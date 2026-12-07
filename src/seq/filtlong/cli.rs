//! `helixloom filtlong`: filter long reads by length and quality, FASTQ (or FASTA) out.

use super::kmers::{KmerSet, SEEN};
use super::records::Input;
use super::units::parse_size;
use super::{filter, Options, Summary};
use std::io::{Read, Write};
use std::path::PathBuf;

pub const USAGE: &str = "\
Usage: helixloom filtlong [options] READS > filtered.fastq

  Filter long reads (Nanopore, PacBio) by length and quality, after Filtlong (Ryan Wick), written from its README (docs/FILTLONG.md). READS
  is a FASTQ file packed with gzip or not, or - for the standard input (as in `cat *.fastq.gz | helixloom filtlong ... -`; it is copied to a
  temporary file, since the reads are read twice). What is kept goes to the standard output in the order it came, and what was done to the standard
  error. A file is not held in memory, so a set of gigabases is no trouble. The scores are this program's own reading of the README, which
  does not give the formulas. Filtlong was not run, and no agreement with it is claimed.

  Keep only the best reads (best by score, whole reads):
  -t, --target_bases N    the best reads up to this many bases (a size: 500000000, 500m, 0.5g); the keeping stops at the first read that
                          would take the total past it, so a target under the best read's length keeps nothing
  -p, --keep_percent P    throw out the worst reads, so long as no more than the rest of P percent of the bases that pass the thresholds
                          below go (more than 0, at most 100); with both, the smaller number of reads is kept

  Drop reads outright (nothing is dropped unless asked; qualities are on a scale of 0 to 100, the percentage of bases that are right,
  not Phred):
  -l, --min_length N      shorter than this (a size: 1000, 1kb)
  -L, --max_length N      longer than this
  -q, --min_mean_q Q      mean quality under this
  --min_window_q Q        window quality under this (the lowest mean quality of any window of --window_size bases)

  Judge reads by a reference instead of by their Phred scores (a base is right when it lies in a 16-mer of the reference; both strands):
  -a, --assembly FILE     a reference assembly, FASTA
  -1, --short_1 FILE      reference short reads, FASTQ or FASTA (a 16-mer must be seen 3 times); with -2 for the mate file
  -2, --short_2 FILE      the other short read file
                          (a reference is packed with gzip or not and, read once, may be a pipe; with one, FASTA reads are allowed
                          and come out as FASTA)
  --trim                  cut the bases at each end of a read that the reference does not support
  --split N               cut a read where N or more bases in a row are not supported (a size). A piece is named ID_START-END (from 1),
                          and the thresholds and the score judge the pieces

  How much each counts in the score (default 1 each; 0 leaves it out):
  --length_weight W
  --mean_q_weight W
  --window_q_weight W

  --window_size N         the window of the window quality (default 250)
  --verbose               a line a piece to the standard error: id, range, length, mean quality, window quality, score, what became of it
  --version               the version
  -h, --help              this text
";

struct Args {
    input: String,
    assembly: Option<String>,
    short_1: Option<String>,
    short_2: Option<String>,
    options: Options,
    verbose: bool,
}

fn size(flag: &str, value: &str) -> Result<u64, String> {
    parse_size(value).map_err(|e| format!("{flag}: {e}"))
}

fn float(flag: &str, value: &str) -> Result<f64, String> {
    value
        .parse::<f64>()
        .ok()
        .filter(|x| x.is_finite())
        .ok_or_else(|| format!("{flag} needs a number, not {value}."))
}

/// Remembers a file named for an option, and refuses it named twice.
fn once(slot: &mut Option<String>, flag: &str, value: String) -> Result<(), String> {
    if slot.is_some() {
        return Err(format!("{flag} was given twice."));
    }
    *slot = Some(value);
    Ok(())
}

fn parse(args: &[String]) -> Result<Args, String> {
    let mut o = Options::default();
    let (mut assembly, mut short_1, mut short_2, mut verbose) = (None, None, None, false);
    let mut inputs = Vec::new();
    let mut it = args.iter();
    while let Some(arg) = it.next() {
        if arg == "--" {
            inputs.extend(it.by_ref().cloned());
            break;
        }
        // `--option=value` is the same as `--option value`
        let (flag, mut inline) = match arg.split_once('=') {
            Some((flag, value)) if flag.starts_with("--") => (flag, Some(value.to_string())),
            _ => (arg.as_str(), None),
        };
        let mut value = || {
            inline
                .take()
                .or_else(|| it.next().cloned())
                .ok_or_else(|| format!("{flag} needs a value."))
        };
        match flag {
            "-t" | "--target_bases" => o.target_bases = Some(size(flag, &value()?)?),
            "-p" | "--keep_percent" => o.keep_percent = Some(float(flag, &value()?)?),
            "-l" | "--min_length" => o.min_length = Some(size(flag, &value()?)?),
            "-L" | "--max_length" => o.max_length = Some(size(flag, &value()?)?),
            "-q" | "--min_mean_q" => o.min_mean_q = Some(float(flag, &value()?)?),
            "--min_window_q" => o.min_window_q = Some(float(flag, &value()?)?),
            "-a" | "--assembly" => once(&mut assembly, flag, value()?)?,
            "-1" | "--short_1" => once(&mut short_1, flag, value()?)?,
            "-2" | "--short_2" => once(&mut short_2, flag, value()?)?,
            "--length_weight" => o.weights.length = float(flag, &value()?)?,
            "--mean_q_weight" => o.weights.mean_q = float(flag, &value()?)?,
            "--window_q_weight" => o.weights.window_q = float(flag, &value()?)?,
            "--window_size" => {
                o.window_size = usize::try_from(size(flag, &value()?)?).unwrap_or(usize::MAX)
            }
            "--split" => o.split = Some(size(flag, &value()?)?),
            "--trim" | "--verbose" if inline.is_some() => {
                return Err(format!("{flag} takes no value."))
            }
            "--trim" => o.trim = true,
            "--verbose" => verbose = true,
            other if other.starts_with('-') && other.len() > 1 => {
                return Err(format!(
                    "{other} is not an option (`helixloom filtlong --help`; a file that begins with - can follow --)."
                ))
            }
            path => inputs.push(path.to_string()),
        }
    }
    let [input] = <[String; 1]>::try_from(inputs).map_err(|v| {
        if v.is_empty() {
            "Name the READS (a file, or - for the standard input).".to_string()
        } else {
            format!(
                "Name one file of READS, not {}: join them first (cat a.fastq b.fastq).",
                v.len()
            )
        }
    })?;
    if short_2.is_some() && short_1.is_none() {
        return Err("-2 needs -1: the short reads come as -1 (and -2 for their mates).".into());
    }
    if assembly.is_some() && short_1.is_some() {
        return Err(
            "Give an assembly (-a) or short reads (-1, -2) as the reference, not both.".into(),
        );
    }
    Ok(Args {
        input,
        assembly,
        short_1,
        short_2,
        options: o,
        verbose,
    })
}

/// A writer for the standard output that notes when the reader has gone (`| head`): the error ends the work, and the caller then ends
/// quietly.
pub struct Gentle<W: Write> {
    inner: W,
    pub closed: bool,
}

impl<W: Write> Gentle<W> {
    pub fn new(inner: W) -> Self {
        Gentle {
            inner,
            closed: false,
        }
    }

    fn note<T>(&mut self, result: std::io::Result<T>) -> std::io::Result<T> {
        if let Err(e) = &result {
            self.closed |= e.kind() == std::io::ErrorKind::BrokenPipe;
        }
        result
    }
}

impl<W: Write> Write for Gentle<W> {
    fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
        let result = self.inner.write(buf);
        self.note(result)
    }

    fn flush(&mut self) -> std::io::Result<()> {
        let result = self.inner.flush();
        self.note(result)
    }
}

/// The standard input copied into a temporary file (the reads are read twice), which is removed when this is dropped.
struct Spool(PathBuf);

impl Spool {
    fn copy(stdin: &mut dyn Read) -> Result<Spool, String> {
        static NUMBER: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
        let path = std::env::temp_dir().join(format!(
            "helixloom-filtlong-{}-{}.reads",
            std::process::id(),
            NUMBER.fetch_add(1, std::sync::atomic::Ordering::Relaxed)
        ));
        Spool::copy_into(path, stdin)
    }

    /// The standard input copied into a new file at `path`; the file is gone again if the copying fails.
    fn copy_into(path: PathBuf, stdin: &mut dyn Read) -> Result<Spool, String> {
        let mut file = std::fs::OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(&path)
            .map_err(|e| format!("Could not make {}: {e}", path.display()))?;
        // (made before it is filled, so that a failure part way is cleaned up too)
        let spool = Spool(path);
        std::io::copy(stdin, &mut file)
            .map_err(|e| format!("Could not read the standard input: {e}"))?;
        Ok(spool)
    }
}

impl Drop for Spool {
    fn drop(&mut self) {
        let _ = std::fs::remove_file(&self.0);
    }
}

/// An error unless `path` is a file that can be read twice (not a pipe, a process substitution or a terminal).
fn regular_file(path: &str) -> Result<(), String> {
    let meta = std::fs::metadata(path).map_err(|e| format!("Could not read {path}: {e}"))?;
    if !meta.is_file() {
        return Err(format!(
            "{path} is not a file, and the reads are read twice: give - to read them from the standard input (a pipe, as in `cat *.fastq.gz | helixloom filtlong ... -`)."
        ));
    }
    Ok(())
}

fn reference(a: &Args) -> Result<Option<KmerSet>, String> {
    if let Some(file) = &a.assembly {
        return KmerSet::from_assembly(Input::Path(file.clone()).records()?).map(Some);
    }
    let Some(first) = &a.short_1 else {
        return Ok(None);
    };
    let inputs: Vec<Input> = std::iter::once(first)
        .chain(a.short_2.as_ref())
        .map(|f| Input::Path(f.clone()))
        .collect();
    let mut records = Vec::new();
    for input in &inputs {
        records.push(input.records()?);
    }
    KmerSet::from_short_reads(records.into_iter().flatten(), SEEN).map(Some)
}

fn tell(s: &Summary) -> String {
    let dropped = [
        (s.too_short, "too short"),
        (s.too_long, "too long"),
        (s.low_mean, "mean quality too low"),
        (s.low_window, "window quality too low"),
        (s.cut, "not among the best"),
        (s.empty, "nothing left of the read"),
    ];
    let why: Vec<String> = dropped
        .iter()
        .filter(|d| d.0 > 0)
        .map(|d| format!("{} {}", d.0, d.1))
        .collect();
    format!(
        "{} reads, {} bases in; {} reads or pieces, {} bases kept{}\n",
        s.reads,
        s.bases,
        s.kept,
        s.kept_bases,
        if why.is_empty() {
            String::new()
        } else {
            format!(" (dropped: {})", why.join(", "))
        }
    )
}

/// Does the work: the kept reads go to `out`, the lines of `--verbose` to `err`; the answer is what to tell the user. The reads are
/// looked at first, so that a wrong name is found before a reference is read.
pub fn run_with(
    args: &[String],
    stdin: &mut dyn Read,
    out: &mut dyn Write,
    err: &mut dyn Write,
) -> Result<String, String> {
    let a = parse(args)?;
    a.options
        .check(a.assembly.is_some() || a.short_1.is_some())?;
    let spool;
    let input = if a.input == "-" {
        spool = Spool::copy(stdin)?;
        Input::Path(spool.0.to_string_lossy().into_owned())
    } else {
        regular_file(&a.input)?;
        Input::Path(a.input.clone())
    };
    // opening it finds a file that cannot be unpacked or is not reads
    input.records()?;
    let reference = reference(&a)?;
    let verbose = a.verbose.then_some(err);
    let summary = filter(&input, reference.as_ref(), &a.options, out, verbose)?;
    Ok(tell(&summary))
}

/// Writes to the standard error and does not mind if it is closed.
fn say(text: &str) {
    let _ = write!(std::io::stderr(), "{text}");
}

pub fn run(args: &[String]) -> i32 {
    if args.is_empty() || args.iter().any(|a| a == "-h" || a == "--help") {
        print!("{USAGE}");
        return 0;
    }
    if args.iter().any(|a| a == "--version") {
        println!("helixloom filtlong {}", env!("CARGO_PKG_VERSION"));
        return 0;
    }
    let mut out = Gentle::new(std::io::BufWriter::new(std::io::stdout().lock()));
    let mut err = std::io::BufWriter::new(std::io::stderr().lock());
    let answer = run_with(args, &mut std::io::stdin().lock(), &mut out, &mut err);
    // (dropping the buffered writer writes what it holds, which is the lines of --verbose)
    drop(err);
    match answer {
        Ok(log) => {
            say(&log);
            0
        }
        // a reader that stopped early (`| head`) is not a fault
        Err(_) if out.closed => 0,
        Err(why) => {
            say(&format!("{why}\n"));
            1
        }
    }
}

#[cfg(test)]
mod tests;
