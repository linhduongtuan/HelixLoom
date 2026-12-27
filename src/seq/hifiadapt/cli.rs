//! The command line of `helixloom hifiadapt` (alias `hifiadapterfilt`).

use super::index::{built_in, load_adapters, seeding_is_complete, Index};
use super::output::{Outputs, Places, Staging};
use super::run::{filter, stats_text, Batching, Tally};
use super::Options;
use crate::seq::gfastats::cli::{can_be_put, same_file};
use std::path::Path;

pub const USAGE: &str = "\
Usage: helixloom hifiadapt [options] INPUT...      (also: helixloom hifiadapterfilt)

  Remove the PacBio HiFi (CCS) reads that still hold adapter sequence, after HiFiAdapterFilt (Sim, Corpuz, Simmonds and Geib, BMC
  Genomics 2022; docs/HIFIADAPT.md), written from its README alone: none of its code and none of its adapter database was read, and it
  was not run. It searches with BLAST+; there is no BLAST here, so the adapters are found by this program's own search (exact seeds of 11
  bases, then a local alignment), and no agreement with HiFiAdapterFilt is claimed.

  INPUT is one or more files of reads: a PacBio BAM (BGZF as every BAM is; unaligned reads, the bases as the file has them), FASTQ or
  FASTA (the README names BAM and FASTQ only), the last two packed with gzip or not; the kind is told by the first bytes of the file, not
  by its name, and SAM text is not read. The original runs on every
  sequence file of the working directory when it is given none: here the files must be named. The files are read as they come, a batch
  of reads at a time. A read is removed when an adapter is found anywhere in it, on either strand.

  For each INPUT, four files are written (and nothing else), all or none of them, and never over a file that the run reads:
    PREFIX.contaminant.blastout   the hits that pass, a line each, as BLAST's -outfmt 6 has them (the e-value is -, the bit score is the
                                  score of the alignment)
    PREFIX.blocklist              the names (the header up to the first blank) of the reads that were removed, in the order of the input
    PREFIX.filt.fastq.gz          the reads without an adapter, in the order of the input, as FASTQ packed with gzip; a read without
                                  qualities (FASTA, or a BAM that has none) is given the quality I (Phred 40) at every base
    PREFIX.stats                  the numbers of reads and bases in, removed and kept, and the settings, a name, a tab and a value a line

  -p, --prefix PREFIX    the start of the names of the files (with one INPUT only); otherwise the name of each INPUT without its
                         .gz and its .bam, .fastq, .fq, .fasta, .fa or .fna
  -o, --outdir DIR       where the files go, made when it is not there [.]
  -l, --min-length N     the least length of a hit, in columns of its alignment [44]
  -m, --min-match P      the least identity of a hit, in percent of its columns (above 0, at most 100) [97]
  -t, --threads N        the most threads; 0 or not given: every core. The files are the same whatever N is
  --adapters FASTA       the adapters searched, in place of the built-in one (the PacBio SMRTbell blunt adapter, 45 bases, as the author
                         of this code knew it, not checked against any database); each record and its reverse complement is searched;
                         can be given again for more files
  -h, --help             this text

  Not built: the mode of HiFiAdapterFilt that takes the report of NCBI FCS-adaptor (-f and -r), since its README does not give the format.
  Exit status: 0 done; 1 a file could not be read or written or is not what it should be; 2 the command line is wrong (an output that
  would be written over an input is that too, and is refused before anything is read or written).
";

/// Why a run did not end well: a command line that is wrong, or work that failed.
#[derive(Debug, PartialEq, Eq)]
pub enum Failure {
    Usage(String),
    Work(String),
}

impl Failure {
    pub fn message(&self) -> &str {
        match self {
            Failure::Usage(m) | Failure::Work(m) => m,
        }
    }

    pub fn code(&self) -> i32 {
        match self {
            Failure::Usage(_) => 2,
            Failure::Work(_) => 1,
        }
    }
}

#[derive(Debug)]
pub(super) struct Args {
    prefix: Option<String>,
    outdir: String,
    options: Options,
    adapters: Vec<String>,
    inputs: Vec<String>,
}

fn number<T: std::str::FromStr>(flag: &str, value: &str) -> Result<T, String> {
    value
        .parse()
        .map_err(|_| format!("{flag} needs a whole number, not {value}."))
}

fn percent(flag: &str, value: &str) -> Result<f64, String> {
    let x = value.parse::<f64>().ok();
    x.filter(|x| x.is_finite() && *x > 0.0 && *x <= 100.0)
        .ok_or(format!(
            "{flag} is a percent above 0 and at most 100, not {value}."
        ))
}

pub(super) fn parse(args: &[String]) -> Result<Args, String> {
    let mut a = Args {
        prefix: None,
        outdir: ".".to_string(),
        options: Options::default(),
        adapters: Vec::new(),
        inputs: Vec::new(),
    };
    let (mut rest, mut files_only) = (args.iter(), false);
    while let Some(arg) = rest.next() {
        if files_only || !arg.starts_with('-') {
            a.inputs.push(arg.clone());
            continue;
        }
        let (flag, inline) = match arg.split_once('=') {
            Some((flag, value)) if flag.starts_with("--") => (flag, Some(value.to_string())),
            _ => (arg.as_str(), None),
        };
        let mut value = || {
            let given = inline.clone().or_else(|| rest.next().cloned());
            given.ok_or(format!("{flag} needs a value."))
        };
        match flag {
            "--" => files_only = true,
            "-p" | "--prefix" => a.prefix = Some(value()?),
            "-o" | "--outdir" => a.outdir = value()?,
            "-l" | "--min-length" => a.options.min_length = number(flag, &value()?)?,
            "-m" | "--min-match" => a.options.min_identity = percent(flag, &value()?)?,
            "-t" | "--threads" => a.options.threads = number(flag, &value()?)?,
            "--adapters" => a.adapters.push(value()?),
            "-f" | "-r" => {
                return Err(format!(
                    "{flag}: the mode that takes the report of NCBI FCS-adaptor is not built (its README does not give the format)."
                ))
            }
            _ => {
                return Err(format!(
                    "{arg} is not an option here (`helixloom hifiadapt --help`)."
                ))
            }
        }
    }
    check(&a)?;
    Ok(a)
}

fn check(a: &Args) -> Result<(), String> {
    if a.inputs.is_empty() {
        return Err("No input file: name one or more files of reads (the original's run on every file of the working directory is not done here).".into());
    }
    if a.inputs.iter().any(|i| i.is_empty() || i == "-") {
        return Err("An input must be a file: the standard input is not read.".into());
    }
    if a.options.min_length == 0 {
        return Err("-l is a number of columns, at least 1.".into());
    }
    match &a.prefix {
        Some(p) if p.is_empty() => Err("-p needs a name.".into()),
        Some(_) if a.inputs.len() > 1 => {
            Err("-p names the files of one input: with several inputs leave it out, and each file gives its own.".into())
        }
        _ => Ok(()),
    }
}

/// The name of a file without a last `.gz` and then without a last `.bam`, `.fastq`, `.fq`, `.fasta`, `.fa` or `.fna`.
fn stem(path: &str) -> Result<String, String> {
    let name = Path::new(path)
        .file_name()
        .map_or_else(String::new, |n| n.to_string_lossy().into_owned());
    let cut = |name: &str, endings: &[&str]| -> usize {
        let lower = name.to_ascii_lowercase();
        let ending = endings.iter().find(|e| lower.ends_with(**e));
        name.len() - ending.map_or(0, |e| e.len())
    };
    let name = &name[..cut(&name, &[".gz"])];
    let stem = &name[..cut(name, &[".bam", ".fastq", ".fq", ".fasta", ".fa", ".fna"])];
    match (stem.is_empty(), name.is_empty()) {
        (false, _) => Ok(stem.to_string()),
        (true, false) => Ok(name.to_string()),
        (true, true) => Err(format!("No prefix can be made from {path}: give -p.")),
    }
}

fn places(a: &Args) -> Result<Vec<Places>, String> {
    a.inputs
        .iter()
        .map(|input| {
            let prefix = match &a.prefix {
                Some(prefix) => prefix.clone(),
                None => stem(input)?,
            };
            Ok(Places::new(&a.outdir, &prefix))
        })
        .collect()
}

/// No output is a file that the run reads, none is another's, and each could be put where it goes: found before any work is done.
fn check_places(a: &Args, places: &[Places]) -> Result<(), String> {
    let reads: Vec<&String> = a.inputs.iter().chain(&a.adapters).collect();
    let outputs: Vec<&str> = places.iter().flat_map(Places::all).collect();
    for (n, out) in outputs.iter().enumerate() {
        if reads.iter().any(|read| same_file(out, read)) {
            return Err(format!(
                "{out} is read by this run: it is not written over."
            ));
        }
        if outputs[..n].iter().any(|other| same_file(out, other)) {
            return Err(format!(
                "{out} would be written twice: two inputs give the same prefix (rename one of them, or run them one at a time, each with an -o of its own)."
            ));
        }
        can_be_put(out)?;
    }
    Ok(())
}

fn adapters_of(a: &Args) -> Result<(Index, String), String> {
    if a.adapters.is_empty() {
        return Ok((Index::new(&built_in()), "built-in".to_string()));
    }
    let mut all = Vec::new();
    for path in &a.adapters {
        all.extend(load_adapters(path)?);
    }
    Ok((Index::new(&all), a.adapters.join(",")))
}

fn readable(path: &str) -> Result<(), String> {
    match std::fs::metadata(path) {
        Ok(m) if m.is_file() => Ok(()),
        Ok(_) => Err(format!("Could not read {path}: it is not a plain file.")),
        Err(e) => Err(format!("Could not read {path}: {e}")),
    }
}

fn summary(input: &str, t: &Tally, places: &Places) -> String {
    let share = if t.reads == 0 {
        "0".to_string()
    } else {
        format!("{:.2}", 100.0 * t.removed as f64 / t.reads as f64)
    };
    let mut said = format!(
        "{input}: {} reads, {} removed ({share} %), {} kept; {} hits. Files: {}, {}, {}, {}.",
        t.reads,
        t.removed,
        t.reads - t.removed,
        t.hits,
        places.blast,
        places.block,
        places.fastq,
        places.stats
    );
    if t.reads == 0 {
        said.push_str(" The file holds no reads.");
    }
    said
}

fn notes(a: &Args, index: &Index) -> Vec<String> {
    let o = &a.options;
    let mut said = Vec::new();
    if !seeding_is_complete(o.min_length, o.min_identity, index.longest()) {
        said.push(format!(
            "With -l {} and -m {} a hit can hold no run of 11 matching bases, which the search needs to find it: some hits that pass will be missed (docs/HIFIADAPT.md).",
            o.min_length, o.min_identity
        ));
    }
    said
}

/// The work of a run, with `batching` reads held at a time.
pub(super) fn run_with(args: &[String], batching: Batching) -> Result<Vec<String>, Failure> {
    let a = parse(args).map_err(Failure::Usage)?;
    let places = places(&a).map_err(Failure::Usage)?;
    check_places(&a, &places).map_err(Failure::Usage)?;
    work(&a, &places, batching).map_err(Failure::Work)
}

fn work(a: &Args, places: &[Places], batching: Batching) -> Result<Vec<String>, String> {
    a.inputs.iter().try_for_each(|input| readable(input))?;
    let (index, adapters) = adapters_of(a)?;
    let mut said = notes(a, &index);
    let mut staging = Staging::default();
    for (input, places) in a.inputs.iter().zip(places) {
        let mut out = Outputs::open(&mut staging, places)?;
        let tally = filter(&index, &a.options, batching, input, &mut out)?;
        out.finish(&stats_text(input, &adapters, &a.options, &tally), places)?;
        said.push(summary(input, &tally, places));
    }
    staging.commit()?;
    Ok(said)
}

/// What the run says; the answers are files.
pub fn run_inner(args: &[String]) -> Result<Vec<String>, Failure> {
    run_with(args, Batching::default())
}

pub fn run(args: &[String]) -> i32 {
    if args.is_empty() || args.iter().any(|a| a == "-h" || a == "--help") {
        print!("{USAGE}");
        return 0;
    }
    match run_inner(args) {
        Ok(said) => {
            for line in said {
                eprintln!("{line}");
            }
            0
        }
        Err(failure) => {
            eprintln!("error: {}", failure.message());
            failure.code()
        }
    }
}
