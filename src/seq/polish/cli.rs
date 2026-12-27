//! `helixloom polish` (also `helixloom racon`): the command line. See `seq::polish` for the method.

use super::overlap;
use super::seqs::{self, Loaded, Seq};
use super::{fasta, polish, Options, Report};
use crate::seq::gfastats::cli::{can_be_put, put, same_file};
use crate::seq::gzip;
use crate::seq::minimap::{map_text, Named, Options as MapOptions};
use std::io::Write as _;

pub const USAGE: &str = "\
Usage: helixloom polish [options] READS OVERLAPS TARGETS > polished.fasta
       helixloom polish [options] --map READS TARGETS > polished.fasta       (the same as: READS - TARGETS)
       (also `helixloom racon`)

  Put the bases of TARGETS (a draft assembly) right with the READS that overlap them, or, with -f, correct reads with the reads that
  overlap them, after Racon (Vaser et al., Genome Res 2017; docs/POLISH.md). Written from Racon's README only: none of its source was
  read, it was not run, and the rules the README leaves open are this program's own (docs/POLISH.md). FASTA or FASTQ for READS and
  TARGETS; OVERLAPS is PAF (with or without cg:Z:), SAM or MHAP; any of them packed with gzip or not. The answer is FASTA on standard
  output, `NAME LN:i:length RC:i:reads XC:f:share of windows polished` in each header.

  With --map, or - for OVERLAPS, this program's own mapper (`helixloom map`) makes the overlaps: READS against TARGETS (with -f, in the
  manner of -x ava-ont, so that READS and TARGETS should be the same file). The mapper uses all the cores whatever -t says.

  -u, --include-unpolished      also write targets of which no window was polished, as they are
  -f, --fragment-correction     correct reads: OVERLAPS holds each overlap both ways, and a read is not overlapped with itself
  -w, --window-length N         the bases of a window, on which the partial-order alignment is done [500]
  -q, --quality-threshold F     the lowest mean Phred quality of the part of a read in a window (reads with qualities only) [10.0]
  -e, --error-threshold F       the highest error rate of an overlap, 0 to 1 (mismatches and gaps over the columns of the alignment) [0.3]
      --no-trimming             do not cut the start of the first window and the end of the last back to where half the reads pass
  -m, --match N                 score of a match, 1 to 100 [3]
  -x, --mismatch N              score of a mismatch, -100 to -1 [-5]
  -g, --gap N                   score of each base of a gap, -100 to -1 [-4]
  -t, --threads N               threads, 0 for one for each core [0]; the answer is the same for any number
      --map                     make the overlaps with the program's own mapper (two files: READS TARGETS)
  -o, --output FILE             write the answer to FILE instead (never over a file that is read; put whole or not at all)
  -h, --help                    this text

  A value goes after its flag as `-w 300` or, for the long names, as `--window-length=300`.
";

#[derive(Debug)]
pub(super) struct Args {
    reads: String,
    /// `None` to map the reads to the targets here.
    overlaps: Option<String>,
    targets: String,
    output: Option<String>,
    options: Options,
}

fn number<T: std::str::FromStr>(flag: &str, value: &str) -> Result<T, String> {
    value
        .parse()
        .map_err(|_| format!("{flag} needs a whole number, not {value}."))
}

fn decimal(flag: &str, value: &str) -> Result<f64, String> {
    value
        .parse()
        .map_err(|_| format!("{flag} needs a number, not {value}."))
}

/// The files of the three names, or what is wrong with how many there are.
fn files(map: bool, given: &[String]) -> Result<(String, Option<String>, String), String> {
    match (map, given) {
        (true, [reads, targets]) => Ok((reads.clone(), None, targets.clone())),
        (false, [reads, overlaps, targets]) => {
            let overlaps = (overlaps != "-").then(|| overlaps.clone());
            Ok((reads.clone(), overlaps, targets.clone()))
        }
        (true, _) => Err("--map takes two files: READS TARGETS (no file of overlaps).".into()),
        (false, _) => Err(
            "Three files are needed: READS OVERLAPS TARGETS (OVERLAPS may be -, to map the reads here)."
                .into(),
        ),
    }
}

pub(super) fn parse(args: &[String]) -> Result<Args, String> {
    let mut o = Options::default();
    let (mut output, mut map, mut given) = (None, false, Vec::new());
    let mut rest = args.iter();
    while let Some(arg) = rest.next() {
        let (flag, inline) = match arg.split_once('=') {
            Some((flag, value)) if flag.starts_with("--") => (flag, Some(value.to_string())),
            _ => (arg.as_str(), None),
        };
        let mut value = || {
            let found = inline.clone().or_else(|| rest.next().cloned());
            found.ok_or(format!("{flag} needs a value."))
        };
        match flag {
            "-u" | "--include-unpolished" => o.unpolished = true,
            "-f" | "--fragment-correction" => o.fragment = true,
            "--no-trimming" => o.trim = false,
            "--map" => map = true,
            "-w" | "--window-length" => o.window = number(flag, &value()?)?,
            "-q" | "--quality-threshold" => o.quality = decimal(flag, &value()?)?,
            "-e" | "--error-threshold" => o.error = decimal(flag, &value()?)?,
            "-m" | "--match" => o.scores.matched = number(flag, &value()?)?,
            "-x" | "--mismatch" => o.scores.mismatched = number(flag, &value()?)?,
            "-g" | "--gap" => o.scores.gap = number(flag, &value()?)?,
            "-t" | "--threads" => o.threads = number(flag, &value()?)?,
            "-o" | "--output" => output = Some(value()?),
            _ if arg == "-" || !arg.starts_with('-') => given.push(arg.clone()),
            _ => {
                return Err(format!(
                    "{arg} is not an option here (`helixloom polish --help`)."
                ))
            }
        }
    }
    let (reads, overlaps, targets) = files(map, &given)?;
    o.check()?;
    Ok(Args {
        reads,
        overlaps,
        targets,
        output,
        options: o,
    })
}

/// Before any work: the output is not a file that the run reads, and could be put.
fn guard(a: &Args) -> Result<(), String> {
    let Some(out) = &a.output else {
        return Ok(());
    };
    let inputs = [Some(&a.reads), a.overlaps.as_ref(), Some(&a.targets)];
    if inputs
        .into_iter()
        .flatten()
        .any(|read| same_file(out, read))
    {
        return Err(format!(
            "{out} is read by this run: it is not written over."
        ));
    }
    can_be_put(out)
}

fn named(seqs: &[Seq]) -> Vec<Named> {
    seqs.iter()
        .map(|s| (s.name.clone(), s.bases.clone()))
        .collect()
}

/// The overlaps that the program's own mapper finds, as PAF with the CIGAR; for fragment correction as between reads.
fn mapped(reads: &[Seq], targets: &[Seq], o: &Options) -> Result<Vec<overlap::Overlap>, String> {
    let base = if o.fragment {
        MapOptions::preset("ava-ont").unwrap_or_default()
    } else {
        MapOptions::default()
    };
    let options = MapOptions {
        cigar: true,
        split: !o.fragment,
        ..base
    };
    let text = map_text(&named(targets), &named(reads), &options)
        .map_err(|e| format!("Could not map the reads: {e}"))?;
    if text.trim().is_empty() {
        return Ok(Vec::new());
    }
    overlap::parse(&text)
}

fn overlaps_of(
    a: &Args,
    reads: &Loaded,
    targets: &Loaded,
) -> Result<Vec<overlap::Overlap>, String> {
    match &a.overlaps {
        Some(path) => {
            let text =
                gzip::read_to_string(path).map_err(|e| format!("Could not read {path}: {e}"))?;
            overlap::parse(&text).map_err(|e| format!("{path}: {e}"))
        }
        None => mapped(&reads.seqs, &targets.seqs, &a.options),
    }
}

fn said(r: &Report, written: usize, sequences: usize, mapped: bool, o: &Options) -> Vec<String> {
    let (s, c) = (&r.select, &r.counts);
    let how = if mapped { "mapped here" } else { "read" };
    let mut out = vec![
        format!(
            "{} overlaps {how}; {} used. Left out: {} naming nothing in the files, {} secondary, {} of a read with itself, {} of other lengths than the files', {} with no bases, {} on a part of a read that a longer one holds, {} with an error rate over {}.",
            s.total, s.used, s.unknown, s.secondary, s.same_name, s.length_differs, s.empty, s.repeat, s.over_error, o.error
        ),
        format!(
            "{} of {} windows polished; {} layers used ({} too short, {} under the quality threshold, {} too large for the table of the alignment).",
            r.polished, r.windows, c.layers, c.short, c.weak, c.refused
        ),
        format!("{written} of {sequences} sequences written."),
    ];
    if mapped && o.threads != 0 {
        out.push("-t is not used by the mapper: it uses all the cores.".into());
    }
    out
}

fn write(a: &Args, text: String) -> Result<(), String> {
    match &a.output {
        Some(path) => put(&[(path.as_str(), text.into_bytes())]),
        None => std::io::stdout()
            .lock()
            .write_all(text.as_bytes())
            .map_err(|e| format!("Could not write the answer: {e}")),
    }
}

fn execute(a: &Args) -> Result<Vec<String>, String> {
    guard(a)?;
    let reads = seqs::load(&a.reads)?;
    let targets = seqs::load(&a.targets)?;
    let overlaps = overlaps_of(a, &reads, &targets)?;
    let (records, report) = polish(&reads.seqs, &targets.seqs, &overlaps, &a.options)?;
    let mut lines = said(
        &report,
        records.len(),
        targets.seqs.len(),
        a.overlaps.is_none(),
        &a.options,
    );
    for (loaded, path) in [(&reads, &a.reads), (&targets, &a.targets)] {
        if loaded.empty > 0 {
            lines.push(format!(
                "{} records of {path} have no bases and were left out.",
                loaded.empty
            ));
        }
    }
    write(a, fasta(&records))?;
    Ok(lines)
}

/// What the run says; the answer is on standard output or in the file of `-o`. (`run` does the two steps apart, for its exit codes.)
#[cfg(test)]
pub fn run_inner(args: &[String]) -> Result<Vec<String>, String> {
    execute(&parse(args)?)
}

pub fn run(args: &[String]) -> i32 {
    if args.is_empty() || args.iter().any(|a| a == "-h" || a == "--help") {
        print!("{USAGE}");
        return 0;
    }
    let parsed = match parse(args) {
        Ok(parsed) => parsed,
        Err(e) => {
            eprintln!("error: {e}\nTry `helixloom polish --help`.");
            return 2;
        }
    };
    match execute(&parsed) {
        Ok(lines) => {
            for line in lines {
                eprintln!("{line}");
            }
            0
        }
        Err(e) => {
            eprintln!("error: {e}");
            1
        }
    }
}
