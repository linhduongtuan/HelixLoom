//! `helixloom subalign`: align short reads to a reference, SAM out.

use super::{align_reads, Options};
use crate::seq::variants::{reads, sam};

pub const USAGE: &str = "\
Usage: helixloom subalign [options] REFERENCE READS...

  Align short reads (Illumina) to a reference by seed-and-vote, after the Subread aligner (Liao, Smyth and Shi, Nucleic Acids Research 2013),
  written from its paper (docs/SUBALIGN.md). REFERENCE is FASTA; READS are FASTA or FASTQ files (packed with gzip or not), each read on its own (no
  pairs). The answer is SAM, one line a read; its mapping quality is the paper's score, 0 to 200, divided by the number of places that are as
  good (their number is the tag NH). The whole read is aligned over the diagonals its subreads give, with gaps of up to -I bases; a tail that
  does not fit is clipped. Subread was not run, and no accuracy is claimed.

  -o FILE      where to write the SAM (the standard output when left out)
  -n N         the places of a read that 16-base subreads are taken at (default 10)
  -m N         the fewest subreads that must agree on a place (default 3)
  -I N         the longest insertion or deletion (default 5, at most 200)
  -f N         16 bases that occur more often than this in the reference are not looked up (default 24)
  -h, --help   this text
";

struct Args {
    options: Options,
    output: Option<String>,
    reference: String,
    reads: Vec<String>,
}

fn number(flag: &str, value: &str) -> Result<usize, String> {
    value
        .parse()
        .map_err(|_| format!("{flag} needs a whole number, not {value}."))
}

fn parse(args: &[String]) -> Result<Args, String> {
    let mut options = Options::default();
    let mut output = None;
    let mut files = Vec::new();
    let mut it = args.iter();
    while let Some(flag) = it.next() {
        let mut value = || {
            it.next()
                .cloned()
                .ok_or_else(|| format!("{flag} needs a value."))
        };
        match flag.as_str() {
            "-o" | "--output" => output = Some(value()?),
            "-n" => options.subreads = number(flag, &value()?)?,
            "-m" => options.min_votes = number(flag, &value()?)?,
            "-I" => options.max_indel = number(flag, &value()?)?,
            "-f" => options.most_repeats = number(flag, &value()?)?,
            other if other.starts_with('-') && other.len() > 1 => {
                return Err(format!(
                    "{other} is not an option (`helixloom subalign --help`)."
                ))
            }
            path => files.push(path.to_string()),
        }
    }
    if files.len() < 2 {
        return Err("Name the REFERENCE and the READS.".into());
    }
    let reference = files.remove(0);
    Ok(Args {
        options,
        output,
        reference,
        reads: files,
    })
}

/// Reads, aligns and writes; the answer is what to tell the user.
fn run_inner(args: &[String]) -> Result<String, String> {
    let a = parse(args)?;
    let targets: Vec<(String, Vec<u8>)> = reads::load_files(std::slice::from_ref(&a.reference))?
        .into_iter()
        .map(|r| (r.name, r.seq))
        .collect();
    let given = reads::load_files(&a.reads)?;
    let found = align_reads(&targets, &given, &a.options)?;
    let mapped = found.records.iter().filter(|r| r.mapped()).count();
    let text = sam::write(&found);
    match &a.output {
        Some(path) => {
            std::fs::write(path, text).map_err(|e| format!("Could not write {path}: {e}"))?
        }
        None => to_standard_output(&text, &mut std::io::stdout().lock())?,
    }
    Ok(format!("{} reads, {mapped} mapped.\n", given.len()))
}

/// Writes the SAM to the standard output; a reader that stops early (`| head`) is not an error.
fn to_standard_output(text: &str, out: &mut impl std::io::Write) -> Result<(), String> {
    match out.write_all(text.as_bytes()).and_then(|()| out.flush()) {
        Err(e) if e.kind() != std::io::ErrorKind::BrokenPipe => {
            Err(format!("Could not write the SAM: {e}"))
        }
        _ => Ok(()),
    }
}

pub fn run(args: &[String]) -> i32 {
    if args.is_empty() || args.iter().any(|a| a == "-h" || a == "--help") {
        print!("{USAGE}");
        return 0;
    }
    match run_inner(args) {
        Ok(log) => {
            eprint!("{log}");
            0
        }
        Err(why) => {
            eprintln!("{why}");
            1
        }
    }
}

#[cfg(test)]
mod tests;
