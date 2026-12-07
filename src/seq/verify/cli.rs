//! `helixloom verify`: say whether reads show that a sequence is the expected one.

use super::{report, verify, Options, Report};
use crate::pipeline::steps::read_fasta;
use crate::seq::variants::reads;

pub const USAGE: &str = "\
Usage: helixloom verify [options] EXPECTED READS...

  Map reads (Sanger or nanopore; FASTA or FASTQ, packed with gzip or not) to the EXPECTED sequence (FASTA), call the consensus, and say PASS or FAIL
  with the evidence: the reads, the depth, the positions with too few reads, the differences from the expected sequence, and the identity of
  the consensus to it (docs/VERIFY.md). It passes when enough positions are covered, the reads there bear out the expected sequence, no reads
  break off and there are no more differences than allowed. The exit code is 0 for PASS, 2 for FAIL and 1 for an error.

  -c, --circular         the expected sequence is a circle (a plasmid): reads that cross its start count
  --min_depth N          the fewest usable reads over a position for it to be covered (default 5)
  --min_coverage P       the share of the positions that must be covered, in percent (default 100)
  --max_differences N    the most differences from the expected sequence that still pass (default 0)
  --end_margin N         positions at each end of a sequence that is not a circle that are not asked about (default 30; at most a
                         quarter of the sequence)
  --min_mapq N           the lowest mapping quality of a read that is used (default 0; not for a circle)
  --min_quality Q        the lowest quality of a call of a difference (default 20)
  --format F             text (default), tsv or json
  -o, --output FILE      write the report here (the standard output when left out)
  --consensus FILE       also write the consensus as FASTA
  -h, --help             this text
";

struct Args {
    expected: String,
    reads: Vec<String>,
    options: Options,
    format: String,
    output: Option<String>,
    consensus: Option<String>,
}

fn number<T: std::str::FromStr>(flag: &str, value: &str) -> Result<T, String> {
    value
        .parse()
        .map_err(|_| format!("{flag} needs a number, not {value}."))
}

fn parse(args: &[String]) -> Result<Args, String> {
    let mut o = Options::default();
    let (mut format, mut output, mut consensus) = ("text".to_string(), None, None);
    let mut files = Vec::new();
    let mut it = args.iter();
    while let Some(flag) = it.next() {
        let mut value = || {
            it.next()
                .cloned()
                .ok_or_else(|| format!("{flag} needs a value."))
        };
        match flag.as_str() {
            "-c" | "--circular" => o.circular = true,
            "--min_depth" => o.min_depth = number(flag, &value()?)?,
            "--min_coverage" => o.min_coverage = number::<f64>(flag, &value()?)? / 100.0,
            "--max_differences" => o.max_differences = number(flag, &value()?)?,
            "--end_margin" => o.end_margin = number(flag, &value()?)?,
            "--min_mapq" => o.min_mapq = number(flag, &value()?)?,
            "--min_quality" => o.call_quality = number(flag, &value()?)?,
            "--format" => {
                format = value()?;
                if !["text", "tsv", "json"].contains(&format.as_str()) {
                    return Err(format!("--format is text, tsv or json, not {format}."));
                }
            }
            "-o" | "--output" => output = Some(value()?),
            "--consensus" => consensus = Some(value()?),
            other if other.starts_with('-') && other.len() > 1 => {
                return Err(format!(
                    "{other} is not an option (`helixloom verify --help`)."
                ))
            }
            path => files.push(path.to_string()),
        }
    }
    if files.len() < 2 {
        return Err("Name the EXPECTED sequence and the READS.".into());
    }
    let expected = files.remove(0);
    Ok(Args {
        expected,
        reads: files,
        options: o,
        format,
        output,
        consensus,
    })
}

/// The report for an expected FASTA text and reads.
pub fn run_inner(args: &[String]) -> Result<(Report, String), String> {
    let a = parse(args)?;
    let text = crate::seq::gzip::read_to_string(&a.expected)
        .map_err(|e| format!("Could not read {}: {e}", a.expected))?;
    let expected: Vec<(String, Vec<u8>)> = read_fasta(&text)
        .into_iter()
        .map(|(h, s)| {
            (
                h.split_whitespace().next().unwrap_or("unnamed").to_string(),
                s,
            )
        })
        .collect();
    if expected.is_empty() {
        return Err(format!(
            "{} holds no sequence (it should be FASTA).",
            a.expected
        ));
    }
    let found = reads::load_files(&a.reads)?;
    let r = verify(&expected, &found, &a.options)?;
    let body = match a.format.as_str() {
        "tsv" => report::tsv(&r),
        "json" => report::json(&r),
        _ => report::text(&r),
    };
    match &a.output {
        Some(path) => {
            std::fs::write(path, &body).map_err(|e| format!("Could not write {path}: {e}"))?
        }
        None => print!("{body}"),
    }
    if let Some(path) = &a.consensus {
        std::fs::write(path, report::consensus_fasta(&r))
            .map_err(|e| format!("Could not write {path}: {e}"))?;
    }
    Ok((r, body))
}

pub fn run(args: &[String]) -> i32 {
    if args.is_empty() || args.iter().any(|a| a == "-h" || a == "--help") {
        print!("{USAGE}");
        return 0;
    }
    match run_inner(args) {
        Ok((r, _)) => {
            if r.pass {
                0
            } else {
                2
            }
        }
        Err(why) => {
            eprintln!("{why}");
            1
        }
    }
}

#[cfg(test)]
mod tests;
