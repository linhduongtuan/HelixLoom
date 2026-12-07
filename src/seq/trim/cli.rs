//! `helixloom trim`: take the poorly aligned columns and sequences out of an alignment (see the module above).

use super::{trim, Rules};
use crate::seq::gfastats::cli::{put, same_file};
use crate::seq::gzip;
use crate::seq::msa::Msa;
use std::io::Write as _;

pub const USAGE: &str = "\
Usage: helixloom trim [options] ALIGNMENT

  Take out the columns of an alignment that are mostly gaps or little conserved, and the sequences that cover too few of the columns
  kept, in the manner of trimAl (Capella-Gutierrez et al., Bioinformatics 2009), whose idea this is and whose automated thresholds it
  does not reproduce (docs/TRIM.md). ALIGNMENT is FASTA (gzip is read), every row the same length, DNA or protein. The trimmed
  alignment is written as FASTA to the standard output; what was kept and taken out goes to the standard error. A share is a number
  from 0 to 1. At least one of the first three options is needed.

  --max-gaps F           drop a column in which more than this share of the sequences have a gap
  --min-conservation S   drop a column whose conservation score (1 for a column of one residue, 0 for an even mix of all) is below this
  --min-coverage F       take out a sequence that has a residue in less than this share of the columns kept; then the columns in
                         which no sequence is left with a residue go too
  --keep-at-least P      keep at least this share of the columns: the best of the dropped ones (fewest gaps, then the most conserved)
                         come back
  --out FILE             write the alignment here instead
  --columns FILE         write the columns kept, counted from 1 in the alignment given, one a line
  -h, --help             this text
";

struct Args {
    alignment: String,
    rules: Rules,
    out: Option<String>,
    columns: Option<String>,
}

fn share(flag: &str, value: &str) -> Result<f64, String> {
    value
        .parse::<f64>()
        .ok()
        .filter(|p| (0.0..=1.0).contains(p))
        .ok_or(format!("{flag} is a number from 0 to 1, not {value}."))
}

fn parse(args: &[String]) -> Result<Args, String> {
    let mut a = Args {
        alignment: String::new(),
        rules: Rules::NONE,
        out: None,
        columns: None,
    };
    let mut files = Vec::new();
    let mut it = args.iter();
    while let Some(arg) = it.next() {
        if !arg.starts_with('-') {
            files.push(arg.clone());
            continue;
        }
        let (flag, inline) = match arg.split_once('=') {
            Some((flag, value)) => (flag, Some(value.to_string())),
            None => (arg.as_str(), None),
        };
        let mut value = || {
            inline
                .clone()
                .or_else(|| it.next().cloned())
                .ok_or_else(|| format!("{flag} needs a value."))
        };
        match flag {
            "--max-gaps" => a.rules.max_gaps = share(flag, &value()?)?,
            "--min-conservation" => a.rules.min_conservation = share(flag, &value()?)?,
            "--min-coverage" => a.rules.min_coverage = share(flag, &value()?)?,
            "--keep-at-least" => a.rules.keep_at_least = share(flag, &value()?)?,
            "--out" => a.out = Some(value()?),
            "--columns" => a.columns = Some(value()?),
            _ => {
                return Err(format!(
                    "{flag} is not an option (`helixloom trim --help`)."
                ))
            }
        }
    }
    match <[String; 1]>::try_from(files) {
        Ok([alignment]) => a.alignment = alignment,
        Err(files) => {
            return Err(match files.len() {
                0 => "Name the alignment to trim.".into(),
                _ => "Name one alignment.".into(),
            })
        }
    }
    let r = &a.rules;
    if r.max_gaps >= 1.0 && r.min_conservation <= 0.0 && r.min_coverage <= 0.0 {
        return Err(
            "Give a rule to trim by: --max-gaps, --min-conservation or --min-coverage.".into(),
        );
    }
    Ok(a)
}

fn run_inner(args: &[String]) -> Result<(String, Vec<String>), String> {
    let a = parse(args)?;
    for path in [&a.out, &a.columns].into_iter().flatten() {
        if same_file(path, &a.alignment) {
            return Err(format!("{path} is the alignment: it is not written over."));
        }
    }
    if let (Some(x), Some(y)) = (&a.out, &a.columns) {
        if same_file(x, y) {
            return Err(format!("{x} is asked for twice."));
        }
    }
    let text = gzip::read_to_string(&a.alignment)
        .map_err(|e| format!("Could not read {}: {e}", a.alignment))?;
    let msa = Msa::from_fasta(&text)?;
    let done = trim(&msa, &a.rules)?;
    let mut said = vec![format!(
        "Kept {} of {} columns and {} of {} sequences.",
        done.columns.len(),
        msa.columns(),
        done.msa.rows.len(),
        msa.rows.len()
    )];
    if !done.removed.is_empty() {
        said.push(format!("Taken out: {}.", done.removed.join(", ")));
    }
    let fasta = done.msa.fasta();
    let mut written = Vec::new();
    let mut shown = String::new();
    match &a.out {
        Some(path) => written.push((path.as_str(), fasta.into_bytes())),
        None => shown = fasta,
    }
    if let Some(path) = &a.columns {
        let list: String = done
            .columns
            .iter()
            .map(|c| format!("{}\n", c + 1))
            .collect();
        written.push((path.as_str(), list.into_bytes()));
    }
    put(&written)?;
    Ok((shown, said))
}

pub fn run(args: &[String]) -> i32 {
    if args.is_empty() || args.iter().any(|a| a == "-h" || a == "--help") {
        print!("{USAGE}");
        return 0;
    }
    match run_inner(args) {
        Ok((shown, said)) => {
            for line in said {
                eprintln!("{line}");
            }
            match std::io::stdout().write_all(shown.as_bytes()) {
                Ok(()) => 0,
                // a reader that stopped reading is not a failure
                Err(e) if e.kind() == std::io::ErrorKind::BrokenPipe => 0,
                Err(e) => {
                    eprintln!("error: could not write: {e}");
                    1
                }
            }
        }
        Err(e) => {
            eprintln!("error: {e}");
            1
        }
    }
}

#[cfg(test)]
mod tests;
