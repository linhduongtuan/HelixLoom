//! The HMM step: a reference protein's alignment to the genome is kept only when HMMER's profile of the gene (from the lineage)
//! recognises the protein the alignment translates to, with a score the lineage says is enough. What compleasm does, from its
//! source: the translated alignments of one gene go to `hmmsearch` against the gene's profile; of the alignments the table
//! reports, the reference protein of the best-scoring one is the gene's protein and only its alignments stay; one stays when its
//! whole-sequence score reaches the gene's entry in `scores_cutoff`; how much of the profile it covers is the length of the
//! union of its `hmm from`-`hmm to` stretches.
//!
//! The search itself is HMMER's, run as a program; `confirm` takes it as a function so that the rule is tested without it.

use super::classify::Hit;
use crate::pipeline::tools;
use std::path::Path;

/// One translated alignment as the table of `hmmsearch --domtblout` describes it.
#[derive(Clone, Debug, PartialEq)]
pub struct Found {
    /// The name the sequence was given to the program under.
    pub target: String,
    /// Its length, and the length of the profile.
    pub translated_len: usize,
    pub model_len: usize,
    /// The bit score of the whole sequence against the profile.
    pub score: f64,
    /// How much of the profile the domains cover: the merged `hmm from`-`hmm to` stretches, each counted as `to - from`.
    pub mapped: usize,
}

/// The fields of a line of the table: for `hmmsearch` the *target* is the sequence and the *query* the profile.
const FIELDS: usize = 22;

/// The sequences a `--domtblout` table of `hmmsearch` reports, in the order they first appear. Comment lines start with `#`.
pub fn parse_search(text: &str) -> Result<Vec<Found>, String> {
    let mut order: Vec<(Found, Vec<(usize, usize)>)> = Vec::new();
    for (k, row) in text.lines().enumerate() {
        let (line, row) = (k + 1, row.trim());
        if row.is_empty() || row.starts_with('#') {
            continue;
        }
        let f: Vec<&str> = row.split_whitespace().collect();
        if f.len() < FIELDS {
            return Err(format!(
                "Line {line} of the hmmsearch table has {} fields; it needs at least {FIELDS}.",
                f.len()
            ));
        }
        let number = |at: usize| -> Result<usize, String> {
            f[at - 1].parse().map_err(|_| {
                format!(
                    "Line {line} of the hmmsearch table: field {at} is {:?}, not a count.",
                    f[at - 1]
                )
            })
        };
        let score: f64 = f[7]
            .parse()
            .ok()
            .filter(|s: &f64| s.is_finite())
            .ok_or(format!(
                "Line {line} of the hmmsearch table: field 8 is {:?}, not a score.",
                f[7]
            ))?;
        let (translated_len, model_len) = (number(3)?, number(6)?);
        let (from, to) = (number(16)?, number(17)?);
        if from < 1 || from > to || to > model_len {
            return Err(format!(
                "Line {line} of the hmmsearch table puts a domain at {from}-{to} on a profile of {model_len} residues."
            ));
        }
        let at = match order.iter().position(|(found, _)| found.target == f[0]) {
            Some(at) => at,
            None => {
                let found = Found {
                    target: f[0].to_string(),
                    translated_len,
                    model_len,
                    score,
                    mapped: 0,
                };
                order.push((found, Vec::new()));
                order.len() - 1
            }
        };
        order[at].1.push((from, to));
    }
    Ok(order
        .into_iter()
        .map(|(found, stretches)| Found {
            mapped: covered(stretches),
            ..found
        })
        .collect())
}

/// The length of the union of stretches of the profile, each counted as `to - from`; stretches that overlap or touch are one.
fn covered(mut stretches: Vec<(usize, usize)>) -> usize {
    stretches.sort_unstable();
    let mut total = 0;
    let mut open: Option<(usize, usize)> = None;
    for (from, to) in stretches {
        open = match open {
            Some((a, b)) if from <= b => Some((a, b.max(to))),
            Some((a, b)) => {
                total += b - a;
                Some((from, to))
            }
            None => Some((from, to)),
        };
    }
    total + open.map_or(0, |(a, b)| b - a)
}

/// The name the sequence of candidate `k` is given to the search under.
fn target_name(k: usize) -> String {
    format!("a{k}")
}

/// The alignments of one gene that its profile confirms. `candidates` are the alignments with the protein each translates to, all
/// of one gene; `cutoff` is the gene's entry in `scores_cutoff`; `search` takes FASTA and gives the text of the table. The hits
/// come back in the order they were given, with the profile's numbers in them (`mapped`, `model_len`, `translated_len`).
pub fn confirm(
    candidates: Vec<(Hit, Vec<u8>)>,
    cutoff: f64,
    search: &mut dyn FnMut(&str) -> Result<String, String>,
) -> Result<Vec<Hit>, String> {
    if candidates.is_empty() {
        return Ok(Vec::new());
    }
    let fasta: String = candidates
        .iter()
        .enumerate()
        .map(|(k, (_, protein))| {
            format!(
                ">{}\n{}\n",
                target_name(k),
                String::from_utf8_lossy(protein)
            )
        })
        .collect();
    let found = parse_search(&search(&fasta)?)?;
    let mut matched: Vec<(usize, &Found)> = Vec::new();
    for f in &found {
        let k = (0..candidates.len())
            .find(|&k| target_name(k) == f.target)
            .ok_or(format!(
                "hmmsearch reported {}, which was not searched.",
                f.target
            ))?;
        if candidates[k].1.len() != f.translated_len {
            return Err(format!(
                "hmmsearch gives {} a length of {}, not {}.",
                f.target,
                f.translated_len,
                candidates[k].1.len()
            ));
        }
        matched.push((k, f));
    }
    // the gene's protein is the one of the best-scoring alignment (the first, on a tie)
    let best = matched
        .iter()
        .fold(None::<&(usize, &Found)>, |best, m| match best {
            Some(b) if b.1.score >= m.1.score => Some(b),
            _ => Some(m),
        })
        .map(|(k, _)| candidates[*k].0.protein.clone());
    let mut kept: Vec<(usize, Hit)> = matched
        .into_iter()
        .filter(|(k, f)| Some(&candidates[*k].0.protein) == best.as_ref() && f.score >= cutoff)
        .map(|(k, f)| {
            let hit = Hit {
                mapped: f.mapped,
                model_len: f.model_len,
                translated_len: f.translated_len,
                ..candidates[k].0.clone()
            };
            (k, hit)
        })
        .collect();
    kept.sort_by_key(|(k, _)| *k);
    Ok(kept.into_iter().map(|(_, hit)| hit).collect())
}

/// Search `fasta` with the `hmmsearch` at `program` against the profile at `profile`; the text of its domain table.
pub fn run_hmmsearch(program: &Path, profile: &Path, fasta: &str) -> Result<String, String> {
    // the program runs in a folder of its own, so a path that is relative to this one would lead nowhere there
    let absolute = |p: &Path| {
        std::path::absolute(p)
            .map_err(|e| format!("Could not find the place of {}: {e}", p.display()))
    };
    let (program, profile) = (absolute(program)?, absolute(profile)?);
    let (program, profile) = (program.as_path(), profile.as_path());
    let dir = tools::WorkFolder::new("compleasm")?;
    let (targets, table, report) = (
        dir.join("targets.faa"),
        dir.join("domains.tbl"),
        dir.join("report.txt"),
    );
    std::fs::write(&targets, fasta)
        .map_err(|e| format!("Could not write the sequences for hmmsearch: {e}"))?;
    let text = |p: &Path| {
        p.to_str()
            .map(String::from)
            .ok_or_else(|| format!("The path {} is not text.", p.display()))
    };
    let args = [
        "--noali".to_string(),
        "-o".into(),
        text(&report)?,
        "--domtblout".into(),
        text(&table)?,
        "--cpu".into(),
        "1".into(),
        text(profile)?,
        text(&targets)?,
    ];
    let args: Vec<&str> = args.iter().map(String::as_str).collect();
    tools::run(program, &args, &dir)?;
    std::fs::read_to_string(&table)
        .map_err(|_| "hmmsearch finished but wrote no table of domains.".to_string())
}

#[cfg(test)]
mod tests;
