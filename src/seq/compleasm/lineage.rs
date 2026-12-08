//! A BUSCO lineage dataset as it lies on disk, and the numbers compleasm reads from it. A dataset is a folder such as
//! `eukaryota_odb12.2/`; what is read here: `scores_cutoff` (the least HMMER score for a hit to count, one line a gene: the id and the
//! score), `lengths_cutoff` (how long a gene's protein is expected to be), `refseq_db.faa(.gz)` (the reference proteins, named
//! `GENEid_...`: a gene's id is the name up to the first `_`) and `hmms/GENEid.hmm`.

use crate::seq::gzip;
use std::collections::HashMap;
use std::path::{Path, PathBuf};

/// Which release of OrthoDB the dataset is from: the three differ in what `lengths_cutoff` holds and how a protein's length is judged.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Odb {
    Odb10,
    Odb12,
    Odb122,
}

impl Odb {
    pub fn parse(text: &str) -> Option<Odb> {
        match text {
            "odb10" => Some(Odb::Odb10),
            "odb12" => Some(Odb::Odb12),
            "odb12.2" => Some(Odb::Odb122),
            _ => None,
        }
    }

    /// The release a folder's name says: `eukaryota_odb12.2` is `odb12.2`.
    pub fn of_folder(name: &str) -> Option<Odb> {
        name.rsplit_once('_').and_then(|(_, tail)| Odb::parse(tail))
    }
}

/// What `lengths_cutoff` says of one gene: the expected length of its protein and the spread of it (a standard deviation for odb10,
/// a scaled median absolute deviation for odb12.2).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Cutoff {
    pub length: f64,
    pub sigma: f64,
}

/// `lengths_cutoff`: odb10 has four columns (gene id, a kind that is not used, the spread, the mean length), odb12 and odb12.2 three
/// (id, median length, spread). A spread of 0 in odb10 is taken as 1. A line that does not read is an error, with its number.
pub fn read_lengths(text: &str, odb: Odb) -> Result<HashMap<String, Cutoff>, String> {
    let mut found = HashMap::new();
    for (n, line) in text
        .lines()
        .enumerate()
        .filter(|(_, l)| !l.trim().is_empty())
    {
        let cols: Vec<&str> = line.split_whitespace().collect();
        let number = |at: usize| {
            cols.get(at)
                .and_then(|c| c.parse::<f64>().ok())
                .ok_or(format!(
                    "lengths_cutoff line {}: not a number in column {}.",
                    n + 1,
                    at + 1
                ))
        };
        let cutoff = if odb == Odb::Odb10 {
            let sigma = number(2)?;
            Cutoff {
                length: number(3)?,
                sigma: if sigma == 0.0 { 1.0 } else { sigma },
            }
        } else {
            Cutoff {
                length: number(1)?,
                sigma: number(2)?,
            }
        };
        found.insert(cols[0].to_string(), cutoff);
    }
    Ok(found)
}

/// `scores_cutoff`: a gene's id and the least score, in the first two columns.
pub fn read_scores(text: &str) -> Result<HashMap<String, f64>, String> {
    let mut found = HashMap::new();
    for (n, line) in text
        .lines()
        .enumerate()
        .filter(|(_, l)| !l.trim().is_empty())
    {
        let mut cols = line.split_whitespace();
        let id = cols.next().unwrap_or_default();
        let score = cols
            .next()
            .and_then(|c| c.parse::<f64>().ok())
            .ok_or(format!(
                "scores_cutoff line {}: no score after the id.",
                n + 1
            ))?;
        found.insert(id.to_string(), score);
    }
    Ok(found)
}

/// The gene a reference protein belongs to: its name up to the first `_`.
pub fn gene_of(protein: &str) -> &str {
    protein.split('_').next().unwrap_or(protein)
}

#[derive(Debug)]
pub struct Lineage {
    pub name: String,
    pub odb: Odb,
    dir: PathBuf,
    pub scores: HashMap<String, f64>,
    /// Empty when the dataset has no `lengths_cutoff` (odb12): then a protein is complete when it covers 80 % of the model.
    pub lengths: HashMap<String, Cutoff>,
}

impl Lineage {
    /// Open the dataset in `dir`. `odb` is the release; when it is not given, the folder's name says it.
    pub fn open(dir: &Path, odb: Option<Odb>) -> Result<Lineage, String> {
        // `.` and `..` name no folder: say which one they are
        let named;
        let dir = if dir.file_name().is_some() {
            dir
        } else {
            named = dir
                .canonicalize()
                .map_err(|e| format!("Could not open {}: {e}", dir.display()))?;
            &named
        };
        let name = dir
            .file_name()
            .map_or_else(String::new, |n| n.to_string_lossy().into_owned());
        let odb = odb.or_else(|| Odb::of_folder(&name)).ok_or(format!(
            "Which OrthoDB release is {}? Name it with --odb (odb10, odb12 or odb12.2), or keep it in a folder named like eukaryota_odb12.2.",
            dir.display()
        ))?;
        let read = |file: &str| {
            let path = dir.join(file);
            gzip::read_to_string(&path)
                .map_err(|e| format!("Could not read {}: {e}", path.display()))
        };
        let scores = read_scores(&read("scores_cutoff")?)?;
        if scores.is_empty() {
            return Err(format!(
                "{} holds no gene.",
                dir.join("scores_cutoff").display()
            ));
        }
        let lengths = if dir.join("lengths_cutoff").is_file() {
            read_lengths(&read("lengths_cutoff")?, odb)?
        } else {
            HashMap::new()
        };
        Ok(Lineage {
            name,
            odb,
            dir: dir.to_path_buf(),
            scores,
            lengths,
        })
    }

    /// The reference proteins as (name, letters), from `refseq_db.faa` or `refseq_db.faa.gz`.
    pub fn proteins(&self) -> Result<Vec<(String, Vec<u8>)>, String> {
        let path = ["refseq_db.faa", "refseq_db.faa.gz"]
            .iter()
            .map(|f| self.dir.join(f))
            .find(|p| p.is_file())
            .ok_or(format!("{} has no refseq_db.faa.", self.dir.display()))?;
        let text = gzip::read_to_string(&path)
            .map_err(|e| format!("Could not read {}: {e}", path.display()))?;
        let mut out: Vec<(String, Vec<u8>)> = Vec::new();
        for line in text.lines() {
            if let Some(head) = line.strip_prefix('>') {
                out.push((
                    head.split_whitespace().next().unwrap_or("").to_string(),
                    Vec::new(),
                ));
            } else if let Some(last) = out.last_mut() {
                last.1.extend(
                    line.bytes()
                        .filter(u8::is_ascii_alphabetic)
                        .map(|b| b.to_ascii_uppercase()),
                );
            }
        }
        out.retain(|(name, seq)| !name.is_empty() && !seq.is_empty());
        Ok(out)
    }

    /// The HMM profile of a gene.
    pub fn profile(&self, gene: &str) -> PathBuf {
        self.dir.join("hmms").join(format!("{gene}.hmm"))
    }
}

#[cfg(test)]
mod tests;
