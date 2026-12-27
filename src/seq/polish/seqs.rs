//! The files of reads and of targets: FASTA or FASTQ, packed with gzip or not. A name is the first word of the header. Bases are taken as
//! capitals; any letter is a base (an `N` or an IUPAC code is carried as a letter of its own); anything else is refused, with its place.
//! FASTQ is four lines to a record.

use crate::seq::fastq::parse_fastq;
use crate::seq::gzip;
use std::collections::HashSet;

/// A sequence: the first word of its header, its bases in capitals, and, from FASTQ, a Phred score for each.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Seq {
    pub name: String,
    pub bases: Vec<u8>,
    pub qual: Option<Vec<u8>>,
}

#[derive(Debug)]
pub struct Loaded {
    pub seqs: Vec<Seq>,
    /// Records with no base, which are left out.
    pub empty: usize,
}

pub fn load(path: &str) -> Result<Loaded, String> {
    let text = gzip::read_to_string(path).map_err(|e| format!("Could not read {path}: {e}"))?;
    parse(&text).map_err(|e| format!("{path}: {e}"))
}

/// The sequences of FASTA or FASTQ text. `Err` for text of neither, a character that is not a letter, a record cut short, two records of
/// one name, and a file in which no record has a base.
pub fn parse(text: &str) -> Result<Loaded, String> {
    let text = text.trim_start_matches('\u{feff}').trim_start();
    let all = match text.chars().next() {
        None => return Err("The file is empty.".into()),
        Some('>') => fasta(text)?,
        Some('@') => fastq(text)?,
        Some(c) => {
            return Err(format!(
                "The file is neither FASTA nor FASTQ: it begins with {c:?}."
            ))
        }
    };
    let mut seen = HashSet::new();
    if let Some(twice) = all.iter().find(|s| !seen.insert(s.name.as_str())) {
        return Err(format!("Two sequences are called {}.", twice.name));
    }
    let total = all.len();
    let seqs: Vec<Seq> = all.into_iter().filter(|s| !s.bases.is_empty()).collect();
    if seqs.is_empty() {
        return Err("The file holds no base at all.".into());
    }
    Ok(Loaded {
        empty: total - seqs.len(),
        seqs,
    })
}

fn fasta(text: &str) -> Result<Vec<Seq>, String> {
    let mut out: Vec<Seq> = Vec::new();
    for (i, line) in text.lines().enumerate() {
        let line = line.trim_end_matches('\r');
        if let Some(head) = line.strip_prefix('>') {
            let name = head.split_whitespace().next().unwrap_or("");
            if name.is_empty() {
                return Err(format!("Line {} has a > and no name.", i + 1));
            }
            out.push(Seq {
                name: name.to_string(),
                bases: Vec::new(),
                qual: None,
            });
        } else if let Some(last) = out.last_mut() {
            for b in line.trim().bytes() {
                if !b.is_ascii_alphabetic() {
                    return Err(format!(
                        "Line {} has {:?}, which is not a letter.",
                        i + 1,
                        char::from(b)
                    ));
                }
                last.bases.push(b.to_ascii_uppercase());
            }
        }
    }
    Ok(out)
}

fn fastq(text: &str) -> Result<Vec<Seq>, String> {
    parse_fastq(text)?
        .into_iter()
        .enumerate()
        .map(|(i, read)| {
            let name = read.name.split_whitespace().next().unwrap_or("");
            if name.is_empty() {
                return Err(format!("Record {} has no name.", i + 1));
            }
            if let Some(&b) = read.seq.iter().find(|b| !b.is_ascii_alphabetic()) {
                return Err(format!(
                    "Record {} has {:?}, which is not a letter.",
                    i + 1,
                    char::from(b)
                ));
            }
            Ok(Seq {
                name: name.to_string(),
                bases: read.seq,
                qual: Some(read.qual),
            })
        })
        .collect()
}
