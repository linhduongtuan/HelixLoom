//! Reading FASTA, FASTQ, GFA 1 and GFA 2 into an assembly, with what is asked of the sequences on the way in: the lists of what to
//! include and exclude, and homopolymer compression.

use super::{Assembly, Item, Path, Segment};
use std::collections::{HashMap, HashSet};

/// Names, each with the regions of it that are meant (from 0, the end not included); no region means the whole of it.
pub type Regions = HashMap<String, Vec<(usize, usize)>>;

#[derive(Clone, Debug, Default, PartialEq)]
pub struct Filters {
    /// `None`: every sequence.
    pub include: Option<Regions>,
    pub exclude: Regions,
    /// Runs of one base longer than this become one base.
    pub compress: Option<usize>,
}

/// Reads a list of what to include or exclude: one `name` or `name start end` (BED: from 0, the end not included) to a line, added to
/// `into`.
pub fn regions(text: &str, into: &mut Regions) -> Result<(), String> {
    for line in text.lines() {
        let f: Vec<&str> = line.split_whitespace().collect();
        let bad = || format!("a line of a list is `name` or `name start end`, not: {line}");
        match f[..] {
            [] => {}
            [name] => {
                into.entry(name.to_string()).or_default();
            }
            [name, start, end, ..] => {
                let (s, e): (usize, usize) = (
                    start.parse().map_err(|_| bad())?,
                    end.parse().map_err(|_| bad())?,
                );
                if e <= s {
                    return Err(bad());
                }
                into.entry(name.to_string()).or_default().push((s, e));
            }
            _ => return Err(bad()),
        }
    }
    Ok(())
}

impl Filters {
    /// The ranges of a sequence of this name and length that are kept, in order; none when nothing of it is.
    fn kept(&self, name: &str, len: usize) -> Option<Vec<(usize, usize)>> {
        let mut ranges = match &self.include {
            None => vec![(0, len)],
            Some(list) => match list.get(name) {
                None => return None,
                Some(r) if r.is_empty() => vec![(0, len)],
                Some(r) => merged(r, len),
            },
        };
        if let Some(out) = self.exclude.get(name) {
            if out.is_empty() {
                return None;
            }
            for (s, e) in merged(out, len) {
                ranges = ranges
                    .into_iter()
                    .flat_map(|(a, b)| [(a, b.min(s)), (a.max(e), b)])
                    .filter(|(a, b)| a < b)
                    .collect();
            }
        }
        // a sequence with no bases is kept as it is when nothing was cut from it
        (!ranges.is_empty()).then_some(ranges)
    }

    /// The bases (and qualities) of a sequence as they are kept; none when nothing of it is.
    fn apply(&self, name: &str, seq: Vec<u8>, qual: Vec<u8>) -> Option<(Vec<u8>, Vec<u8>)> {
        let ranges = self.kept(name, seq.len())?;
        let cut = |from: &[u8]| -> Vec<u8> {
            ranges
                .iter()
                .filter_map(|&(a, b)| from.get(a..b))
                .flatten()
                .copied()
                .collect()
        };
        let (seq, qual) = if ranges == [(0, seq.len())] {
            (seq, qual)
        } else {
            (cut(&seq), cut(&qual))
        };
        Some(match self.compress {
            Some(longest) => compressed(&seq, &qual, longest),
            None => (seq, qual),
        })
    }
}

fn merged(ranges: &[(usize, usize)], len: usize) -> Vec<(usize, usize)> {
    let mut sorted: Vec<(usize, usize)> = ranges
        .iter()
        .map(|&(a, b)| (a.min(len), b.min(len)))
        .filter(|(a, b)| a < b)
        .collect();
    sorted.sort_unstable();
    let mut out: Vec<(usize, usize)> = Vec::new();
    for (a, b) in sorted {
        match out.last_mut() {
            Some(last) if a <= last.1 => last.1 = last.1.max(b),
            _ => out.push((a, b)),
        }
    }
    out
}

/// Every run of one base longer than `longest` made one base; its first quality stays.
fn compressed(seq: &[u8], qual: &[u8], longest: usize) -> (Vec<u8>, Vec<u8>) {
    let (mut s, mut q) = (Vec::new(), Vec::new());
    let mut at = 0;
    for run in seq.chunk_by(|a, b| a == b) {
        // the length of a gap is not a homopolymer's
        let keep = if run.len() > longest && !is_gap(run[0]) {
            1
        } else {
            run.len()
        };
        s.extend_from_slice(&run[..keep]);
        if let Some(part) = qual.get(at..at + keep) {
            q.extend_from_slice(part);
        }
        at += run.len();
    }
    (s, q)
}

fn is_gap(b: u8) -> bool {
    matches!(b, b'N' | b'n' | b'X' | b'x')
}

fn header(line: &str) -> (String, String) {
    let (name, comment) = line.split_once(char::is_whitespace).unwrap_or((line, ""));
    (name.to_string(), comment.trim().to_string())
}

/// A sequence of a FASTA or FASTQ file as a path: segments and the gaps (runs of N or X) between them, numbered together.
fn add_record(
    a: &mut Assembly,
    names: &mut HashSet<String>,
    name: String,
    comment: String,
    seq: &[u8],
    qual: &[u8],
) -> Result<(), String> {
    if !names.insert(name.clone()) {
        return Err(format!(
            "two sequences are named '{name}': their names must differ"
        ));
    }
    let mut items = Vec::new();
    let mut from = 0;
    for (i, run) in seq.chunk_by(|x, y| is_gap(*x) == is_gap(*y)).enumerate() {
        let part = format!("{name}.{}", i + 1);
        if is_gap(run[0]) {
            items.push(Item::Gap {
                name: part,
                len: run.len(),
            });
        } else {
            let id = a.add_segment(Segment {
                name: part,
                comment: comment.clone(),
                seq: run.to_vec(),
                len: run.len(),
                qual: qual
                    .get(from..from + run.len())
                    .unwrap_or_default()
                    .to_vec(),
                ..Segment::default()
            });
            items.push(a.whole(id, false));
        }
        from += run.len();
    }
    a.paths.push(Path {
        name,
        comment,
        items,
    });
    Ok(())
}

fn fasta(text: &str, f: &Filters) -> Result<Assembly, String> {
    let mut a = Assembly::default();
    let mut names = HashSet::new();
    let mut open: Option<(String, String, Vec<u8>)> = None;
    let mut close = |a: &mut Assembly, record: Option<(String, String, Vec<u8>)>| {
        let Some((name, comment, seq)) = record else {
            return Ok(());
        };
        match f.apply(&name, seq, Vec::new()) {
            Some((seq, _)) => add_record(a, &mut names, name, comment, &seq, &[]),
            None => Ok(()),
        }
    };
    for line in text.lines() {
        if let Some(head) = line.strip_prefix('>') {
            close(&mut a, open.take())?;
            let (name, comment) = header(head.trim_end());
            open = Some((name, comment, Vec::new()));
        } else if let Some((_, _, seq)) = open.as_mut() {
            seq.extend(line.bytes().filter(|b| !b.is_ascii_whitespace()));
        }
    }
    close(&mut a, open.take())?;
    Ok(a)
}

fn fastq(text: &str, f: &Filters) -> Result<Assembly, String> {
    let mut a = Assembly::default();
    let mut names = HashSet::new();
    let mut lines = text.lines().map(str::trim_end);
    // blank lines may lie between records; inside one, an empty line is a sequence or its qualities with nothing in them
    while let Some(head) = lines.find(|l| !l.is_empty()) {
        let (name, comment) = header(
            head.strip_prefix('@')
                .ok_or_else(|| format!("a FASTQ record starts with @, not: {head}"))?,
        );
        let (Some(seq), Some(plus), Some(qual)) = (lines.next(), lines.next(), lines.next()) else {
            return Err(format!("the FASTQ record '{name}' is cut short"));
        };
        if !plus.starts_with('+') || seq.len() != qual.len() {
            return Err(format!(
                "the FASTQ record '{name}' needs a + line and as many qualities as bases"
            ));
        }
        if let Some((seq, qual)) = f.apply(&name, seq.into(), qual.into()) {
            add_record(&mut a, &mut names, name, comment, &seq, &qual)?;
        }
    }
    Ok(a)
}

mod gfa;
#[cfg(test)]
mod tests;

/// Reads an assembly, told apart by its first character: `>` FASTA, `@` FASTQ, anything else GFA.
pub fn parse(text: &str, f: &Filters) -> Result<Assembly, String> {
    let a = match text.trim_start().chars().next() {
        None => return Err("the input is empty".into()),
        Some('>') => fasta(text.trim_start(), f)?,
        Some('@') => fastq(text, f)?,
        Some(_) => gfa::parse(text, f)?,
    };
    Ok(a)
}
