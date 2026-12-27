//! The overlaps: PAF, SAM or MHAP, found out from the first line (not from the name of the file), gzip or not.
//!
//! * **PAF**: twelve columns and tags; the CIGAR is the tag `cg:Z:` when there is one, `tp:A:S` marks a secondary mapping. The part of
//!   the read is on the read as it is written, and the CIGAR is of the read turned over when the strand is `-`. A CIGAR that runs over
//!   more than the columns say is refused; one that stops short of them is believed from its start (this program's own mapper writes
//!   such lines now and then), and the ends of the overlap are where the CIGAR ends.
//! * **SAM**: the program's own reader (`seq::variants::sam`); a line that is unmapped is not an overlap, flag 256 is secondary. Clips
//!   are taken off the CIGAR and counted in the length of the read.
//! * **MHAP**: twelve numbers (tabs or blanks): the read, the target, the error, the shared minmers, the strand flag of the read, its
//!   start, end and length, the strand flag of the target, its start, end and length. **This program's reading of it, not tried on a
//!   real MHAP file** (the README says only that MHAP is read): a name that is a number is the place of the sequence in its file, from 1
//!   (any other name is a name); the places are on the sequences as they are written; the overlap is on the other strand when the two
//!   flags differ; the error is read and not used (the error rate is worked out from the alignment); there is no CIGAR.

use crate::seq::variants::sam::{self, REVERSE, SECONDARY, UNMAPPED};

pub type Cigar = Vec<(char, usize)>;

/// How an overlap names a read or a target: by its name, or (MHAP) by its place in its file, from 1.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Name {
    Text(String),
    Number(usize),
}

#[derive(Clone, Debug, PartialEq)]
pub struct Overlap {
    pub query: Name,
    pub target: Name,
    /// The read is turned over (reverse complemented) to lie along the target.
    pub rev: bool,
    pub q_len: usize,
    /// The part of the read, from 0, end not included, on the read as it is written.
    pub q: (usize, usize),
    pub t_len: Option<usize>,
    pub t: (usize, usize),
    /// The CIGAR of the read as it lies along the target, against the part of the target: `M = X I D N`.
    pub cigar: Option<Cigar>,
    pub secondary: bool,
}

impl Overlap {
    /// Where the aligned part begins on the read as it lies along the target.
    pub fn q_begin(&self) -> usize {
        if self.rev {
            self.q_len - self.q.1
        } else {
            self.q.0
        }
    }
}

/// The bases of the read and of the target that a CIGAR runs over.
pub fn spans(cigar: &Cigar) -> (usize, usize) {
    let sum = |ops: &str| {
        cigar
            .iter()
            .filter(|c| ops.contains(c.0))
            .map(|c| c.1)
            .sum()
    };
    (sum("MI=X"), sum("MD=XN"))
}

#[derive(Clone, Copy)]
enum Format {
    Paf,
    Sam,
    Mhap,
}

/// The format of a file by its first line.
fn detect(first: &str) -> Option<Format> {
    let f: Vec<&str> = first.split('\t').collect();
    if first.starts_with('@') {
        Some(Format::Sam)
    } else if f.len() >= 12 && (f[4] == "+" || f[4] == "-") {
        Some(Format::Paf)
    } else if f.len() >= 11
        && f[1].parse::<u16>().is_ok()
        && f[3].parse::<usize>().is_ok()
        && (f[5] == "*" || sam::parse_cigar(f[5]).is_ok())
    {
        Some(Format::Sam)
    } else if first.split_whitespace().count() == 12 {
        Some(Format::Mhap)
    } else {
        None
    }
}

/// The overlaps of PAF, SAM or MHAP text. `Err` when there is none, when the format is none of the three, and for a line that cannot be
/// (with its number).
pub fn parse(text: &str) -> Result<Vec<Overlap>, String> {
    let lines = || text.lines().map(|l| l.trim_end_matches('\r'));
    let Some(first) = lines().find(|l| !l.trim().is_empty()) else {
        return Err("The file holds no overlaps.".into());
    };
    let by_line = |one: fn(&str, usize) -> Result<Overlap, String>| {
        let mut out = Vec::new();
        for (i, line) in lines().enumerate().filter(|(_, l)| !l.trim().is_empty()) {
            out.push(one(line, i + 1)?);
        }
        Ok(out)
    };
    match detect(first) {
        Some(Format::Paf) => by_line(paf),
        Some(Format::Mhap) => by_line(mhap),
        Some(Format::Sam) => from_sam(text),
        None => Err(format!(
            "The first line is not one of PAF, SAM or MHAP: {}",
            first.chars().take(60).collect::<String>()
        )),
    }
}

/// A whole number from a column, or what is wrong with it.
fn count(field: &str, what: &str, line: usize) -> Result<usize, String> {
    field
        .parse()
        .map_err(|_| format!("Line {line}: {field} is not a whole number for the {what}."))
}

fn within(what: &str, (a, b): (usize, usize), len: usize, line: usize) -> Result<(), String> {
    if a > b || b > len {
        return Err(format!(
            "Line {line}: the {what} {a} to {b} does not lie within its sequence of {len} bases."
        ));
    }
    Ok(())
}

/// A stretch of a sequence, from base to base (the end not included).
type Span = (usize, usize);

/// A CIGAR and the parts of the read and target that it runs over, which are those of the columns or, when the CIGAR stops short of
/// them, less: the CIGAR is believed from its start. This program's own mapper writes such lines; its last anchor was passed over when
/// the bases were aligned. A CIGAR that runs over more than the columns say is refused.
fn believed(
    text: &str,
    mut q: Span,
    mut t: Span,
    rev: bool,
    n: usize,
) -> Result<(Cigar, Span, Span), String> {
    let cigar = sam::parse_cigar(text).map_err(|e| format!("Line {n}: {e}"))?;
    let (on_read, on_target) = spans(&cigar);
    if on_read > q.1 - q.0 || on_target > t.1 - t.0 {
        return Err(format!(
            "Line {n}: the CIGAR runs over {on_read} bases of the read and {on_target} of the target, more than the columns say ({} and {}).",
            q.1 - q.0,
            t.1 - t.0
        ));
    }
    t.1 = t.0 + on_target;
    if rev {
        q.0 = q.1 - on_read;
    } else {
        q.1 = q.0 + on_read;
    }
    Ok((cigar, q, t))
}

fn paf(line: &str, n: usize) -> Result<Overlap, String> {
    let f: Vec<&str> = line.split('\t').collect();
    if f.len() < 12 || (f[4] != "+" && f[4] != "-") {
        return Err(format!(
            "Line {n} is not a PAF line (twelve columns, the strand + or - in the fifth)."
        ));
    }
    let (q_len, t_len) = (
        count(f[1], "read length", n)?,
        count(f[6], "target length", n)?,
    );
    let q = (count(f[2], "read start", n)?, count(f[3], "read end", n)?);
    let t = (
        count(f[7], "target start", n)?,
        count(f[8], "target end", n)?,
    );
    within("part of the read", q, q_len, n)?;
    within("part of the target", t, t_len, n)?;
    let tag = |name: &str| f[12..].iter().find_map(|t| t.strip_prefix(name));
    let rev = f[4] == "-";
    let (cigar, q, t) = match tag("cg:Z:") {
        Some(text) => {
            let (cigar, q, t) = believed(text, q, t, rev, n)?;
            (Some(cigar), q, t)
        }
        None => (None, q, t),
    };
    Ok(Overlap {
        query: Name::Text(f[0].to_string()),
        target: Name::Text(f[5].to_string()),
        rev,
        q_len,
        q,
        t_len: Some(t_len),
        t,
        cigar,
        secondary: tag("tp:A:") == Some("S"),
    })
}

fn named(field: &str) -> Name {
    field
        .parse()
        .map_or_else(|_| Name::Text(field.to_string()), Name::Number)
}

fn mhap(line: &str, n: usize) -> Result<Overlap, String> {
    let f: Vec<&str> = line.split_whitespace().collect();
    if f.len() != 12 {
        return Err(format!("Line {n} is not an MHAP line (twelve columns)."));
    }
    let flag = |i: usize| match f[i] {
        "0" => Ok(false),
        "1" => Ok(true),
        other => Err(format!("Line {n}: {other} is not 0 or 1 for a strand.")),
    };
    let (q_len, t_len) = (
        count(f[7], "read length", n)?,
        count(f[11], "target length", n)?,
    );
    let q = (count(f[5], "read start", n)?, count(f[6], "read end", n)?);
    let t = (
        count(f[9], "target start", n)?,
        count(f[10], "target end", n)?,
    );
    within("part of the read", q, q_len, n)?;
    within("part of the target", t, t_len, n)?;
    Ok(Overlap {
        query: named(f[0]),
        target: named(f[1]),
        rev: flag(4)? != flag(8)?,
        q_len,
        q,
        t_len: Some(t_len),
        t,
        cigar: None,
        secondary: false,
    })
}

/// The overlap that one mapped SAM record is, or `None` for one that is unmapped or has no CIGAR.
fn sam_overlap(record: &sam::Record, targets: &[(String, usize)]) -> Option<Overlap> {
    let target = record
        .target
        .as_ref()
        .filter(|_| record.flag & UNMAPPED == 0)?;
    if record.cigar.is_empty() {
        return None;
    }
    let length = |ops: &str| -> usize {
        record
            .cigar
            .iter()
            .filter(|c| ops.contains(c.0))
            .map(|c| c.1)
            .sum()
    };
    let q_len = length("SHMI=X");
    let lead: usize = record
        .cigar
        .iter()
        .take_while(|c| matches!(c.0, 'S' | 'H'))
        .map(|c| c.1)
        .sum();
    let cigar: Cigar = record
        .cigar
        .iter()
        .filter(|c| "MID=XN".contains(c.0))
        .copied()
        .collect();
    let (aligned, on_target) = spans(&cigar);
    let rev = record.flag & REVERSE != 0;
    let lies = (lead, lead + aligned);
    Some(Overlap {
        query: Name::Text(record.name.clone()),
        target: Name::Text(target.clone()),
        rev,
        q_len,
        q: if rev {
            (q_len - lies.1, q_len - lies.0)
        } else {
            lies
        },
        t_len: targets.iter().find(|t| &t.0 == target).map(|t| t.1),
        t: (record.pos, record.pos + on_target),
        cigar: Some(cigar),
        secondary: record.flag & SECONDARY != 0,
    })
}

fn from_sam(text: &str) -> Result<Vec<Overlap>, String> {
    let parsed = sam::parse(text)?;
    Ok(parsed
        .records
        .iter()
        .filter_map(|r| sam_overlap(r, &parsed.targets))
        .collect())
}
