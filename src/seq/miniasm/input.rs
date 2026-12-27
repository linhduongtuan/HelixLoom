//! PAF in (`paf.c`, `sdict.c` and the reading half of `hit.c`). The file is not trusted: a line that is not PAF, a place outside its
//! read, a read with two lengths and a number past 31 bits are errors that name the line. miniasm passes over lines with fewer than ten
//! columns and does not look at the rest; here nothing is passed over in silence.

use super::{Open, Options};
use std::collections::{HashMap, HashSet};
use std::io::{BufRead, Read as _};

/// The longest line that is taken for PAF: a CIGAR of a read of millions of bases fits many times.
const LONGEST_LINE: u64 = 64 << 20;
/// Lengths and counts are 31 bits, as miniasm holds them.
const MOST: u64 = i32::MAX as u64;
/// A vertex is a read and a strand in 32 bits.
const MOST_READS: usize = 1 << 30;

/// A read that some overlap names.
#[derive(Clone, Debug, PartialEq)]
pub struct Read {
    pub name: String,
    pub length: u32,
}

/// An overlap seen from the query: the places of both reads on their own forward strands, from 0, the end past the last base.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Hit {
    pub q: u32,
    pub qs: u32,
    pub qe: u32,
    pub t: u32,
    pub ts: u32,
    pub te: u32,
    /// The two are on opposite strands.
    pub rev: bool,
    pub matches: u32,
    pub block: u32,
}

impl Hit {
    /// The same overlap seen from the target.
    fn turned(self) -> Hit {
        Hit {
            q: self.t,
            qs: self.ts,
            qe: self.te,
            t: self.q,
            ts: self.qs,
            te: self.qe,
            ..self
        }
    }
}

/// What a PAF holds for the assembler: the reads in the order in which they are first named by an overlap that is used, the overlaps
/// sorted by query and start, how many lines there were and how many of them are used.
#[derive(Debug)]
pub struct Overlaps {
    pub reads: Vec<Read>,
    pub hits: Vec<Hit>,
    pub records: u64,
    pub used: u64,
}

/// One line.
struct Record<'a> {
    qname: &'a str,
    qlen: u32,
    qs: u32,
    qe: u32,
    rev: bool,
    tname: &'a str,
    tlen: u32,
    ts: u32,
    te: u32,
    matches: u32,
    block: u32,
}

impl Record<'_> {
    fn long_enough(&self, o: &Options) -> bool {
        self.qe - self.qs >= o.min_span
            && self.te - self.ts >= o.min_span
            && self.matches >= o.min_match
    }
}

fn record(line: &str) -> Result<Record<'_>, String> {
    let mut f = [""; 12];
    let mut fields = line.split('\t');
    for slot in &mut f {
        *slot = fields.next().ok_or("PAF has 12 columns or more")?;
    }
    let number = |text: &str| {
        text.bytes()
            .all(|b| b.is_ascii_digit())
            .then(|| text.parse::<u64>().ok())
            .flatten()
            .filter(|&n| n <= MOST)
            .map(|n| n as u32)
            .ok_or_else(|| {
                let shown: String = text.chars().take(40).collect();
                format!("`{shown}` is not a whole number from 0 to {MOST}")
            })
    };
    let rev = match f[4] {
        "+" => false,
        "-" => true,
        _ => return Err("the strand (column 5) is not + or -".into()),
    };
    if f[0].is_empty() || f[5].is_empty() {
        return Err("a read has no name".into());
    }
    let r = Record {
        qname: f[0],
        qlen: number(f[1])?,
        qs: number(f[2])?,
        qe: number(f[3])?,
        rev,
        tname: f[5],
        tlen: number(f[6])?,
        ts: number(f[7])?,
        te: number(f[8])?,
        matches: number(f[9])?,
        block: number(f[10])?,
    };
    for (name, start, end, length) in [(r.qname, r.qs, r.qe, r.qlen), (r.tname, r.ts, r.te, r.tlen)]
    {
        if start > end || end > length {
            return Err(format!(
                "{start}..{end} is outside the {length} bases of {name}"
            ));
        }
    }
    Ok(r)
}

/// Calls `take` with every line of the PAF that is not empty.
fn records(
    paf: &mut Open,
    mut take: impl FnMut(Record) -> Result<(), String>,
) -> Result<u64, String> {
    let mut reader = paf()?;
    let mut line = Vec::new();
    let (mut number, mut count) = (0u64, 0u64);
    loop {
        line.clear();
        number += 1;
        let at = |why: String| format!("PAF line {number}: {why}.");
        let got = (&mut reader)
            .take(LONGEST_LINE + 1)
            .read_until(b'\n', &mut line)
            .map_err(|e| at(format!("could not be read: {e}")))?;
        if got == 0 {
            return Ok(count);
        }
        if got as u64 > LONGEST_LINE {
            return Err(at("is too long to be PAF".into()));
        }
        let text = std::str::from_utf8(&line).map_err(|_| at("is not text".into()))?;
        let text = text.trim_end_matches(['\n', '\r']);
        if text.is_empty() {
            continue;
        }
        count += 1;
        record(text).and_then(&mut take).map_err(at)?;
    }
}

/// The names that have been seen: the length of each, and its number once an overlap that is used has named it.
#[derive(Default)]
struct Names {
    seen: HashMap<String, (u32, Option<u32>)>,
    reads: Vec<Read>,
}

impl Names {
    fn see(&mut self, name: &str, length: u32) -> Result<(), String> {
        match self.seen.get(name) {
            Some(&(known, _)) if known != length => Err(format!(
                "{name} is {length} bases here and {known} on an earlier line"
            )),
            Some(_) => Ok(()),
            None => {
                self.seen.insert(name.to_string(), (length, None));
                Ok(())
            }
        }
    }

    /// The number of a name that `see` has taken.
    fn number(&mut self, name: &str) -> Result<u32, String> {
        let next = self.reads.len();
        let (length, number) = self.seen.get_mut(name).ok_or("a read was not seen")?;
        if let Some(n) = number {
            return Ok(*n);
        }
        if next >= MOST_READS {
            return Err("there are too many reads".into());
        }
        *number = Some(next as u32);
        self.reads.push(Read {
            name: name.to_string(),
            length: *length,
        });
        Ok(next as u32)
    }
}

/// `-R`: the reads that lie well inside a read of more than twice their length (`ma_hit_no_cont`).
fn contained(paf: &mut Open, o: &Options) -> Result<HashSet<String>, String> {
    let hang = i64::from(o.max_hang);
    let mut out = HashSet::new();
    records(paf, |r| {
        if !r.long_enough(o) {
            return Ok(());
        }
        let (qlen, qs, qe) = (i64::from(r.qlen), i64::from(r.qs), i64::from(r.qe));
        let (tlen, ts, te) = (i64::from(r.tlen), i64::from(r.ts), i64::from(r.te));
        // the unmatched ends of the target, in the query's direction
        let (left, right) = if r.rev {
            (tlen - te, ts)
        } else {
            (ts, tlen - te)
        };
        let whole = |span: i64, length: i64| (span as f32) >= length as f32 * o.int_frac;
        if qlen >> 1 > tlen {
            if left <= hang >> 2
                && right <= hang >> 2
                && whole(te - ts, tlen)
                && qs - left > hang << 1
                && (qlen - qe) - right > hang << 1
            {
                out.insert(r.tname.to_string());
            }
        } else if qlen < tlen >> 1
            && qs <= hang >> 2
            && qlen - qe <= hang >> 2
            && whole(qe - qs, qlen)
            && left - qs > hang << 1
            && right - (qlen - qe) > hang << 1
        {
            out.insert(r.qname.to_string());
        }
        Ok(())
    })?;
    Ok(out)
}

/// The reads and overlaps of a PAF (`ma_hit_read`).
pub fn read(paf: &mut Open, o: &Options) -> Result<Overlaps, String> {
    let excluded = if o.prefilter {
        contained(paf, o)?
    } else {
        HashSet::new()
    };
    let mut names = Names::default();
    let mut hits = Vec::new();
    let mut used = 0;
    let count = records(paf, |r| {
        names.see(r.qname, r.qlen)?;
        names.see(r.tname, r.tlen)?;
        if !r.long_enough(o) || excluded.contains(r.qname) || excluded.contains(r.tname) {
            return Ok(());
        }
        let q = names.number(r.qname)?;
        let hit = Hit {
            q,
            qs: r.qs,
            qe: r.qe,
            t: names.number(r.tname)?,
            ts: r.ts,
            te: r.te,
            rev: r.rev,
            matches: r.matches,
            block: r.block,
        };
        used += 1;
        hits.push(hit);
        if !o.both_given && hit.q != hit.t {
            hits.push(hit.turned());
        }
        Ok(())
    })?;
    if count == 0 {
        return Err("There are no overlaps in the PAF: it is empty.".into());
    }
    // stable, so that hits that start together stay in the order of the file
    hits.sort_by_key(|h| (h.q, h.qs));
    Ok(Overlaps {
        reads: names.reads,
        hits,
        records: count,
        used,
    })
}
