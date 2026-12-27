//! Which overlaps are used, and where each lies. An overlap is left out when it is secondary, when it names a read or a target that is not
//! in the files, when (fragment correction) a read is overlapped with itself, when its lengths are not those of the files' sequences,
//! when it has no bases, when it lies on a part of the read that a longer overlap of the same read and target holds (a repeat: of the
//! two, the longer on the target stays; two that share no more than half of the shorter on the read both stay, as when a read runs over
//! the origin of a circle), and when its **error rate** is over `-e`. The error rate is this program's own measure: the columns of the
//! alignment that are a mismatch, an inserted base or a deleted base, over all its columns. An overlap that has no CIGAR is aligned end
//! to end, at unit cost, by `seq::wfa`; an alignment that would need more errors than `-e` allows is not looked for.

use super::overlap::{Cigar, Name, Overlap};
use super::seqs::Seq;
use super::Options;
use crate::seq::dna::revcom;
use crate::seq::par::par_queue_on;
use crate::seq::wfa::{align, Limits, Penalties};
use std::collections::{BTreeMap, HashMap};

/// An overlap that is used: the read (turned over when `rev`), from base `q_begin` of it as it lies, along the target from `t_begin`.
#[derive(Clone, Debug, PartialEq)]
pub struct Placed {
    pub read: usize,
    pub target: usize,
    pub rev: bool,
    pub q_begin: usize,
    pub t_begin: usize,
    pub cigar: Cigar,
}

/// How many overlaps were left out, and why (each overlap once, for the first reason that holds, in the order of the fields).
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Tally {
    pub total: usize,
    pub unknown: usize,
    pub secondary: usize,
    pub same_name: usize,
    pub length_differs: usize,
    pub empty: usize,
    pub repeat: usize,
    pub over_error: usize,
    pub used: usize,
}

/// An overlap with the places of its read and target in the files.
struct Candidate {
    read: usize,
    target: usize,
    at: usize,
}

fn index(seqs: &[Seq]) -> HashMap<&str, usize> {
    let mut by_name = HashMap::new();
    for (i, s) in seqs.iter().enumerate() {
        by_name.entry(s.name.as_str()).or_insert(i);
    }
    by_name
}

fn find(name: &Name, by_name: &HashMap<&str, usize>, count: usize) -> Option<usize> {
    match name {
        Name::Text(t) => by_name.get(t.as_str()).copied(),
        Name::Number(n) => n.checked_sub(1).filter(|&i| i < count),
    }
}

/// The overlaps that are not left out for what can be told without aligning.
fn candidates(
    reads: &[Seq],
    targets: &[Seq],
    overlaps: &[Overlap],
    o: &Options,
    tally: &mut Tally,
) -> Vec<Candidate> {
    let (read_ix, target_ix) = (index(reads), index(targets));
    let mut out = Vec::new();
    for (at, ov) in overlaps.iter().enumerate() {
        let found = (
            find(&ov.query, &read_ix, reads.len()),
            find(&ov.target, &target_ix, targets.len()),
        );
        let (Some(read), Some(target)) = found else {
            tally.unknown += 1;
            continue;
        };
        let t_bases = targets[target].bases.len();
        if ov.secondary {
            tally.secondary += 1;
        } else if o.fragment && reads[read].name == targets[target].name {
            tally.same_name += 1;
        } else if ov.q_len != reads[read].bases.len()
            || ov.t_len.is_some_and(|l| l != t_bases)
            || ov.t.1 > t_bases
        {
            tally.length_differs += 1;
        } else if ov.q.0 >= ov.q.1 || ov.t.0 >= ov.t.1 {
            tally.empty += 1;
        } else {
            out.push(Candidate { read, target, at });
        }
    }
    out
}

/// Of the overlaps of one read with one target, those that lie on a part of the read that a longer one (on the target) holds are dropped.
fn without_repeats(
    cands: Vec<Candidate>,
    overlaps: &[Overlap],
    tally: &mut Tally,
) -> Vec<Candidate> {
    let mut groups: BTreeMap<(usize, usize), Vec<usize>> = BTreeMap::new();
    for (k, c) in cands.iter().enumerate() {
        groups.entry((c.read, c.target)).or_default().push(k);
    }
    let mut keep = vec![false; cands.len()];
    for mut group in groups.into_values() {
        let by_length = |&k: &usize| {
            let t = overlaps[cands[k].at].t;
            (std::cmp::Reverse(t.1 - t.0), k)
        };
        group.sort_by_key(by_length);
        let mut kept: Vec<(usize, usize)> = Vec::new();
        for k in group {
            let q = overlaps[cands[k].at].q;
            let shared = |&(a, b): &(usize, usize)| b.min(q.1).saturating_sub(a.max(q.0));
            if kept.iter().map(shared).max().unwrap_or(0) * 2 <= q.1 - q.0 {
                keep[k] = true;
                kept.push(q);
            } else {
                tally.repeat += 1;
            }
        }
    }
    cands
        .into_iter()
        .zip(keep)
        .filter_map(|(c, keep)| keep.then_some(c))
        .collect()
}

/// The CIGAR of the whole of `q` against the whole of `t` at unit cost (a mismatch and each base of a gap cost 1), or `None` when it
/// would take more errors than `error` allows of the columns.
fn by_edit_distance(t: &[u8], q: &[u8], error: f64) -> Option<Cigar> {
    let most = (error * (t.len() + q.len()) as f64).ceil() as usize + 1;
    let unit = Penalties {
        mismatch: 1,
        gap_open: 0,
        gap_extend: 1,
    };
    let limits = Limits {
        max_cost: most,
        ..Limits::default()
    };
    let done = align(t, q, &unit, &limits).ok()?;
    Some(
        done.cigar
            .into_iter()
            .map(|(k, n)| (char::from(k), n))
            .collect(),
    )
}

/// The share of the columns of an alignment that are not a match.
pub fn error_rate(cigar: &Cigar, q: &[u8], t: &[u8]) -> f64 {
    let (mut qi, mut ti, mut errors, mut columns) = (0, 0, 0usize, 0usize);
    for &(op, n) in cigar {
        match op {
            'M' | '=' | 'X' => {
                errors += (0..n).filter(|&k| q.get(qi + k) != t.get(ti + k)).count();
                (qi, ti, columns) = (qi + n, ti + n, columns + n);
            }
            'I' => (qi, errors, columns) = (qi + n, errors + n, columns + n),
            'D' | 'N' => (ti, errors, columns) = (ti + n, errors + n, columns + n),
            _ => {}
        }
    }
    if columns == 0 {
        1.0
    } else {
        errors as f64 / columns as f64
    }
}

/// The overlap with its CIGAR, found if it had none, when its error rate is within `-e`.
fn aligned(
    reads: &[Seq],
    targets: &[Seq],
    ov: &Overlap,
    c: &Candidate,
    o: &Options,
) -> Option<Placed> {
    let part = &reads[c.read].bases[ov.q.0..ov.q.1];
    let q = if ov.rev { revcom(part) } else { part.to_vec() };
    let t = &targets[c.target].bases[ov.t.0..ov.t.1];
    let cigar = match &ov.cigar {
        Some(given) => given.clone(),
        None => by_edit_distance(t, &q, o.error)?,
    };
    (error_rate(&cigar, &q, t) <= o.error).then(|| Placed {
        read: c.read,
        target: c.target,
        rev: ov.rev,
        q_begin: ov.q_begin(),
        t_begin: ov.t.0,
        cigar,
    })
}

/// The overlaps that are used, in the order of the file, and the account of those that are not.
pub fn place(
    reads: &[Seq],
    targets: &[Seq],
    overlaps: &[Overlap],
    o: &Options,
) -> (Vec<Placed>, Tally) {
    let mut tally = Tally {
        total: overlaps.len(),
        ..Tally::default()
    };
    let cands = candidates(reads, targets, overlaps, o, &mut tally);
    let mut cands = without_repeats(cands, overlaps, &mut tally);
    cands.sort_by_key(|c| c.at);
    let done = par_queue_on(&cands, o.threads, |c| {
        aligned(reads, targets, &overlaps[c.at], c, o)
    });
    let placed: Vec<Placed> = done.into_iter().flatten().collect();
    tally.over_error = cands.len() - placed.len();
    tally.used = placed.len();
    (placed, tally)
}
