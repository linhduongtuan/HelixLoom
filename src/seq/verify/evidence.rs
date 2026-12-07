//! What the alignments say against the expected sequence besides the differences that the caller names. The caller counts an insertion
//! by its exact bases, which the errors of long reads split among many forms; it needs several reads more than half to believe an indel; and
//! a read that goes elsewhere partway (a rearrangement, a long insertion, a duplication) is only cut off by the mapper. So a verdict that
//! asked for no more than "no difference called" would pass samples that are plainly not the expected sequence. What is counted here, for
//! each position, whatever the inserted bases are:
//!
//! * the reads that have more bases inserted than deleted within `AROUND` bases;
//! * the reads with an insertion or deletion of `LONG` bases or more within `NEAR`;
//! * the reads that **break off** within `NEAR`: the alignment ends there and `CLIP` bases or more of the read (of mean quality 13 or more)
//!   go on **as something else**. The mapper stops at its last anchor, so the first `COMPARED` bases that are left over are aligned with the
//!   expected sequence that follows, and when `SAME` of the columns match and no gap of `LONG` or more is needed, the read only ends in
//!   errors (without the second condition a copy of a short repeat that the sample has lost would pass as noise). Where the expected sequence
//!   ends (within `CLIP` of an end of one that is not a circle) a read going on says nothing;
//! * the reads that go on over `NEAR` bases on both sides.
//!
//! The numbers, and the shares of them that fail a sequence (`verify`), are this program's choices.

use crate::seq::align::{align, Alignment, Scoring};
use crate::seq::variants::sam::{uses_read, uses_target, Record};

pub(super) const LONG: usize = 10;
pub(super) const NEAR: usize = 25;
pub(super) const AROUND: usize = 2;
pub(super) const CLIP: usize = 100;
const GOOD_QUALITY: usize = 13;
const COMPARED: usize = 150;
/// Unrelated stretches align with at most about 0.6 of the columns matching, reads with 15 % errors with about 0.8 or more.
const SAME: f64 = 0.7;

#[derive(Debug, PartialEq)]
pub(super) struct Evidence {
    pub inserted: Vec<u32>,
    pub long: Vec<u32>,
    pub broken: Vec<u32>,
    pub spanning: Vec<u32>,
}

/// Adds 1 to every position of the union of the `spans`, taken round a sequence of the length of `into`.
fn add(into: &mut [u32], mut spans: Vec<(usize, usize)>) {
    spans.sort_unstable();
    let mut done = 0;
    for (from, to) in spans {
        for p in from.max(done)..to {
            into[p % into.len()] += 1;
        }
        done = done.max(to);
    }
}

fn good(clip: &[u8]) -> bool {
    clip.is_empty()
        || clip.iter().map(|&q| usize::from(q)).sum::<usize>() >= GOOD_QUALITY * clip.len()
}

/// The longest run of columns with a gap, not counting the run at the far end, where the compared stretch was cut off: the end of the
/// alignment when the stretch comes `after` the junction, its start otherwise.
fn longest_gap(a: &Alignment, after: bool) -> usize {
    let mut gaps: Vec<bool> =
        a.a.iter()
            .zip(&a.b)
            .map(|(&x, &y)| x == b'-' || y == b'-')
            .collect();
    if !after {
        gaps.reverse();
    }
    while gaps.last() == Some(&true) {
        gaps.pop();
    }
    gaps.split(|&gap| !gap)
        .map(<[bool]>::len)
        .max()
        .unwrap_or(0)
}

/// Do the bases `left_over` of a read go on as the expected sequence does from the place where its alignment ends (`after`: they follow it;
/// otherwise they come before it)? `target` is the sequence as it was mapped to, `copies` of `expected` end to end.
fn goes_on(left_over: &[u8], expected: &[u8], end: usize, after: bool, copies: usize) -> bool {
    let whole = expected.len() * copies;
    let room = if after { whole - end } else { end };
    let n = left_over.len().min(room).min(COMPARED);
    let (read, from) = if after {
        (&left_over[..n], end)
    } else {
        (&left_over[left_over.len() - n..], end - n)
    };
    let target: Vec<u8> = (from..from + n)
        .map(|i| expected[i % expected.len()])
        .collect();
    align(read, &target, &Scoring::default(), false)
        .is_ok_and(|a| a.identity() >= SAME && longest_gap(&a, after) < LONG)
}

/// The evidence of the `records` that lie on the target `name`: `copies` of the `expected` sequence end to end.
pub(super) fn gather(
    records: &[Record],
    name: &str,
    expected: &[u8],
    copies: usize,
    min_mapq: u8,
) -> Evidence {
    let length = expected.len();
    let mut e = Evidence {
        inserted: vec![0; length],
        long: vec![0; length],
        broken: vec![0; length],
        spanning: vec![0; length],
    };
    let whole = length * copies;
    let around = |a: usize, b: usize, w: usize| (a.saturating_sub(w), (b + w + 1).min(whole));
    for r in records {
        if !r.usable() || r.mapq < min_mapq || r.target.as_deref() != Some(name) {
            continue;
        }
        let (mut read_at, mut at) = (0, r.pos);
        let (mut inserted, mut long, mut broken) = (Vec::new(), Vec::new(), Vec::new());
        // the bases put in (more than 0) and taken out (less) after each place, in the order of the places
        let mut indels: Vec<(usize, isize)> = Vec::new();
        for (i, &(op, n)) in r.cigar.iter().enumerate() {
            match op {
                // the base after which the bases are put in
                'I' => {
                    let after = at.saturating_sub(1);
                    indels.push((after, n as isize));
                    if n >= LONG {
                        long.push(around(after, after, NEAR));
                    }
                }
                'D' => {
                    indels.extend((at..at + n).map(|p| (p, -1)));
                    if n >= LONG {
                        long.push(around(at, at + n - 1, NEAR));
                    }
                }
                'S' if n >= CLIP => {
                    let end = if i == 0 { r.pos } else { at };
                    let inside = end >= CLIP && end + CLIP <= whole;
                    let left_over = r.seq.get(read_at..read_at + n);
                    if inside
                        && r.qual.get(read_at..read_at + n).is_none_or(good)
                        && left_over.is_some_and(|b| !goes_on(b, expected, end, i > 0, copies))
                    {
                        broken.push(around(end, end, NEAR));
                    }
                }
                _ => {}
            }
            if uses_read(op) {
                read_at += n;
            }
            if uses_target(op) {
                at += n;
            }
        }
        for &(after, n) in &indels {
            if n < 0 {
                continue;
            }
            let (from, to) = around(after, after, AROUND);
            let first = indels.partition_point(|&(p, _)| p < from);
            let net: isize = indels[first..]
                .iter()
                .take_while(|&&(p, _)| p < to)
                .map(|&(_, n)| n)
                .sum();
            if net > 0 {
                inserted.push((from, to));
            }
        }
        add(&mut e.inserted, inserted);
        add(&mut e.long, long);
        add(&mut e.broken, broken);
        let (from, to) = (r.pos + NEAR, at.min(whole).saturating_sub(NEAR));
        if from < to {
            add(&mut e.spanning, vec![(from, to)]);
        }
    }
    e
}

#[cfg(test)]
mod tests;
