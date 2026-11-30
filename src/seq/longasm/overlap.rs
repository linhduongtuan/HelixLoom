//! The overlaps of reads with each other (the program's mapper), what each of them is, and which are good enough: the filters of NECAT's
//! paper on identity (one level for all, and a stricter one for a read whose overlaps are good), overhang and coverage.

use super::Params;
use crate::seq::minimap::{map_read, Index, Options};
use crate::seq::par::par_queue;
use crate::seq::variants::reads::Read;

/// Two reads that share a stretch: the first as it is written, the second turned round when `rev`, and the places on each so turned.
#[derive(Clone, Debug, PartialEq)]
pub struct Overlap {
    pub a: usize,
    pub b: usize,
    pub rev: bool,
    pub a_from: usize,
    pub a_to: usize,
    pub b_from: usize,
    pub b_to: usize,
    /// Matching columns over all columns of the alignment.
    pub identity: f64,
}

impl Overlap {
    /// The aligned length (the longer of the two sides).
    pub fn length(&self) -> usize {
        (self.a_to - self.a_from).max(self.b_to - self.b_from)
    }
}

/// What two reads are to each other (the classes of miniasm's paper).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Kind {
    /// Both go on for long beyond what they share: a repeat, or reads that do not belong together there.
    Internal,
    /// The first lies inside the second, or the other way round.
    FirstInside,
    SecondInside,
    /// The end of one runs into the beginning of the other.
    FirstThenSecond,
    SecondThenFirst,
}

/// The overlap's class: it is internal when what hangs over at the shared ends is over `max_overhang`, or over `share` of the overlap.
pub fn classify(o: &Overlap, a: usize, b: usize, max_overhang: usize, share: f64) -> Kind {
    let (a_after, b_after) = (a - o.a_to, b - o.b_to);
    let overhang = o.a_from.min(o.b_from) + a_after.min(b_after);
    if overhang as f64 > (max_overhang as f64).min(share * o.length() as f64) {
        Kind::Internal
    } else if o.a_from <= o.b_from && a_after <= b_after {
        Kind::FirstInside
    } else if o.a_from >= o.b_from && a_after >= b_after {
        Kind::SecondInside
    } else if o.a_from > o.b_from {
        Kind::FirstThenSecond
    } else {
        Kind::SecondThenFirst
    }
}

/// The share of an overlap that may hang over (miniasm's default).
pub const OVERHANG_SHARE: f64 = 0.8;

/// Every pair of reads that chains, each once, with its alignment.
pub fn find(reads: &[Read], p: &Params) -> Result<Vec<Overlap>, String> {
    if reads.is_empty() {
        return Ok(Vec::new());
    }
    let options = Options {
        k: p.k,
        w: p.w,
        cigar: true,
        overlaps: true,
        min_score: 100.0,
        bandwidth: 2000,
        ..Options::default()
    };
    let index = Index::build(
        reads
            .iter()
            .map(|r| (r.name.clone(), r.seq.clone()))
            .collect(),
        &options,
    )?;
    let ids: Vec<usize> = (0..reads.len()).collect();
    let found = par_queue(&ids, |&a| {
        map_read(&index, &reads[a].seq, &options, &|t| t <= a)
            .into_iter()
            .filter_map(|h| {
                let base = h.base.as_ref()?;
                let b = reads[h.target].seq.len();
                let (b_from, b_to) = if h.rev {
                    (b - h.tend, b - h.tstart)
                } else {
                    (h.tstart, h.tend)
                };
                Some(Overlap {
                    a,
                    b: h.target,
                    rev: h.rev,
                    a_from: h.qstart,
                    a_to: h.qend,
                    b_from,
                    b_to,
                    identity: base.matches as f64 / base.block.max(1) as f64,
                })
            })
            .collect::<Vec<_>>()
    });
    Ok(found.into_iter().flatten().collect())
}

/// The lowest identity each read allows: `min` for all, and for a read whose overlaps are at least as good as the overlaps of all on
/// average, its own mean less three standard deviations when that is higher.
fn levels(overlaps: &[&Overlap], reads: usize, min: f64) -> Vec<f64> {
    let mean = |v: &[f64]| v.iter().sum::<f64>() / v.len().max(1) as f64;
    let all: Vec<f64> = overlaps.iter().map(|o| o.identity).collect();
    let everyone = mean(&all);
    let mut own = vec![Vec::new(); reads];
    for o in overlaps {
        own[o.a].push(o.identity);
        own[o.b].push(o.identity);
    }
    own.iter()
        .map(|of| {
            let m = mean(of);
            if of.is_empty() || m < everyone {
                return min;
            }
            let variance = of.iter().map(|x| (x - m).powi(2)).sum::<f64>() / of.len() as f64;
            (m - 3.0 * variance.sqrt()).max(min)
        })
        .collect()
}

/// Whether the coverage of a read by its overlaps (past the ends, where alignments stop short) is within the limits.
fn covered_well(length: usize, stretches: &[(usize, usize)], p: &Params) -> bool {
    let margin = if length > 2 * p.max_overhang {
        p.max_overhang
    } else {
        0
    };
    let (from, to) = (margin, length - margin);
    let mut change = vec![0i64; length + 1];
    for &(a, b) in stretches {
        change[a.min(length)] += 1;
        change[b.min(length)] -= 1;
    }
    let mut depth = 0;
    let (mut least, mut most) = (usize::MAX, 0);
    for (at, c) in change.iter().enumerate().take(to) {
        depth += c;
        if at >= from {
            least = least.min(depth as usize);
            most = most.max(depth as usize);
        }
    }
    least >= p.min_coverage
        && p.max_coverage.is_none_or(|limit| most <= limit)
        && p.max_diff
            .is_none_or(|limit| most.saturating_sub(least) <= limit)
}

/// The overlaps that are good enough and, for each read, whether it is left out for its coverage (its overlaps go with it).
pub fn filter(overlaps: &[Overlap], lengths: &[usize], p: &Params) -> (Vec<Overlap>, Vec<bool>) {
    let proper: Vec<&Overlap> = overlaps
        .iter()
        .filter(|o| {
            o.length() >= p.min_overlap
                && classify(
                    o,
                    lengths[o.a],
                    lengths[o.b],
                    p.max_overhang,
                    OVERHANG_SHARE,
                ) != Kind::Internal
        })
        .collect();
    let level = levels(&proper, lengths.len(), p.min_identity);
    let good: Vec<&Overlap> = proper
        .into_iter()
        .filter(|o| o.identity >= level[o.a] && o.identity >= level[o.b])
        .collect();
    let mut stretches = vec![Vec::new(); lengths.len()];
    for o in &good {
        stretches[o.a].push((o.a_from, o.a_to));
        // on the second read as it is written
        let b = lengths[o.b];
        stretches[o.b].push(if o.rev {
            (b - o.b_to, b - o.b_from)
        } else {
            (o.b_from, o.b_to)
        });
    }
    let removed: Vec<bool> = lengths
        .iter()
        .zip(&stretches)
        .map(|(&length, s)| !covered_well(length, s, p))
        .collect();
    let kept = good
        .into_iter()
        .filter(|o| !removed[o.a] && !removed[o.b])
        .cloned()
        .collect();
    (kept, removed)
}

#[cfg(test)]
mod tests;
