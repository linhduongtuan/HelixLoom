//! The search of one read: exact seeds of the adapters on the read, the places they point to gathered by diagonal, and the adapter
//! aligned (`local`) against a stretch of the read around each place. A hit is reported when it passes the length and the identity.
//! There is no e-value: a hit is in or out by those two numbers alone.

use super::index::{for_each_kmer, Index};
use super::local::{self, Local};
use super::Options;

/// One adapter found in a read.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Hit {
    /// The place in `Index::targets`: the adapter and its strand.
    pub target: usize,
    /// The bases of the read, from 0, the end not in them.
    pub query: (usize, usize),
    /// The bases of the adapter as written, from 1, as a BLAST table has them: the start is after the end when the read holds the
    /// reverse complement of the adapter.
    pub subject: (usize, usize),
    pub score: i32,
    pub columns: usize,
    pub matches: usize,
    pub mismatches: usize,
    pub gap_opens: usize,
}

impl Hit {
    /// Matches in a hundred columns.
    pub fn identity(&self) -> f64 {
        100.0 * self.matches as f64 / self.columns.max(1) as f64
    }
}

/// How far the places of one adapter may lie from each other, and from the stretch that is aligned, in bases: the gaps that a hit
/// which passes can hold, and two more.
fn slack(adapter: usize, o: &Options) -> i64 {
    ((100.0 - o.min_identity) * adapter as f64 / 100.0).ceil() as i64 + 2
}

/// How many places `candidates` holds before it takes the repeated ones out. A read and an adapter that are both one letter over and
/// over would otherwise hold a place for every pair of positions, a read of 20,000 bases and an adapter of 1,000 holding 20 million.
const COMPACT_AT: usize = 1 << 16;

/// `(target, diagonal)` of every seed of the read in an adapter, the diagonal being the place in the read minus the place in the
/// adapter; once each, in order.
pub(super) fn candidates(index: &Index, read: &[u8]) -> Vec<(u32, i64)> {
    let mut found = Vec::new();
    let mut limit = COMPACT_AT;
    for_each_kmer(read, |place, code| {
        for &(target, at) in index.seeds_of(code) {
            found.push((target, place as i64 - i64::from(at)));
        }
        if found.len() >= limit {
            found.sort_unstable();
            found.dedup();
            // what is left is one place for each diagonal, never more than a read and an adapter have between them; the next
            // round is when as many again have come
            limit = COMPACT_AT.max(2 * found.len());
        }
    });
    found.sort_unstable();
    found.dedup();
    found
}

/// The stretches of the read to align, as `(target, start, end)`: the diagonals of an adapter that lie within the slack of each other
/// (and no more than the adapter's length from the first) are one stretch, which reaches the slack beyond them and the adapter's
/// length past the last.
pub(super) fn stretches(
    index: &Index,
    found: &[(u32, i64)],
    read: usize,
    o: &Options,
) -> Vec<(usize, usize, usize)> {
    let mut out = Vec::new();
    let mut at = 0;
    while at < found.len() {
        let (target, first) = found[at];
        let adapter = index.targets[target as usize].seq.len();
        let (length, slack) = (adapter as i64, slack(adapter, o));
        let (mut last, mut next) = (first, at + 1);
        while let Some(&(t, d)) = found.get(next) {
            if t != target || d - last > slack || d - first > length {
                break;
            }
            (last, next) = (d, next + 1);
        }
        let start = (first - slack).max(0);
        let end = (last + length + slack).min(read as i64);
        if start < end {
            out.push((target as usize, start as usize, end as usize));
        }
        at = next;
    }
    out
}

fn hit_of(index: &Index, target: usize, start: usize, found: &Local) -> Hit {
    let adapter = &index.targets[target];
    let length = adapter.seq.len();
    let subject = if adapter.reverse {
        (length - found.target.0, length - found.target.1 + 1)
    } else {
        (found.target.0 + 1, found.target.1)
    };
    Hit {
        target,
        query: (start + found.window.0, start + found.window.1),
        subject,
        score: found.score,
        columns: found.columns,
        matches: found.matches,
        mismatches: found.mismatches,
        gap_opens: found.gap_opens,
    }
}

/// The hits of a read that pass `o`, by their place in the read. A read too short to hold a hit that passes has none: its matches
/// cannot be more than its bases, and they must be the identity of at least `min_length` columns.
pub fn search(index: &Index, read: &[u8], o: &Options) -> Vec<Hit> {
    if read.len() < o.matches_needed(o.min_length) {
        return Vec::new();
    }
    let found = candidates(index, read);
    let mut hits: Vec<Hit> = stretches(index, &found, read.len(), o)
        .into_iter()
        .filter_map(|(target, start, end)| {
            let window = read[start..end].to_ascii_uppercase();
            let aligned = local::align(&index.targets[target].seq, &window)?;
            Some(hit_of(index, target, start, &aligned))
        })
        .filter(|h| o.passes(h.columns, h.matches))
        .collect();
    hits.sort_by_key(|h| (h.query, h.target, h.subject));
    // two stretches that overlap may find the same alignment
    hits.dedup_by_key(|h| (h.target, h.query, h.subject));
    hits
}
