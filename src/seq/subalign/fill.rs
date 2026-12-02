//! Filling in a candidate: the subreads say which diagonals of the target the read lies on, and the whole read is aligned (a banded
//! alignment, affine gaps) over the band of diagonals they span, widened at each side by the longest indel. This is **this program's** way
//! of doing what the paper does with bases between and beyond the subreads (it works out each gap from the shift between two subreads and
//! looks for indels near an end with a window); one alignment over all of the read places an indel where the bases fit best, finds two
//! indels in one read, and leaves a stretch of repeat alone unless a gap makes it fit better. A part of an end that does not fit is clipped.
//!
//! The score is the paper's mapping quality score.

use super::index::Index;
use super::vote::Candidate;
use crate::seq::variants::sam::Cigar;

/// The scores of the alignment (this program's): a base that matches, one that does not, opening a gap and each base of it, and clipping a
/// part of an end (a part beyond the end of the target is clipped for nothing).
const MATCH: i32 = 1;
const MISMATCH: i32 = -4;
const GAP_OPEN: i32 = -6;
const GAP_BASE: i32 = -1;
const CLIP: i32 = -10;
/// The most cells (a base of the read against a diagonal) that one alignment may have: a read longer than this allows is not aligned.
const MOST_CELLS: usize = 8_000_000;
/// A score that no alignment has.
const NONE: i32 = i32::MIN / 2;

#[derive(Clone, Debug, PartialEq)]
pub struct Alignment {
    pub target: usize,
    /// The first base of the target that the read is aligned to, from 0.
    pub pos: usize,
    pub cigar: Cigar,
    pub mismatches: usize,
    pub inserted: usize,
    pub deleted: usize,
    /// The mapping quality score of the paper, 0 to 200.
    pub score: f64,
}

/// How a cell of the alignment was reached.
#[derive(Clone, Copy, PartialEq, Eq)]
enum State {
    Match,
    Insert,
    Delete,
}

/// The alignment of `read` (as it lies against the target, with its Phred qualities or none) to `target`, over the diagonals `lo..=hi`
/// (the read's first base against the base `d` of the target, for each `d`). `None` when no base of it lies on the target or the band holds
/// too many cells.
pub fn banded(
    index: &Index,
    read: &[u8],
    qual: &[u8],
    target: usize,
    lo: i64,
    hi: i64,
) -> Option<Alignment> {
    let seq = index.sequence(target);
    let (n, width) = (read.len(), usize::try_from(hi - lo + 1).ok()?);
    if n == 0 || width == 0 || (n + 1).saturating_mul(width) > MOST_CELLS {
        return None;
    }
    let length = seq.len() as i64;
    let cell = |i: usize, k: usize| i * width + k;
    let mut m = vec![NONE; (n + 1) * width];
    let mut ins = vec![NONE; (n + 1) * width];
    let mut del = vec![NONE; (n + 1) * width];
    // where each score came from: 0 the match state, 1 the insertion state, 2 the deletion state, 3 the start of the alignment
    let mut from_m = vec![0u8; (n + 1) * width];
    let mut from_i = vec![0u8; (n + 1) * width];
    let mut from_d = vec![0u8; (n + 1) * width];
    for i in 0..=n {
        // a deletion moves from a diagonal to the next one, using up a base of the target
        if i >= 1 {
            for k in 1..width {
                let (open, extend) = (
                    m[cell(i, k - 1)] + GAP_OPEN + GAP_BASE,
                    del[cell(i, k - 1)] + GAP_BASE,
                );
                (del[cell(i, k)], from_d[cell(i, k)]) = if open >= extend {
                    (open, 0)
                } else {
                    (extend, 2)
                };
            }
        }
        if i == n {
            break;
        }
        for k in 0..width {
            let c = cell(i, k);
            let at = lo + k as i64 + i as i64;
            if (0..length).contains(&at) {
                let base = seq[at as usize];
                let same = base == read[i].to_ascii_uppercase() && base != b'N';
                // an alignment may begin here, with what is before clipped, for nothing where it lies beyond the target
                let start = if i == 0 || at == 0 { 0 } else { CLIP };
                let mut best = (m[c], 0u8);
                for (score, how) in [(start, 3u8), (ins[c], 1), (del[c], 2)] {
                    if score > best.0 {
                        best = (score, how);
                    }
                }
                let next = cell(i + 1, k);
                m[next] = best.0 + if same { MATCH } else { MISMATCH };
                from_m[next] = best.1;
            }
            // an insertion uses up a base of the read and moves to the diagonal before
            if i >= 1 && k >= 1 {
                let (open, extend) = (m[c] + GAP_OPEN + GAP_BASE, ins[c] + GAP_BASE);
                let next = cell(i + 1, k - 1);
                (ins[next], from_i[next]) = if open >= extend {
                    (open, 0)
                } else {
                    (extend, 1)
                };
            }
        }
    }
    // the end: the best score, the rest of the read clipped (for nothing beyond the target); of equals the longer, then the first diagonal
    let mut end: Option<(i32, usize, usize)> = None;
    for i in 1..=n {
        for k in 0..width {
            let score = m[cell(i, k)];
            if score <= NONE / 2 {
                continue;
            }
            let beyond = lo + k as i64 + i as i64 >= length;
            let total = score + if i == n || beyond { 0 } else { CLIP };
            if end.is_none_or(|e| {
                (total, i, std::cmp::Reverse(k)) > (e.0, e.1, std::cmp::Reverse(e.2))
            }) {
                end = Some((total, i, k));
            }
        }
    }
    let (_, last, mut k) = end?;
    // back along the way it came
    let (mut state, mut i) = (State::Match, last);
    let mut ops: Vec<char> = Vec::new();
    let (clipped, first_k) = loop {
        let c = cell(i, k);
        match state {
            State::Match => {
                ops.push('M');
                match from_m[c] {
                    3 => break (i - 1, k),
                    0 => {}
                    1 => state = State::Insert,
                    _ => state = State::Delete,
                }
                i -= 1;
            }
            State::Insert => {
                ops.push('I');
                state = if from_i[c] == 0 {
                    State::Match
                } else {
                    State::Insert
                };
                (i, k) = (i - 1, k + 1);
            }
            State::Delete => {
                ops.push('D');
                state = if from_d[c] == 0 {
                    State::Match
                } else {
                    State::Delete
                };
                k -= 1;
            }
        }
    };
    ops.reverse();
    let pos = usize::try_from(lo + first_k as i64 + clipped as i64).ok()?;
    let mut cigar = Cigar::new();
    let mut push = |op: char, count: usize| match cigar.last_mut() {
        Some((last, n)) if *last == op => *n += count,
        _ if count > 0 => cigar.push((op, count)),
        _ => {}
    };
    push('S', clipped);
    let right = |i: usize| match qual.get(i) {
        Some(&q) => 1.0 - 10f64.powf(-f64::from(q) / 10.0),
        None => 1.0,
    };
    let (mut at_read, mut at_target) = (clipped, pos);
    let (mut mismatches, mut inserted, mut deleted) = (0, 0, 0);
    let mut sum = 0.0;
    for op in &ops {
        push(*op, 1);
        match op {
            'M' => {
                let base = seq[at_target];
                if base == read[at_read].to_ascii_uppercase() && base != b'N' {
                    sum += right(at_read);
                } else {
                    mismatches += 1;
                    sum -= right(at_read);
                }
                (at_read, at_target) = (at_read + 1, at_target + 1);
            }
            // the paper counts an inserted base as a matched one
            'I' => {
                inserted += 1;
                sum += right(at_read);
                at_read += 1;
            }
            _ => {
                deleted += 1;
                at_target += 1;
            }
        }
    }
    push('S', n - at_read);
    Some(Alignment {
        target,
        pos,
        cigar,
        mismatches,
        inserted,
        deleted,
        score: (100.0 + 100.0 * sum / n as f64).clamp(0.0, 200.0),
    })
}

/// The alignment of `read` to a candidate, over the diagonals of its subreads and `longest` more on each side.
pub fn fill(
    index: &Index,
    read: &[u8],
    qual: &[u8],
    candidate: &Candidate,
    longest: usize,
) -> Option<Alignment> {
    let places = candidate.anchors.iter().map(|a| a.location);
    let (low, high) = (places.clone().min()?, places.max()?);
    banded(
        index,
        read,
        qual,
        candidate.target,
        low - longest as i64,
        high + longest as i64,
    )
}

#[cfg(test)]
mod tests;
