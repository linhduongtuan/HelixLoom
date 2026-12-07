//! A **candidate** for a gap: a long read that is aligned to the end of the scaftig on each side of it (the paper's flanks of 2 kb), and so
//! reads across the gap. The segment of the read from the start of the left flank to the end of the right is the candidate; the bases
//! between the two scaftigs are what would fill the gap.
//!
//! The paper scores a candidate by `QS = a ln(A_i) + b ln(I_i) + a ln(A_{i+1}) + b ln(I_{i+1})`, `A` the length of the alignment to a
//! flank and `I` its identity, `a:b` 1:6 for nanopore reads, and says no more of which alignments make a candidate. **Here**, a read is a
//! candidate when the mapper (`seq::minimap`, with base-level alignments) aligns it to both flanks of the gap on one strand, each alignment
//! with at least `min_idy` identity and `min_match` matching bases (the README's options), the alignments leaving at most `MOST_UNALIGNED`
//! bases of the scaftig's end unaligned (the rest of that end is taken to lie along the alignment's diagonal), the read reaching the end of
//! one scaftig and the start of the other, and the two scaftigs overlapping by less than the flanks.
//!
//! **A repeat that both ends hold must not pass for a bridge**, so two more things are asked. A read that goes on past the far end of an
//! alignment (away from the gap) where the flank goes on too, by more than `MOST_UNALIGNED` bases of each, shares only a part with that
//! flank and is refused. And each alignment must cover `min_match` bases of the read beyond what the other covers: the left one before the
//! right one begins, the right one after the left one ends. A read that ends not far past a copy of a repeat, in bases that nothing here
//! knows, can still be taken in; no threshold tells it from a bridge.

use super::Options;
use crate::seq::dna::revcom;
use crate::seq::minimap::{map_read, Hit, Index, Options as MapOptions};
use crate::seq::variants::sam::parse_cigar;

/// The most bases at an end of a flank that an alignment may leave out (this program's choice).
pub const MOST_UNALIGNED: usize = 500;

/// How well a read is aligned to one flank.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Side {
    /// The columns of the alignment, and those where the two have the same base.
    pub block: usize,
    pub matches: usize,
    /// `matches / block`.
    pub identity: f64,
}

/// The lengths of the two flanks of a gap (the end of the scaftig on each side, at most the flank of the options).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct GapMeta {
    pub left_len: usize,
    pub right_len: usize,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Candidate {
    pub gap: usize,
    /// The read, from 0, to tell candidates of one score apart.
    pub read: usize,
    pub qs: f64,
    pub left: Side,
    pub right: Side,
    /// The read as it lies along the scaffold, from the start of the left flank to the end of the right.
    pub segment: Vec<u8>,
    /// Where in the segment the left scaftig ends and the right one begins; the second may be before the first when the scaftigs overlap.
    pub left_end: usize,
    pub right_start: usize,
    /// The bases of the end of the left scaftig that are also the start of the right one, as the scaffold counts them (a read with
    /// insertions or deletions counts the same stretch longer or shorter); 0 when the read shows no overlap.
    pub overlap: usize,
}

impl Candidate {
    /// The bases that the read puts between the scaftigs: negative when it shows them overlap.
    pub fn fill_len(&self) -> i64 {
        self.right_start as i64 - self.left_end as i64
    }

    /// The bases of the fill (none when the scaftigs touch or overlap).
    pub fn fill(&self) -> &[u8] {
        if self.right_start > self.left_end {
            &self.segment[self.left_end..self.right_start]
        } else {
            &[]
        }
    }
}

/// The paper's score.
pub fn qs(left: &Side, right: &Side, a: f64, b: f64) -> f64 {
    let term = |s: &Side| a * (s.block.max(1) as f64).ln() + b * s.identity.max(1e-6).ln();
    term(left) + term(right)
}

fn side(h: &Hit) -> Option<Side> {
    let base = h.base.as_ref()?;
    (base.block > 0).then(|| Side {
        block: base.block,
        matches: base.matches,
        identity: base.matches as f64 / base.block as f64,
    })
}

/// The hit of the read with the most score on a flank, on the strand asked for.
fn best(hits: &[Hit], target: usize, rev: bool) -> Option<&Hit> {
    hits.iter()
        .filter(|h| h.target == target && h.rev == rev)
        .max_by(|a, b| a.score.total_cmp(&b.score))
}

/// Where on the target the base `p` of the read lies, in an alignment that begins at the base `from` of the read (as the read lies along
/// the scaffold).
fn target_at(h: &Hit, from: usize, p: usize) -> Option<usize> {
    let (mut t, mut q) = (h.tstart, from);
    for (op, n) in parse_cigar(&h.base.as_ref()?.cigar).ok()? {
        let (on_read, on_target) = match op {
            'I' => (n, 0),
            'D' => (0, n),
            _ => (n, n),
        };
        if p < q + on_read {
            return Some(t + if on_target > 0 { p - q } else { 0 });
        }
        q += on_read;
        t += on_target;
    }
    None
}

/// The candidate that `read` makes for `gap`, from its hits on the gap's two flanks (targets `2 gap` and `2 gap + 1`): the better of the
/// two strands, none when it does not read across the gap.
pub fn from_hits(
    gap: usize,
    read_id: usize,
    read: &[u8],
    hits: &[Hit],
    meta: &GapMeta,
    o: &Options,
) -> Option<Candidate> {
    [false, true]
        .into_iter()
        .filter_map(|rev| on_strand(gap, read_id, read, hits, meta, o, rev))
        .max_by(|a, b| a.qs.total_cmp(&b.qs))
}

fn on_strand(
    gap: usize,
    read_id: usize,
    read: &[u8],
    hits: &[Hit],
    meta: &GapMeta,
    o: &Options,
    rev: bool,
) -> Option<Candidate> {
    let (hl, hr) = (best(hits, 2 * gap, rev)?, best(hits, 2 * gap + 1, rev)?);
    let (left, right) = (side(hl)?, side(hr)?);
    let good = |s: &Side| s.identity >= o.min_idy && s.matches >= o.min_match;
    if !good(&left) || !good(&right) {
        return None;
    }
    let qlen = read.len();
    let along = if rev { revcom(read) } else { read.to_vec() };
    // the part of the read that each alignment covers, as the read lies along the scaffold
    let span = |h: &Hit| {
        if rev {
            (qlen - h.qend, qlen - h.qstart)
        } else {
            (h.qstart, h.qend)
        }
    };
    let ((qs_l, qe_l), (qs_r, qe_r)) = (span(hl), span(hr));
    // a repeat that both ends hold: a part of the read matches a flank while both go on, or the two alignments cover the same bases
    let far_left = hl.tstart.min(qs_l);
    let far_right = meta.right_len.saturating_sub(hr.tend).min(qlen - qe_r);
    let own = o.min_match.max(1);
    if far_left.max(far_right) > MOST_UNALIGNED || qs_r < qs_l + own || qe_r < qe_l + own {
        return None;
    }
    let (unaligned_left, unaligned_right) = (meta.left_len.checked_sub(hl.tend)?, hr.tstart);
    if unaligned_left > MOST_UNALIGNED || unaligned_right > MOST_UNALIGNED {
        return None;
    }
    // where the scaftigs end and begin along the read, the unaligned bits of the flanks lying along the diagonal of the alignment
    let left_end = qe_l + unaligned_left;
    let right_start = qs_r.checked_sub(unaligned_right)?;
    let seg_from = qs_l.saturating_sub(hl.tstart);
    let seg_to = (qe_r + meta.right_len.saturating_sub(hr.tend)).min(qlen);
    // an overlap is counted on the scaffold, by a base of the read that both alignments cover
    let overlap = if right_start < left_end {
        let (from, to) = (qs_l.max(qs_r), qe_l.min(qe_r));
        (from < to)
            .then(|| from + (to - from) / 2)
            .and_then(|p| Some((target_at(hl, qs_l, p)?, target_at(hr, qs_r, p)?)))
            .map_or(left_end - right_start, |(l, r)| {
                (meta.left_len + r).saturating_sub(l)
            })
    } else {
        0
    };
    if left_end > qlen || seg_to <= seg_from || left_end > seg_to || right_start < seg_from {
        return None;
    }
    if overlap >= meta.left_len.min(meta.right_len) {
        return None;
    }
    Some(Candidate {
        gap,
        read: read_id,
        qs: qs(&left, &right, o.qs_a, o.qs_b),
        left,
        right,
        segment: along[seg_from..seg_to].to_vec(),
        left_end: left_end - seg_from,
        right_start: right_start - seg_from,
        overlap,
    })
}

/// Every candidate that `read` makes, for the gaps whose flanks it is aligned to.
pub fn of_read(
    index: &Index,
    read_id: usize,
    read: &[u8],
    metas: &[GapMeta],
    o: &Options,
    mapper: &MapOptions,
) -> Vec<Candidate> {
    let hits = map_read(index, read, mapper, &|_| false);
    let mut gaps: Vec<usize> = hits.iter().map(|h| h.target / 2).collect();
    gaps.sort_unstable();
    gaps.dedup();
    gaps.into_iter()
        .filter_map(|g| {
            let mine: Vec<Hit> = hits.iter().filter(|h| h.target / 2 == g).cloned().collect();
            from_hits(g, read_id, read, &mine, &metas[g], o)
        })
        .collect()
}

#[cfg(test)]
mod tests;
