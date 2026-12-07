//! Choosing what fills a gap. The candidates are ranked by the paper's score (`candidates::qs`) and the best that may be accepted fills it:
//!
//! * a gap is closed only when at least `min_nread` reads bridge it, and not when more than `max_nread` do (the README's options; its
//!   `--max_nread` is not explained, so **here** a gap that more reads bridge than that is left, as a sign of a repeat);
//! * a candidate that **shortens** the gap (puts fewer bases than its N run, or none, or shows the two scaftigs overlap) is accepted only
//!   under stricter criteria, the paper says, which it does not give: **here**, both flanks must align with at least `STRICT_IDENTITY`
//!   identity and at least twice `min_match` matching bases, and with `g_check` (the README's "gap size difference check", not explained)
//!   no candidate may shorten a gap at all. A candidate that shows an overlap makes the gap collapse: the end of the left scaftig is cut by
//!   the overlap.

use super::candidates::Candidate;
use super::Options;

/// The identity that both flanks of a candidate that shortens the gap must reach.
pub const STRICT_IDENTITY: f64 = 0.6;

#[derive(Clone, Debug, PartialEq)]
pub struct Fill {
    /// The bases that replace the N run.
    pub bases: Vec<u8>,
    /// The bases cut from the end of the left scaftig, when the read shows the two scaftigs overlap.
    pub overlap: usize,
    /// How many reads bridge the gap.
    pub reads: usize,
    pub qs: f64,
}

/// Why a gap stays as it is.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Why {
    NoRead,
    TooFewReads,
    TooManyReads,
    Rejected,
}

/// Whether a candidate may fill a gap of `gap_len` bases.
pub fn acceptable(c: &Candidate, gap_len: usize, o: &Options) -> bool {
    if c.fill_len() >= gap_len as i64 {
        return true;
    }
    if o.g_check {
        return false;
    }
    c.left.identity.min(c.right.identity) >= STRICT_IDENTITY
        && c.left.matches.min(c.right.matches) >= 2 * o.min_match
}

/// The fill for a gap of `gap_len` bases that `reads` reads bridge, whose best candidates are `cands` (in any order).
pub fn choose(cands: &[Candidate], reads: usize, gap_len: usize, o: &Options) -> Result<Fill, Why> {
    if reads == 0 || cands.is_empty() {
        return Err(Why::NoRead);
    }
    if reads < o.min_nread {
        return Err(Why::TooFewReads);
    }
    if o.max_nread.is_some_and(|most| reads > most) {
        return Err(Why::TooManyReads);
    }
    let mut ranked: Vec<&Candidate> = cands.iter().collect();
    ranked.sort_by(|a, b| b.qs.total_cmp(&a.qs).then(a.read.cmp(&b.read)));
    let best = ranked
        .into_iter()
        .find(|c| acceptable(c, gap_len, o))
        .ok_or(Why::Rejected)?;
    Ok(Fill {
        bases: best.fill().to_vec(),
        overlap: best.overlap,
        reads,
        qs: best.qs,
    })
}

#[cfg(test)]
mod tests;
