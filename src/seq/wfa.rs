//! Exact pairwise alignment with gap-affine penalties by the **wavefront algorithm** (WFA; Marco-Sola et al., *Bioinformatics* 2021,
//! doi:10.1093/bioinformatics/btaa777) and its bidirectional form, **BiWFA** (Marco-Sola et al., *Bioinformatics* 2023,
//! doi:10.1093/bioinformatics/btad074), after the authors' library WFA2-lib (github.com/smarco/WFA2-lib, MIT licence, Copyright (c) 2017
//! Santiago Marco-Sola). Parts of its source were read for the backtrace, the bidirectional search and the defaults; the program here is
//! written anew. WFA2-lib was not built or run (`docs/WFA.md` says where the two differ).
//!
//! A match costs nothing, a mismatch `x`, a gap of `L` bases `o + L*e`; the alignment is end to end and no other costs less. The work
//! grows with the cost and not with the product of the lengths, because for each cost only the farthest place that each diagonal reaches
//! is held. In the code the *pattern* is the reference and the *text* is the query.
//!
//! * `wave`: the places reached at one cost, and the step from the costs before;
//! * `plain`: every cost kept and the way read back from the end (memory grows with the square of the cost), for small pieces;
//! * `both` (BiWFA): a search from each end that keeps the last few costs only, to find a place that an optimal alignment passes through,
//!   and the same again on the two halves (memory grows with the cost);
//! * `cli`: `helixloom wfa`.

mod both;
pub mod cli;
mod plain;
mod wave;

/// What an alignment pays; a match is free.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Penalties {
    pub mismatch: u32,
    /// Paid once by a gap, which also pays `gap_extend` for each of its bases, the first too.
    pub gap_open: u32,
    pub gap_extend: u32,
}

impl Default for Penalties {
    /// Those of WFA2-lib.
    fn default() -> Self {
        Penalties {
            mismatch: 4,
            gap_open: 6,
            gap_extend: 2,
        }
    }
}

/// The most a penalty may be: the memory of the bidirectional search grows with the largest.
pub const MAX_PENALTY: u32 = 1000;

/// The longest sequence: places in it are held in 32 bits.
const MAX_LENGTH: usize = 1 << 29;

/// When to give up, and when a piece is small.
#[derive(Clone, Copy, Debug)]
pub struct Limits {
    /// An alignment that would cost more than this is not looked for: time grows with the square of the cost.
    pub max_cost: usize,
    /// The most memory that the places reached may take.
    pub max_bytes: usize,
    /// A piece of two sequences of no more bases than this, or that is known to cost no more than `base_cost`, is aligned with every
    /// cost kept. The values are WFA2-lib's; the tests set them to nothing.
    pub base_length: usize,
    pub base_cost: usize,
}

impl Default for Limits {
    fn default() -> Self {
        Limits {
            max_cost: 200_000,
            max_bytes: 1 << 30,
            base_length: 100,
            base_cost: 250,
        }
    }
}

/// So many columns of one kind: `=` the same letter, `X` two different ones, `I` a letter of the query alone, `D` one of the reference
/// alone (the letters of a CIGAR).
pub type Run = (u8, usize);

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Alignment {
    pub cost: usize,
    pub cigar: Vec<Run>,
}

impl Alignment {
    /// The columns of one kind.
    pub fn count(&self, kind: u8) -> usize {
        let of_kind = self.cigar.iter().filter(|r| r.0 == kind);
        of_kind.map(|r| r.1).sum()
    }
}

/// Adds a run to a CIGAR, joined to the last when that is of the same kind.
fn push(cigar: &mut Vec<Run>, kind: u8, n: usize) {
    match cigar.last_mut() {
        _ if n == 0 => {}
        Some(last) if last.0 == kind => last.1 += n,
        _ => cigar.push((kind, n)),
    }
}

/// The alignment of the whole of `query` with the whole of `reference` that costs least. Letters are compared as they are (case too).
pub fn align(
    reference: &[u8],
    query: &[u8],
    penalties: &Penalties,
    limits: &Limits,
) -> Result<Alignment, String> {
    let Penalties {
        mismatch,
        gap_open,
        gap_extend,
    } = *penalties;
    if mismatch == 0 || gap_extend == 0 || mismatch.max(gap_open).max(gap_extend) > MAX_PENALTY {
        return Err(format!(
            "The cost of a mismatch and of each base of a gap are 1 to {MAX_PENALTY}, that of opening a gap 0 to {MAX_PENALTY}."
        ));
    }
    if reference.len().max(query.len()) > MAX_LENGTH {
        return Err(format!(
            "A sequence of more than {MAX_LENGTH} bases is too long."
        ));
    }
    // a difference of length is a gap at the least: no need to search to know that it is too dear
    let longer_by = reference.len().abs_diff(query.len());
    let least = match longer_by {
        0 => 0,
        n => gap_open as usize + n * gap_extend as usize,
    };
    if least > limits.max_cost {
        return Err(both::too_dear(limits));
    }
    let mut cigar = Vec::new();
    let cost = both::align(reference, query, penalties, limits, &mut cigar)?;
    Ok(Alignment { cost, cigar })
}

#[cfg(test)]
mod tests;
