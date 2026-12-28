//! `helixloom polypolish`: polish a draft assembly with short reads, after Polypolish (Wick and Holt, *PLOS Computational Biology* 2022,
//! 18(3):e1009802, doi:10.1371/journal.pcbi.1009802). Polypolish is under the GPL (version 3) and HelixLoom is MIT, so **none of its source
//! was read or copied**; this follows its paper and its wiki. See `docs/POLYPOLISH.md` for what was read, what is this program's own choice,
//! and what was not tried.
//!
//! Short reads are aligned to the draft to **every** place they fit, not only the best one, so that the copies of a repeat all get
//! coverage and an error in one copy is seen. A base is changed only when the reads leave no doubt.
//!
//! * `filter`: the alignments of a read that has several are kept only where its mate lies at the usual distance and in the usual
//!   direction.
//! * the pileup (`pileup`, `alignment`): each end-to-end alignment votes at every base of the draft it covers; a read with `k`
//!   alignments adds `1/k` to the depth of each place.
//! * the decision (`decide`): one text (a base, `-` for a deleted base, a base and the bases inserted after it) that is valid and every
//!   other one invalid.
//! * `map`: this program's own all-places mapper (`seq::subalign`), so that no other aligner is needed.

pub mod alignment;
pub mod cli;
pub mod decide;
pub mod filter;
pub mod map;
pub mod pair;
pub mod pileup;
#[cfg(test)]
mod tests;

pub use pileup::{apply, Change, Pileup, Report};

/// The thresholds of the polisher (the options of `polypolish polish`, with its defaults).
#[derive(Clone, Debug, PartialEq)]
pub struct Rules {
    /// A text needs at least this many votes to be valid, and the depth must be at least this (`-d`, 5).
    pub min_depth: usize,
    /// A text with fewer votes than this share of the depth is invalid (`-i`, 0.2).
    pub fraction_invalid: f64,
    /// A text with at least this share of the depth is valid (`-v`, 0.5).
    pub fraction_valid: f64,
    /// An alignment with more mismatches and inserted and deleted bases than this is not used (`-m`, 10).
    pub max_errors: usize,
    /// Leave out every read that has more than one alignment (`--careful`).
    pub careful: bool,
}

impl Default for Rules {
    fn default() -> Self {
        Rules {
            min_depth: 5,
            fraction_invalid: 0.2,
            fraction_valid: 0.5,
            max_errors: 10,
            careful: false,
        }
    }
}

impl Rules {
    pub fn check(&self) -> Result<(), String> {
        if self.min_depth == 0 {
            return Err("-d (the least depth) must be at least 1.".into());
        }
        let share = |x: f64| x.is_finite() && (0.0..=1.0).contains(&x);
        if !share(self.fraction_invalid) || !share(self.fraction_valid) {
            return Err("-i and -v are shares of the depth, from 0 to 1.".into());
        }
        if self.fraction_invalid > self.fraction_valid {
            return Err(
                "-i must not be more than -v: a text could be both valid and invalid.".into(),
            );
        }
        Ok(())
    }
}
