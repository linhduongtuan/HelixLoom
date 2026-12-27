//! The decision at one base: what the reads say there, and what to do about it.
//!
//! The rule is Polypolish's, as its wiki gives it: with the depth `d` (a read with `k` alignments adds `1/k` to each), a text with fewer
//! votes than `max(1, fraction_invalid x d)` is **invalid**, one with at least `max(min_depth, fraction_valid x d)` is **valid**, and one
//! in between is neither. The base is changed only when every text is valid or invalid and exactly one is valid and it is not the
//! draft's base. This program's own reading of what the wiki leaves open: both products are rounded to a whole number with ties to the
//! even number (the rows of the wiki's example fit that and not rounding up, down or half up), and the depth is first rounded to a
//! millionth so that fractions that do not add up exactly in floating point cannot put it under the least.

use super::Rules;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Status {
    /// The depth is under the least depth.
    LowDepth,
    /// No text is valid.
    Nothing,
    /// More than one text is valid.
    Multiple,
    /// A text is neither valid nor invalid.
    TooClose,
    /// One text is valid and it is the draft's base.
    Kept,
    /// One text is valid and every other is invalid, and it is not the draft's base.
    Changed,
}

impl Status {
    /// The word of the debug table.
    pub fn word(self) -> &'static str {
        match self {
            Status::LowDepth => "low_depth",
            Status::Nothing => "none",
            Status::Multiple => "multiple",
            Status::TooClose => "too_close",
            Status::Kept => "kept",
            Status::Changed => "changed",
        }
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct Verdict {
    /// A text with fewer votes than this is invalid.
    pub invalid: usize,
    /// A text with at least this many votes is valid.
    pub valid: usize,
    pub status: Status,
    /// The text that replaces the base, for `Changed`: `-` for a deleted base, a base and the bases inserted after it, or a base.
    pub new: Option<Vec<u8>>,
}

/// What to do at a base `base` of the draft, with `depth` and `entries` (each text the reads give there, with its votes).
pub fn decide(depth: f64, entries: &[(Vec<u8>, u32)], base: u8, rules: &Rules) -> Verdict {
    let depth = (depth * 1e6).round() / 1e6;
    let whole = |share: f64| (share * depth).round_ties_even() as usize;
    let invalid = whole(rules.fraction_invalid).max(1);
    let valid = whole(rules.fraction_valid).max(rules.min_depth);
    let verdict = |status, new| Verdict {
        invalid,
        valid,
        status,
        new,
    };
    if depth < rules.min_depth as f64 {
        return verdict(Status::LowDepth, None);
    }
    let (mut good, mut close) = (Vec::new(), false);
    for (text, votes) in entries {
        let votes = *votes as usize;
        if votes >= valid {
            good.push(text);
        } else if votes >= invalid {
            close = true;
        }
    }
    if close {
        return verdict(Status::TooClose, None);
    }
    match good.as_slice() {
        [] => verdict(Status::Nothing, None),
        [one] if one.as_slice() == [base.to_ascii_uppercase()] => verdict(Status::Kept, None),
        [one] => verdict(Status::Changed, Some((*one).clone())),
        _ => verdict(Status::Multiple, None),
    }
}
