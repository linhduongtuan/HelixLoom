//! The score of a read, 0 to 100, from the three things the README of Filtlong says make it up: its length, its mean quality and its window
//! quality. **The README gives the shape and not the formulas** (the equation is a picture, and the length score is a graph), so what is
//! here is this program's own, made to fit what the README does say:
//!
//! * the **length score** is `100 · L / (L + 5000)`: a read of 5,000 bases scores 50 (the README's one point), longer reads score more, towards
//!   100 and never past it;
//! * the **mean quality score** is the mean quality of the read scaled so that the worst read of those being scored gets 0 and the best 100
//!   (the README says: "converted to a z-score and scaled to 0 to 100"; a z-score is a straight-line change of the mean, so scaling it to the
//!   range is the same as scaling the mean; if all are equal they all get 100);
//! * the **window quality score** is the mean quality score times the window quality over the mean quality (at most 1): the README's example
//!   has a read with half the window quality of its mean score half as much;
//! * the **final score** is the weighted geometric mean of the length score and the mean quality score (the weights `length_weight` and
//!   `mean_q_weight`), times the window ratio (window quality over mean quality, at most 1) raised to `window_q_weight`.

use super::quality::Measure;

/// How much each of the three counts (the README: 1 each).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Weights {
    pub length: f64,
    pub mean_q: f64,
    pub window_q: f64,
}

impl Default for Weights {
    fn default() -> Self {
        Weights {
            length: 1.0,
            mean_q: 1.0,
            window_q: 1.0,
        }
    }
}

/// The length at which the length score is 50 (the README's: 5 kbp).
const HALF: f64 = 5000.0;

/// The length score of a read of `length` bases.
pub fn length_score(length: usize) -> f64 {
    let l = length as f64;
    100.0 * l / (l + HALF)
}

/// The mean quality score of a read of mean quality `mean` among reads whose means run from `lowest` to `highest`.
pub fn mean_q_score(mean: f64, lowest: f64, highest: f64) -> f64 {
    if highest <= lowest {
        return 100.0;
    }
    100.0 * (mean - lowest) / (highest - lowest)
}

/// The window quality over the mean quality, from 0 to 1 (1 for a read whose mean quality is 0, which has nothing to lose).
fn window_ratio(m: &Measure) -> f64 {
    if m.mean <= 0.0 {
        return 1.0;
    }
    (m.window / m.mean).clamp(0.0, 1.0)
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Score {
    pub length: f64,
    pub mean_q: f64,
    pub window_q: f64,
    pub total: f64,
}

/// The score of a read of `length` bases with these measures, among reads whose mean qualities run from `lowest` to `highest`.
pub fn score(length: usize, m: &Measure, lowest: f64, highest: f64, w: &Weights) -> Score {
    let (ls, ms) = (length_score(length), mean_q_score(m.mean, lowest, highest));
    let ratio = window_ratio(m);
    // the exponents are the shares of the two weights; taken from the larger so that two huge weights do not add up to infinity
    let top = w.length.max(w.mean_q);
    let (a, b) = if top > 0.0 {
        (w.length / top, w.mean_q / top)
    } else {
        (1.0, 1.0)
    };
    let geometric = ls.powf(a / (a + b)) * ms.powf(b / (a + b));
    Score {
        length: ls,
        mean_q: ms,
        window_q: ms * ratio,
        total: geometric * ratio.powf(w.window_q),
    }
}

#[cfg(test)]
mod tests;
