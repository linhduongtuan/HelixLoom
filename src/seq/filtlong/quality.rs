//! How good a read is, on the scale of Filtlong (the README): 0 to 100, the percentage of its bases that are right. Judged by Phred scores,
//! a base of quality Q is right with the probability 1 − 10^(−Q/10) (the README's example: a read all of Q10 has the quality 90). Judged by
//! a reference, a base is 100 when it lies in a 16-mer of the reference and 0 when it does not.
//!
//! A read has two measures: its **mean** quality, and its **window** quality, the lowest mean of any window of a given size along it. A
//! read shorter than the window has the window quality of its mean (the README does not say what happens).
//!
//! Qualities are held as whole numbers of a billionth of a point (`SCALE` to a point) and summed exactly: a read whose bases are all of
//! one quality then has exactly that quality as its mean and its window quality, and a read at a threshold is not dropped by the rounding
//! of a sum.

use std::sync::OnceLock;

/// The largest Phred score a quality character can carry (`~` is 93 over the offset).
pub const MOST_PHRED: usize = 93;
/// The offset of Phred+33.
pub const OFFSET: u8 = 33;
/// The number of units in a point of quality.
pub const SCALE: u64 = 1_000_000_000;

/// The quality of a base of Phred score `phred`, in units of 1/`SCALE` of a point: 0 to 100 · `SCALE`.
pub fn identity(phred: u8) -> u64 {
    static TABLE: OnceLock<[u64; MOST_PHRED + 1]> = OnceLock::new();
    let table = TABLE.get_or_init(|| {
        std::array::from_fn(|q| {
            (100.0 * (1.0 - 10f64.powf(-(q as f64) / 10.0)) * SCALE as f64).round() as u64
        })
    });
    table[usize::from(phred).min(MOST_PHRED)]
}

/// The quality of each base given by its quality characters (Phred+33), set into `out`.
pub fn from_phred(qual: &[u8], out: &mut Vec<u64>) {
    out.clear();
    out.extend(qual.iter().map(|&c| identity(c.saturating_sub(OFFSET))));
}

/// The quality of each base given by whether a reference covers it (100 or 0), set into `out`.
pub fn from_cover(covered: &[bool], out: &mut Vec<u64>) {
    out.clear();
    out.extend(covered.iter().map(|&c| if c { 100 * SCALE } else { 0 }));
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Measure {
    pub mean: f64,
    pub window: f64,
}

/// A sum of qualities over a number of bases as a quality from 0 to 100 (the mean, to a billionth of a point, rounded down).
fn points(sum: u128, bases: usize) -> f64 {
    (sum / bases as u128) as f64 / SCALE as f64
}

/// The mean and window quality of bases of the qualities `values` (none: both 0).
pub fn measure(values: &[u64], window: usize) -> Measure {
    let n = values.len();
    if n == 0 {
        return Measure {
            mean: 0.0,
            window: 0.0,
        };
    }
    let total: u128 = values.iter().map(|&v| u128::from(v)).sum();
    let mean = points(total, n);
    if window == 0 || window >= n {
        return Measure { mean, window: mean };
    }
    let mut sum: u128 = values[..window].iter().map(|&v| u128::from(v)).sum();
    let mut lowest = sum;
    for i in window..n {
        sum = sum + u128::from(values[i]) - u128::from(values[i - window]);
        lowest = lowest.min(sum);
    }
    Measure {
        mean,
        window: points(lowest, window),
    }
}

#[cfg(test)]
mod tests;
