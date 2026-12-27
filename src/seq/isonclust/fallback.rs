//! The second look at a read that the minimizers put in no cluster: an alignment with free ends to a representative, and the share of the
//! windows of `k` columns of it, one from each base of the read, that have no more wrong columns than the two error rates allow.

use crate::seq::align::{align, Scoring, MATCH};

/// The scores are those of isONclust's description (match 2, mismatch -2, gap extension 1, gap opening 2 to 5), times what makes the
/// match the aligner's own.
const SCALE: f32 = MATCH / 2.0;

/// The cost of opening a gap, by the sum of the error rates of the two reads.
fn gap_open(error: f64) -> f32 {
    match error {
        e if e > 0.1 => 2.0,
        e if e > 0.04 => 3.0,
        e if e > 0.01 => 4.0,
        _ => 5.0,
    }
}

/// The share of good windows, or `None` when the two are too long to align (the table would pass `align::MAX_CELLS`). `error` is the
/// sum of the two error rates.
pub fn aligned_fraction(read: &[u8], other: &[u8], error: f64, k: usize) -> Option<f64> {
    let scoring = Scoring {
        mismatch: -2.0 * SCALE,
        gap_open: -gap_open(error) * SCALE,
        gap_extend: -SCALE,
    };
    let done = align(read, other, &scoring, true).ok()?;
    Some(good_windows(&done.a, &done.b, read.len(), k, error))
}

/// `a` and `b` are the rows of the alignment, `a` that of the read of `length` bases. A window is good when no more than `error * k` of
/// its columns are other than a match (a mismatch, a gap, or an end of one read that overhangs the other).
fn good_windows(a: &[u8], b: &[u8], length: usize, k: usize, error: f64) -> f64 {
    let windows = (length + 1).saturating_sub(k);
    if windows == 0 {
        return 0.0;
    }
    // before[c]: how many columns before column c are no match
    let mut before = vec![0usize];
    for (x, y) in a.iter().zip(b) {
        before.push(before[before.len() - 1] + usize::from(x != y));
    }
    let good = a
        .iter()
        .enumerate()
        .filter(|&(_, &x)| x != b'-')
        .take(windows)
        // a window from one of these bases has k columns: the read alone has k bases left
        .filter(|&(c, _)| (before[c + k] - before[c]) as f64 <= error * k as f64)
        .count();
    good as f64 / windows as f64
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_gap_opening_falls_as_the_errors_rise() {
        let opened: Vec<f32> = [0.2, 0.101, 0.1, 0.041, 0.04, 0.011, 0.01, 0.0]
            .into_iter()
            .map(gap_open)
            .collect();
        assert_eq!(opened, [2.0, 2.0, 3.0, 3.0, 4.0, 4.0, 5.0, 5.0]);
    }

    #[test]
    fn a_window_is_good_when_its_wrong_columns_are_within_the_errors() {
        // 10 bases of the read, one wrong at base 5: of the 8 windows of 3, those from bases 3, 4 and 5 hold it
        let (a, b) = (b"ACGTACGTAC".as_slice(), b"ACGTAGGTAC".as_slice());
        assert_eq!(good_windows(a, b, 10, 3, 0.0), 5.0 / 8.0);
        // a third of three columns may be wrong: all are good
        assert_eq!(good_windows(a, b, 10, 3, 0.34), 1.0);
        assert_eq!(good_windows(a, b, 10, 3, 0.33), 5.0 / 8.0);
        // a column that only the other has lies in the windows that cross it, and starts none
        let (a, b) = (b"ACGTA-CGTAC".as_slice(), b"ACGTAGCGTAC".as_slice());
        assert_eq!(good_windows(a, b, 10, 3, 0.0), 6.0 / 8.0);
        // ends that overhang are wrong columns
        let (a, b) = (b"ACGTACGT".as_slice(), b"----ACGT".as_slice());
        assert_eq!(good_windows(a, b, 8, 4, 0.0), 1.0 / 5.0);
        assert_eq!(good_windows(b"AC", b"AC", 2, 3, 0.5), 0.0);
    }

    #[test]
    fn a_pair_too_large_for_the_table_is_not_aligned() {
        let long = vec![b'A'; 7000];
        assert_eq!(aligned_fraction(&long, &long, 0.1, 13), None);
        assert_eq!(
            aligned_fraction(&long[..100], &long[..100], 0.1, 13),
            Some(1.0)
        );
    }
}
