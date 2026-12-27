//! The local alignment on cases worked out by hand: a match scores 2, a mismatch -3, a gap of g columns -(5 + 2 g).

use super::super::index::SMRTBELL;
use super::super::local::{align, Local};

fn flanked(inside: &[u8]) -> Vec<u8> {
    [b"GGG".as_slice(), inside, b"CCC"].concat()
}

#[test]
fn an_exact_copy_is_aligned_end_to_end_and_the_flanks_are_left_out() {
    let found = align(SMRTBELL, &flanked(SMRTBELL)).unwrap();
    assert_eq!(
        found,
        Local {
            target: (0, 45),
            window: (3, 48),
            score: 90,
            columns: 45,
            matches: 45,
            mismatches: 0,
            gap_opens: 0
        }
    );
}

#[test]
fn a_mismatch_inside_is_kept_and_counted() {
    let mut read = SMRTBELL.to_vec();
    read[22] = b'T';
    let found = align(SMRTBELL, &flanked(&read)).unwrap();
    // 44 matches of 2, one mismatch of 3
    assert_eq!((found.score, found.columns, found.matches), (85, 45, 44));
    assert_eq!((found.mismatches, found.gap_opens), (1, 0));
    assert_eq!(found.target, (0, 45));
}

#[test]
fn a_base_missing_from_the_read_is_one_gap_column() {
    let mut read = SMRTBELL.to_vec();
    read.remove(22);
    let found = align(SMRTBELL, &flanked(&read)).unwrap();
    // 44 matches of 2, one gap of one column: 5 + 2
    assert_eq!((found.score, found.columns, found.matches), (81, 45, 44));
    assert_eq!((found.mismatches, found.gap_opens), (0, 1));
    assert_eq!((found.target, found.window), ((0, 45), (3, 47)));
}

#[test]
fn a_base_too_many_in_the_read_is_one_gap_column_too() {
    let mut read = SMRTBELL.to_vec();
    read.insert(30, b'C');
    let found = align(SMRTBELL, &flanked(&read)).unwrap();
    assert_eq!((found.score, found.columns, found.matches), (83, 46, 45));
    assert_eq!((found.mismatches, found.gap_opens), (0, 1));
    assert_eq!((found.target, found.window), ((0, 45), (3, 49)));
}

#[test]
fn a_gap_of_three_is_one_gap_open_and_costs_five_and_two_a_column() {
    let mut read = SMRTBELL.to_vec();
    read.drain(20..23);
    let found = align(SMRTBELL, &flanked(&read)).unwrap();
    // 42 matches of 2, one gap of three columns: 5 + 6
    assert_eq!((found.score, found.columns, found.matches), (73, 45, 42));
    assert_eq!(found.gap_opens, 1);
}

#[test]
fn a_mismatch_at_the_first_base_is_cut_off_and_one_at_the_second_cuts_two() {
    for (at, from, columns) in [(0, 1, 44), (1, 2, 43)] {
        let mut read = SMRTBELL.to_vec();
        read[at] = b'G';
        let found = align(SMRTBELL, &flanked(&read)).unwrap();
        // keeping the mismatch costs 3 and the bases before it give 2 each
        assert_eq!(found.target, (from, 45), "mismatch at {at}");
        assert_eq!((found.columns, found.mismatches), (columns, 0));
    }
}

#[test]
fn a_mismatch_at_the_third_base_is_kept_since_two_matches_before_it_pay_for_it() {
    let mut read = SMRTBELL.to_vec();
    read[2] = b'A';
    let found = align(SMRTBELL, &flanked(&read)).unwrap();
    assert_eq!(found.target, (0, 45));
    assert_eq!((found.score, found.columns, found.mismatches), (85, 45, 1));
}

#[test]
fn the_same_at_the_other_end() {
    for (back, to, columns) in [(0, 44, 44), (1, 43, 43), (2, 45, 45)] {
        let mut read = SMRTBELL.to_vec();
        let at = 44 - back;
        read[at] = if read[at] == b'A' { b'C' } else { b'A' };
        let found = align(SMRTBELL, &flanked(&read)).unwrap();
        assert_eq!(found.target, (0, to), "{back} from the end");
        assert_eq!(found.columns, columns);
    }
}

#[test]
fn n_never_matches_and_nothing_in_common_is_no_alignment() {
    let mut read = SMRTBELL.to_vec();
    read[22] = b'N';
    let found = align(SMRTBELL, &read).unwrap();
    assert_eq!((found.matches, found.mismatches), (44, 1));
    assert_eq!(align(b"AAAAAAAAAA", b"CCCCCCCCCC"), None);
    assert_eq!(align(b"AAAAAAAAAA", b"NNNNNNNNNN"), None);
}

#[test]
fn an_empty_side_gives_none_and_no_panic() {
    assert_eq!(align(b"", b"ACGT"), None);
    assert_eq!(align(b"ACGT", b""), None);
    assert_eq!(align(b"", b""), None);
}

#[test]
fn the_alignment_is_found_in_a_window_that_holds_it_twice_the_same_way_every_time() {
    let window = [SMRTBELL, b"TTTTTTTTTTTTTTTTTTTT", SMRTBELL].concat();
    let first = align(SMRTBELL, &window).unwrap();
    assert_eq!(first, align(SMRTBELL, &window).unwrap());
    // equal scores: the one that ends first in the table is kept
    assert_eq!(first.window, (0, 45));
}

/// The best local score by the plain recurrences of Smith-Waterman with affine gaps (three whole tables, no traceback, written
/// independently of `local.rs`): a gap of g columns costs 5 + 2 g.
fn best_score(target: &[u8], window: &[u8]) -> i32 {
    let (n, m) = (target.len() + 1, window.len() + 1);
    let low = -1_000_000;
    let mut h = vec![vec![0i32; m]; n];
    let mut e = vec![vec![low; m]; n];
    let mut f = vec![vec![low; m]; n];
    let mut best = 0;
    for i in 1..n {
        for j in 1..m {
            e[i][j] = (e[i][j - 1] - 2).max(h[i][j - 1] - 7);
            f[i][j] = (f[i - 1][j] - 2).max(h[i - 1][j] - 7);
            let pair = if target[i - 1] == window[j - 1] {
                2
            } else {
                -3
            };
            h[i][j] = 0.max(h[i - 1][j - 1] + pair).max(e[i][j]).max(f[i][j]);
            best = best.max(h[i][j]);
        }
    }
    best
}

#[test]
fn the_score_is_the_best_of_the_plain_recurrences_and_the_counts_are_those_of_that_score() {
    use crate::seq::minimap::sim::{genome, noisy, Rng};
    let mut r = Rng::new(5);
    for case in 0..4000u32 {
        let target = genome(11 + r.below(50), case);
        // a window that holds a copy of the target with errors (some of them gaps) among other bases, or one that is only other bases
        let copy = if r.chance(0.8) {
            noisy(&target, 0.08, 0.06, 0.06, &mut r)
        } else {
            Vec::new()
        };
        let window = [
            genome(r.below(30), case + 1),
            copy,
            genome(r.below(30), case + 2),
        ]
        .concat();
        let found = align(&target, &window);
        let best = best_score(&target, &window);
        let what = format!(
            "case {case}: {} / {}",
            String::from_utf8_lossy(&target),
            String::from_utf8_lossy(&window)
        );
        let Some(l) = found else {
            assert_eq!(best, 0, "{what}");
            continue;
        };
        assert_eq!(l.score, best, "{what}");
        // the counts must give the score back
        let gap_columns = l.columns - l.matches - l.mismatches;
        let from_counts = 2 * l.matches as i32
            - 3 * l.mismatches as i32
            - 5 * l.gap_opens as i32
            - 2 * gap_columns as i32;
        assert_eq!(from_counts, l.score, "{what}: {l:?}");
        // and the two ranges must hold what the columns say: the pairs, and each side's bases with no partner
        let (alen, qlen) = (l.target.1 - l.target.0, l.window.1 - l.window.0);
        assert_eq!(
            l.columns + l.matches + l.mismatches,
            alen + qlen,
            "{what}: {l:?}"
        );
        assert!(
            l.target.1 <= target.len() && l.window.1 <= window.len(),
            "{what}: {l:?}"
        );
        // the alignment is a real one: its ends are matches
        assert_eq!(target[l.target.0], window[l.window.0], "{what}: {l:?}");
        assert_eq!(
            target[l.target.1 - 1],
            window[l.window.1 - 1],
            "{what}: {l:?}"
        );
    }
}
