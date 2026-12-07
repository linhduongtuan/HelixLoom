use super::*;
use crate::seq::gapclose::candidates::Side;

/// A candidate with the given score, identity on both flanks, matches on both, and fill length (negative for an overlap).
fn cand(read: usize, qs: f64, identity: f64, matches: usize, fill: i64) -> Candidate {
    let left_end = 100usize;
    let right_start = usize::try_from(left_end as i64 + fill).unwrap();
    let side = Side {
        block: matches,
        matches,
        identity,
    };
    Candidate {
        gap: 0,
        read,
        qs,
        left: side,
        right: side,
        segment: vec![b'A'; 400],
        left_end,
        right_start,
        overlap: left_end.saturating_sub(right_start),
    }
}

fn options() -> Options {
    Options::default()
}

#[test]
fn the_candidate_of_the_best_score_fills_the_gap() {
    let cands = [
        cand(0, 5.0, 0.9, 900, 120),
        cand(1, 9.0, 0.9, 900, 150),
        cand(2, 7.0, 0.9, 900, 130),
    ];
    let f = choose(&cands, 3, 100, &options()).unwrap();
    assert_eq!((f.bases.len(), f.overlap, f.reads, f.qs), (150, 0, 3, 9.0));
}

#[test]
fn candidates_of_one_score_go_by_the_read_that_comes_first() {
    let cands = [
        cand(4, 5.0, 0.9, 900, 120),
        cand(2, 5.0, 0.9, 900, 150),
        cand(7, 5.0, 0.9, 900, 130),
    ];
    assert_eq!(choose(&cands, 3, 100, &options()).unwrap().bases.len(), 150);
}

#[test]
fn a_gap_with_no_read_and_one_with_too_few_or_too_many_stay() {
    let o = Options {
        min_nread: 2,
        max_nread: Some(4),
        ..options()
    };
    let one = [cand(0, 5.0, 0.9, 900, 120)];
    assert_eq!(choose(&[], 0, 100, &o), Err(Why::NoRead));
    assert_eq!(choose(&one, 0, 100, &o), Err(Why::NoRead));
    assert_eq!(choose(&one, 1, 100, &o), Err(Why::TooFewReads));
    assert!(choose(&one, 2, 100, &o).is_ok());
    assert!(choose(&one, 4, 100, &o).is_ok());
    assert_eq!(choose(&one, 5, 100, &o), Err(Why::TooManyReads));
    // no limit at the top by default
    assert!(choose(&one, 100_000, 100, &options()).is_ok());
}

#[test]
fn a_candidate_that_makes_the_gap_longer_or_the_same_is_accepted_on_any_identity() {
    let weak = cand(0, 5.0, 0.31, 300, 100);
    assert!(acceptable(&weak, 100, &options()));
    assert!(acceptable(&cand(0, 5.0, 0.31, 300, 101), 100, &options()));
    assert!(acceptable(
        &weak,
        100,
        &Options {
            g_check: true,
            ..options()
        }
    ));
}

#[test]
fn a_candidate_that_shortens_the_gap_needs_the_stricter_identity_and_match() {
    let o = options();
    // the least: an identity of 0.6 and twice the matching bases of the least
    assert!(acceptable(
        &cand(0, 5.0, STRICT_IDENTITY, 2 * o.min_match, 99),
        100,
        &o
    ));
    assert!(!acceptable(
        &cand(0, 5.0, STRICT_IDENTITY - 0.01, 2 * o.min_match, 99),
        100,
        &o
    ));
    assert!(!acceptable(
        &cand(0, 5.0, STRICT_IDENTITY, 2 * o.min_match - 1, 99),
        100,
        &o
    ));
    // either flank may be the weak one
    let mut c = cand(0, 5.0, 0.9, 900, 99);
    c.right.identity = 0.5;
    assert!(!acceptable(&c, 100, &o));
    let mut c = cand(0, 5.0, 0.9, 900, 99);
    c.left.matches = 100;
    assert!(!acceptable(&c, 100, &o));
}

#[test]
fn g_check_refuses_every_candidate_that_shortens_the_gap() {
    let o = Options {
        g_check: true,
        ..options()
    };
    assert!(!acceptable(&cand(0, 5.0, 1.0, 5000, 99), 100, &o));
    assert!(!acceptable(&cand(0, 5.0, 1.0, 5000, 0), 100, &o));
    assert!(!acceptable(&cand(0, 5.0, 1.0, 5000, -30), 100, &o));
    assert_eq!(
        choose(&[cand(0, 5.0, 1.0, 5000, 50)], 1, 100, &o),
        Err(Why::Rejected)
    );
}

#[test]
fn the_best_candidate_that_may_be_accepted_fills_the_gap_not_the_best_of_all() {
    // the best score belongs to a candidate whose identity is too low for the gap it shortens
    let cands = [cand(0, 9.0, 0.4, 900, 50), cand(1, 6.0, 0.8, 900, 150)];
    let f = choose(&cands, 2, 100, &options()).unwrap();
    assert_eq!((f.bases.len(), f.qs), (150, 6.0));
    // and when none may be, the gap stays
    assert_eq!(choose(&cands[..1], 1, 100, &options()), Err(Why::Rejected));
}

#[test]
fn an_overlap_gives_no_bases_and_the_bases_to_cut_from_the_left_scaftig() {
    let f = choose(&[cand(0, 5.0, 0.95, 900, -25)], 1, 50, &options()).unwrap();
    assert_eq!((f.bases.len(), f.overlap), (0, 25));
    let touching = choose(&[cand(0, 5.0, 0.95, 900, 0)], 1, 50, &options()).unwrap();
    assert_eq!((touching.bases.len(), touching.overlap), (0, 0));
}
