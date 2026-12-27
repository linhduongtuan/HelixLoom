use super::*;
use crate::seq::align::{align as gotoh, Scoring};
use crate::seq::minimap::sim::{genome, noisy, Rng};

fn pen(mismatch: u32, gap_open: u32, gap_extend: u32) -> Penalties {
    Penalties {
        mismatch,
        gap_open,
        gap_extend,
    }
}

/// Penalties of several shapes: the default, no opening, a dear mismatch, a dear opening, dear bases of a gap, odd ones.
fn penalties() -> [Penalties; 8] {
    [
        Penalties::default(),
        pen(1, 0, 1),
        pen(10, 1, 1),
        pen(1, 20, 1),
        pen(2, 3, 7),
        pen(7, 11, 3),
        pen(5, 0, 2),
        pen(3, 13, 4),
    ]
}

/// Every place of the search is cut in two: nothing is small enough to be aligned with the history kept.
fn cut_to_nothing() -> Limits {
    Limits {
        base_length: 0,
        base_cost: 0,
        ..Limits::default()
    }
}

/// The least cost as the program's Gotoh aligner finds it. It scores a match 10; with a mismatch of `10 - x/2`, a first gap column of
/// `(10 - e - o)/2` and a further one of `(10 - e)/2`, every alignment of `n` and `m` bases scores `(10 (n + m) - cost) / 2`.
fn by_gotoh(a: &[u8], b: &[u8], p: &Penalties) -> usize {
    let [x, o, e] = [p.mismatch, p.gap_open, p.gap_extend].map(|n| n as f32);
    let scoring = Scoring {
        mismatch: 10.0 - x / 2.0,
        gap_open: (10.0 - e - o) / 2.0,
        gap_extend: (10.0 - e) / 2.0,
    };
    let found = gotoh(a, b, &scoring, false).unwrap();
    let twice = 2.0 * f64::from(found.score);
    (10 * (a.len() + b.len()) as i64 - twice as i64) as usize
}

/// The columns take all of both sequences, say truly where they match, and cost what is reported.
fn assert_sound(a: &[u8], b: &[u8], p: &Penalties, found: &Alignment, what: &str) {
    let (mut i, mut j, mut cost, mut last) = (0, 0, 0, b' ');
    for &(kind, n) in &found.cigar {
        assert!(
            n > 0 && kind != last,
            "{what}: a run is empty or split: {:?}",
            found.cigar
        );
        last = kind;
        match kind {
            b'=' => assert_eq!(a[i..i + n], b[j..j + n], "{what}: = at {i},{j}"),
            b'X' => assert!((0..n).all(|t| a[i + t] != b[j + t]), "{what}: X at {i},{j}"),
            b'I' | b'D' => cost += p.gap_open as usize + n * p.gap_extend as usize,
            other => panic!("{what}: {other}"),
        }
        if kind == b'X' {
            cost += n * p.mismatch as usize;
        }
        i += if kind == b'I' { 0 } else { n };
        j += if kind == b'D' { 0 } else { n };
    }
    assert_eq!((i, j), (a.len(), b.len()), "{what}: not all consumed");
    assert_eq!(cost, found.cost, "{what}: the columns cost otherwise");
}

fn check(a: &[u8], b: &[u8], p: &Penalties, limits: &Limits, what: &str) {
    let what = format!(
        "{what}, {p:?}, {limits:?}, {} {}",
        String::from_utf8_lossy(a),
        String::from_utf8_lossy(b)
    );
    let found = align(a, b, p, limits).unwrap_or_else(|e| panic!("{what}: {e}"));
    assert_eq!(found.cost, by_gotoh(a, b, p), "{what}");
    assert_sound(a, b, p, &found, &what);
}

/// A copy of `a` with errors, and with `blocks` long stretches taken out or put in.
fn changed(a: &[u8], rate: f64, blocks: usize, r: &mut Rng) -> Vec<u8> {
    let mut b = noisy(a, rate, rate / 2.0, rate / 2.0, r);
    for _ in 0..blocks {
        let at = r.below(b.len() + 1);
        let long = 1 + r.below(a.len() / 4 + 1);
        if r.chance(0.5) {
            b.drain(at..b.len().min(at + long));
        } else {
            let more = genome(long, r.next());
            b.splice(at..at, more);
        }
    }
    b
}

#[test]
fn short_pairs_cost_what_gotoh_finds_with_every_cost_kept_and_with_every_piece_cut_in_two() {
    let mut r = Rng::new(1);
    for round in 0..4000 {
        let a = genome(r.below(60), r.next());
        let b = match round % 4 {
            0 => genome(r.below(60), r.next()),
            1 => changed(&a, 0.05, 0, &mut r),
            2 => changed(&a, 0.2, 1, &mut r),
            _ => changed(&a, 0.1, 2, &mut r),
        };
        let p = penalties()[round % 8];
        for limits in [Limits::default(), cut_to_nothing()] {
            check(&a, &b, &p, &limits, &format!("round {round}"));
        }
    }
}

#[test]
fn pairs_of_two_letters_where_many_alignments_tie_cost_what_gotoh_finds() {
    let mut r = Rng::new(2);
    let two = |n: usize, r: &mut Rng| -> Vec<u8> { (0..n).map(|_| b"AC"[r.below(2)]).collect() };
    for round in 0..4000 {
        let a = two(r.below(40), &mut r);
        let b = two(r.below(40), &mut r);
        let p = pen(
            1 + r.below(6) as u32,
            r.below(8) as u32,
            1 + r.below(4) as u32,
        );
        let limits = Limits {
            base_length: r.below(6),
            base_cost: r.below(6),
            ..Limits::default()
        };
        check(&a, &b, &p, &limits, &format!("round {round}"));
    }
}

#[test]
fn long_pairs_with_long_gaps_cost_what_gotoh_finds_when_split_at_the_default_and_tiny_sizes() {
    let mut r = Rng::new(3);
    for round in 0..160 {
        let a = genome(150 + r.below(1500), r.next());
        let rate = [0.002, 0.02, 0.1, 0.2][round % 4];
        let b = changed(&a, rate, round % 3, &mut r);
        let p = penalties()[(round / 4) % 8];
        let limits = match round % 5 {
            0 => cut_to_nothing(),
            1 => Limits {
                base_length: 7,
                base_cost: 20,
                ..Limits::default()
            },
            _ => Limits::default(),
        };
        check(&a, &b, &p, &limits, &format!("round {round}"));
    }
}

#[test]
fn a_gap_longer_than_the_rest_is_found_whole() {
    let a = genome(3000, 4);
    let mut b = a.clone();
    b.drain(500..2500);
    for limits in [Limits::default(), cut_to_nothing()] {
        for p in penalties() {
            check(&a, &b, &p, &limits, "a deletion");
            check(&b, &a, &p, &limits, "an insertion");
        }
    }
    let found = align(&a, &b, &Penalties::default(), &Limits::default()).unwrap();
    assert_eq!(found.cost, 6 + 2 * 2000);
    assert_eq!(found.count(b'D'), 2000);
}

#[test]
fn the_ends_that_can_go_wrong_are_right() {
    let p = Penalties::default();
    let limits = Limits::default();
    for (a, b, cost, cigar) in [
        ("", "", 0, vec![]),
        ("", "ACG", 12, vec![(b'I', 3)]),
        ("ACG", "", 12, vec![(b'D', 3)]),
        ("A", "A", 0, vec![(b'=', 1)]),
        ("A", "G", 4, vec![(b'X', 1)]),
        ("ACGTACGT", "ACGTACGT", 0, vec![(b'=', 8)]),
        (
            "ACGTACGT",
            "ACGACGT",
            8,
            vec![(b'=', 3), (b'D', 1), (b'=', 4)],
        ),
        // letters are compared as they are
        ("ANNA", "ANNA", 0, vec![(b'=', 4)]),
        ("AA", "aa", 8, vec![(b'X', 2)]),
    ] {
        for limits in [limits, cut_to_nothing()] {
            let found = align(a.as_bytes(), b.as_bytes(), &p, &limits).unwrap();
            assert_eq!(
                (found.cost, &found.cigar),
                (cost, &cigar),
                "{a} {b} {limits:?}"
            );
        }
    }
}

#[test]
fn a_long_pair_with_few_differences_is_aligned_at_once() {
    let a = genome(300_000, 5);
    let mut b = a.clone();
    b[100] = if b[100] == b'A' { b'C' } else { b'A' };
    b.drain(150_000..150_003);
    b.insert(299_000, b'N');
    let p = Penalties::default();
    let found = align(&a, &b, &p, &Limits::default()).unwrap();
    assert_eq!(found.cost, 4 + 12 + 8);
    assert_sound(&a, &b, &p, &found, "long");
    // identical sequences meet before the first step
    let same = align(&a, &a, &p, &Limits::default()).unwrap();
    assert_eq!((same.cost, same.cigar), (0, vec![(b'=', a.len())]));
}

#[test]
fn what_would_cost_more_than_allowed_is_given_up_and_what_costs_just_that_is_not() {
    let p = Penalties::default();
    let mut r = Rng::new(6);
    // short: the history is kept; long: the search goes from both ends
    for n in [80, 1500] {
        for round in 0..20 {
            let a = genome(n, r.next());
            let b = changed(&a, 0.1, round % 2, &mut r);
            let cost = by_gotoh(&a, &b, &p);
            let at = |max_cost| {
                let limits = Limits {
                    max_cost,
                    ..Limits::default()
                };
                align(&a, &b, &p, &limits)
            };
            assert_eq!(at(cost).unwrap().cost, cost);
            let why = at(cost - 1).unwrap_err();
            assert!(why.contains("--max-cost"), "{why}");
        }
    }
    // the lengths alone say that this one is too dear: no search of two million costs
    let long = genome(1_000_000, 7);
    let why = align(&long, b"ACGT", &p, &Limits::default()).unwrap_err();
    assert!(why.contains("--max-cost"), "{why}");
    // two unrelated sequences are given up and not worked at for hours
    let limits = Limits {
        max_cost: 2000,
        ..Limits::default()
    };
    let why = align(&genome(200_000, 8), &genome(200_000, 9), &p, &limits).unwrap_err();
    assert!(why.contains("more than 2000"), "{why}");
}

#[test]
fn what_would_take_more_memory_than_allowed_is_given_up() {
    let p = Penalties::default();
    let (a, b) = (genome(5000, 10), genome(5000, 11));
    // short pieces keep every cost, long ones only the last few: both count what they hold
    for base_length in [100_000, 100] {
        let limits = Limits {
            max_bytes: 20_000,
            base_length,
            ..Limits::default()
        };
        let why = align(&a, &b, &p, &limits).unwrap_err();
        assert!(why.contains("memory"), "{why}");
    }
    // 2 MB hold every small piece, but not the last few wavefronts of two unrelated sequences of 20,000
    let limits = Limits {
        max_bytes: 2 << 20,
        ..Limits::default()
    };
    let why = align(&genome(20_000, 14), &genome(20_000, 15), &p, &limits).unwrap_err();
    assert!(why.contains("memory"), "{why}");
}

#[test]
fn the_memory_of_the_two_searches_grows_with_the_cost_and_not_with_its_square() {
    let a = genome(20_000, 12);
    let b = changed(&a, 0.1, 0, &mut Rng::new(13));
    let p = Penalties::default();
    // about 13,000 of cost: all the wavefronts would be some 500 MB, the last nine of each side a few
    let limits = Limits {
        max_bytes: 8 << 20,
        ..Limits::default()
    };
    let found = align(&a, &b, &p, &limits).unwrap();
    assert!(found.cost > 8_000, "{}", found.cost);
    assert_sound(&a, &b, &p, &found, "20 kb");
}

#[test]
fn penalties_that_make_no_sense_are_refused() {
    for p in [
        pen(0, 6, 2),
        pen(4, 6, 0),
        pen(1001, 6, 2),
        pen(4, 1001, 2),
        pen(4, 6, 1001),
    ] {
        let why = align(b"ACGT", b"ACGA", &p, &Limits::default()).unwrap_err();
        assert!(why.contains("1 to 1000"), "{p:?} {why}");
    }
    assert!(align(b"ACGT", b"ACGA", &pen(1000, 1000, 1000), &Limits::default()).is_ok());
}
