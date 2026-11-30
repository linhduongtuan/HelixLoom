use super::*;
use crate::seq::dna::revcom;
use crate::seq::minimap::sim::genome;

fn overlap(a: (usize, usize), b: (usize, usize)) -> Overlap {
    Overlap {
        a: 0,
        b: 1,
        rev: false,
        a_from: a.0,
        a_to: a.1,
        b_from: b.0,
        b_to: b.1,
        identity: 0.99,
    }
}

#[test]
fn an_overlap_is_a_dovetail_a_containment_or_inside_both_reads() {
    let kind = |a, b| classify(&overlap(a, b), 1000, 1000, 100, 0.8);
    // the end of the first against the beginning of the second, and the other way round
    assert_eq!(kind((600, 1000), (0, 400)), Kind::FirstThenSecond);
    assert_eq!(kind((0, 400), (600, 1000)), Kind::SecondThenFirst);
    // overhangs that are small do not matter
    assert_eq!(kind((600, 960), (30, 400)), Kind::FirstThenSecond);
    // one lies inside the other
    let inside = classify(&overlap((0, 500), (200, 700)), 500, 1000, 100, 0.8);
    assert_eq!(inside, Kind::FirstInside);
    let around = classify(&overlap((200, 700), (0, 500)), 1000, 500, 100, 0.8);
    assert_eq!(around, Kind::SecondInside);
    // both go on for far on either side of what they share
    assert_eq!(kind((300, 700), (300, 700)), Kind::Internal);
}

#[test]
fn the_overhang_may_be_the_limit_and_no_more_and_never_much_of_a_short_overlap() {
    // overhangs: 60 before and 40 after
    let at = overlap((600, 960), (60, 420));
    assert_eq!(classify(&at, 1000, 1000, 100, 0.8), Kind::FirstThenSecond);
    assert_eq!(classify(&at, 1000, 1000, 99, 0.8), Kind::Internal);
    // 80 of overhang on an overlap of 100: all of 0.8, and no more
    let short = overlap((820, 920), (0, 100));
    assert_eq!(
        classify(&short, 1000, 1000, 100, 0.8),
        Kind::FirstThenSecond
    );
    assert_eq!(classify(&short, 1000, 1000, 100, 0.79), Kind::Internal);
}

fn read(name: &str, seq: &[u8]) -> Read {
    Read {
        name: name.into(),
        seq: seq.to_vec(),
        qual: Vec::new(),
    }
}

#[test]
fn the_overlaps_of_reads_are_found_with_where_they_lie_on_each() {
    let g = genome(3000, 4);
    // a covers 0..2000, b covers 1000..3000 and is written on the other strand
    let reads = vec![read("a", &g[..2000]), read("b", &revcom(&g[1000..]))];
    let found = find(&reads, &Params::default()).unwrap();
    assert_eq!(found.len(), 1, "{found:?}");
    let o = &found[0];
    assert_eq!((o.a, o.b, o.rev), (0, 1, true));
    // on b turned to match a, the shared 1000 bases are its first
    assert!(
        o.a_from.abs_diff(1000) < 30 && o.a_to.abs_diff(2000) < 30,
        "{o:?}"
    );
    assert!(o.b_from < 30 && o.b_to.abs_diff(1000) < 30, "{o:?}");
    assert!(o.identity > 0.999, "{o:?}");
    assert_eq!(classify(o, 2000, 2000, 200, 0.8), Kind::FirstThenSecond);
    assert!(find(&[], &Params::default()).unwrap().is_empty());
}

fn pair(a: usize, b: usize, af: (usize, usize), bf: (usize, usize), identity: f64) -> Overlap {
    Overlap {
        a,
        b,
        identity,
        ..overlap(af, bf)
    }
}

fn rules() -> Params {
    Params {
        max_overhang: 50,
        min_overlap: 300,
        min_identity: 0.9,
        min_coverage: 0,
        ..Params::default()
    }
}

#[test]
fn poor_short_and_internal_overlaps_are_left_out() {
    let lengths = [1000; 6];
    let overlaps = vec![
        pair(0, 1, (500, 1000), (0, 500), 0.95),
        pair(1, 2, (500, 1000), (0, 500), 0.89),
        pair(2, 3, (701, 1000), (0, 299), 0.99),
        pair(3, 4, (300, 700), (300, 700), 0.99),
        pair(4, 5, (700, 1000), (0, 300), 0.90),
    ];
    let (kept, removed) = filter(&overlaps, &lengths, &rules());
    let pairs: Vec<(usize, usize)> = kept.iter().map(|o| (o.a, o.b)).collect();
    assert_eq!(pairs, [(0, 1), (4, 5)]);
    assert!(removed.iter().all(|&r| !r));
}

#[test]
fn a_read_with_good_overlaps_loses_those_far_under_its_own_level() {
    // read 0 has ten overlaps at 0.99 and one at 0.91, far under its mean less three deviations, and above the mean of all
    let mut overlaps: Vec<Overlap> = (1..=10)
        .map(|b| pair(0, b, (500, 1000), (0, 500), 0.99))
        .collect();
    overlaps.push(pair(0, 11, (500, 1000), (0, 500), 0.91));
    // two reads of poor overlaps all round keep them: the mean of read 12 is under that of all
    overlaps.push(pair(12, 13, (500, 1000), (0, 500), 0.91));
    let lengths = vec![1000; 14];
    let (kept, _) = filter(&overlaps, &lengths, &rules());
    assert_eq!(kept.len(), 11);
    assert!(kept.iter().all(|o| !(o.a == 0 && o.b == 11)));
    assert!(kept.iter().any(|o| (o.a, o.b) == (12, 13)));
}

#[test]
fn a_read_that_is_covered_too_little_too_much_or_too_unevenly_is_taken_out() {
    // read 0 (1000 bases): covered once over 0..600, three times over 600..1000 (past the margins of 50 at the ends)
    let overlaps = vec![
        pair(0, 1, (0, 1000), (0, 1000), 0.99),
        pair(0, 2, (600, 1000), (0, 400), 0.99),
        pair(0, 3, (600, 1000), (0, 400), 0.99),
        // read 4's middle is covered by nothing
        pair(4, 5, (0, 400), (600, 1000), 0.99),
        pair(4, 6, (600, 1000), (0, 400), 0.99),
    ];
    let lengths = vec![1000; 7];
    let removed = |p: Params| -> Vec<usize> {
        let (_, removed) = filter(&overlaps, &lengths, &p);
        (0..7).filter(|&i| removed[i]).collect()
    };
    assert!(removed(rules()).is_empty());
    // at least once: read 4 has a gap in its middle (so have 2, 3, 5 and 6, which little covers); 0 and 1 are covered all along
    let at_least = removed(Params {
        min_coverage: 1,
        ..rules()
    });
    assert!(
        at_least.contains(&4) && !at_least.contains(&0),
        "{at_least:?}"
    );
    let at_most = removed(Params {
        max_coverage: Some(2),
        ..rules()
    });
    assert_eq!(at_most, [0]);
    assert!(removed(Params {
        max_coverage: Some(3),
        ..rules()
    })
    .is_empty());
    let uneven = removed(Params {
        max_diff: Some(1),
        ..rules()
    });
    assert!(uneven.contains(&0), "{uneven:?}");
    assert!(!removed(Params {
        max_diff: Some(2),
        ..rules()
    })
    .contains(&0));
}

#[test]
fn the_overlaps_of_a_read_taken_out_go_with_it() {
    let overlaps = vec![
        pair(0, 1, (0, 400), (600, 1000), 0.99),
        pair(0, 2, (600, 1000), (0, 400), 0.99),
    ];
    let p = Params {
        min_coverage: 1,
        ..rules()
    };
    let (kept, removed) = filter(&overlaps, &[1000, 1000, 1000], &p);
    assert!(removed[0]);
    assert!(kept.is_empty());
}

#[test]
fn a_read_whose_overlaps_are_under_the_average_keeps_all_that_reach_the_common_level() {
    // twenty overlaps at 0.99 between pairs of their own; read 40 has ten at 0.93 and one at 0.905, which is under its own mean less
    // three deviations
    let mut overlaps: Vec<Overlap> = (0..20)
        .map(|i| pair(2 * i, 2 * i + 1, (500, 1000), (0, 500), 0.99))
        .collect();
    overlaps.extend((41..51).map(|b| pair(40, b, (500, 1000), (0, 500), 0.93)));
    overlaps.push(pair(40, 51, (500, 1000), (0, 500), 0.905));
    let (kept, _) = filter(&overlaps, &[1000; 52], &rules());
    assert_eq!(kept.len(), 31);
}
