use super::*;
use crate::seq::minimap::{Base, Hit};

fn side(block: usize, identity: f64) -> Side {
    Side {
        block,
        matches: (block as f64 * identity) as usize,
        identity,
    }
}

#[test]
fn the_score_is_the_papers_formula_with_the_weights_a_and_b() {
    let (l, r) = (side(1000, 0.8), side(500, 0.9));
    let want = (1000f64.ln() + 6.0 * 0.8f64.ln()) + (500f64.ln() + 6.0 * 0.9f64.ln());
    assert!((qs(&l, &r, 1.0, 6.0) - want).abs() < 1e-12);
    // other weights: the length counts twice, the identity not at all
    let want = 2.0 * (1000f64.ln() + 500f64.ln());
    assert!((qs(&l, &r, 2.0, 0.0) - want).abs() < 1e-12);
}

#[test]
fn a_longer_and_a_more_identical_alignment_both_score_more() {
    let base = qs(&side(1000, 0.8), &side(1000, 0.8), 1.0, 6.0);
    assert!(qs(&side(2000, 0.8), &side(1000, 0.8), 1.0, 6.0) > base);
    assert!(qs(&side(1000, 0.9), &side(1000, 0.8), 1.0, 6.0) > base);
    assert!(qs(&side(1000, 0.8), &side(1000, 0.9), 1.0, 6.0) > base);
    // identity counts six times as much as length: 15 % more identity beats doubling the length (6 ln 1.15 > ln 2), 10 % does not
    let doubled = qs(&side(2000, 0.8), &side(1000, 0.8), 1.0, 6.0);
    assert!(qs(&side(1000, 0.92), &side(1000, 0.8), 1.0, 6.0) > doubled);
    assert!(qs(&side(1000, 0.88), &side(1000, 0.8), 1.0, 6.0) < doubled);
}

#[test]
fn an_identity_of_nothing_and_a_block_of_nothing_do_not_make_the_score_infinite() {
    let s = qs(&side(0, 0.0), &side(0, 0.0), 1.0, 6.0);
    assert!(s.is_finite(), "{s}");
}

fn candidate(left_end: usize, right_start: usize) -> Candidate {
    Candidate {
        gap: 0,
        read: 0,
        qs: 0.0,
        left: side(1000, 1.0),
        right: side(1000, 1.0),
        segment: (0..200u8).map(|i| b"ACGT"[usize::from(i) % 4]).collect(),
        left_end,
        right_start,
        overlap: left_end.saturating_sub(right_start),
    }
}

#[test]
fn the_fill_is_the_bases_between_the_scaftigs_and_negative_when_they_overlap() {
    let c = candidate(50, 80);
    assert_eq!((c.fill_len(), c.fill().len()), (30, 30));
    assert_eq!(c.fill(), &c.segment[50..80]);
    let touching = candidate(60, 60);
    assert_eq!((touching.fill_len(), touching.fill().len()), (0, 0));
    let overlap = candidate(60, 40);
    assert_eq!(overlap.fill_len(), -20);
    assert!(overlap.fill().is_empty());
}

/// A hit of a read on flank `target`: the part `q` of the read (as the read lies along the scaffold) on the part `t` of the flank, with
/// the share `identity` of the columns matching.
fn hit(target: usize, q: (usize, usize), t: (usize, usize), identity: f64) -> Hit {
    let (on_read, on_target) = (q.1 - q.0, t.1 - t.0);
    let both = on_read.min(on_target);
    let mut cigar = format!("{both}M");
    if on_read > both {
        cigar += &format!("{}I", on_read - both);
    }
    if on_target > both {
        cigar += &format!("{}D", on_target - both);
    }
    let block = on_read.max(on_target);
    let matches = (block as f64 * identity).round() as usize;
    Hit {
        target,
        rev: false,
        qstart: q.0,
        qend: q.1,
        tstart: t.0,
        tend: t.1,
        score: matches as f64,
        anchors: Vec::new(),
        primary: true,
        best_secondary: 0.0,
        mapq: 60,
        divergence: None,
        covered: 0,
        base: Some(Base {
            cigar,
            matches,
            block,
            differences: block - matches,
        }),
    }
}

/// The same hit of a read of `qlen` bases that lies on the other strand.
fn on_reverse(h: Hit, qlen: usize) -> Hit {
    Hit {
        rev: true,
        qstart: qlen - h.qend,
        qend: qlen - h.qstart,
        ..h
    }
}

/// A read of 4,500 bases: 2,000 on the left flank, 500 in the gap, 2,000 on the right flank.
fn found(hits: &[Hit], o: &Options) -> Option<Candidate> {
    let meta = GapMeta {
        left_len: 2000,
        right_len: 2000,
    };
    from_hits(0, 0, &[b'A'; 4500], hits, &meta, o)
}

fn left(identity: f64) -> Hit {
    hit(0, (0, 2000), (0, 2000), identity)
}

fn right(identity: f64) -> Hit {
    hit(1, (2500, 4500), (0, 2000), identity)
}

#[test]
fn an_alignment_to_either_flank_with_too_little_identity_makes_no_candidate() {
    let o = Options::default(); // at least 0.3
    assert!(found(&[left(0.31), right(0.31)], &o).is_some());
    assert!(found(&[left(0.29), right(0.9)], &o).is_none());
    assert!(found(&[left(0.9), right(0.29)], &o).is_none());
}

#[test]
fn an_alignment_to_either_flank_with_too_few_matching_bases_makes_no_candidate() {
    let o = Options {
        min_idy: 0.0,
        ..Options::default() // at least 300 matching bases
    };
    assert!(found(&[left(0.15), right(0.15)], &o).is_some());
    assert!(found(&[left(0.14), right(0.9)], &o).is_none());
    assert!(found(&[left(0.9), right(0.14)], &o).is_none());
}

#[test]
fn at_most_500_bases_at_the_end_of_either_scaftig_are_left_unaligned() {
    let o = Options::default();
    let short_left = |n: usize| hit(0, (0, n), (0, n), 0.9);
    assert!(found(&[short_left(1500), right(0.9)], &o).is_some());
    assert!(found(&[short_left(1499), right(0.9)], &o).is_none());
    let late_right = |t: usize| hit(1, (2500, 4500 - t), (t, 2000), 0.9);
    assert!(found(&[left(0.9), late_right(500)], &o).is_some());
    assert!(found(&[left(0.9), late_right(501)], &o).is_none());
}

#[test]
fn of_the_two_strands_the_better_candidate_is_taken() {
    for (forward, reverse) in [(0.8, 0.95), (0.95, 0.8)] {
        let hits = [
            left(forward),
            right(forward),
            on_reverse(left(reverse), 4500),
            on_reverse(right(reverse), 4500),
        ];
        let c = found(&hits, &Options::default()).unwrap();
        assert_eq!(c.left.identity, 0.95, "{forward} {reverse}");
    }
}

#[test]
fn a_hit_of_the_other_strand_does_not_stand_in_for_a_flank() {
    // a far higher score on the left flank, but on the other strand and with nothing on the right flank there
    let mut stray = on_reverse(left(0.1), 4500);
    stray.score = 1e9;
    let c = found(&[left(0.8), right(0.8), stray], &Options::default()).unwrap();
    assert_eq!(c.left.identity, 0.8);
}

#[test]
fn scaftigs_that_overlap_by_a_whole_flank_make_no_candidate() {
    let meta = GapMeta {
        left_len: 1000,
        right_len: 1000,
    };
    // the base 650 of the read lies at 650 of the left flank and, by where the right alignment begins, at `t + 250` of the right one
    let with = |t: usize| {
        let hits = [
            hit(0, (0, 900), (0, 900), 1.0),
            hit(1, (400, 1300), (t, 1000), 1.0),
        ];
        from_hits(0, 0, &[b'A'; 1300], &hits, &meta, &Options::default())
    };
    assert_eq!(with(399).map(|c| c.overlap), Some(999));
    assert_eq!(with(400), None);
}
