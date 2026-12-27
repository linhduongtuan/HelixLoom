//! Which overlaps are used, and what becomes of one that has no CIGAR.

use crate::seq::dna::revcom;
use crate::seq::polish::overlap::{Name, Overlap};
use crate::seq::polish::select::{place, Placed, Tally};
use crate::seq::polish::tests::sim::{genome, seq, with_errors, Rng};
use crate::seq::polish::{Options, Seq};

fn name(s: &str) -> Name {
    Name::Text(s.to_string())
}

/// An overlap of the whole of read `read` (`len` bases) with `t` of target `target`, with a CIGAR of matches.
fn exact(read: &str, target: &str, len: usize, t_at: usize) -> Overlap {
    Overlap {
        query: name(read),
        target: name(target),
        rev: false,
        q_len: len,
        q: (0, len),
        t_len: Some(1000),
        t: (t_at, t_at + len),
        cigar: Some(vec![('M', len)]),
        secondary: false,
    }
}

fn world() -> (Vec<Seq>, Vec<Seq>) {
    let g = genome(1000, 1);
    (
        vec![
            seq("a", &g[100..200]),
            seq("b", &g[300..400]),
            seq("c", &g[500..600]),
        ],
        vec![seq("ctg", &g), seq("other", &genome(1000, 2))],
    )
}

fn go(overlaps: &[Overlap], o: &Options) -> (Vec<Placed>, Tally) {
    let (reads, targets) = world();
    place(&reads, &targets, overlaps, o)
}

#[test]
fn an_overlap_that_is_right_is_placed_where_it_says() {
    let (placed, tally) = go(&[exact("b", "ctg", 100, 300)], &Options::default());
    assert_eq!(tally.used, 1);
    assert_eq!(
        placed,
        [Placed {
            read: 1,
            target: 0,
            rev: false,
            q_begin: 0,
            t_begin: 300,
            cigar: vec![('M', 100)]
        }]
    );
}

#[test]
fn what_is_secondary_unnamed_of_another_length_or_empty_is_left_out_and_counted() {
    let mut secondary = exact("a", "ctg", 100, 100);
    secondary.secondary = true;
    let unknown_read = exact("zzz", "ctg", 100, 100);
    let unknown_target = exact("a", "zzz", 100, 100);
    let mut short_read = exact("a", "ctg", 100, 100);
    short_read.q_len = 99;
    let mut other_target = exact("a", "ctg", 100, 100);
    other_target.t_len = Some(999);
    let mut empty = exact("a", "ctg", 100, 100);
    empty.q = (50, 50);
    let mut off_the_end = exact("a", "ctg", 100, 950);
    off_the_end.t_len = None;
    let good = exact("c", "ctg", 100, 500);
    let all = [
        secondary,
        unknown_read,
        unknown_target,
        short_read,
        other_target,
        empty,
        off_the_end,
        good,
    ];
    let (placed, tally) = go(&all, &Options::default());
    assert_eq!(placed.len(), 1);
    assert_eq!(
        tally,
        Tally {
            total: 8,
            secondary: 1,
            unknown: 2,
            length_differs: 3,
            empty: 1,
            used: 1,
            ..Tally::default()
        }
    );
}

#[test]
fn an_overlap_of_a_read_with_one_of_its_own_name_is_left_out_only_in_fragment_correction() {
    let reads = vec![seq("a", &genome(100, 3)), seq("b", &genome(100, 4))];
    let mut ab = exact("a", "b", 100, 0);
    ab.t_len = Some(100);
    let mut aa = exact("a", "a", 100, 0);
    aa.t_len = Some(100);
    let both = [ab, aa];
    let fragment = Options {
        fragment: true,
        ..lenient()
    };
    let (placed, tally) = place(&reads, &reads, &both, &fragment);
    assert_eq!((placed.len(), tally.same_name), (1, 1));
    let (placed, tally) = place(&reads, &reads, &both, &lenient());
    assert_eq!((placed.len(), tally.same_name), (2, 0));
}

/// Overlaps whose bases do not match are no matter to the rule that picks among them: the error threshold is let go.
fn lenient() -> Options {
    Options {
        error: 1.0,
        ..Options::default()
    }
}

fn on_read(read: &str, q: (usize, usize), t_at: usize) -> Overlap {
    let mut o = exact(read, "ctg", q.1 - q.0, t_at);
    o.q_len = 100;
    o.q = q;
    o
}

#[test]
fn of_two_overlaps_of_a_read_with_a_target_that_lie_on_the_same_part_of_the_read_the_longer_stays()
{
    // the same 80 bases of the read, along two places of the target (a repeat): only the longer, whichever comes first
    let longer = on_read("a", (10, 90), 100);
    let shorter = on_read("a", (20, 70), 600);
    for order in [
        [longer.clone(), shorter.clone()],
        [shorter.clone(), longer.clone()],
    ] {
        let (placed, tally) = go(&order, &lenient());
        assert_eq!((placed.len(), tally.repeat), (1, 1));
        assert_eq!(placed[0].t_begin, 100);
    }
}

#[test]
fn two_overlaps_that_lie_on_different_parts_of_the_read_both_stay_as_for_a_read_across_the_origin_of_a_circle(
) {
    let first = on_read("a", (0, 40), 900);
    let second = on_read("a", (40, 100), 0);
    let (placed, tally) = go(&[first, second], &lenient());
    assert_eq!((placed.len(), tally.repeat), (2, 0));
    // sharing no more than half of the shorter one's bases they stay; sharing more they do not
    let a = on_read("a", (0, 60), 100);
    let b = on_read("a", (30, 100), 400);
    assert_eq!(go(&[a, b], &lenient()).0.len(), 2, "30 of 60 shared: half");
    let a = on_read("a", (0, 60), 100);
    let b = on_read("a", (29, 100), 400);
    assert_eq!(
        go(&[a, b], &lenient()).0.len(),
        1,
        "31 of 71... of the shorter 60: more than half"
    );
}

#[test]
fn an_overlap_whose_error_rate_is_over_the_threshold_is_left_out_and_one_at_it_is_kept() {
    // a read that is the target's bases but for the first of every four
    let (reads, targets) = world();
    let mut r = reads[0].bases.clone();
    for i in (0..100).step_by(4) {
        r[i] = if r[i] == b'A' { b'C' } else { b'A' };
    }
    let reads = vec![seq("a", &r)];
    let o = exact("a", "ctg", 100, 100);
    let at = |e: f64| {
        let opts = Options {
            error: e,
            ..Options::default()
        };
        place(&reads, &targets, std::slice::from_ref(&o), &opts)
    };
    let (placed, tally) = at(0.25);
    assert_eq!(
        (placed.len(), tally.over_error),
        (1, 0),
        "25 of 100 columns differ: 0.25 is allowed"
    );
    let (placed, tally) = at(0.24);
    assert_eq!((placed.len(), tally.over_error), (0, 1));
}

#[test]
fn an_insertion_or_a_deletion_counts_as_one_error_for_each_base() {
    let g = genome(1000, 1);
    let mut r = g[100..200].to_vec();
    r.drain(40..50);
    let reads = vec![seq("a", &r)];
    let (_, targets) = world();
    let mut o = exact("a", "ctg", 90, 100);
    o.t = (100, 200);
    o.cigar = Some(vec![('M', 40), ('D', 10), ('M', 50)]);
    let tight = Options {
        error: 0.09,
        ..Options::default()
    };
    // 10 errors in 100 columns
    assert_eq!(
        place(&reads, &targets, std::slice::from_ref(&o), &tight)
            .0
            .len(),
        0
    );
    let loose = Options {
        error: 0.10,
        ..Options::default()
    };
    assert_eq!(
        place(&reads, &targets, std::slice::from_ref(&o), &loose)
            .0
            .len(),
        1
    );
}

#[test]
fn an_overlap_with_no_cigar_is_aligned_end_to_end_and_the_runs_are_found() {
    let g = genome(1000, 1);
    let mut r = g[100..200].to_vec();
    r[30] = if r[30] == b'A' { b'C' } else { b'A' };
    r.drain(60..63);
    let reads = vec![seq("a", &r)];
    let (_, targets) = world();
    let mut o = exact("a", "ctg", r.len(), 100);
    o.t = (100, 200);
    o.cigar = None;
    let (placed, _) = place(&reads, &targets, &[o], &Options::default());
    assert_eq!(placed.len(), 1);
    let runs = &placed[0].cigar;
    // the read has one base that differs and three that are missing
    let count = |c: char| runs.iter().filter(|r| r.0 == c).map(|r| r.1).sum::<usize>();
    assert_eq!(
        (count('X'), count('D'), count('I'), count('=')),
        (1, 3, 0, 96)
    );
}

#[test]
fn an_overlap_with_no_cigar_that_is_nothing_like_is_dropped_for_its_error_rate() {
    let r = genome(400, 11);
    let t = genome(400, 12);
    let reads = vec![seq("a", &r)];
    let targets = vec![seq("ctg", &t)];
    let mut o = exact("a", "ctg", 400, 0);
    o.t_len = Some(400);
    o.cigar = None;
    let (placed, tally) = place(
        &reads,
        &targets,
        std::slice::from_ref(&o),
        &Options::default(),
    );
    assert_eq!((placed.len(), tally.over_error), (0, 1));
}

#[test]
fn a_reverse_overlap_is_turned_and_begins_where_the_aligned_part_begins_as_it_lies() {
    let g = genome(1000, 1);
    // the read is a stretch of the target turned over, with 10 bases of its own at the front as written
    let mut written = revcom(&g[300..400]);
    let mut extra = vec![b'A'; 10];
    extra.extend(&written);
    written = extra;
    let reads = vec![seq("a", &written)];
    let (_, targets) = world();
    let mut o = exact("a", "ctg", 100, 300);
    o.rev = true;
    o.q_len = 110;
    o.q = (10, 110);
    let (placed, tally) = place(&reads, &targets, &[o], &Options::default());
    assert_eq!(tally.over_error, 0);
    assert_eq!(placed.len(), 1);
    // as it lies along the target the 10 extra bases are at the end: the aligned part begins at 0
    assert_eq!(
        (placed[0].rev, placed[0].q_begin, placed[0].t_begin),
        (true, 0, 300)
    );
}

#[test]
fn numbers_name_the_reads_and_the_targets_from_one_in_the_order_of_their_files() {
    let (reads, targets) = world();
    let mut o = exact("b", "ctg", 100, 300);
    (o.query, o.target) = (Name::Number(2), Name::Number(1));
    let (placed, tally) = place(&reads, &targets, &[o.clone()], &Options::default());
    assert_eq!((placed[0].read, placed[0].target, tally.unknown), (1, 0, 0));
    (o.query, o.target) = (Name::Number(0), Name::Number(1));
    assert_eq!(
        place(&reads, &targets, &[o.clone()], &Options::default())
            .1
            .unknown,
        1
    );
    (o.query, o.target) = (Name::Number(4), Name::Number(1));
    assert_eq!(
        place(&reads, &targets, &[o], &Options::default()).1.unknown,
        1
    );
}

#[test]
fn the_same_overlaps_give_the_same_answer_for_any_number_of_threads() {
    let g = genome(2000, 5);
    let mut r = Rng::new(9);
    let targets = vec![seq("ctg", &g)];
    let mut reads = Vec::new();
    let mut overlaps = Vec::new();
    for i in 0..30 {
        let at = r.below(1000);
        let bases = with_errors(&g[at..at + 800], 0.08, &mut r);
        let mut o = exact(&format!("r{i}"), "ctg", bases.len(), at);
        o.t_len = Some(2000);
        o.t = (at, at + 800);
        o.cigar = None;
        reads.push(seq(&format!("r{i}"), &bases));
        overlaps.push(o);
    }
    let with = |threads| {
        let o = Options {
            threads,
            ..Options::default()
        };
        place(&reads, &targets, &overlaps, &o).0
    };
    let one = with(1);
    assert!(one.len() > 20);
    assert_eq!(one, with(4));
    assert_eq!(one, with(0));
}
