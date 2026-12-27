//! The windows: which part of a read goes into which window, what is polished, and how the windows are joined.

use crate::seq::dna::revcom;
use crate::seq::polish::select::Placed;
use crate::seq::polish::tests::sim::{genome, seq, seq_q};
use crate::seq::polish::window::run;
use crate::seq::polish::Options;

fn exact_placed(read: usize, target: usize, len: usize, t_begin: usize) -> Placed {
    Placed {
        read,
        target,
        rev: false,
        q_begin: 0,
        t_begin,
        cigar: vec![('M', len)],
    }
}

fn with_one_wrong_base(truth: &[u8], at: usize) -> Vec<u8> {
    let mut draft = truth.to_vec();
    draft[at] = if truth[at] == b'A' { b'C' } else { b'A' };
    draft
}

#[test]
fn every_window_that_has_two_layers_is_polished_and_the_windows_are_joined_in_order() {
    let truth = genome(1250, 1);
    let mut draft = truth.clone();
    // the last base of one window, the first of the next, and a base in the short last window
    for at in [499, 500, 1100] {
        draft = with_one_wrong_base(&draft, at);
    }
    let targets = vec![seq("ctg", &draft)];
    let reads = vec![seq("r1", &truth), seq("r2", &truth), seq("r3", &truth)];
    let placed: Vec<Placed> = (0..3).map(|r| exact_placed(r, 0, 1250, 0)).collect();
    let (joined, counts) = run(&reads, &targets, &placed, &Options::default());
    assert_eq!(joined.len(), 1);
    assert_eq!(joined[0].bases, truth);
    assert_eq!(
        (joined[0].windows, joined[0].polished, joined[0].reads),
        (3, 3, 3)
    );
    assert_eq!(counts.layers, 9);
}

#[test]
fn windows_of_other_sizes_are_cut_at_their_own_edges() {
    let truth = genome(103, 2);
    let draft = with_one_wrong_base(&truth, 49);
    let targets = vec![seq("ctg", &draft)];
    let reads = vec![seq("r1", &truth), seq("r2", &truth)];
    let placed = vec![exact_placed(0, 0, 103, 0), exact_placed(1, 0, 103, 0)];
    for window in [1, 7, 50, 51, 103, 104, 5000] {
        let o = Options {
            window,
            ..Options::default()
        };
        let (joined, _) = run(&reads, &targets, &placed, &o);
        assert_eq!(joined[0].bases, truth, "window of {window}");
        assert_eq!(joined[0].windows, 103usize.div_ceil(window));
    }
}

#[test]
fn a_window_that_has_one_layer_only_is_not_polished_and_keeps_the_targets_bases() {
    let truth = genome(1000, 3);
    let draft = with_one_wrong_base(&truth, 700);
    let targets = vec![seq("ctg", &draft)];
    let reads = vec![seq("r1", &truth), seq("r2", &truth)];
    // both reads cover the first window, only one covers the second
    let placed = vec![
        exact_placed(0, 0, 1000, 0),
        Placed {
            cigar: vec![('M', 500)],
            ..exact_placed(1, 0, 500, 0)
        },
    ];
    let (joined, _) = run(&reads, &targets, &placed, &Options::default());
    assert_eq!(joined[0].bases, draft);
    assert_eq!(
        (joined[0].windows, joined[0].polished, joined[0].reads),
        (2, 1, 2)
    );
}

#[test]
fn a_piece_with_no_bases_of_the_target_is_not_a_layer() {
    // 6M2I at the edge of a window of 6: the insertion opens a piece of the next window that has no base of the target
    let truth = genome(12, 4);
    let targets = vec![seq("ctg", &truth)];
    let reads = vec![
        seq("r1", &[truth[..6].to_vec(), b"TT".to_vec()].concat()),
        seq("r2", &truth[..6]),
    ];
    let placed = vec![
        Placed {
            cigar: vec![('M', 6), ('I', 2)],
            ..exact_placed(0, 0, 6, 0)
        },
        exact_placed(1, 0, 6, 0),
    ];
    let o = Options {
        window: 6,
        ..Options::default()
    };
    let (_, counts) = run(&reads, &targets, &placed, &o);
    assert_eq!((counts.layers, counts.short), (2, 1));
}

#[test]
fn a_layer_of_less_than_a_fiftieth_of_a_window_is_not_used() {
    let truth = genome(500, 5);
    let targets = vec![seq("ctg", &truth)];
    let short_ones = |n: usize| {
        let reads = vec![
            seq("r1", &truth[100..100 + n]),
            seq("r2", &truth[100..100 + n]),
        ];
        let placed = vec![exact_placed(0, 0, n, 100), exact_placed(1, 0, n, 100)];
        run(&reads, &targets, &placed, &Options::default()).1
    };
    let nine = short_ones(9);
    assert_eq!((nine.layers, nine.short), (0, 2));
    let ten = short_ones(10);
    assert_eq!((ten.layers, ten.short), (2, 0));
}

#[test]
fn a_layer_of_a_low_mean_quality_is_not_used_and_a_read_with_no_qualities_always_is() {
    let truth = genome(500, 6);
    // the draft has a wrong base; three layers of quality 6 say the truth and one of quality 12 agrees with the draft
    let draft = with_one_wrong_base(&truth, 250);
    let targets = vec![seq("ctg", &draft)];
    let weak = |n: &str| seq_q(n, &truth, &[6; 500]);
    let reads = vec![
        weak("w1"),
        weak("w2"),
        weak("w3"),
        seq_q("s", &draft, &[12; 500]),
    ];
    let placed: Vec<Placed> = (0..4).map(|r| exact_placed(r, 0, 500, 0)).collect();
    // below 10 the weak ones are out: one layer is left, and a window with one is not polished
    let (joined, counts) = run(&reads, &targets, &placed, &Options::default());
    assert_eq!(counts.weak, 3);
    assert_eq!(joined[0].bases, draft);
    // with the threshold at 5 all four count, and three of weight 6 outvote one of 12 (and the draft's own base)
    let o = Options {
        quality: 5.0,
        ..Options::default()
    };
    let (joined, counts) = run(&reads, &targets, &placed, &o);
    assert_eq!(counts.weak, 0);
    assert_eq!(joined[0].bases, truth);
    // a read with no qualities is not judged by them
    let plain = vec![seq("p1", &truth), seq("p2", &truth)];
    let placed: Vec<Placed> = (0..2).map(|r| exact_placed(r, 0, 500, 0)).collect();
    let high = Options {
        quality: 90.0,
        ..Options::default()
    };
    assert_eq!(run(&plain, &targets, &placed, &high).0[0].bases, truth);
}

#[test]
fn a_read_that_lies_on_the_other_strand_is_turned_back_with_its_qualities() {
    // the draft has a wrong base at 70. One layer on the forward strand says the truth at quality 10; one on the reverse strand says
    // something else, at a quality that is 2 at 70 as the read lies along the target and 40 where the read as written has 70
    let truth = genome(100, 7);
    let draft = with_one_wrong_base(&truth, 70);
    let mut other = truth.clone();
    other[70] = match (truth[70], draft[70]) {
        (b'G', _) | (_, b'G') => b'T',
        _ => b'G',
    };
    let targets = vec![seq("ctg", &draft)];
    // as it lies: quality 2 from 60 to 80, 40 elsewhere
    let lies: Vec<u8> = (0..100)
        .map(|i| if (60..=80).contains(&i) { 2 } else { 40 })
        .collect();
    let written: Vec<u8> = lies.iter().rev().copied().collect();
    let reads = vec![
        seq_q("fwd", &truth, &[10; 100]),
        seq_q("rev", &revcom(&other), &written),
    ];
    let placed = vec![
        exact_placed(0, 0, 100, 0),
        Placed {
            rev: true,
            ..exact_placed(1, 0, 100, 0)
        },
    ];
    let o = Options {
        quality: 0.0,
        ..Options::default()
    };
    let (joined, _) = run(&reads, &targets, &placed, &o);
    assert_eq!(
        joined[0].bases[70], truth[70],
        "the weight of the reverse read at 70 is 2, not 40"
    );
}

#[test]
fn the_ends_of_a_target_are_trimmed_where_fewer_than_half_the_layers_pass_and_the_middle_never() {
    let truth = genome(600, 8);
    let targets = vec![seq("ctg", &truth)];
    // six reads over bases 100 to 400 of a target of one window of 1000: both ends are cut
    let reads: Vec<_> = (0..6)
        .map(|i| seq(&format!("r{i}"), &truth[100..400]))
        .collect();
    let placed: Vec<Placed> = (0..6).map(|r| exact_placed(r, 0, 300, 100)).collect();
    let one_window = Options {
        window: 1000,
        ..Options::default()
    };
    let (joined, _) = run(&reads, &targets, &placed, &one_window);
    assert_eq!(joined[0].bases, truth[100..400]);
    let (joined, _) = run(
        &reads,
        &targets,
        &placed,
        &Options {
            trim: false,
            ..one_window.clone()
        },
    );
    assert_eq!(joined[0].bases, truth);
    // two windows of 500: the first window is cut at its start only, the second (100 bases, no layers) is not polished
    let (joined, _) = run(&reads, &targets, &placed, &Options::default());
    assert_eq!(joined[0].bases, [&truth[100..500], &truth[500..]].concat());
}

#[test]
fn threads_do_not_change_the_answer() {
    let truth = genome(2100, 9);
    let draft = with_one_wrong_base(&with_one_wrong_base(&truth, 900), 1500);
    let targets = vec![seq("ctg", &draft)];
    let reads: Vec<_> = (0..4).map(|i| seq(&format!("r{i}"), &truth)).collect();
    let placed: Vec<Placed> = (0..4).map(|r| exact_placed(r, 0, 2100, 0)).collect();
    let with = |threads| {
        let o = Options {
            threads,
            ..Options::default()
        };
        run(&reads, &targets, &placed, &o).0
    };
    let one = with(1);
    assert_eq!(one[0].bases, truth);
    assert_eq!(one, with(3));
    assert_eq!(one, with(0));
}

#[test]
fn layers_too_large_for_the_table_are_counted_and_the_window_is_left_as_it_was() {
    let truth = genome(6000, 10);
    let targets = vec![seq("ctg", &truth)];
    let reads = vec![seq("r1", &truth), seq("r2", &truth)];
    let placed = vec![exact_placed(0, 0, 6000, 0), exact_placed(1, 0, 6000, 0)];
    let o = Options {
        window: 6000,
        ..Options::default()
    };
    let (joined, counts) = run(&reads, &targets, &placed, &o);
    assert_eq!((counts.refused, counts.layers), (2, 0));
    assert_eq!((joined[0].polished, joined[0].bases.clone()), (0, truth));
}
