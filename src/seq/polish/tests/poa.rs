//! The partial-order graph on tiny cases: what a consensus must do with a lone odd base, a minority gap, and a tie.

use crate::seq::polish::poa::{Graph, Scores, MAX_CELLS};
use crate::seq::polish::tests::sim::{genome, with_errors, Rng};

fn ones(s: &[u8]) -> Vec<u32> {
    vec![1; s.len()]
}

/// The consensus of the sequences, the first being the backbone, every base of weight 1.
fn consensus_of(seqs: &[&[u8]]) -> Vec<u8> {
    let mut g = Graph::new(seqs[0], &ones(seqs[0]));
    for s in &seqs[1..] {
        assert!(g.add(s, &ones(s), None, &Scores::default()));
    }
    g.consensus(0.0)
}

fn text(v: Vec<u8>) -> String {
    String::from_utf8(v).unwrap()
}

#[test]
fn identical_sequences_give_that_sequence_back() {
    let s: &[u8] = b"ACGTTGCAAGCT";
    assert_eq!(text(consensus_of(&[s, s, s, s])), "ACGTTGCAAGCT");
    // a lone backbone is its own consensus
    assert_eq!(text(consensus_of(&[s])), "ACGTTGCAAGCT");
}

#[test]
fn one_odd_base_is_outvoted_whether_it_sits_in_the_backbone_or_in_a_layer() {
    let good: &[u8] = b"ACGATCGGATCC";
    let odd: &[u8] = b"ACGATGGGATCC";
    assert_eq!(text(consensus_of(&[good, good, good, odd])), "ACGATCGGATCC");
    assert_eq!(text(consensus_of(&[odd, good, good, good])), "ACGATCGGATCC");
    // two against one: the two win
    assert_eq!(text(consensus_of(&[odd, good, good])), "ACGATCGGATCC");
}

#[test]
fn a_deletion_in_the_minority_is_outvoted() {
    let full: &[u8] = b"ACGATCGAGTCA";
    let short: &[u8] = b"ACGTCGAGTCA";
    assert_eq!(
        text(consensus_of(&[full, full, full, short])),
        "ACGATCGAGTCA"
    );
    assert_eq!(
        text(consensus_of(&[short, full, full, full])),
        "ACGATCGAGTCA"
    );
}

#[test]
fn a_deletion_in_the_majority_wins_and_so_does_a_majority_insertion() {
    let full: &[u8] = b"ACGATCGAGTCA";
    let short: &[u8] = b"ACGTCGAGTCA";
    assert_eq!(
        text(consensus_of(&[full, short, short, short])),
        "ACGTCGAGTCA"
    );
    let longer: &[u8] = b"ACGATGCGAGTCA";
    assert_eq!(
        text(consensus_of(&[full, longer, longer, longer])),
        "ACGATGCGAGTCA"
    );
    // an insertion in the minority is outvoted: two of five hold it, and the longer path must not win for being longer
    assert_eq!(
        text(consensus_of(&[full, full, full, longer, longer])),
        "ACGATCGAGTCA"
    );
}

#[test]
fn qualities_decide_a_tie() {
    let a: &[u8] = b"ACGTACCGTA";
    let b: &[u8] = b"ACGTAGCGTA";
    let heavy = vec![30u32; a.len()];
    let light = vec![10u32; a.len()];
    let build = |first: (&[u8], &[u32]), second: (&[u8], &[u32])| {
        let mut g = Graph::new(first.0, first.1);
        let s = Scores::default();
        assert!(g.add(first.0, first.1, None, &s));
        assert!(g.add(second.0, second.1, None, &s));
        assert!(g.add(second.0, second.1, None, &s));
        g.consensus(0.0)
    };
    // two of each, the a-reads (backbone and one layer) of quality 30 against two b-layers of 10
    assert_eq!(text(build((a, &heavy), (b, &light))), "ACGTACCGTA");
    assert_eq!(text(build((b, &heavy), (a, &light))), "ACGTAGCGTA");
}

#[test]
fn a_layer_with_a_span_is_aligned_between_its_ends_and_corrects_only_there() {
    let truth = genome(60, 3);
    let mut backbone = truth.clone();
    backbone[25] = if truth[25] == b'A' { b'C' } else { b'A' };
    backbone[50] = if truth[50] == b'A' { b'C' } else { b'A' };
    let mut g = Graph::new(&backbone, &ones(&backbone));
    let part = &truth[20..40];
    for _ in 0..3 {
        assert!(g.add(part, &ones(part), Some((20, 40)), &Scores::default()));
    }
    let got = g.consensus(0.0);
    assert_eq!(got.len(), 60);
    assert_eq!(got[25], truth[25], "the base the layers cover is put right");
    assert_eq!(got[50], backbone[50], "the base no layer covers is left");
    assert_eq!(got[..20], truth[..20]);
}

#[test]
fn trimming_cuts_the_ends_where_fewer_sequences_pass_than_asked() {
    let s = genome(40, 4);
    let mut g = Graph::new(&s, &ones(&s));
    // two layers over all of it and four over the second half: the first half has three sequences through it, the second half seven
    for _ in 0..2 {
        assert!(g.add(&s, &ones(&s), None, &Scores::default()));
    }
    for _ in 0..4 {
        assert!(g.add(
            &s[20..],
            &ones(&s[20..]),
            Some((20, 40)),
            &Scores::default()
        ));
    }
    assert_eq!(g.consensus(0.0), s);
    assert_eq!(
        g.consensus(3.5),
        s[20..],
        "below 3.5 sequences, trimmed from the start"
    );
    // everything is below the bar: nothing is trimmed away to nothing
    assert_eq!(g.consensus(100.0), s);
}

#[test]
fn a_graph_that_has_taken_many_noisy_layers_stays_in_order_and_gives_a_close_consensus() {
    let truth = genome(300, 8);
    let mut r = Rng::new(21);
    let mut g = Graph::new(&with_errors(&truth, 0.1, &mut r), &[]);
    for _ in 0..25 {
        let layer = with_errors(&truth, 0.1, &mut r);
        assert!(g.add(&layer, &ones(&layer), None, &Scores::default()));
        assert!(g.is_ordered(), "the graph has a cycle");
    }
    let got = g.consensus(0.0);
    let off = crate::seq::polish::tests::sim::edit_distance(&got, &truth);
    assert!(off <= 3, "{off} edits from the truth");
}

#[test]
fn an_empty_layer_and_a_layer_too_large_for_the_table_are_refused_and_change_nothing() {
    let s = genome(3000, 5);
    let mut g = Graph::new(&s, &[]);
    assert!(!g.add(b"", &[], None, &Scores::default()));
    let big = genome(3000, 6);
    const { assert!(3000 * 3001 > MAX_CELLS) };
    assert!(!g.add(&big, &[], None, &Scores::default()));
    assert_eq!(g.consensus(0.0), s);
}

#[test]
fn missing_weights_count_as_one_and_a_bad_span_means_the_whole_graph() {
    let s: &[u8] = b"ACGTACGGTC";
    let mut g = Graph::new(s, &[]);
    assert!(g.add(s, &[], Some((7, 3)), &Scores::default()));
    assert!(g.add(s, &[], Some((0, 99)), &Scores::default()));
    assert_eq!(g.consensus(0.0), s);
}

#[test]
fn bases_a_layer_has_before_its_first_and_after_its_last_aligned_base_are_not_put_in() {
    // Such a base hangs on nothing: it would be a node with no edge in (or out) that the heaviest path could start (or end) at, for one
    // layer in thirty, and the consensus would take it.
    let s: &[u8] = b"ACGTACGTAC";
    let lead = [&b"G"[..], s].concat();
    let tail = [s, &b"G"[..]].concat();
    let mut g = Graph::new(s, &ones(s));
    for layer in [s, s, &lead, &tail] {
        assert!(g.add(layer, &ones(layer), None, &Scores::default()));
    }
    assert_eq!(text(g.consensus(0.0)), "ACGTACGTAC");
}

#[test]
fn a_layer_of_which_no_base_meets_a_node_adds_nothing_and_says_so() {
    // every base against every node costs more than the gaps, as the scores are set here
    let s: &[u8] = b"AAAAAAAA";
    let mut g = Graph::new(s, &[]);
    let scores = Scores {
        matched: 1,
        mismatched: -1,
        gap: -1,
    };
    assert!(!g.add(
        b"CCCC",
        &[],
        None,
        &Scores {
            mismatched: -100,
            ..scores
        }
    ));
    assert_eq!(g.consensus(0.0), s);
}

#[test]
fn the_two_ends_are_trimmed_by_their_own_bars() {
    let s = genome(40, 4);
    let mut g = Graph::new(&s, &ones(&s));
    for _ in 0..2 {
        assert!(g.add(&s, &ones(&s), None, &Scores::default()));
    }
    for _ in 0..4 {
        assert!(g.add(
            &s[20..],
            &ones(&s[20..]),
            Some((20, 40)),
            &Scores::default()
        ));
    }
    // the start has three sequences through it, the end seven
    assert_eq!(g.consensus_ends(3.5, 0.0), s[20..]);
    assert_eq!(g.consensus_ends(0.0, 3.5), s);
    assert_eq!(g.consensus_ends(0.0, 0.0), s);
    // and the other way about: four layers over the first half, two over all of it
    let mut h = Graph::new(&s, &ones(&s));
    for _ in 0..2 {
        assert!(h.add(&s, &ones(&s), None, &Scores::default()));
    }
    for _ in 0..4 {
        assert!(h.add(&s[..20], &ones(&s[..20]), Some((0, 20)), &Scores::default()));
    }
    assert_eq!(h.consensus_ends(0.0, 3.5), s[..20]);
    assert_eq!(h.consensus_ends(3.5, 0.0), s);
}

#[test]
fn many_graphs_of_noisy_layers_never_make_a_cycle() {
    for seed in 0..12 {
        let truth = genome(80, 100 + seed);
        let mut r = Rng::new(seed);
        let mut g = Graph::new(&with_errors(&truth, 0.15, &mut r), &[]);
        for _ in 0..8 {
            let layer = with_errors(&truth, 0.15, &mut r);
            assert!(g.add(&layer, &[], None, &Scores::default()));
            assert!(g.is_ordered(), "seed {seed}: a cycle");
        }
        assert!(!g.consensus(0.0).is_empty());
    }
}
