use super::*;
use crate::seq::longasm::overlap::Overlap;

/// The node of a read as it is written, and turned round.
fn f(read: usize) -> usize {
    2 * read
}
fn r(read: usize) -> usize {
    2 * read + 1
}

fn targets(g: &Graph, v: usize) -> Vec<usize> {
    let mut to: Vec<usize> = g.out(v).iter().map(|e| e.to).collect();
    to.sort_unstable();
    to
}

/// A graph of `reads` reads with an edge for each (from, to, how far the second begins into the first, overlap).
fn graph(reads: usize, edges: &[(usize, usize, usize, usize)]) -> Graph {
    let mut g = Graph::new(reads);
    for &(v, w, ext, overlap) in edges {
        g.add(v, w, ext, overlap);
        g.add(w ^ 1, v ^ 1, ext, overlap);
    }
    g
}

fn overlap(a: usize, b: usize, rev: bool, af: (usize, usize), bf: (usize, usize)) -> Overlap {
    Overlap {
        a,
        b,
        rev,
        a_from: af.0,
        a_to: af.1,
        b_from: bf.0,
        b_to: bf.1,
        identity: 0.99,
    }
}

#[test]
fn a_dovetail_is_an_edge_in_each_direction_with_how_far_the_second_begins_into_the_first() {
    // read 0 (1000) then read 1 (900) turned round: they share 400 bases, 0 starting 600 before 1
    let lengths = [1000, 900];
    let o = overlap(0, 1, true, (600, 1000), (0, 400));
    let (g, contained) = Graph::from_overlaps(&[o], &lengths, &Params::default());
    assert_eq!(contained, [None, None]);
    assert_eq!(
        g.out(f(0)),
        [Edge {
            to: r(1),
            ext: 600,
            overlap: 400
        }]
    );
    // seen from the other end: read 1 as written, then read 0 turned round, beginning 500 into it
    assert_eq!(
        g.out(f(1)),
        [Edge {
            to: r(0),
            ext: 500,
            overlap: 400
        }]
    );
    // the second read first
    let o = overlap(0, 1, false, (0, 400), (500, 900));
    let (g, _) = Graph::from_overlaps(&[o], &lengths, &Params::default());
    assert_eq!(
        g.out(f(1)),
        [Edge {
            to: f(0),
            ext: 500,
            overlap: 400
        }]
    );
    assert_eq!(
        g.out(r(0)),
        [Edge {
            to: r(1),
            ext: 600,
            overlap: 400
        }]
    );
}

#[test]
fn the_shorter_of_two_reads_that_lie_one_inside_the_other_is_taken_out_with_its_edges() {
    let lengths = [1000, 500, 1000, 1000];
    let overlaps = [
        overlap(0, 1, false, (200, 700), (0, 500)),
        // an edge of the contained read says nothing
        overlap(1, 2, false, (100, 500), (0, 400)),
        // two reads that are each inside the other: the one that comes later goes
        overlap(2, 3, false, (0, 1000), (0, 1000)),
    ];
    let (g, contained) = Graph::from_overlaps(&overlaps, &lengths, &Params::default());
    assert_eq!(contained, [None, Some(0), None, Some(2)]);
    assert!((0..8).all(|v| g.out(v).is_empty()));
}

#[test]
fn of_two_overlaps_between_the_same_ends_the_longest_is_kept() {
    let mut g = Graph::new(2);
    g.add(f(0), f(1), 600, 300);
    g.add(f(0), f(1), 500, 400);
    g.add(f(0), f(1), 700, 200);
    assert_eq!(g.out(f(0)).len(), 1);
    assert_eq!(g.out(f(0))[0].overlap, 400);
    assert_eq!(g.out(f(0))[0].ext, 500);
}

#[test]
fn an_edge_that_two_others_say_is_taken_out_with_its_twin() {
    // reads every 100 bases: 0 to 1, 1 to 2 and 0 to 2
    let mut g = graph(
        3,
        &[
            (f(0), f(1), 100, 900),
            (f(1), f(2), 100, 900),
            (f(0), f(2), 205, 795),
        ],
    );
    g.reduce(10);
    assert_eq!(targets(&g, f(0)), [f(1)]);
    assert_eq!(targets(&g, r(2)), [r(1)]);
    // a longer way than the fuzz allows is another way, not the same one
    let mut g = graph(
        3,
        &[
            (f(0), f(1), 100, 900),
            (f(1), f(2), 100, 900),
            (f(0), f(2), 211, 789),
        ],
    );
    g.reduce(10);
    assert_eq!(targets(&g, f(0)), [f(1), f(2)]);
    // exactly the fuzz is the same way still
    let mut g = graph(
        3,
        &[
            (f(0), f(1), 100, 900),
            (f(1), f(2), 100, 900),
            (f(0), f(2), 210, 790),
        ],
    );
    g.reduce(10);
    assert_eq!(targets(&g, f(0)), [f(1)]);
}

#[test]
fn of_two_edges_that_each_could_be_said_by_way_of_the_other_the_nearer_stays() {
    // 1 and 2 begin in each other, as the reads of a very small circle can: only the farther edge out of 0 is said (the edges of one
    // strand alone, since the twins of these would have lengths of their own)
    let mut g = Graph::new(3);
    for (from, to, ext) in [(0, 1, 100), (0, 2, 105), (1, 2, 8), (2, 1, 3)] {
        g.add(f(from), f(to), ext, 900);
    }
    g.reduce(10);
    assert_eq!(targets(&g, f(0)), [f(1)]);
}

#[test]
fn tidying_takes_out_edges_that_others_say_and_the_weak_ones() {
    // 0 1 2 in a line with 0 to 2 said again (and the longest overlap of all), 4 to 5, and a weak edge from 0 to 5
    let mut g = graph(
        6,
        &[
            (f(0), f(1), 100, 800),
            (f(1), f(2), 100, 800),
            (f(0), f(2), 200, 900),
            (f(4), f(5), 100, 700),
            (f(0), f(5), 500, 100),
        ],
    );
    // (with no second way cut, so that only the first two rules can take the edge said again)
    g.simplify(
        &Params {
            max_bubble: 0,
            ..Params::default()
        },
        &one,
    );
    assert_eq!(targets(&g, f(0)), [f(1)]);
    assert_eq!(targets(&g, f(1)), [f(2)]);
    assert_eq!(targets(&g, f(4)), [f(5)]);
}

#[test]
fn a_long_chain_of_reads_that_all_overlap_comes_down_to_next_neighbours() {
    let mut edges = Vec::new();
    for a in 0..6 {
        for b in a + 1..6 {
            edges.push((f(a), f(b), (b - a) * 100, 1000 - (b - a) * 100));
        }
    }
    let mut g = graph(6, &edges);
    g.reduce(10);
    for a in 0..5 {
        assert_eq!(targets(&g, f(a)), [f(a + 1)], "{a}");
        assert_eq!(targets(&g, r(a + 1)), [r(a)], "{a}");
    }
}

#[test]
fn an_edge_that_is_the_longest_of_neither_end_is_taken_out() {
    // 0 has two ways out, to 1 (overlap 800) and 2 (overlap 300); 2 also comes from 3 with 700: the weak edge goes
    let mut g = graph(
        4,
        &[
            (f(0), f(1), 100, 800),
            (f(0), f(2), 600, 300),
            (f(3), f(2), 200, 700),
        ],
    );
    g.keep_best();
    assert_eq!(targets(&g, f(0)), [f(1)]);
    assert_eq!(targets(&g, f(3)), [f(2)]);
    // an edge that is the longest into its end stays, though not the longest out of its start
    let mut g = graph(3, &[(f(0), f(1), 100, 800), (f(0), f(2), 600, 300)]);
    g.keep_best();
    assert_eq!(targets(&g, f(0)), [f(1), f(2)]);
}

#[test]
fn a_short_dead_end_that_runs_into_another_path_is_cut_off() {
    // 0 1 2 3 4 in a line, and 5 coming into 2 from the side
    let line = [(0, 1), (1, 2), (2, 3), (3, 4), (5, 2)];
    let edges: Vec<_> = line.iter().map(|&(a, b)| (f(a), f(b), 100, 500)).collect();
    let mut g = graph(6, &edges);
    assert!(!g.trim_tips(0));
    assert!(g.trim_tips(1));
    assert_eq!(targets(&g, f(1)), [f(2)]);
    assert!(g.out(f(5)).is_empty());
    assert_eq!(g.indegree(f(2)), 1);
    // once the side is gone, the beginning of the line is no tip: it runs into nothing
    assert!(!g.trim_tips(10));
}

#[test]
fn of_two_dead_ends_into_one_place_the_shorter_goes_and_the_longer_stays() {
    // 0 1 into 3, and 2 into 3, then 3 4: the shorter is the one whose number is higher
    let edges: Vec<_> = [(0, 1), (1, 3), (2, 3), (3, 4)]
        .iter()
        .map(|&(a, b)| (f(a), f(b), 100, 500))
        .collect();
    let mut g = graph(5, &edges);
    assert!(g.trim_tips(4));
    assert!(g.out(f(2)).is_empty());
    assert_eq!(targets(&g, f(0)), [f(1)]);
    assert_eq!(targets(&g, f(1)), [f(3)]);
}

/// Bases that always agree.
fn one(_: &[(usize, usize)], _: &[(usize, usize)]) -> bool {
    true
}

#[test]
fn of_two_ways_between_the_same_places_the_one_with_fewer_reads_goes() {
    // 0, then 1 2 3 or 4, and both into 5, which goes on to 6; the way with fewer reads begins with the longer overlap
    let edges: Vec<_> = [(0, 1), (1, 2), (2, 3), (3, 5), (0, 4), (4, 5), (5, 6)]
        .iter()
        .map(|&(a, b)| (f(a), f(b), 100, if (a, b) == (0, 4) { 600 } else { 500 }))
        .collect();
    let mut g = graph(7, &edges);
    // the longer way has three reads: a limit of two does not reach the end of it
    assert!(!g.pop_bubbles(2, 200, &one));
    // what spells each way: the nodes from the start to the one before the end, with how far the next begins into each
    let asked = std::cell::RefCell::new(Vec::new());
    assert!(g.pop_bubbles(3, 200, &|a, b| {
        asked.borrow_mut().push((a.to_vec(), b.to_vec()));
        true
    }));
    let steps =
        |nodes: &[usize]| -> Vec<(usize, usize)> { nodes.iter().map(|&n| (f(n), 100)).collect() };
    assert_eq!(asked.borrow()[0], (steps(&[0, 1, 2, 3]), steps(&[0, 4])));
    assert_eq!(targets(&g, f(0)), [f(1)]);
    assert_eq!(g.indegree(f(5)), 1);
    assert!(g.out(f(4)).is_empty() && g.indegree(f(4)) == 0);
}

#[test]
fn two_ways_that_spell_different_bases_both_stay() {
    // the two parts of a molecule between two copies of a repeat lie between the same nodes
    let edges: Vec<_> = [(0, 1), (1, 3), (0, 2), (2, 3)]
        .iter()
        .map(|&(a, b)| (f(a), f(b), 100, 500))
        .collect();
    let mut g = graph(4, &edges);
    assert!(!g.pop_bubbles(10, 200, &|_, _| false));
    assert_eq!(targets(&g, f(0)), [f(1), f(2)]);
}

#[test]
fn an_edge_straight_across_a_way_with_reads_in_it_goes_when_both_say_one_length() {
    // the way says that 2 begins 200 into 0; the edge says 400, which is the most that may differ from it with a fuzz of 200
    let straight = |ext: usize| {
        let mut g = graph(
            3,
            &[
                (f(0), f(1), 100, 500),
                (f(1), f(2), 100, 500),
                (f(0), f(2), ext, 100),
            ],
        );
        let popped = g.pop_bubbles(10, 200, &one);
        (popped, targets(&g, f(0)))
    };
    assert_eq!(straight(400), (true, vec![f(1)]));
    // an edge that says another length goes another way, and stays
    assert_eq!(straight(401), (false, vec![f(1), f(2)]));
}

#[test]
fn long_ways_may_differ_by_a_tenth_of_the_longer() {
    let straight = |ext: usize| {
        let mut g = graph(
            3,
            &[
                (f(0), f(1), 4500, 500),
                (f(1), f(2), 4500, 500),
                (f(0), f(2), ext, 100),
            ],
        );
        g.pop_bubbles(10, 200, &one)
    };
    // 9,000 against 10,000: a tenth of the longer
    assert!(straight(10_000));
    assert!(!straight(10_001));
}

#[test]
fn two_loops_from_a_node_back_to_it_are_no_bubble() {
    // a repeat that a molecule holds twice: from its end through one part back to it, or through the other
    let edges: Vec<_> = [(0, 1), (1, 0), (0, 2), (2, 0)]
        .iter()
        .map(|&(a, b)| (f(a), f(b), 100, 500))
        .collect();
    let mut g = graph(3, &edges);
    assert!(!g.pop_bubbles(10, 200, &one));
    assert_eq!(targets(&g, f(0)), [f(1), f(2)]);
}

#[test]
fn the_part_between_a_repeat_and_its_turned_copy_is_not_lost() {
    // from 0 through 1 into 0 turned round: the same read seen from the other strand is the second way
    let mut g = graph(2, &[(f(0), f(1), 100, 500), (f(1), r(0), 100, 500)]);
    assert_eq!(targets(&g, f(0)), [f(1), r(1)]);
    assert!(!g.pop_bubbles(10, 200, &one));
    assert_eq!(targets(&g, f(0)), [f(1), r(1)]);
}

#[test]
fn a_limit_of_ways_far_over_the_number_of_reads_does_no_more_work() {
    // a circle of reads, with a limit that would otherwise be walked step by step
    let edges: Vec<_> = (0..50).map(|i| (f(i), f((i + 1) % 50), 100, 500)).collect();
    let mut g = graph(50, &edges);
    assert!(!g.pop_bubbles(usize::MAX, 200, &one));
}

#[test]
fn ways_that_do_not_meet_again_are_left_alone() {
    let edges: Vec<_> = [(0, 1), (1, 2), (0, 3), (3, 4)]
        .iter()
        .map(|&(a, b)| (f(a), f(b), 100, 500))
        .collect();
    let mut g = graph(5, &edges);
    assert!(!g.pop_bubbles(10, 200, &one));
    assert_eq!(targets(&g, f(0)), [f(1), f(3)]);
}
