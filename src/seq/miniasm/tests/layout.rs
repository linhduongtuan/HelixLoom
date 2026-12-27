//! The string graph, its cleaning, unitigs and their lines.

use super::*;

// ---- the string graph -------------------------------------------------------------------------------------------------------

#[test]
fn an_arc_that_two_others_explain_is_reduced_when_the_lengths_agree_within_the_fuzz() {
    let mut g = graph(
        3,
        &[
            (fw(0), fw(1), 1000),
            (fw(1), fw(2), 1000),
            (fw(0), fw(2), 2000),
        ],
    );
    assert_eq!(g.reduce_transitive(1000), 2);
    assert_eq!(
        arcs(&g),
        [
            (fw(0), fw(1)),
            (fw(1), fw(2)),
            (bw(1), bw(0)),
            (bw(2), bw(1))
        ]
    );
    // 1,000 + 1,500 is more than the longest arc of read 0 (2,000) and a fuzz of 100, so on that side nothing is reduced; on the other
    // strand the arc 2- -> 0- (2,000) is not explained either (1,500 + 1,000)
    let mut g = graph(
        3,
        &[
            (fw(0), fw(1), 1000),
            (fw(1), fw(2), 1500),
            (fw(0), fw(2), 2000),
        ],
    );
    assert_eq!(g.reduce_transitive(100), 0);
    assert_eq!(g.arcs().len(), 6);
    // with a fuzz of 500 the 2,500 of the path are within reach, on both strands
    assert_eq!(g.reduce_transitive(500), 2);
}

#[test]
fn an_overlap_far_shorter_than_the_best_of_its_end_is_cut_on_both_strands() {
    // overlaps of 9,000, 6,000 and 4,000 at the end of read 0: half of the best is 4,500
    let mut g = graph(
        4,
        &[
            (fw(0), fw(1), 1000),
            (fw(0), fw(2), 4000),
            (fw(0), fw(3), 6000),
        ],
    );
    assert_eq!(g.drop_short(0.5), 1);
    assert_eq!(
        arcs(&g),
        [
            (fw(0), fw(1)),
            (fw(0), fw(2)),
            (bw(1), bw(0)),
            (bw(2), bw(0))
        ]
    );
}

/// Reads `first..first + n` one after another.
fn chain(first: u32, n: u32) -> Vec<(u32, u32, u32)> {
    (first..first + n - 1)
        .map(|r| (fw(r), fw(r + 1), 3000))
        .collect()
}

#[test]
fn a_dead_end_of_up_to_four_reads_is_cut_and_one_of_five_is_not() {
    let mut four = graph(4, &chain(0, 4));
    assert_eq!(cut_tips(&mut four, 4), 1);
    assert!(alive(&four).is_empty() && four.arcs().is_empty());
    let mut five = graph(5, &chain(0, 5));
    assert_eq!(cut_tips(&mut five, 4), 0);
    assert_eq!(five.arcs().len(), 8);
    // a side branch of two reads (10, 11) into the middle of a chain of ten
    let mut links = chain(0, 10);
    links.extend([(fw(10), fw(11), 3000), (fw(11), fw(5), 4000)]);
    let mut g = graph(12, &links);
    assert_eq!(cut_tips(&mut g, 4), 1);
    assert_eq!(alive(&g), (0..10).collect::<Vec<_>>());
}

#[test]
fn a_single_read_between_a_fork_and_a_join_is_cut() {
    // 0 -> 1 -> 2, 0 -> 3 and 4 -> 2
    let mut g = graph(
        5,
        &[
            (fw(0), fw(1), 3000),
            (fw(1), fw(2), 3000),
            (fw(0), fw(3), 3000),
            (fw(4), fw(2), 3000),
        ],
    );
    assert_eq!(cut_internal(&mut g, 1), 1);
    assert_eq!(alive(&g), [0, 2, 3, 4]);
}

#[test]
fn the_weaker_way_into_a_loop_that_returns_on_the_other_strand_is_cut() {
    // w (0) -> v (1) -> t (2); t -> w on the other strand, which is also w -> t backwards; t goes on to 3
    let mut g = graph(
        4,
        &[
            (fw(0), fw(1), 1000),
            (fw(1), fw(2), 1000),
            (fw(0), bw(2), 3000),
            (fw(2), fw(3), 1000),
        ],
    );
    assert_eq!(cut_biloops(&mut g, 4), 1);
    assert!(!arcs(&g).contains(&(fw(0), bw(2))));
    assert!(!arcs(&g).contains(&(fw(2), bw(0))));
    assert_eq!(g.arcs().len(), 6);
}

#[test]
fn of_the_two_ways_through_a_bubble_one_is_taken_out() {
    // 0 -> 1 -> 3 -> 4 and 0 -> 2 -> 3
    let links = [
        (fw(0), fw(1), 1000),
        (fw(1), fw(3), 1000),
        (fw(0), fw(2), 1200),
        (fw(2), fw(3), 900),
        (fw(3), fw(4), 1000),
    ];
    let mut g = graph(5, &links);
    assert_eq!(bubble::pop(&mut g, 50_000), (1, 0));
    // read 1 is reached last (the stack gives the later arc first), so it is the way that stays
    assert_eq!(alive(&g), [0, 1, 3, 4]);
    assert_eq!(g.arcs().len(), 6);
    // the far end is 2,000 or 2,100 from the start: with a limit under that the bubble is left alone
    let mut g = graph(5, &links);
    assert_eq!(bubble::pop(&mut g, 1999), (0, 0));
    assert_eq!(alive(&g).len(), 5);
}

#[test]
fn a_read_that_is_its_own_reverse_is_taken_out_of_the_graph() {
    let reads: Vec<input::Read> = ["a", "b"]
        .iter()
        .map(|n| input::Read {
            name: (*n).into(),
            length: 10_000,
        })
        .collect();
    // the same 7,000 bases of read 0 on its own other strand, from 3,000 to the end: an "arc" from the read to itself
    let hits = [
        hit(0, 3000, 10_000, true, 0, 3000, 10_000),
        hit(0, 6000, 10_000, false, 1, 0, 4000),
    ];
    let g = Graph::from_hits(&reads, None, &hits, &Options::default());
    assert_eq!(alive(&g), [1]);
    assert!(g.arcs().is_empty());
}

// ---- unitigs ----------------------------------------------------------------------------------------------------------------

#[test]
fn a_path_without_branches_is_one_unitig_wherever_the_walk_begins() {
    // 1 -> 0 -> 2: the walk begins at read 0, goes forwards and then backwards
    let g = graph(3, &[(fw(1), fw(0), 4000), (fw(0), fw(2), 3000)]);
    let found = unitig::unitigs(&g);
    assert_eq!(found.unitigs.len(), 1);
    let u = &found.unitigs[0];
    assert_eq!(u.path, [(fw(1), 4000), (fw(0), 3000), (fw(2), 10_000)]);
    assert_eq!((u.length, u.ends), (17_000, Some((fw(1), bw(2)))));
    assert!(found.links.is_empty());
}

#[test]
fn a_ring_is_a_circular_unitig_and_a_fork_gives_three_joined_ones() {
    let ring = graph(
        3,
        &[
            (fw(0), fw(1), 4000),
            (fw(1), fw(2), 3000),
            (fw(2), fw(0), 2000),
        ],
    );
    let found = unitig::unitigs(&ring);
    assert_eq!(found.unitigs.len(), 1);
    assert_eq!(
        (found.unitigs[0].length, found.unitigs[0].ends),
        (9000, None)
    );

    let fork = graph(3, &[(fw(0), fw(1), 4000), (fw(0), fw(2), 5000)]);
    let found = unitig::unitigs(&fork);
    let paths: Vec<&[(u32, u32)]> = found.unitigs.iter().map(|u| &u.path[..]).collect();
    // reads 1 and 2 are first met on the strand that has the arc
    assert_eq!(
        paths,
        [[(fw(0), 10_000)], [(bw(1), 10_000)], [(bw(2), 10_000)]]
    );
    let links: Vec<(u32, u32, u32, u32)> = found
        .links
        .iter()
        .map(|a| (a.from, a.to, a.overlap, a.len))
        .collect();
    assert_eq!(
        links,
        [
            (fw(0), bw(1), 6000, 4000),
            (fw(0), bw(2), 5000, 5000),
            (fw(1), bw(0), 6000, 4000),
            (fw(2), bw(0), 5000, 5000),
        ]
    );
}

#[test]
fn the_bases_of_a_unitig_are_cut_from_the_kept_parts_of_its_reads() {
    let reads = [
        input::Read {
            name: "one".into(),
            length: 10,
        },
        input::Read {
            name: "two".into(),
            length: 10,
        },
    ];
    let kept = [region(2, 8), region(0, 10)];
    let mut found = unitig::Unitigs {
        unitigs: vec![Unitig {
            path: vec![(fw(0), 4), (bw(1), 6)],
            length: 10,
            ends: Some((fw(0), fw(1))),
            bases: None,
        }],
        links: Vec::new(),
    };
    let bases = |list: &[(&str, &str)]| -> Vec<Read> {
        list.iter()
            .map(|(name, seq)| Read {
                name: (*name).into(),
                seq: seq.as_bytes().to_vec(),
                qual: Vec::new(),
            })
            .collect()
    };
    let both = [("two", "TTTTGGGGCC"), ("extra", "A"), ("one", "ACGTACGTAC")];
    unitig::add_bases(&mut found, &reads, Some(&kept), bases(&both)).unwrap();
    // 4 bases of GTACGT, then 6 of the reverse complement of the second read, GGCCCCAAAA
    assert_eq!(found.unitigs[0].bases.as_deref(), Some(&b"GTACGGCCCC"[..]));
    let mut fail = |list: &[(&str, &str)]| {
        unitig::add_bases(&mut found, &reads, Some(&kept), bases(list)).unwrap_err()
    };
    assert!(fail(&both[..2]).contains("one"));
    assert!(fail(&[("one", "ACGTACGTA")]).contains("9 bases"));
    assert!(fail(&[both[0], both[2], both[2]]).contains("twice"));
    assert!(fail(&[both[0], ("one", "ACGT\tCGTAC")]).contains("one"));
}

#[test]
fn links_and_circles_are_written_as_miniasm_writes_them() {
    let reads: Vec<input::Read> = (0..3)
        .map(|i| input::Read {
            name: format!("r{i}"),
            length: 10_000,
        })
        .collect();
    let text =
        |g: &Graph| String::from_utf8(output::ug(&reads, None, &unitig::unitigs(g))).expect("text");
    let fork = graph(3, &[(fw(0), fw(1), 4000), (fw(0), fw(2), 5000)]);
    assert_eq!(
        text(&fork).lines().collect::<Vec<_>>(),
        [
            "S\tutg000001l\t*\tLN:i:10000",
            "a\tutg000001l\t0\tr0\t+\t10000",
            "S\tutg000002l\t*\tLN:i:10000",
            "a\tutg000002l\t0\tr1\t-\t10000",
            "S\tutg000003l\t*\tLN:i:10000",
            "a\tutg000003l\t0\tr2\t-\t10000",
            "L\tutg000001l\t+\tutg000002l\t-\t6000M\tSD:i:4000",
            "L\tutg000001l\t+\tutg000003l\t-\t5000M\tSD:i:5000",
            "L\tutg000002l\t+\tutg000001l\t-\t6000M\tSD:i:4000",
            "L\tutg000003l\t+\tutg000001l\t-\t5000M\tSD:i:5000",
            // links into it, links out of it
            "x\tutg000001l\t10000\t1\t0\t2\tr0\t+\tr0\t-",
            "x\tutg000002l\t10000\t1\t0\t1\tr1\t-\tr1\t+",
            "x\tutg000003l\t10000\t1\t0\t1\tr2\t-\tr2\t+",
        ]
    );
    let ring = graph(
        3,
        &[
            (fw(0), fw(1), 4000),
            (fw(1), fw(2), 3000),
            (fw(2), fw(0), 2000),
        ],
    );
    assert_eq!(
        text(&ring).lines().collect::<Vec<_>>(),
        [
            "S\tutg000001c\t*\tLN:i:9000",
            "L\tutg000001c\t+\tutg000001c\t+\t0M",
            "L\tutg000001c\t-\tutg000001c\t-\t0M",
            "a\tutg000001c\t0\tr0\t+\t4000",
            "a\tutg000001c\t4000\tr1\t+\t3000",
            "a\tutg000001c\t7000\tr2\t+\t2000",
            "x\tutg000001c\t9000\t3",
        ]
    );
}

#[test]
fn a_graph_that_is_not_symmetric_does_not_send_a_walk_round_for_ever() {
    // 0 -> 1 -> 2 -> 1, with the other strands of the last two only (-S under 7 can leave a graph like this)
    let arcs = [
        (fw(0), fw(1)),
        (fw(1), fw(2)),
        (fw(2), fw(1)),
        (bw(2), bw(1)),
        (bw(1), bw(2)),
    ];
    let arcs: Vec<Arc> = arcs
        .iter()
        .map(|&(from, to)| Arc::new(from, to, 3000, 7000))
        .collect();
    let mut g = Graph::new(vec![10_000; 3], vec![false; 3], arcs);
    assert!(!unitig::unitigs(&g).unitigs.is_empty());
    cut_tips(&mut g, u32::MAX);
    cut_internal(&mut g, u32::MAX);
    cut_biloops(&mut g, u32::MAX);
}
