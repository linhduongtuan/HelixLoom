use super::*;
use crate::seq::dna::revcom;
use crate::seq::minimap::sim::{genome, noisy, Rng};

fn contig(seq: &[u8]) -> Contig {
    Contig {
        seq: seq.to_vec(),
        circular: false,
        reads: 5,
    }
}

fn reads(set: &[Vec<u8>]) -> Vec<Read> {
    set.iter()
        .enumerate()
        .map(|(i, s)| Read {
            name: format!("raw{i}"),
            seq: s.clone(),
            qual: Vec::new(),
        })
        .collect()
}

/// Rules under which one read makes a link.
fn one_will_do() -> Rules {
    Rules {
        min_links: 1,
        ..Rules::default()
    }
}

fn same_either_way(a: &[u8], b: &[u8]) -> bool {
    a == b || a == revcom(b)
}

#[test]
fn reads_that_run_from_one_contig_into_another_join_them_with_the_bases_between() {
    let g = genome(6000, 21);
    // two contigs with 500 bases between them that neither holds
    let contigs = vec![contig(&g[..2500]), contig(&g[3000..])];
    // one read forward and one turned round, both across the gap
    let raw = reads(&[g[1200..4300].to_vec(), revcom(&g[1500..4600])]);
    let (joined, used) = join(contigs.clone(), &raw, &Rules::default()).unwrap();
    assert_eq!((used, joined.len()), (1, 1));
    assert_eq!(joined[0].reads, 10);
    assert!(!joined[0].circular);
    assert!(
        same_either_way(&joined[0].seq, &g),
        "{}",
        joined[0].seq.len()
    );
}

#[test]
fn a_contig_given_the_other_way_round_is_turned_to_join() {
    let g = genome(6000, 22);
    let contigs = vec![contig(&revcom(&g[..2500])), contig(&g[3000..])];
    let raw = reads(&[g[1200..4300].to_vec(), g[1500..4600].to_vec()]);
    let (joined, _) = join(contigs, &raw, &Rules::default()).unwrap();
    assert_eq!(joined.len(), 1);
    assert!(
        same_either_way(&joined[0].seq, &g),
        "{}",
        joined[0].seq.len()
    );
}

#[test]
fn contigs_that_overlap_are_joined_with_the_overlap_once() {
    let g = genome(5000, 23);
    // the two share 150 bases
    let contigs = vec![contig(&g[..2500]), contig(&g[2350..])];
    let raw = reads(&[g[1000..4000].to_vec()]);
    let (joined, used) = join(contigs, &raw, &one_will_do()).unwrap();
    assert_eq!((used, joined.len()), (1, 1));
    assert!(
        same_either_way(&joined[0].seq, &g),
        "{}",
        joined[0].seq.len()
    );
}

#[test]
fn three_contigs_in_a_row_are_joined_into_one() {
    let g = genome(9000, 24);
    let contigs = vec![
        contig(&g[6200..]),
        contig(&g[..2800]),
        contig(&g[3000..6000]),
    ];
    let raw = reads(&[g[1500..4400].to_vec(), revcom(&g[4800..7600])]);
    let (joined, used) = join(contigs, &raw, &one_will_do()).unwrap();
    assert_eq!(joined.len(), 1, "{used}");
    assert_eq!(used, 2);
    assert!(
        same_either_way(&joined[0].seq, &g),
        "{}",
        joined[0].seq.len()
    );
}

#[test]
fn a_link_needs_as_many_reads_as_asked() {
    let g = genome(6000, 25);
    let contigs = vec![contig(&g[..2500]), contig(&g[3000..])];
    let raw = reads(&[g[1200..4300].to_vec()]);
    let (kept, used) = join(contigs.clone(), &raw, &Rules::default()).unwrap();
    assert_eq!((used, kept.len()), (0, 2));
    let (joined, used) = join(contigs, &raw, &one_will_do()).unwrap();
    assert_eq!((used, joined.len()), (1, 1));
}

#[test]
fn of_reads_that_disagree_on_the_gap_the_group_with_the_most_support_wins() {
    let g = genome(8000, 26);
    let contigs = vec![contig(&g[..2500]), contig(&g[3000..5500])];
    // two reads with the bases as they are, one with 1500 bases put into the gap
    let mut longer = g[1200..2700].to_vec();
    longer.extend(genome(1500, 27));
    longer.extend(&g[2700..4300]);
    let raw = reads(&[g[1200..4300].to_vec(), g[1400..4500].to_vec(), longer]);
    let (joined, _) = join(contigs, &raw, &one_will_do()).unwrap();
    assert_eq!(joined.len(), 1);
    assert!(
        same_either_way(&joined[0].seq, &g[..5500]),
        "{}",
        joined[0].seq.len()
    );
}

#[test]
fn reads_whose_gaps_differ_by_less_than_the_limit_are_one_group() {
    // three reads with gaps 0, 600 and 1200 longer than the truth: neighbours are within 1000, so all are one group
    let g = genome(8000, 28);
    let contigs = vec![contig(&g[..2500]), contig(&g[3000..5500])];
    let with = |extra: usize| {
        let mut r = g[1200..2700].to_vec();
        r.extend(genome(extra, 29));
        r.extend(&g[2700..4300]);
        r
    };
    let raw = reads(&[with(0), with(600), with(1200)]);
    let three = Rules {
        min_links: 3,
        ..Rules::default()
    };
    assert_eq!(join(contigs.clone(), &raw, &three).unwrap().1, 1);
    let narrow = Rules {
        cluster: 500,
        min_links: 3,
        ..Rules::default()
    };
    assert_eq!(join(contigs, &raw, &narrow).unwrap().1, 0);
}

#[test]
fn a_read_from_the_end_of_a_contig_into_its_beginning_closes_the_circle() {
    let g = genome(5000, 30);
    // the contig lacks 300 bases of the circle
    let raw = reads(&[[&g[3500..], &g[..1500]].concat()]);
    let (joined, used) = join(vec![contig(&g[..4700])], &raw, &one_will_do()).unwrap();
    assert_eq!((used, joined.len()), (1, 1));
    assert!(joined[0].circular);
    assert_eq!(joined[0].seq.len(), 5000);
    let twice = [&g[..], &g[..]].concat();
    assert!(twice
        .windows(5000)
        .any(|w| same_either_way(w, &joined[0].seq)));
    // a contig whose end runs over its own beginning loses the overlap
    let long = [&g[..], &g[..200]].concat();
    let raw = reads(&[[&g[3500..], &g[..1500]].concat()]);
    let (joined, _) = join(vec![contig(&long)], &raw, &one_will_do()).unwrap();
    assert!(joined[0].circular);
    assert_eq!(joined[0].seq.len(), 5000);
}

#[test]
fn a_read_inside_a_contig_or_of_something_else_joins_nothing() {
    let g = genome(6000, 31);
    let contigs = vec![contig(&g[..2500]), contig(&g[3000..])];
    let raw = reads(&[
        g[300..1900].to_vec(),
        genome(3000, 32),
        // too little of the second contig to be sure of it
        g[1200..3300].to_vec(),
    ]);
    let (kept, used) = join(contigs, &raw, &one_will_do()).unwrap();
    assert_eq!((used, kept.len()), (0, 2));
}

#[test]
fn a_circle_takes_no_part_and_without_reads_nothing_changes() {
    let g = genome(6000, 33);
    let mut ring = contig(&g[..2500]);
    ring.circular = true;
    let contigs = vec![ring, contig(&g[3000..])];
    let raw = reads(&[g[1200..4300].to_vec()]);
    let (kept, used) = join(contigs.clone(), &raw, &one_will_do()).unwrap();
    assert_eq!((used, kept.len()), (0, 2));
    assert!(kept.iter().any(|c| c.circular));
    let (kept, used) = join(contigs, &[], &one_will_do()).unwrap();
    assert_eq!((used, kept.len()), (0, 2));
    assert!(join(Vec::new(), &raw, &one_will_do()).unwrap().0.is_empty());
}

/// A link with `gap` bases between the two ends, forward on both contigs unless said.
fn link(from: (usize, bool), to: (usize, bool), gap: i64) -> Link {
    Link {
        from,
        to,
        gap,
        score: 1.0,
        reads: 2,
        support: Support {
            read: 0,
            flipped: false,
            cut: 0,
            enter: 0,
            read_cut: 0,
            read_enter: 0,
            score: 1.0,
        },
    }
}

#[test]
fn a_link_that_two_others_say_is_taken_out_whichever_way_it_is_written() {
    // contig 1 (600 bases) lies between 0 and 2: 100 before it and 50 after
    let lengths = [3000, 600, 3000];
    let near = [
        link((0, false), (1, false), 100),
        link((1, false), (2, false), 50),
    ];
    let ends = |links: Vec<Link>| -> Vec<((usize, bool), (usize, bool))> {
        links.iter().map(|l| (l.from, l.to)).collect()
    };
    // the long way round says 100 + 600 + 50 = 750: a read that gives 900 agrees to within the limit
    let said = [
        near[0].clone(),
        near[1].clone(),
        link((0, false), (2, false), 900),
    ];
    assert_eq!(
        ends(without_transitive(said.to_vec(), &lengths, 200)).len(),
        2
    );
    assert_eq!(
        ends(without_transitive(said.to_vec(), &lengths, 150)).len(),
        2
    );
    assert_eq!(
        ends(without_transitive(said.to_vec(), &lengths, 149)).len(),
        3
    );
    // the same link written from its other end
    let turned = [
        near[0].clone(),
        near[1].clone(),
        link((2, true), (0, true), 750),
    ];
    assert_eq!(
        ends(without_transitive(turned.to_vec(), &lengths, 10)).len(),
        2
    );
    // another contig in between, read the other way, says nothing about it
    let other = [
        near[0].clone(),
        link((1, true), (2, false), 50),
        link((0, false), (2, false), 750),
    ];
    assert_eq!(
        ends(without_transitive(other.to_vec(), &lengths, 200)).len(),
        3
    );
}

#[test]
fn contigs_are_joined_only_where_there_is_one_way_on() {
    let g = genome(9000, 34);
    let contigs = vec![
        contig(&g[..2500]),
        contig(&g[3000..5500]),
        contig(&g[6000..8500]),
    ];
    // the first contig goes on to the second, and by another read to the third
    let mut other = g[1200..2700].to_vec();
    other.extend(&g[5800..7400]);
    let raw = reads(&[g[1200..4300].to_vec(), other]);
    let (kept, used) = join(contigs.clone(), &raw, &one_will_do()).unwrap();
    assert_eq!((used, kept.len()), (0, 3));
    // and the second is come to from the first, and by another read from the third
    let mut other = g[7400..8500].to_vec();
    other.extend(&g[3000..4300]);
    let raw = reads(&[g[1200..4300].to_vec(), other]);
    let (kept, used) = join(contigs, &raw, &one_will_do()).unwrap();
    assert_eq!((used, kept.len()), (0, 3));
}

#[test]
fn an_alignment_under_the_lowest_identity_takes_no_part() {
    let g = genome(6000, 35);
    let contigs = vec![contig(&g[..2500]), contig(&g[3000..])];
    // 2 in 100 of each kind of error: about 94 % of the columns match
    let mut random = Rng::new(1);
    let raw = reads(&[noisy(&g[1200..4300], 0.02, 0.02, 0.02, &mut random)]);
    let strict = Rules {
        min_identity: 0.99,
        ..one_will_do()
    };
    assert_eq!(join(contigs.clone(), &raw, &strict).unwrap().1, 0);
    assert_eq!(join(contigs, &raw, &one_will_do()).unwrap().1, 1);
}

#[test]
fn a_stretch_of_a_read_that_lies_in_the_middle_of_a_contig_does_not_break_a_link() {
    let (g, other) = (genome(6000, 36), genome(4000, 37));
    let contigs = vec![contig(&g[..2500]), contig(&g[3000..5500]), contig(&other)];
    // between the two ends the read has 800 bases from the middle of the third contig
    let read = [&g[1500..2500], &other[1000..1800], &g[3000..4000]].concat();
    let (kept, used) = join(contigs, &reads(&[read]), &one_will_do()).unwrap();
    assert_eq!((used, kept.len()), (1, 2));
}

#[test]
fn a_read_that_enters_a_contig_and_then_ends_the_other_links_nothing() {
    let g = genome(6000, 38);
    let contigs = vec![contig(&g[..2500]), contig(&g[3000..5500])];
    // the beginning of the first and then the end of the second: neither is a way out of the one into the other
    let read = [&g[..1000], &g[4500..5500]].concat();
    let (_, used) = join(contigs, &reads(&[read]), &one_will_do()).unwrap();
    assert_eq!(used, 0);
}

#[test]
fn the_gap_counts_the_bases_of_a_contig_that_the_read_does_not_reach() {
    let g = genome(6000, 39);
    // the first contig ends in 200 bases that are nowhere else
    let first = [&g[..2500], &genome(200, 40)].concat();
    let contigs = [contig(&first), contig(&g[3000..5500])];
    let found = links(&contigs, &reads(&[g[1200..4300].to_vec()]), &one_will_do()).unwrap();
    assert_eq!(found.len(), 1);
    // 500 bases of the genome between, less the 200 that the first contig has beyond what is shared
    assert!((found[0].gap - 300).abs() <= 10, "{}", found[0].gap);
}

#[test]
fn a_link_across_a_short_contig_is_taken_out_before_the_contigs_are_joined() {
    let g = genome(6000, 41);
    let contigs = vec![
        contig(&g[..2500]),
        contig(&g[2700..3400]),
        contig(&g[3600..]),
    ];
    // one read from the first into the middle one, one from there into the last, and one that has other bases where the middle one lies
    let skipping = [&g[1500..2700], &genome(700, 42), &g[3400..4600]].concat();
    let raw = reads(&[g[1500..3400].to_vec(), g[2700..4600].to_vec(), skipping]);
    let (joined, used) = join(contigs, &raw, &one_will_do()).unwrap();
    assert_eq!((used, joined.len()), (2, 1));
}

#[test]
fn a_contig_that_closes_on_itself_says_nothing_of_other_links() {
    let lengths = [3000, 600];
    // a contig joined to itself with an overlap as long as it is would "say" any link from or into it
    let closing_second = [
        link((0, false), (1, false), 100),
        link((1, false), (1, false), -600),
    ];
    assert_eq!(
        without_transitive(closing_second.to_vec(), &lengths, 10).len(),
        2
    );
    let closing_first = [
        link((0, false), (0, false), -3000),
        link((0, false), (1, false), 100),
    ];
    assert_eq!(
        without_transitive(closing_first.to_vec(), &lengths, 10).len(),
        2
    );
}

#[test]
fn contigs_that_end_deep_inside_a_repeat_are_not_closed_into_a_circle_through_it() {
    // a circle with the same 6,000 bases twice: u1 R u2 R u3
    let (u, repeat) = (genome(30_000, 332), genome(6000, 333));
    let g = [
        &u[..10_000],
        &repeat,
        &u[10_000..20_000],
        &repeat,
        &u[20_000..],
    ]
    .concat();
    let at = |from: usize, to: usize| -> Vec<u8> { (from..to).map(|i| g[i % g.len()]).collect() };
    // as the graph leaves them: u3 u1 reaching far into the repeat from both sides, and the repeat itself; joined to each other they
    // would be a circle that leaves u2 out
    let contigs = vec![
        contig(&at(29_200, 42_000 + 13_000)),
        contig(&at(9_820, 16_120)),
    ];
    let raw: Vec<Vec<u8>> = (0..g.len())
        .step_by(50)
        .map(|from| at(from, from + 3000))
        .collect();
    let (kept, used) = join(contigs, &reads(&raw), &Rules::default()).unwrap();
    assert_eq!((used, kept.len()), (0, 2));
    assert!(kept.iter().all(|c| !c.circular));
}

#[test]
fn one_read_that_says_a_link_twice_is_one_read() {
    // a read two and a half times round a small circle leaves the end of its contig and enters its beginning twice
    let g = genome(3000, 43);
    let long = [&g[1500..], &g[..], &g[..1500]].concat();
    let (kept, used) = join(
        vec![contig(&g)],
        &reads(std::slice::from_ref(&long)),
        &Rules::default(),
    )
    .unwrap();
    assert_eq!(used, 0);
    assert!(!kept[0].circular);
    // two such reads are two
    let (kept, used) = join(
        vec![contig(&g)],
        &reads(&[long.clone(), long]),
        &Rules::default(),
    )
    .unwrap();
    assert_eq!(used, 1);
    assert!(kept[0].circular);
}
