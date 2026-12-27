//! The search of one read: where the hits are, what they say, and the lengths and identities at which they count.

use super::super::index::{
    built_in, parse_adapters, seeding_is_complete, Adapter, Index, SEED, SMRTBELL,
};
use super::super::search::{candidates, search, stretches, Hit};
use super::super::Options;
use super::support::{changed, put_in};
use crate::seq::dna::revcom;
use crate::seq::minimap::sim::genome;

fn built_in_index() -> Index {
    Index::new(&built_in())
}

fn hits(read: &[u8]) -> Vec<Hit> {
    search(&built_in_index(), read, &Options::default())
}

fn with(min_length: usize, min_identity: f64) -> Options {
    Options {
        min_length,
        min_identity,
        threads: 0,
    }
}

#[test]
fn the_built_in_adapter_is_45_bases_and_is_searched_on_both_strands() {
    let index = built_in_index();
    assert_eq!(SMRTBELL.len(), 45);
    assert_eq!(index.targets.len(), 2);
    assert_eq!(index.targets[0].seq, SMRTBELL);
    assert!(!index.targets[0].reverse && index.targets[1].reverse);
    assert_eq!(index.targets[1].seq, revcom(SMRTBELL));
    assert_ne!(index.targets[1].seq, SMRTBELL);
    assert_eq!(index.longest(), 45);
}

#[test]
fn an_adapter_that_is_its_own_reverse_complement_is_one_target() {
    let index = Index::new(&[Adapter {
        name: "p".into(),
        seq: b"ACGTACGTACGTACGT".to_vec(),
    }]);
    assert_eq!(index.targets.len(), 1);
}

#[test]
fn an_adapter_is_found_where_it_was_put_and_with_the_coordinates_of_a_blast_table() {
    let flank = genome(400, 3);
    let reverse = revcom(SMRTBELL);
    for (place, adapter, subject) in [
        (0, SMRTBELL, (1, 45)),
        (200, SMRTBELL, (1, 45)),
        (400, SMRTBELL, (1, 45)),
        (0, &reverse[..], (45, 1)),
        (200, &reverse[..], (45, 1)),
        (400, &reverse[..], (45, 1)),
    ] {
        let found = hits(&put_in(&flank, adapter, place));
        assert_eq!(found.len(), 1, "at {place}");
        let h = &found[0];
        assert_eq!(h.query, (place, place + 45), "at {place}");
        assert_eq!(h.subject, subject);
        assert_eq!(
            (h.columns, h.matches, h.mismatches, h.gap_opens),
            (45, 45, 0, 0)
        );
        assert_eq!(h.score, 90);
        assert_eq!(h.identity(), 100.0);
    }
}

#[test]
fn a_read_that_is_only_the_adapter_is_a_hit_and_so_are_44_of_its_bases_but_not_30() {
    assert_eq!(hits(SMRTBELL).len(), 1);
    // 44 columns of 100 percent are what -l 44 asks
    assert_eq!(hits(&SMRTBELL[..44]).len(), 1);
    assert!(hits(&SMRTBELL[..43]).is_empty());
    assert!(hits(&SMRTBELL[..30]).is_empty());
}

#[test]
fn a_hit_of_43_columns_is_not_reported_at_44_and_is_at_43() {
    // the base after the 43 is not the one the adapter has next, nor is it near to being it
    let read = [
        genome(300, 4),
        SMRTBELL[..43].to_vec(),
        b"CCCCCCCCCCCC".to_vec(),
    ]
    .concat();
    let index = built_in_index();
    assert!(search(&index, &read, &with(44, 97.0)).is_empty());
    let found = search(&index, &read, &with(43, 97.0));
    assert_eq!(found.len(), 1);
    assert_eq!((found[0].columns, found[0].query), (43, (300, 343)));
}

#[test]
fn a_hit_of_95_6_percent_is_not_reported_at_97_and_is_at_95() {
    // two mismatches far from the ends and from each other: 43 of 45 columns
    let adapter = changed(&changed(SMRTBELL, 15), 30);
    let read = put_in(&genome(300, 5), &adapter, 100);
    let index = built_in_index();
    assert!(search(&index, &read, &with(44, 97.0)).is_empty());
    let found = search(&index, &read, &with(44, 95.0));
    assert_eq!(found.len(), 1);
    assert_eq!(
        (found[0].columns, found[0].matches, found[0].mismatches),
        (45, 43, 2)
    );
}

#[test]
fn a_hit_of_exactly_96_percent_is_reported_at_96_and_not_above() {
    // a 100-base adapter of our own with four mismatches in 100 columns
    let adapter = genome(100, 6);
    let index = Index::new(&[Adapter {
        name: "long".into(),
        seq: adapter.clone(),
    }]);
    let mut read = adapter;
    for at in [20, 40, 60, 80] {
        read = changed(&read, at);
    }
    let read = put_in(&genome(300, 7), &read, 150);
    assert!(search(&index, &read, &with(44, 96.5)).is_empty());
    assert!(search(&index, &read, &with(44, 97.0)).is_empty());
    for m in [96.0, 95.0] {
        let found = search(&index, &read, &with(44, m));
        assert_eq!(found.len(), 1, "-m {m}");
        assert_eq!((found[0].columns, found[0].matches), (100, 96));
        assert_eq!(found[0].identity(), 96.0);
    }
}

#[test]
fn one_mismatch_or_one_missing_base_in_45_columns_is_97_8_percent_and_passes() {
    let one_wrong = put_in(&genome(300, 8), &changed(SMRTBELL, 22), 100);
    let found = hits(&one_wrong);
    assert_eq!(found.len(), 1);
    assert_eq!(
        (found[0].columns, found[0].matches, found[0].mismatches),
        (45, 44, 1)
    );
    let mut short = SMRTBELL.to_vec();
    short.remove(22);
    let found = hits(&put_in(&genome(300, 9), &short, 100));
    assert_eq!(found.len(), 1);
    assert_eq!(
        (found[0].columns, found[0].gap_opens, found[0].matches),
        (45, 1, 44)
    );
}

#[test]
fn the_search_does_not_mind_the_case_of_the_read() {
    let read = put_in(&genome(300, 10), SMRTBELL, 100).to_ascii_lowercase();
    let found = hits(&read);
    assert_eq!((found.len(), found[0].query), (1, (100, 145)));
}

#[test]
fn a_read_of_another_letter_than_acgt_next_to_the_adapter_changes_nothing() {
    let read = put_in(&[b"N".repeat(50), genome(200, 11)].concat(), SMRTBELL, 150);
    assert_eq!(hits(&read).len(), 1);
}

#[test]
fn reads_with_no_adapter_in_them_have_no_hits_whatever_they_are() {
    assert!(hits(b"").is_empty());
    assert!(hits(b"A").is_empty());
    assert!(hits(&[b'A'; 5000]).is_empty());
    assert!(hits(&[b'N'; 5000]).is_empty());
    assert!(hits(&b"GGA".repeat(3000)).is_empty());
    assert!(hits(&b"ACAAC".repeat(3000)).is_empty());
    assert!(hits(&genome(20_000, 12)).is_empty());
}

#[test]
fn a_part_of_the_adapter_at_the_end_of_a_read_is_not_a_hit_at_44() {
    let read = [genome(500, 13), SMRTBELL[..30].to_vec()].concat();
    assert!(hits(&read).is_empty());
    let found = search(&built_in_index(), &read, &with(30, 97.0));
    assert_eq!(found.len(), 1);
    assert_eq!(found[0].columns, 30);
}

#[test]
fn two_adapters_in_a_read_are_two_hits_in_the_order_of_the_read() {
    let first = put_in(&genome(600, 14), SMRTBELL, 100);
    let read = put_in(&first, &revcom(SMRTBELL), 400);
    let found = hits(&read);
    assert_eq!(found.len(), 2);
    assert_eq!((found[0].query, found[0].subject), ((100, 145), (1, 45)));
    assert_eq!((found[1].query, found[1].subject), ((400, 445), (45, 1)));
}

#[test]
fn the_adapter_and_its_reverse_complement_end_to_end_are_both_found() {
    let joined = [SMRTBELL.to_vec(), revcom(SMRTBELL)].concat();
    let found = hits(&put_in(&genome(500, 15), &joined, 200));
    assert_eq!(found.len(), 2);
    assert_eq!((found[0].query, found[1].query), ((200, 245), (245, 290)));
}

#[test]
fn the_same_adapter_twice_in_the_file_is_two_subjects_for_one_place() {
    let list = parse_adapters(
        ">a\nACGTTGCAAGGCTTAACCGGTT\n>b\nACGTTGCAAGGCTTAACCGGTT\n",
        "x",
    )
    .unwrap();
    let index = Index::new(&list);
    let read = put_in(&genome(300, 16), &list[0].seq, 100);
    let found = search(&index, &read, &with(22, 97.0));
    let names: Vec<&str> = found
        .iter()
        .map(|h| index.targets[h.target].name.as_str())
        .collect();
    assert_eq!(names, ["a", "b"]);
}

#[test]
fn the_seeds_find_every_place_that_can_pass_at_the_defaults_and_not_at_lower_identities() {
    assert_eq!(SEED, 11);
    assert!(seeding_is_complete(44, 97.0, 45));
    assert!(seeding_is_complete(44, 95.0, 45));
    // 44 columns with 4 not matching leave stretches of 8 at the longest
    assert!(!seeding_is_complete(44, 90.0, 45));
    // 20 columns with one error: two stretches of 10
    assert!(!seeding_is_complete(20, 95.0, 45));
    assert!(seeding_is_complete(20, 100.0, 45));
    assert!(!seeding_is_complete(5, 100.0, 45));
}

#[test]
fn adapters_are_checked_when_they_are_read() {
    assert!(parse_adapters("", "f").is_err());
    assert!(parse_adapters(">a\n", "f").is_err());
    assert!(parse_adapters(">a\nACGTACGTAC\n", "f")
        .unwrap_err()
        .contains("10 bases"));
    assert!(parse_adapters(">a\nACGTACGTACGTRACGT\n", "f")
        .unwrap_err()
        .contains("letter R"));
    let rna = parse_adapters(">a\nacguacguacgu\n>b\nTTTTGGGGCCCCAAAA\nTTTT\n", "f").unwrap();
    assert_eq!(rna[0].seq, b"ACGTACGTACGT");
    assert_eq!(rna[1].seq, b"TTTTGGGGCCCCAAAATTTT");
    let long = format!(">a\n{}\n", "A".repeat(1001));
    assert!(parse_adapters(&long, "f")
        .unwrap_err()
        .contains("1001 bases"));
}

#[test]
fn a_percent_typed_as_a_decimal_counts_exactly_where_it_is_met() {
    // 64.4 percent of 250 columns is 161 matches; in binary the product is a hair above 161, which asked for 162
    let o = with(250, 64.4);
    assert_eq!(o.matches_needed(250), 161);
    assert!(o.passes(250, 161));
    assert!(!o.passes(250, 160));
    // and the defaults: 97 percent of 45 is 43.65, of 44 is 42.68, of 100 is 97 exactly
    let o = Options::default();
    assert_eq!(
        (
            o.matches_needed(45),
            o.matches_needed(44),
            o.matches_needed(100)
        ),
        (44, 43, 97)
    );
    assert!(o.passes(44, 43) && !o.passes(44, 42) && o.passes(100, 97) && !o.passes(100, 96));
    // 100 percent is every column
    assert!(with(10, 100.0).passes(300, 300) && !with(10, 100.0).passes(300, 299));
}

#[test]
fn a_read_of_the_matches_that_are_needed_and_no_more_is_searched() {
    // 20 columns at 95 percent need 19 matches: a read of 19 bases (one missing, at 4, which leaves a run of 15 for a seed) holds such
    // a hit, and a read of 18 cannot
    let adapter = genome(20, 21);
    let index = Index::new(&[Adapter {
        name: "short".into(),
        seq: adapter.clone(),
    }]);
    let mut read = adapter;
    read.remove(4);
    assert_eq!(read.len(), 19);
    let found = search(&index, &read, &with(20, 95.0));
    assert_eq!(found.len(), 1);
    assert_eq!((found[0].columns, found[0].matches), (20, 19));
    assert!(search(&index, &read[..18], &with(20, 95.0)).is_empty());
}

#[test]
fn the_seeds_are_sure_when_a_pigeonhole_says_so_and_not_a_base_sooner() {
    // 22 columns at 95 percent may hold one column that is not a match: 21 matches in two runs, one of them 11 or more
    assert!(seeding_is_complete(22, 95.0, 45));
    // 21 columns hold 20 matches in two runs of 10
    assert!(!seeding_is_complete(21, 95.0, 45));
    // at 100 percent a hit of 11 columns is a seed itself
    assert!(seeding_is_complete(11, 100.0, 45));
    assert!(!seeding_is_complete(10, 100.0, 45));
}

#[test]
fn a_read_and_an_adapter_of_one_letter_do_not_hold_a_place_for_every_pair_of_positions() {
    let one_letter = |n: usize| {
        Index::new(&[Adapter {
            name: "a".into(),
            seq: vec![b'A'; n],
        }])
    };
    // 19,990 seeds in the read, 990 in the adapter: 20 million pairs, 20,979 different diagonals (-989 to 19,989)
    let found = candidates(&one_letter(1000), &vec![b'A'; 20_000]);
    assert_eq!(found.len(), 20_979);
    assert!(found.windows(2).all(|w| w[0] < w[1]));
    assert!(found.capacity() < 1_000_000, "{}", found.capacity());
    // the places that are kept are those that there are, when the repeated ones are taken out on the way
    let adapter: Vec<u8> = [vec![b'A'; 100], genome(60, 22)].concat();
    let index = Index::new(&[Adapter {
        name: "mixed".into(),
        seq: adapter.clone(),
    }]);
    let mut read = [
        genome(50, 23),
        vec![b'A'; 1500],
        genome(300, 24),
        adapter[60..].to_vec(),
        vec![b'A'; 700],
    ]
    .concat();
    // a letter that is not one of the four ends every seed that holds it, and the case of the letters is of no matter
    for at in (40..read.len()).step_by(37) {
        read[at] = if at % 2 == 0 { b'N' } else { b'R' };
    }
    read[600..1100].make_ascii_lowercase();
    let mut naive = std::collections::BTreeSet::new();
    for (t, target) in index.targets.iter().enumerate() {
        for i in 0..=read.len() - SEED {
            for j in 0..=target.seq.len() - SEED {
                if read[i..i + SEED].eq_ignore_ascii_case(&target.seq[j..j + SEED]) {
                    naive.insert((t as u32, i as i64 - j as i64));
                }
            }
        }
    }
    assert!(naive.len() > 1000);
    assert_eq!(
        candidates(&index, &read),
        naive.into_iter().collect::<Vec<_>>()
    );
}

#[test]
fn places_of_an_adapter_are_one_stretch_when_the_slack_holds_them_and_the_adapters_length_and_not_more(
) {
    let index = built_in_index();
    // an adapter of 45 bases at 97 percent: one gap column at most is a hit, so the slack is 2, and two more make 4
    let o = Options::default();
    let one = |found: &[(u32, i64)]| stretches(&index, found, 1000, &o);
    // 4 apart is one stretch that reaches 4 before the first and 45 + 4 past the last; 5 apart are two
    assert_eq!(one(&[(0, 100), (0, 104)]), [(0, 96, 153)]);
    assert_eq!(one(&[(0, 100), (0, 105)]), [(0, 96, 149), (0, 101, 154)]);
    // the two strands of an adapter are two targets, and never one stretch
    assert_eq!(one(&[(0, 100), (1, 100)]), [(0, 96, 149), (1, 96, 149)]);
    // 12 places 4 apart reach 44 from the first, which is within the length of the adapter, and a 13th at 48 is not
    let row: Vec<(u32, i64)> = (0..12).map(|k| (0, 100 + 4 * k)).collect();
    assert_eq!(one(&row), [(0, 96, 193)]);
    let longer: Vec<(u32, i64)> = (0..13).map(|k| (0, 100 + 4 * k)).collect();
    assert_eq!(one(&longer), [(0, 96, 193), (0, 144, 197)]);
    // the slack follows the identity: at 90 percent it is 5 and 2 more, so 7 apart is one stretch and 8 apart are two
    let loose = with(44, 90.0);
    assert_eq!(
        stretches(&index, &[(0, 100), (0, 107)], 1000, &loose),
        [(0, 93, 159)]
    );
    assert_eq!(
        stretches(&index, &[(0, 100), (0, 108)], 1000, &loose).len(),
        2
    );
    // a stretch is cut at the ends of the read, and one that is wholly before the read is none
    assert_eq!(stretches(&index, &[(0, 2), (0, 3)], 40, &o), [(0, 0, 40)]);
    assert_eq!(one(&[(0, -48)]), [(0, 0, 1)]);
    assert!(one(&[(0, -49)]).is_empty());
}

#[test]
fn two_stretches_that_reach_the_same_alignment_make_one_hit() {
    // an adapter that is a unit of 5 bases nine times over has a seed on a diagonal in every 5, which is further apart than the slack of
    // 4: a stretch for each. The read holds the adapter but for its first base, which is 44 columns on the diagonal `at`: the stretch of
    // that diagonal reaches it, and so does the next, 5 further on, which begins one base into it
    let list = parse_adapters(&format!(">p\n{}\n", "ACGTT".repeat(9)), "x").unwrap();
    let index = Index::new(&list);
    let o = Options::default();
    let read = [
        genome(199, 17),
        b"C".to_vec(),
        list[0].seq[1..].to_vec(),
        genome(100, 18),
    ]
    .concat();
    let several = stretches(&index, &candidates(&index, &read), read.len(), &o);
    assert!(several.len() >= 5, "{several:?}");
    let found = search(&index, &read, &o);
    let places: Vec<_> = found.iter().map(|h| (h.query, h.subject)).collect();
    assert_eq!(places, [((200, 244), (2, 45))]);
}
