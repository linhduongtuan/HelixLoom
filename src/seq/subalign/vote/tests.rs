use super::*;
use crate::seq::minimap::sim::genome;
use crate::seq::subalign::index::Index;

fn index_of(set: &[&[u8]]) -> Index {
    Index::build(
        set.iter()
            .enumerate()
            .map(|(i, s)| (format!("t{i}"), s.to_vec()))
            .collect(),
        24,
    )
    .unwrap()
}

#[test]
fn ten_places_of_a_read_are_taken_three_times_one_base_apart() {
    let found = offsets(100, 10);
    assert_eq!(found.len(), 30);
    // ten equally spaced places over 100 - 16 - 2 bases, each taken from there and one and two bases on
    for slot in 0..10 {
        let mine: Vec<usize> = found.iter().filter(|o| o.0 == slot).map(|o| o.1).collect();
        assert_eq!(mine, [slot * 82 / 9, slot * 82 / 9 + 1, slot * 82 / 9 + 2]);
    }
    // the last subread ends with the read
    assert_eq!(found.iter().map(|o| o.1).max(), Some(84));
}

#[test]
fn a_short_read_has_fewer_places_so_that_no_offset_is_taken_twice() {
    // 30 bases: 30 - 18 = 12 apart hold five places three bases from each other
    let found = offsets(30, 10);
    let taken: Vec<usize> = found.iter().map(|o| o.1).collect();
    assert_eq!(taken, (0..15).collect::<Vec<_>>());
    assert_eq!(found.iter().map(|o| o.0).max(), Some(4));
    // 20 bases hold one place
    assert_eq!(offsets(20, 10), [(0, 0), (0, 1), (0, 2)]);
    // 16 and 17 bases: one place, and only the offsets that fit; 15: none
    assert_eq!(offsets(16, 10), [(0, 0)]);
    assert_eq!(offsets(17, 10), [(0, 0), (0, 1)]);
    assert!(offsets(15, 10).is_empty());
    assert_eq!(offsets(100, 1), [(0, 0), (0, 1), (0, 2)]);
    for length in 16..200 {
        let mut taken: Vec<usize> = offsets(length, 10).iter().map(|o| o.1).collect();
        let all = taken.len();
        taken.sort_unstable();
        taken.dedup();
        assert_eq!(taken.len(), all, "{length}");
        assert!(taken.iter().all(|o| o + 16 <= length), "{length}");
    }
}

#[test]
fn every_place_of_an_exact_read_votes_for_where_it_came_from() {
    let g = genome(3000, 11);
    let index = index_of(&[&g]);
    for start in [700, 701, 702] {
        let read = &g[start..start + 100];
        let found = candidates(&index, read, &Rules::default());
        let best = &found[0];
        assert_eq!((best.votes, best.target), (10, 0), "{start}");
        assert!(best.anchors.iter().all(|a| a.location == start as i64));
        // every base from the first subread to the end of the last is covered
        assert!(best.covered > 90, "{}", best.covered);
        assert_eq!(found.len(), 1);
    }
}

#[test]
fn a_deletion_leaves_votes_on_both_sides_for_places_that_far_apart() {
    let g = genome(3000, 12);
    let index = index_of(&[&g]);
    let read = [&g[500..550], &g[553..603]].concat();
    let together = candidates(&index, &read, &Rules::default());
    let best = &together[0];
    assert!(best.votes >= 7, "{}", best.votes);
    let mut places: Vec<i64> = best.anchors.iter().map(|a| a.location).collect();
    places.sort_unstable();
    places.dedup();
    assert_eq!(places, [500, 503]);
    // an indel over the limit: the two sides are two places, each with fewer votes
    let strict = Rules {
        max_indel: 2,
        ..Rules::default()
    };
    let apart = candidates(&index, &read, &strict);
    assert_eq!(apart.len(), 2, "{apart:?}");
    assert!(apart.iter().all(|c| c.votes < best.votes));
    // a limit of exactly the length keeps them together
    let exact = Rules {
        max_indel: 3,
        ..Rules::default()
    };
    assert_eq!(candidates(&index, &read, &exact)[0].votes, best.votes);
}

#[test]
fn places_that_fewer_subreads_vote_for_than_asked_are_not_given() {
    let g = genome(3000, 13);
    let index = index_of(&[&g]);
    // 100 bases of which only the first 40 are from the genome
    let read = [&g[900..940], &genome(60, 14)].concat();
    let found = candidates(&index, &read, &Rules::default());
    assert_eq!(found.len(), 1);
    let votes = found[0].votes;
    assert!((2..=4).contains(&votes), "{votes}");
    let rules = |min_votes| Rules {
        min_votes,
        ..Rules::default()
    };
    assert_eq!(candidates(&index, &read, &rules(votes)).len(), 1);
    assert!(candidates(&index, &read, &rules(votes + 1)).is_empty());
    assert!(candidates(&index, &genome(100, 15), &Rules::default()).is_empty());
}

#[test]
fn a_stretch_that_is_twice_in_the_reference_gives_two_places_of_the_same_weight_best_first() {
    let (a, copy, b) = (genome(800, 16), genome(300, 17), genome(800, 18));
    let g = [&a[..], &copy, &b, &copy].concat();
    let index = index_of(&[&g]);
    let found = candidates(&index, &copy[100..200], &Rules::default());
    assert_eq!(found.len(), 2, "{found:?}");
    assert_eq!((found[0].votes, found[1].votes), (10, 10));
    let mut places: Vec<i64> = found.iter().map(|c| c.anchors[0].location).collect();
    places.sort_unstable();
    assert_eq!(places, [900, 2000]);
    // a read that runs out of the copy into what follows one of them gets more votes there
    let read = &g[1050..1150];
    let found = candidates(&index, read, &Rules::default());
    assert_eq!(found[0].anchors[0].location, 1050);
    assert!(found[0].votes > found.get(1).map_or(0, |c| c.votes));
}

#[test]
fn votes_do_not_join_across_two_targets() {
    // the end of one target and the beginning of the next lie next to each other in the index
    let (a, b) = (genome(300, 19), genome(300, 20));
    let index = index_of(&[&a, &b]);
    let read = [&a[250..300], &b[..50]].concat();
    for c in candidates(&index, &read, &Rules::default()) {
        assert!(c.votes <= 5, "{c:?}");
        // every subread lies inside the target of its candidate
        assert!(c.anchors.iter().all(|x| {
            let at = x.location + x.offset as i64;
            at >= 0 && at + 16 <= 300
        }));
    }
}

#[test]
fn a_place_found_several_times_in_a_window_votes_once_and_no_finding_is_in_two_candidates() {
    // thirty As: five indexed stretches of As, three bases apart, all within the longest indel of one another
    let (left, right) = (genome(300, 21), genome(300, 22));
    let g = [&left[..], b"G", &b"A".repeat(30), b"G", &right].concat();
    let index = index_of(&[&g]);
    let found = candidates(&index, &b"A".repeat(45), &Rules::default());
    assert!(!found.is_empty());
    for c in &found {
        assert!(c.votes <= 10, "{c:?}");
    }
    let mut all: Vec<(usize, i64)> = found
        .iter()
        .flat_map(|c| c.anchors.iter().map(|a| (a.offset, a.location)))
        .collect();
    let given = all.len();
    all.sort_unstable();
    all.dedup();
    assert_eq!(all.len(), given);
}

#[test]
fn identical_targets_each_give_a_candidate_in_the_order_of_the_targets() {
    let g = genome(500, 23);
    let index = index_of(&[&g, &g]);
    let found = candidates(&index, &g[100..200], &Rules::default());
    let told: Vec<(usize, usize)> = found.iter().map(|c| (c.target, c.votes)).collect();
    assert_eq!(told, [(0, 10), (1, 10)]);
}

#[test]
fn the_bases_covered_run_from_the_first_subread_to_the_end_of_the_last_each_counted_once() {
    let g = genome(2000, 24);
    let index = index_of(&[&g]);
    // the ten places begin 9 bases apart (0, 9, ... 72, 82) and cover 16 each: 0 to 98
    let found = candidates(&index, &g[500..600], &Rules::default());
    assert_eq!(found[0].covered, 98);
    // a read of 60 bases: places 0, 4, 9, ... 42 (the last at 42) cover 0 to 58
    let found = candidates(&index, &g[500..560], &Rules::default());
    assert_eq!(found[0].covered, 58);
}

#[test]
fn targets_are_taken_one_at_a_time_though_their_places_lie_between_each_other() {
    // the second target is the first with a base in front: the read's places lie at 500 and 503 in one and 501 and 504 in the other
    let g = genome(1000, 25);
    let shifted = [b"A", &g[..]].concat();
    let index = index_of(&[&g, &shifted]);
    let read = [&g[500..550], &g[553..603]].concat();
    let found = candidates(&index, &read, &Rules::default());
    assert_eq!(found.len(), 2, "{found:?}");
    assert!(found.iter().all(|c| c.votes >= 7), "{found:?}");
    assert_eq!(found.iter().map(|c| c.target).collect::<Vec<_>>(), [0, 1]);
}

#[test]
fn the_anchors_of_a_candidate_are_in_the_order_of_the_read() {
    // an insertion: the second half of the read lies at a smaller location than the first
    let g = genome(1000, 26);
    let index = index_of(&[&g]);
    let read = [&g[500..550], b"TGC", &g[550..600]].concat();
    let found = candidates(&index, &read, &Rules::default());
    assert_eq!(found.len(), 1, "{found:?}");
    let places: Vec<(usize, i64)> = found[0]
        .anchors
        .iter()
        .map(|a| (a.offset, a.location))
        .collect();
    assert!(places.windows(2).all(|w| w[0].0 <= w[1].0), "{places:?}");
    assert!(
        places.first().unwrap().1 > places.last().unwrap().1,
        "{places:?}"
    );
}
