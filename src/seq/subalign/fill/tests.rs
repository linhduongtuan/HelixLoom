use super::*;
use crate::seq::minimap::sim::genome;
use crate::seq::subalign::index::Index;
use crate::seq::subalign::vote::{candidates, Rules};

fn index_of(g: &[u8]) -> Index {
    Index::build(vec![("t".to_string(), g.to_vec())], 24).unwrap()
}

/// The alignment of the best candidate of a read on a genome.
fn aligned(g: &[u8], read: &[u8], qual: &[u8]) -> Alignment {
    let index = index_of(g);
    let found = candidates(&index, read, &Rules::default());
    fill(&index, read, qual, &found[0], Rules::default().max_indel).expect("aligned")
}

fn text(a: &Alignment) -> String {
    crate::seq::variants::sam::cigar_text(&a.cigar)
}

/// Another base than `b`.
fn other(b: u8) -> u8 {
    match b {
        b'A' => b'C',
        b'C' => b'G',
        b'G' => b'T',
        _ => b'A',
    }
}

#[test]
fn an_exact_read_is_matched_whole_with_the_highest_score() {
    let g = genome(2000, 21);
    let a = aligned(&g, &g[300..400], &[]);
    assert_eq!((a.target, a.pos, text(&a)), (0, 300, "100M".to_string()));
    assert_eq!((a.mismatches, a.inserted, a.deleted), (0, 0, 0));
    assert!((a.score - 200.0).abs() < 1e-9);
}

#[test]
fn the_score_is_that_of_the_papers_formula() {
    let g = genome(2000, 22);
    let mut read = g[500..600].to_vec();
    read[40] = other(read[40]);
    // without qualities every base counts one: 100 + (99 - 1)
    let a = aligned(&g, &read, &[]);
    assert_eq!((text(&a), a.mismatches), ("100M".to_string(), 1));
    assert!((a.score - 198.0).abs() < 1e-9, "{}", a.score);
    // with them, a base counts the chance that it is right: 99 of 20 (0.99) and the wrong one of 10 (0.9)
    let mut qual = vec![20u8; 100];
    qual[40] = 10;
    let a = aligned(&g, &read, &qual);
    let want = 100.0 + (99.0 * 0.99 - 0.9);
    assert!((a.score - want).abs() < 1e-9, "{} {want}", a.score);
}

#[test]
fn a_deletion_between_subreads_is_one_gap_where_the_bases_fit() {
    let g = genome(2000, 23);
    let read = [&g[600..647], &g[651..704]].concat();
    let a = aligned(&g, &read, &[]);
    assert_eq!(
        (a.pos, a.deleted, a.mismatches, a.inserted),
        (600, 4, 0, 0),
        "{}",
        text(&a)
    );
    assert_eq!(a.cigar.len(), 3, "{}", text(&a));
    assert_eq!(a.cigar[1], ('D', 4));
    // the gap is at the place of the deletion, give or take bases that repeat there
    assert!(a.cigar[0].1.abs_diff(47) <= 3, "{}", text(&a));
}

#[test]
fn an_insertion_between_subreads_is_one_gap_and_its_bases_count_as_matched() {
    let g = genome(2000, 24);
    let read = [&g[700..748], b"GGGG", &g[748..796]].concat();
    let a = aligned(&g, &read, &[]);
    assert_eq!(
        (a.pos, a.inserted, a.mismatches, a.deleted),
        (700, 4, 0, 0),
        "{}",
        text(&a)
    );
    assert_eq!(a.cigar[1], ('I', 4));
    assert!((a.score - 200.0).abs() < 1e-9);
    assert_eq!(
        a.cigar
            .iter()
            .filter(|c| c.0 != 'D')
            .map(|c| c.1)
            .sum::<usize>(),
        100
    );
}

#[test]
fn an_indel_near_an_end_where_no_subread_reaches_past_it_is_found() {
    let g = genome(2000, 25);
    // a deletion of 3 bases eight bases before the end, and an insertion of 3 eight bases after the start
    let late = [&g[900..992], &g[995..1003]].concat();
    let a = aligned(&g, &late, &[]);
    assert_eq!((a.deleted, a.mismatches), (3, 0), "{}", text(&a));
    let early = [&g[1200..1208], b"TTT", &g[1208..1297]].concat();
    let a = aligned(&g, &early, &[]);
    assert_eq!(a.pos, 1200, "{}", text(&a));
    assert!(a.inserted == 3 && a.mismatches <= 1, "{}", text(&a));
    // and the other way round: an insertion near the end, a deletion near the start
    let late = [&g[900..986], b"CCC", &g[986..997]].concat();
    let a = aligned(&g, &late, &[]);
    assert!(a.inserted == 3 && a.mismatches <= 1, "{}", text(&a));
    let early = [&g[1200..1208], &g[1211..1303]].concat();
    let a = aligned(&g, &early, &[]);
    assert_eq!(
        (a.pos, a.deleted, a.mismatches),
        (1200, 3, 0),
        "{}",
        text(&a)
    );
}

#[test]
fn wrong_bases_near_an_end_are_mismatches_and_no_gap() {
    let g = genome(2000, 26);
    for places in [&[97][..], &[1][..], &[96, 98][..], &[2, 3][..]] {
        let mut read = g[1500..1600].to_vec();
        for &i in places {
            read[i] = other(read[i]);
        }
        let a = aligned(&g, &read, &[]);
        assert_eq!(
            (text(&a), a.mismatches),
            ("100M".to_string(), places.len()),
            "{places:?}"
        );
    }
}

#[test]
fn bases_beyond_either_end_of_the_target_are_clipped() {
    let g = genome(500, 27);
    let before = [&genome(7, 28)[..], &g[..93]].concat();
    let a = aligned(&g, &before, &[]);
    assert_eq!((a.pos, text(&a)), (0, "7S93M".to_string()));
    let after = [&g[410..], &genome(10, 29)[..]].concat();
    let a = aligned(&g, &after, &[]);
    assert_eq!((a.pos, text(&a)), (410, "90M10S".to_string()));
    // the clipped bases count nothing in the score
    assert!((a.score - 190.0).abs() < 1e-9, "{}", a.score);
}

#[test]
fn the_cigar_uses_each_base_of_the_read_once_and_matches_what_it_says() {
    // many reads with substitutions and an indel: whatever is chosen must add up
    let g = genome(5000, 30);
    let index = index_of(&g);
    let mut random = crate::seq::minimap::sim::Rng::new(31);
    for trial in 0..300 {
        let start = 10 + random.below(4800);
        let gap = 1 + random.below(5);
        let at = 5 + random.below(90);
        let mut read = if trial % 2 == 0 {
            [
                &g[start..start + at],
                &g[start + at + gap..start + 100 + gap],
            ]
            .concat()
        } else {
            let extra = genome(gap, trial);
            [
                &g[start..start + at],
                &extra,
                &g[start + at..start + 100 - gap],
            ]
            .concat()
        };
        for _ in 0..random.below(3) {
            let i = random.below(read.len());
            read[i] = other(read[i]);
        }
        let found = candidates(&index, &read, &Rules::default());
        let Some(first) = found.first() else { continue };
        let a = fill(&index, &read, &[], first, 5).unwrap();
        let (mut at, mut i, mut wrong, mut inserted, mut deleted) = (a.pos, 0, 0, 0, 0);
        for &(op, n) in &a.cigar {
            match op {
                'M' => {
                    wrong += (0..n).filter(|&k| read[i + k] != g[at + k]).count();
                    at += n;
                    i += n;
                }
                'I' => {
                    inserted += n;
                    i += n;
                }
                'D' => {
                    deleted += n;
                    at += n;
                }
                'S' => i += n,
                other => panic!("{other} in {}", text(&a)),
            }
            assert!(n > 0);
        }
        assert_eq!(i, read.len(), "trial {trial}: {}", text(&a));
        assert_eq!(
            (wrong, inserted, deleted),
            (a.mismatches, a.inserted, a.deleted),
            "trial {trial}: {}",
            text(&a)
        );
        // no two runs of one letter side by side, and none begins or ends with a gap
        assert!(a.cigar.windows(2).all(|w| w[0].0 != w[1].0), "{}", text(&a));
        let ends = [a.cigar[0].0, a.cigar[a.cigar.len() - 1].0];
        assert!(!ends.contains(&'D') && !ends.contains(&'I'), "{}", text(&a));
    }
}
