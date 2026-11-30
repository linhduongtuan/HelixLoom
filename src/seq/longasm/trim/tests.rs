use super::*;
use crate::seq::longasm::overlap::Overlap;

#[test]
fn the_longest_covered_stretch_is_kept() {
    let stretches = vec![
        (100, 300),
        (250, 500),
        (700, 900),
        (880, 1500),
        (1800, 1900),
    ];
    assert_eq!(covered(2000, stretches, 0), Some((700, 1500)));
    assert_eq!(covered(2000, vec![(5, 9)], 0), Some((5, 9)));
    assert_eq!(covered(2000, Vec::new(), 50), None);
    // a stretch inside the one before does not draw its end back
    let nested = vec![(100, 800), (200, 300), (750, 900)];
    assert_eq!(covered(1000, nested, 0), Some((100, 900)));
}

#[test]
fn stretches_that_only_touch_are_two() {
    // an alignment that ends where the next begins covers no base over the join
    assert_eq!(
        covered(1000, vec![(0, 400), (400, 1000)], 0),
        Some((400, 1000))
    );
    assert_eq!(
        covered(1000, vec![(0, 401), (400, 1000)], 0),
        Some((0, 1000))
    );
}

#[test]
fn a_stretch_that_comes_within_the_slack_of_an_end_reaches_it() {
    assert_eq!(covered(1000, vec![(50, 950)], 50), Some((0, 1000)));
    assert_eq!(covered(1000, vec![(51, 949)], 50), Some((51, 949)));
    // the ends are reached before the lengths are compared: 440 bases lose to 400 that reach the end
    assert_eq!(
        covered(1000, vec![(100, 540), (550, 950)], 50),
        Some((550, 1000))
    );
}

fn read(name: &str, length: usize) -> Read {
    Read {
        name: name.into(),
        seq: (0..length).map(|i| b"ACGT"[i % 4]).collect(),
        qual: (0..length).map(|i| (i % 40) as u8).collect(),
    }
}

fn overlap(
    a: usize,
    b: usize,
    rev: bool,
    af: (usize, usize),
    bf: (usize, usize),
    identity: f64,
) -> Overlap {
    Overlap {
        a,
        b,
        rev,
        a_from: af.0,
        a_to: af.1,
        b_from: bf.0,
        b_to: bf.1,
        identity,
    }
}

#[test]
fn reads_are_cut_to_what_good_overlaps_cover_on_both_sides_of_each() {
    let reads = vec![read("a", 1000), read("b", 1000), read("c", 600)];
    let overlaps = vec![
        // a's last 700 against b's first 700, b turned round: on b as it is written that is its last 700
        overlap(0, 1, true, (300, 1000), (0, 700), 0.95),
        // too poor to count
        overlap(0, 2, false, (0, 600), (0, 600), 0.89),
    ];
    let p = Params {
        max_overhang: 20,
        ..Params::default()
    };
    let (kept, trimmed, dropped) = trim(&reads, &overlaps, &p);
    assert_eq!((trimmed, dropped), (2, 1));
    assert_eq!(kept.len(), 2);
    assert_eq!(kept[0].name, "a");
    assert_eq!(kept[0].seq, reads[0].seq[300..1000]);
    assert_eq!(kept[0].qual, reads[0].qual[300..1000]);
    assert_eq!(kept[1].seq, reads[1].seq[300..1000]);
    assert_eq!(kept[1].qual, reads[1].qual[300..1000]);
}

#[test]
fn a_read_that_is_covered_whole_stays_as_it_is_and_one_without_qualities_stays_without() {
    let mut reads = vec![read("a", 800), read("b", 800)];
    reads[1].qual.clear();
    let overlaps = vec![overlap(0, 1, false, (10, 795), (3, 790), 0.99)];
    let p = Params {
        max_overhang: 20,
        ..Params::default()
    };
    let (kept, trimmed, dropped) = trim(&reads, &overlaps, &p);
    assert_eq!((trimmed, dropped), (0, 0));
    assert_eq!(kept, reads);
}
