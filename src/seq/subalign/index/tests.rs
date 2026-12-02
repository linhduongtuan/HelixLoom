use super::*;
use crate::seq::minimap::sim::genome;

fn named(set: &[&[u8]]) -> Vec<(String, Vec<u8>)> {
    set.iter()
        .enumerate()
        .map(|(i, s)| (format!("t{i}"), s.to_vec()))
        .collect()
}

#[test]
fn sixteen_bases_are_a_number_of_two_bits_each_and_other_letters_none() {
    assert_eq!(encode(b"AAAAAAAAAAAAAAAA"), Some(0));
    assert_eq!(encode(b"AAAAAAAAAAAAAAAC"), Some(1));
    assert_eq!(encode(b"CAAAAAAAAAAAAAAA"), Some(1 << 30));
    assert_eq!(encode(b"TTTTTTTTTTTTTTTT"), Some(u32::MAX));
    assert_eq!(encode(b"ACGTacgtACGTACGT"), encode(b"ACGTACGTACGTACGT"));
    assert_eq!(encode(b"ACGTACGTNCGTACGT"), None);
    assert_eq!(encode(b"ACGT"), None);
}

#[test]
fn every_third_stretch_of_each_target_is_indexed_and_found_again() {
    let (a, b) = (genome(100, 1), genome(50, 2));
    let index = Index::build(named(&[&a, &b]), 24).unwrap();
    for (t, seq) in [&a, &b].into_iter().enumerate() {
        for at in 0..seq.len() - 15 {
            let found: Vec<(usize, usize)> = index
                .hits(encode(&seq[at..at + 16]).unwrap())
                .map(|g| index.locate(g))
                .collect();
            // only the stretches that start at every third base are in the index
            let expected = if at % 3 == 0 { vec![(t, at)] } else { vec![] };
            assert_eq!(found, expected, "target {t} at {at}");
        }
    }
    assert_eq!(
        index.targets(),
        [("t0".to_string(), 100), ("t1".to_string(), 50)]
    );
    assert_eq!(index.sequence(1), &b[..]);
    // the last base of the first target and the first of the second
    assert_eq!((index.locate(99), index.locate(100)), ((0, 99), (1, 0)));
}

#[test]
fn a_stretch_that_occurs_more_often_than_allowed_is_not_looked_up() {
    // one stretch four times, at places 0, 30, 61 and 91: two of them start at a third base
    let unit = genome(16, 3);
    let filler = |seed| genome(14, seed);
    let seq = [
        &unit[..],
        &filler(4),
        &unit,
        &filler(5),
        b"A",
        &unit,
        &filler(6),
        &unit,
    ]
    .concat();
    let looked_up = |most: usize| {
        Index::build(named(&[&seq]), most)
            .unwrap()
            .hits(encode(&unit).unwrap())
            .count()
    };
    // all four places count, and the two that are indexed are given
    assert_eq!(looked_up(4), 2);
    assert_eq!(looked_up(3), 0);
}

#[test]
fn small_letters_and_short_targets_are_taken_and_nothing_at_all_is_refused() {
    let g = genome(40, 7);
    let small = g.to_ascii_lowercase();
    let index = Index::build(named(&[&small, b"ACGTACGT"]), 24).unwrap();
    assert_eq!(index.sequence(0), &g[..]);
    assert_eq!(index.hits(encode(&g[3..19]).unwrap()).count(), 1);
    assert!(Index::build(Vec::new(), 24).is_err_and(|e| e.contains("reference")));
    assert!(Index::build(named(&[b"ACGT"]), 0).is_err_and(|e| e.contains("-f")));
}

#[test]
fn a_letter_that_is_no_base_breaks_the_stretches_that_would_hold_it() {
    let g = genome(60, 8);
    let mut with = g.clone();
    with[20] = b'N';
    let index = Index::build(named(&[&with]), 24).unwrap();
    for at in (0..60 - 15).step_by(3) {
        let found = index.hits(encode(&g[at..at + 16]).unwrap()).count();
        // the stretches from 5 to 20 hold the letter
        let holds = (5..=20).contains(&at);
        assert_eq!(found, usize::from(!holds), "{at}");
    }
    // nor is a stretch made of the bases on both sides of the letter, as if it were not there
    let joined = [&g[..20], &g[21..]].concat();
    for j in 5..=19 {
        let number = encode(&joined[j..j + 16]).unwrap();
        assert_eq!(index.hits(number).count(), 0, "{j}");
    }
}
