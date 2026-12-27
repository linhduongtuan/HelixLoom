use super::*;
use crate::seq::minimap::sim::{genome, noisy, Rng};

/// The edit distance by the whole table.
fn distance(a: &[u8], b: &[u8]) -> usize {
    let mut row: Vec<usize> = (0..=b.len()).collect();
    for (i, x) in a.iter().enumerate() {
        let mut diagonal = row[0];
        row[0] = i + 1;
        for (j, y) in b.iter().enumerate() {
            let best = (diagonal + usize::from(x != y))
                .min(row[j] + 1)
                .min(row[j + 1] + 1);
            diagonal = row[j + 1];
            row[j + 1] = best;
        }
    }
    row[b.len()]
}

#[test]
fn the_band_of_the_table_gives_the_answer_of_the_whole_table() {
    let mut r = Rng::new(7);
    for seed in 0..300 {
        let a = genome(r.below(60), seed);
        let b = if seed % 3 == 0 {
            genome(r.below(60), seed + 1000)
        } else {
            noisy(&a, 0.1, 0.1, 0.1, &mut r)
        };
        let longer = a.len().max(b.len());
        if longer == 0 {
            continue;
        }
        let similarity = 1.0 - distance(&a, &b) as f64 / longer as f64;
        for need in [0.1, 0.5, 0.75, 0.9, 1.0, similarity] {
            assert_eq!(
                edit_similar(&a, &b, need).unwrap(),
                similarity >= need - 1e-9,
                "seed {seed}, need {need}"
            );
        }
    }
}

#[test]
fn a_pair_of_sequences_too_long_to_compare_is_refused_and_not_tried() {
    let (a, b) = (genome(100_000, 3), genome(100_000, 4));
    let said = edit_similar(&a, &b, 0.5).unwrap_err();
    assert!(said.contains("100000 and 100000 bases"), "{said}");
    // the same length of sequence is fine when the two are nearly equal
    let mut c = a.clone();
    c[500] = if c[500] == b'A' { b'C' } else { b'A' };
    assert!(edit_similar(&a, &c, 0.9).unwrap());
}

#[test]
fn jaccard_counts_each_k_mer_as_often_as_it_is_there() {
    // AA three times against AA once and AC once: one shared of four
    let share = jaccard(&kmers(b"AAAA", 2), &kmers(b"AAC", 2));
    assert!((share - 0.25).abs() < 1e-12, "{share}");
    // letters that are no base are passed over, and case does not count
    assert_eq!(kmers(b"acNNgt", 3), kmers(b"ACGT", 3));
    assert_eq!(jaccard(&kmers(b"AC", 3), &kmers(b"GGGG", 3)), 1.0);
    assert_eq!(kmers(&genome(100, 5), 31).len(), 70);
}
