//! The rules one at a time, on cases worked out by hand or made so that the answer is plain.

use super::*;
use crate::seq::minimap::sim::genome;

mod command;
mod whole;

/// A read with one quality at every base.
fn read(name: &str, bases: &[u8], quality: u8) -> FastqRead {
    FastqRead {
        name: name.to_string(),
        seq: bases.to_vec(),
        qual: vec![quality; bases.len()],
    }
}

fn run(reads: &[FastqRead], o: &Options) -> Clustering {
    cluster(reads, o).unwrap()
}

fn ont() -> Options {
    Options {
        k: ONT.0,
        w: ONT.1,
        ..Options::default()
    }
}

#[test]
fn a_run_of_one_base_becomes_one_base_with_its_best_quality() {
    let (bases, quality) = compress(b"GCCTGGG", &[10, 5, 30, 7, 3, 40, 2]);
    assert_eq!(bases, b"GCTG");
    assert_eq!(quality, [10, 30, 7, 40]);
    assert_eq!(compress(b"", &[]), (Vec::new(), Vec::new()));
}

#[test]
fn the_expected_number_of_right_kmers_is_the_sum_of_the_products() {
    // quality 0 is surely wrong, 10 wrong once in ten
    let expected = expected_right(&[0, 10, 10, 10], 2);
    assert!((expected - 1.62).abs() < 1e-12, "{expected}");
    assert_eq!(expected_right(&[40], 2), 0.0);
}

#[test]
fn the_minimizers_of_the_worked_example_and_of_the_odd_cases() {
    // AC = 1, CC = 5, AT = 3
    assert_eq!(minimizers(b"ACGCCGATC", 2, 4), [(1, 0), (5, 3), (3, 6)]);
    // of two equal k-mers in a window the left one
    assert_eq!(minimizers(b"ACGACG", 2, 4), [(1, 0), (1, 3)]);
    // fewer k-mers than a window holds are one window; fewer bases than k, none
    assert_eq!(minimizers(b"GCA", 2, 10), [(4, 1)]);
    assert!(minimizers(b"A", 2, 4).is_empty());
    assert!(minimizers(b"", 13, 20).is_empty());
    assert_eq!(minimizers(&[b'T'; 40], 32, 32), [(u64::MAX, 0)]);
}

#[test]
fn a_stretch_without_shared_minimizers_counts_when_errors_explain_it() {
    let places: Vec<(u64, usize)> = (0..5).map(|n| (n as u64, n * 10)).collect();
    let share = |found: &[usize], missed, least| shared_fraction(&places, found, 50, missed, least);
    assert_eq!(share(&[0, 1, 2, 3, 4], 0.5, 0.1), 1.0);
    // three lost in a row: 0.125 is more than 0.1 and not more than 0.2
    assert_eq!(share(&[0, 4], 0.5, 0.1), 1.0);
    assert_eq!(share(&[0, 4], 0.5, 0.2), 0.2);
    // the stretches at the two ends are judged alike
    assert_eq!(share(&[3, 4], 0.3, 0.1), 0.4);
    assert_eq!(share(&[0], 0.5, 0.1), 0.0);
    assert_eq!(share(&[1], 0.5, 0.2), 0.2);
}

#[test]
fn clusters_are_tried_from_the_most_shared_to_the_share_and_number_asked_for() {
    let candidates = |counts: &[(usize, usize)]| -> Vec<(usize, Vec<usize>)> {
        counts.iter().map(|&(c, n)| (c, (0..n).collect())).collect()
    };
    let tried = |counts: &[(usize, usize)], o: &Options| {
        let mut seen = Vec::new();
        let none = first_that_passes(&candidates(counts), o, |c, _| {
            seen.push(c);
            false
        });
        assert_eq!(none, None);
        seen
    };
    let o = Options::default();
    // 8 of 10 is within 0.8, 7 is not
    assert_eq!(tried(&[(3, 10), (1, 8), (0, 7)], &o), [3, 1]);
    // 5 shared are enough, 4 are not
    assert_eq!(tried(&[(2, 5), (4, 4)], &o), [2]);
    assert!(tried(&[(2, 4)], &o).is_empty());
    assert!(tried(&[], &o).is_empty());
    let second = first_that_passes(&candidates(&[(3, 10), (1, 9)]), &o, |c, _| c == 1);
    assert_eq!(second, Some(1));
}

#[test]
fn representatives_come_by_what_they_share_and_the_older_first_among_equals() {
    let index = HashMap::from([(7, vec![2, 0]), (8, vec![1]), (9, vec![1, 2, 0])]);
    let found = candidates(&index, &[(7, 0), (8, 5), (9, 9), (9, 12), (6, 20)]);
    assert_eq!(
        found,
        [(0, vec![0, 2, 3]), (1, vec![1, 2, 3]), (2, vec![0, 2, 3])]
    );
}

#[test]
fn the_share_of_lost_minimizers_grows_with_the_errors() {
    let mut table = table::Table::new(13, 20);
    let (low, middle, high) = (
        table.get(0.01, 0.01),
        table.get(0.05, 0.05),
        table.get(0.12, 0.12),
    );
    assert!(
        0.1 < low && low < middle && middle < high && high < 1.0,
        "{low} {middle} {high}"
    );
    // of a k-mer of 13 about a quarter has an error in one of two reads of 99 %
    assert!(low < 0.4 && high > 0.85, "{low} {high}");
    // rates are taken in whole percent, 1 at the least; the same number every time
    assert_eq!(table.get(0.0001, 0.0001), low);
    assert_eq!(table::Table::new(13, 20).get(0.0503, 0.049), middle);
}

#[test]
fn reads_are_taken_best_first_and_clusters_are_listed_largest_first() {
    let (a, b, c) = (genome(600, 1), genome(600, 2), genome(600, 3));
    let reads = [
        read("a-low", &a, 15),
        read("b-1", &b, 25),
        read("c-1", &c, 22),
        read("a-best", &a, 40),
        read("a-middle", &a, 30),
        read("b-2", &b, 24),
        read("c-2", &c, 21),
        read("b-3", &b, 23),
    ];
    let done = run(&reads, &ont());
    // b has three reads and so do a: a was founded first (its best read is the best of all); c, with two, is last
    assert_eq!(
        done.clusters,
        [vec![3, 4, 0], vec![1, 5, 7], vec![2, 6]],
        "representative first, then by score; equal sizes in the order of founding"
    );
    assert_eq!(done.by_minimizers, 5);
    assert_eq!(done.by_alignment, 0);
    // the larger comes first even when it was founded last
    let done = run(&reads[..4], &ont());
    assert_eq!(done.clusters, [vec![3, 0], vec![1], vec![2]]);
}

#[test]
fn homopolymer_lengths_do_not_matter_to_the_minimizers() {
    let whole = genome(500, 4);
    // the same with every base said two or three times
    let stretched: Vec<u8> = whole
        .iter()
        .enumerate()
        .flat_map(|(i, &b)| std::iter::repeat_n(b, 2 + i % 2))
        .collect();
    let reads = [read("one", &whole, 40), read("many", &stretched, 20)];
    let done = run(&reads, &ont());
    assert_eq!(done.clusters.len(), 1);
    assert_eq!(done.by_minimizers, 1);
}

#[test]
fn half_a_read_of_another_gene_is_judged_by_the_two_thresholds() {
    let (a, other) = (genome(900, 5), genome(900, 6));
    let mut half = a[..400].to_vec();
    half.extend_from_slice(&other[..400]);
    let reads = [read("rep", &a, 40), read("half", &half, 30)];
    // the minimizers cover about half: too little for 0.7, and the windows of the alignment are about half good: enough for 0.4
    let done = run(&reads, &ont());
    assert_eq!((done.by_minimizers, done.by_alignment), (0, 1));
    let strict = Options {
        aligned_threshold: 0.7,
        ..ont()
    };
    assert_eq!(run(&reads, &strict).clusters.len(), 2);
    let loose = Options {
        mapped_threshold: 0.4,
        ..ont()
    };
    assert_eq!(run(&reads, &loose).by_minimizers, 1);
}

#[test]
fn a_read_that_shares_few_minimizers_is_aligned() {
    let a = genome(900, 7);
    let reads = [read("rep", &a, 40), read("piece", &a[300..360], 30)];
    let done = run(&reads, &ont());
    assert_eq!((done.by_minimizers, done.by_alignment), (0, 1));
    let few = Options {
        min_shared: 1,
        ..ont()
    };
    assert_eq!(run(&reads, &few).by_minimizers, 1);
}

#[test]
fn the_oldest_of_equally_shared_clusters_that_aligns_takes_the_read() {
    // twenty clusters: the 11th and 12th align well, the 3rd is too long to align, the others are at the threshold
    let tied: Vec<usize> = (100..120).collect();
    let share = |c| match c {
        102 => None,
        110 | 111 => Some(0.9),
        _ => Some(0.4),
    };
    assert_eq!(first_that_aligns(&tied, 0.4, share), (Some(110), 1));
    assert_eq!(first_that_aligns(&tied, 0.9, share), (None, 1));
    assert_eq!(first_that_aligns(&tied, 0.3, share), (Some(100), 1));
    assert_eq!(first_that_aligns(&[], 0.4, share), (None, 0));
}

#[test]
fn short_empty_and_odd_reads_are_clusters_of_their_own_or_read_as_a() {
    let a = genome(400, 12);
    let mut odd = a.clone();
    odd[10] = b'N';
    odd[200] = b'R';
    let rna: Vec<u8> = a
        .iter()
        .map(|&b| if b == b'T' { b'U' } else { b })
        .collect();
    let reads = [
        read("a", &a, 40),
        read("odd", &odd, 30),
        read("rna", &rna, 30),
        read("short", b"ACGT", 30),
        read("run", &[b'A'; 500], 30),
        read("empty", b"", 30),
    ];
    let done = run(&reads, &ont());
    assert_eq!(done.clusters, [vec![0, 1, 2], vec![3], vec![4], vec![5]]);
    assert_eq!((done.short, done.other_letters), (3, 2));
    assert!(run(&[], &ont()).clusters.is_empty());
}

#[test]
fn a_k_or_w_out_of_range_is_an_error() {
    let reads = [read("a", &genome(100, 13), 30)];
    for (k, w) in [(0, 10), (33, 40), (15, 14)] {
        let o = Options {
            k,
            w,
            ..Options::default()
        };
        assert!(cluster(&reads, &o).is_err(), "k {k} w {w}");
    }
}
