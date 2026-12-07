use super::*;
use crate::seq::tree::Rng;

fn dna(len: usize, seed: u64) -> Vec<u8> {
    let mut rng = Rng::new(mix(seed));
    (0..len).map(|_| b"ACGT"[rng.below(4)]).collect()
}

fn sketched(seq: &[u8], k: usize, size: usize, seed: u64) -> Vec<u64> {
    let mut bottom = Bottom::new(size, 1);
    hashes(seq, k, seed, |h| bottom.add(h));
    bottom.finish()
}

/// What `Bottom` should give: every distinct value that comes `min` times or more, ascending, the first `size`.
fn by_hand(values: &[u64], size: usize, min: u32) -> Vec<u64> {
    let mut counts = std::collections::BTreeMap::new();
    for &v in values {
        *counts.entry(v).or_insert(0u32) += 1;
    }
    counts
        .into_iter()
        .filter(|&(_, n)| n >= min.max(1))
        .map(|(v, _)| v)
        .take(size)
        .collect()
}

#[test]
fn the_distance_is_the_one_of_the_mash_tutorial() {
    // "genome1.fna genome2.fna 0.0222766 0 456/1000", k = 21
    assert!((distance(456, 1000, 21) - 0.022_276_6).abs() < 5e-8);
}

#[test]
fn the_same_sketch_is_at_0_and_nothing_shared_is_at_1() {
    let same = distance(1000, 1000, 21);
    assert_eq!(same, 0.0);
    assert!(same.is_sign_positive(), "not -0");
    assert_eq!(distance(0, 1000, 21), 1.0);
    assert_eq!(distance(0, 0, 21), 1.0);
    // a formula that gives more than 1 is cut at 1
    assert_eq!(distance(1, 1000, 1), 1.0);
    // by hand: j = 1/2, 2j/(1+j) = 2/3
    assert!((distance(5, 10, 3) - (1.5f64).ln() / 3.0).abs() < 1e-12);
}

#[test]
fn the_window_walks_the_smallest_of_the_union() {
    let (a, b) = ([1, 3, 5, 7], [1, 4, 5, 9]);
    let mut places = Vec::new();
    assert_eq!(window(&a, &b, 4, |i, j| places.push((i, j))), 4); // 1 3 4 5
    assert_eq!(places, vec![(0, 0), (2, 2)]);
    places.clear();
    assert_eq!(window(&a, &b, 10, |i, j| places.push((i, j))), 6); // 1 3 4 5 7 9
    assert_eq!(places, vec![(0, 0), (2, 2)]);
    places.clear();
    assert_eq!(window(&a, &b, 3, |i, j| places.push((i, j))), 3);
    assert_eq!(places, vec![(0, 0)]);
    // one that ends first, either way round
    assert_eq!(window(&[2], &[1, 3, 4], 10, |_, _| {}), 4);
    assert_eq!(window(&[1, 3, 4], &[2], 10, |_, _| {}), 4);
    assert_eq!(window(&[], &[], 10, |_, _| {}), 0);
}

#[test]
fn the_bottom_keeps_the_smallest_that_come_often_enough() {
    let mut bottom = Bottom::new(3, 2);
    for v in [9, 9, 5, 1, 5, 7, 7, 3, 3, 2] {
        bottom.add(v);
    }
    // 1 and 2 came once
    assert_eq!(bottom.finish(), vec![3, 5, 7]);
}

#[test]
fn the_bottom_is_the_same_as_counting_everything_in_any_order() {
    let mut rng = Rng::new(7);
    for (size, min) in [(1, 1), (8, 1), (8, 3), (50, 2), (1000, 1)] {
        // many repeats, and far more distinct values than the table is pruned at
        let mut values: Vec<u64> = (0..3000).map(|_| mix(rng.below(900) as u64)).collect();
        let want = by_hand(&values, size, min);
        for _ in 0..3 {
            let mut bottom = Bottom::new(size, min);
            values.iter().for_each(|&v| bottom.add(v));
            assert_eq!(bottom.finish(), want, "size {size} min {min}");
            for i in (1..values.len()).rev() {
                values.swap(i, rng.below(i + 1));
            }
        }
    }
}

#[test]
fn a_depth_of_0_is_1_and_a_size_of_0_holds_nothing() {
    let mut bottom = Bottom::new(2, 0);
    [5, 4].iter().for_each(|&v| bottom.add(v));
    assert_eq!(bottom.finish(), vec![4, 5]);
    let mut none = Bottom::new(0, 1);
    none.add(1);
    assert!(none.finish().is_empty());
}

#[test]
fn a_sequence_longer_than_a_step_gives_every_k_mer_once() {
    let seq = dna(STEP + 500, 3);
    let mut got = Vec::new();
    hashes(&seq, 21, 42, |h| got.push(h));
    let salt = mix(42);
    let want: Vec<u64> = windows(&seq, 21)
        .into_iter()
        .flatten()
        .map(|kmer| mix(kmer ^ salt))
        .collect();
    assert_eq!(got.len(), seq.len() - 20);
    assert!(got == want);
}

#[test]
fn both_strands_and_both_cases_give_one_sketch() {
    let seq = dna(5000, 1);
    let other = crate::seq::dna::revcom(&seq);
    let sketch = sketched(&seq, 21, 100, 42);
    assert_eq!(sketch.len(), 100);
    assert_eq!(sketched(&other, 21, 100, 42), sketch);
    assert_eq!(sketched(&seq.to_ascii_lowercase(), 21, 100, 42), sketch);
    // another seed picks other k-mers
    assert_ne!(sketched(&seq, 21, 100, 43), sketch);
    // too short for one k-mer
    assert!(sketched(&seq[..20], 21, 100, 42).is_empty());
    assert_eq!(sketched(&seq[..21], 21, 100, 42).len(), 1);
}

#[test]
fn the_distance_is_near_the_share_of_bases_changed() {
    let a = dna(200_000, 11);
    let mut rng = Rng::new(5);
    for rate in [0.005, 0.02] {
        let b: Vec<u8> = a
            .iter()
            .map(|&base| {
                if rng.unit() < rate {
                    // another base than the one there
                    let at = b"ACGT".iter().position(|&x| x == base).unwrap();
                    b"ACGT"[(at + 1 + rng.below(3)) % 4]
                } else {
                    base
                }
            })
            .collect();
        let (x, y) = (sketched(&a, 21, 5000, 42), sketched(&b, 21, 5000, 42));
        let mut shared = 0;
        let of = window(&x, &y, 5000, |_, _| shared += 1);
        let d = distance(shared, of, 21);
        assert!((d - rate).abs() < rate * 0.2, "rate {rate}: {d}");
    }
}

#[test]
fn the_sample_holds_whole_counts_of_the_smallest_hashes_in_any_order() {
    let mut rng = Rng::new(9);
    let mut values: Vec<u64> = (0..4000).map(|_| mix(rng.below(1000) as u64)).collect();
    let mut first = None;
    for _ in 0..3 {
        let mut sample = Sample::new(100);
        values.iter().for_each(|&v| sample.add(v));
        assert!(sample.counts.len() <= 100 && sample.counts.len() > 20);
        for (&h, &n) in &sample.counts {
            assert!(h <= sample.limit);
            assert_eq!(n as usize, values.iter().filter(|&&v| v == h).count());
        }
        // every value under the limit is held
        assert!(values
            .iter()
            .all(|&v| v > sample.limit || sample.counts.contains_key(&v)));
        let now = (sample.limit, sample.counts.len());
        assert_eq!(*first.get_or_insert(now), now);
        for i in (1..values.len()).rev() {
            values.swap(i, rng.below(i + 1));
        }
    }
}

#[test]
fn the_valley_lies_between_the_errors_and_the_genome() {
    let mut sample = Sample::new(1 << 20);
    // 500 k-mers seen about 30 times, 2000 errors seen once, 100 seen twice
    let mut add = |from: u64, count: u64, times: u32| {
        for v in from..from + count {
            (0..times).for_each(|_| sample.add(mix(v)));
        }
    };
    add(0, 2000, 1);
    add(10_000, 100, 2);
    for (i, times) in (26..=34).enumerate() {
        add(
            20_000 + 100 * i as u64,
            20 + 20 * (4 - (i as i64 - 4).unsigned_abs()),
            times,
        );
    }
    let spec = sample.spectrum();
    assert_eq!((spec[1], spec[2], spec[30]), (2000, 100, 100));
    let valley = sample.valley().expect("a valley");
    assert!((3..=24).contains(&valley), "{valley}");
    // nothing but k-mers seen once: no valley
    let mut flat = Sample::new(1 << 20);
    (0..100).for_each(|v| flat.add(mix(v)));
    assert_eq!(flat.valley(), None);
    assert_eq!(Sample::new(5).valley(), None);
}

/// A sample holding, for each (how many k-mers, how often each).
fn sample_of(groups: &[(u64, u32)]) -> Sample {
    let mut sample = Sample::new(1 << 20);
    let mut next = 0;
    for &(count, times) in groups {
        for v in next..next + count {
            (0..times).for_each(|_| sample.add(mix(v)));
        }
        next += count;
    }
    sample
}

#[test]
fn a_bump_far_out_in_the_tail_of_too_few_reads_is_no_valley() {
    // errors and a genome read about once, and one sticky k-mer in the last entry
    assert_eq!(
        sample_of(&[(100_000, 1), (3000, 2), (200, 3), (1, 1200)]).valley(),
        None
    );
    // the same with a few repeats at 21 times
    assert_eq!(
        sample_of(&[(50_000, 1), (3000, 2), (100, 3), (50, 21)]).valley(),
        None
    );
    // very deep reads of a small genome: all in the last entry; the valley is just past the errors, not beside them
    assert_eq!(sample_of(&[(5000, 1), (500, 1500)]).valley(), Some(2));
    assert_eq!(
        sample_of(&[(5000, 1), (50, 2), (500, 1500)]).valley(),
        Some(3)
    );
}

#[test]
fn counts_above_the_last_entry_are_in_it() {
    let mut sample = Sample::new(10);
    (0..HIGH + 7).for_each(|_| sample.add(3));
    assert_eq!(sample.spectrum()[HIGH], 1);
}
