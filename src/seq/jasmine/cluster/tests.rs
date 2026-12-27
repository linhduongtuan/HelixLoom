use super::*;
use crate::seq::minimap::sim::Rng;

/// A record at a point with a reach, from an input.
fn point(i: usize, file: usize, x: f64, y: f64, reach: f64) -> Record<'static> {
    Record {
        file,
        number: i + 1,
        line: "",
        id: format!("{file}_{i}"),
        x,
        y,
        reach,
        min_id: 0.0,
        seq: None,
        span: None,
        hash: (i * 37 % 101) as u32,
    }
}

fn scattered(n: usize, seed: u32) -> Vec<Record<'static>> {
    let mut r = Rng::new(seed);
    (0..n)
        .map(|i| {
            let file = r.below(4);
            let (x, y) = (r.below(300) as f64, r.below(80) as f64);
            point(i, file, x, y, r.below(60) as f64)
        })
        .collect()
}

#[test]
fn the_window_finds_the_pairs_that_a_search_of_all_pairs_finds() {
    let records = scattered(250, 1);
    let at: Vec<&Record> = records.iter().collect();
    for non_mutual in [false, true] {
        let s = Settings {
            non_mutual,
            ..Settings::default()
        };
        let mut found: Vec<(usize, usize)> = edges(&at, &s, usize::MAX)
            .unwrap()
            .iter()
            .map(|&(_, a, b)| (a.min(b) as usize, a.max(b) as usize))
            .collect();
        found.sort_unstable();
        let mut all = Vec::new();
        for i in 0..at.len() {
            for j in i + 1..at.len() {
                let (a, b) = (at[i], at[j]);
                let limit = if non_mutual {
                    a.reach.max(b.reach)
                } else {
                    a.reach.min(b.reach)
                };
                if a.file != b.file && between(a, b, &s) <= limit + EPS {
                    all.push((i, j));
                }
            }
        }
        assert!(all.len() > 100);
        assert_eq!(found, all);
    }
}

#[test]
fn edges_are_taken_from_the_shortest_on_and_ties_go_by_hash_and_id() {
    let records = scattered(150, 2);
    let at: Vec<&Record> = records.iter().collect();
    let sorted = edges(&at, &Settings::default(), usize::MAX).unwrap();
    let key = |e: &Edge| {
        let (a, b) = (at[e.1 as usize], at[e.2 as usize]);
        (a.hash, b.hash, a.id.clone(), b.id.clone())
    };
    assert!(sorted
        .windows(2)
        .all(|w| w[0].0 < w[1].0 || (w[0].0 == w[1].0 && key(&w[0]) < key(&w[1]))));
}

#[test]
fn more_edges_than_the_most_are_refused_and_not_held() {
    let records: Vec<Record> = (0..10).map(|i| point(i, i, 0.0, 0.0, 5.0)).collect();
    let at: Vec<&Record> = records.iter().collect();
    // ten records at one place from ten inputs are 45 pairs
    assert_eq!(edges(&at, &Settings::default(), 45).unwrap().len(), 45);
    let said = edges(&at, &Settings::default(), 44).unwrap_err();
    assert!(said.contains("more than 44 pairs"), "{said}");
}

#[test]
fn a_distance_of_any_power_neither_overflows_nor_vanishes() {
    let far = (3.0, 4.0);
    assert_eq!(distance((0.0, 0.0), far, 1), 7.0);
    assert_eq!(distance((0.0, 0.0), far, 2), 5.0);
    assert!((distance((0.0, 0.0), far, 3) - 91f64.cbrt()).abs() < 1e-12);
    assert!((distance((0.0, 0.0), (1e11, 1e11), 1000) / 1e11 - 1.0).abs() < 0.001);
    assert!((distance((0.0, 0.0), (1e-9, 0.0), 1000) - 1e-9).abs() < 1e-15);
    assert_eq!(distance((1.0, 1.0), (1.0, 1.0), 5), 0.0);
}

#[test]
fn many_records_of_two_inputs_are_paired_one_to_one() {
    // 400 places, two records at each, in two inputs
    let records: Vec<Record> = (0..800)
        .map(|i| point(i, i / 400, (i % 400) as f64 * 1000.0, 50.0, 100.0))
        .collect();
    let group: Vec<usize> = (0..800).collect();
    let sets = cluster(&records, &group, &Settings::default()).unwrap();
    assert_eq!(sets.len(), 400);
    assert!(sets.iter().all(|s| s.len() == 2 && s[1] == s[0] + 400));
}
