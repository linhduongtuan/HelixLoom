use super::*;

fn near(a: f64, b: f64) -> bool {
    (a - b).abs() < 1e-9
}

/// Qualities given in points as the whole numbers the module holds.
fn fx(points: &[f64]) -> Vec<u64> {
    points
        .iter()
        .map(|p| (p * SCALE as f64).round() as u64)
        .collect()
}

fn points(units: u64) -> f64 {
    units as f64 / SCALE as f64
}

#[test]
fn a_phred_score_is_the_chance_that_the_base_is_right() {
    assert!(near(points(identity(0)), 0.0));
    assert_eq!(identity(10), 90 * SCALE);
    assert_eq!(identity(20), 99 * SCALE);
    assert_eq!(identity(30), 99_900_000_000);
    assert_eq!(identity(40), 99_990_000_000);
    assert!(identity(93) > 99_999_999_000);
    assert!(identity(93) < 100 * SCALE);
    // a score past the end of the table is the last
    assert_eq!(identity(200), identity(93));
    // the better the score the better the base
    assert!((0..93).all(|q| identity(q) < identity(q + 1)));
}

#[test]
fn a_read_all_of_q10_has_the_quality_90_as_the_readme_says() {
    let mut values = Vec::new();
    from_phred(b"++++++++++", &mut values);
    assert_eq!(values.len(), 10);
    let m = measure(&values, 250);
    assert!(m.mean == 90.0 && m.window == 90.0, "{m:?}");
    // the characters are Phred+33: '!' is 0 and '5' is 20
    from_phred(b"!5", &mut values);
    assert_eq!(values, [0, 99 * SCALE]);
    // a character below the offset is a score of 0, not a panic
    from_phred(b" ", &mut values);
    assert_eq!(values, [0]);
}

#[test]
fn a_read_of_one_quality_has_exactly_that_quality_whatever_its_length() {
    // 99.9 is not a number that sums of floats keep: here it is exact, and a read at a threshold of 99.9 is not under it
    let mut values = Vec::new();
    for n in [1, 7, 250, 251, 1000, 1_000_003] {
        from_phred(&vec![b'?'; n], &mut values);
        let m = measure(&values, 250);
        assert!(m.mean == 99.9 && m.window == 99.9, "{n}: {m:?}");
    }
    from_phred(&vec![b'I'; 4000], &mut values);
    let m = measure(&values, 100);
    assert!(m.mean == 99.99 && m.window == 99.99, "{m:?}");
}

#[test]
fn the_window_quality_is_the_lowest_mean_of_any_window() {
    // ten of 100, ten of 0, ten of 100
    let values = fx(&(0..30)
        .map(|i| if (10..20).contains(&i) { 0.0 } else { 100.0 })
        .collect::<Vec<_>>());
    let m = measure(&values, 10);
    assert!(near(m.mean, 200.0 / 3.0) && near(m.window, 0.0), "{m:?}");
    // a window of 20 cannot sit inside the bad ten: the lowest has the ten and ten more
    assert!(near(measure(&values, 20).window, 50.0));
    // the window may sit at either end of the read
    let ends = fx(&[vec![0.0; 5], vec![100.0; 20]].concat());
    assert!(near(measure(&ends, 5).window, 0.0));
    let ends = fx(&[vec![100.0; 20], vec![0.0; 5]].concat());
    assert!(near(measure(&ends, 5).window, 0.0));
    // a window of one is the worst base
    assert!(near(measure(&fx(&[100.0, 40.0, 100.0]), 1).window, 40.0));
}

#[test]
fn a_read_no_longer_than_the_window_has_the_window_quality_of_its_mean() {
    let values = fx(&[100.0, 0.0, 50.0]);
    for window in [3, 4, 250, 0] {
        let m = measure(&values, window);
        assert!(near(m.mean, 50.0) && near(m.window, 50.0), "{window} {m:?}");
    }
    // one base shorter than the read the windows are two
    assert!(near(measure(&values, 2).window, 25.0));
    assert_eq!(
        measure(&[], 5),
        Measure {
            mean: 0.0,
            window: 0.0
        }
    );
}

#[test]
fn a_covered_base_is_100_and_the_mean_is_the_share_covered() {
    let mut values = Vec::new();
    from_cover(&[true, true, false, true], &mut values);
    assert_eq!(values, [100 * SCALE, 100 * SCALE, 0, 100 * SCALE]);
    let m = measure(&values, 2);
    assert!(near(m.mean, 75.0) && near(m.window, 50.0), "{m:?}");
    // the mean is of whole units, rounded down: a third of 100 points
    from_cover(&[true, false, false], &mut values);
    assert_eq!(measure(&values, 250).mean, 33.333_333_333);
}

#[test]
fn sums_do_not_overflow_whatever_the_values() {
    // five values of the largest size add up to more than 64 bits hold
    let m = measure(&[u64::MAX; 5], 2);
    let top = u64::MAX as f64 / SCALE as f64;
    assert!(m.mean == top && m.window == top, "{m:?}");
}
