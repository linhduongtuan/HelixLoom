use super::*;

fn near(a: f64, b: f64) -> bool {
    (a - b).abs() < 1e-9
}

fn m(mean: f64, window: f64) -> Measure {
    Measure { mean, window }
}

#[test]
fn a_read_of_5_kbp_scores_50_and_longer_reads_score_more_but_never_100() {
    assert!(near(length_score(5000), 50.0));
    assert!(near(length_score(0), 0.0));
    let mut last = 0.0;
    for length in [100, 1000, 5000, 20_000, 100_000, 1_000_000, 100_000_000] {
        let s = length_score(length);
        assert!(s > last && s < 100.0, "{length}: {s}");
        last = s;
    }
    assert!(near(length_score(15_000), 75.0));
}

#[test]
fn mean_quality_is_scaled_so_that_the_worst_read_scores_0_and_the_best_100() {
    assert!(near(mean_q_score(80.0, 80.0, 95.0), 0.0));
    assert!(near(mean_q_score(95.0, 80.0, 95.0), 100.0));
    assert!(near(mean_q_score(87.5, 80.0, 95.0), 50.0));
    // reads all as good as each other all score 100
    assert!(near(mean_q_score(90.0, 90.0, 90.0), 100.0));
}

#[test]
fn the_window_quality_score_is_the_mean_quality_score_times_the_window_over_the_mean() {
    // the README: mean quality 90 scores 60; a window quality of 45 (half) scores 30
    let s = score(
        5000,
        &m(90.0, 45.0),
        0.0,
        100.0 * 90.0 / 60.0,
        &Weights::default(),
    );
    assert!(near(s.mean_q, 60.0), "{s:?}");
    assert!(near(s.window_q, 30.0), "{s:?}");
    // a window better than the mean is no better than the mean
    let s = score(5000, &m(90.0, 95.0), 0.0, 150.0, &Weights::default());
    assert!(near(s.window_q, s.mean_q), "{s:?}");
}

#[test]
fn the_final_score_is_the_geometric_mean_of_length_and_mean_quality_times_the_window_ratio() {
    // length score 50, mean quality score 100 (the only read), window as good as the mean
    let s = score(5000, &m(90.0, 90.0), 90.0, 90.0, &Weights::default());
    assert!(near(s.length, 50.0) && near(s.mean_q, 100.0));
    assert!(near(s.total, (50.0f64 * 100.0).sqrt()), "{s:?}");
    // half the window quality takes the score down by half
    let s = score(5000, &m(90.0, 45.0), 90.0, 90.0, &Weights::default());
    assert!(near(s.total, (50.0f64 * 100.0).sqrt() * 0.5), "{s:?}");
}

#[test]
fn the_weights_turn_each_part_up_and_down() {
    let w = |length, mean_q, window_q| Weights {
        length,
        mean_q,
        window_q,
    };
    // a weight of 0 takes a part out; the others are the mean of what is left
    let s = score(15_000, &m(80.0, 80.0), 60.0, 100.0, &w(1.0, 0.0, 1.0));
    assert!(near(s.total, 75.0), "{s:?}");
    let s = score(15_000, &m(80.0, 80.0), 60.0, 100.0, &w(0.0, 1.0, 1.0));
    assert!(near(s.total, 100.0 * 20.0 / 40.0), "{s:?}");
    // a weight of 3 on length: 75^(3/4) * 50^(1/4)
    let s = score(15_000, &m(80.0, 80.0), 60.0, 100.0, &w(3.0, 1.0, 1.0));
    assert!(near(s.total, 75f64.powf(0.75) * 50f64.powf(0.25)), "{s:?}");
    // a window weight of 2 squares the ratio, of 0 leaves it out
    let bad = m(80.0, 40.0);
    let s1 = score(5000, &bad, 80.0, 80.0, &w(1.0, 1.0, 1.0)).total;
    let s2 = score(5000, &bad, 80.0, 80.0, &w(1.0, 1.0, 2.0)).total;
    let s0 = score(5000, &bad, 80.0, 80.0, &w(1.0, 1.0, 0.0)).total;
    assert!(near(s1, s0 * 0.5) && near(s2, s0 * 0.25), "{s0} {s1} {s2}");
}

#[test]
fn the_worst_read_scores_0_and_a_read_with_no_quality_to_lose_is_not_marked_down_for_its_window() {
    let s = score(50_000, &m(70.0, 70.0), 70.0, 95.0, &Weights::default());
    assert!(near(s.total, 0.0), "{s:?}");
    // a mean quality of 0 (nothing covered): no division by 0, no NaN
    let s = score(5000, &m(0.0, 0.0), 0.0, 100.0, &Weights::default());
    assert!(s.total.is_finite() && near(s.window_q, 0.0), "{s:?}");
    // with the weight of the mean at 0 a worst read is still scored by its length
    let s = score(
        15_000,
        &m(0.0, 0.0),
        0.0,
        100.0,
        &Weights {
            length: 1.0,
            mean_q: 0.0,
            window_q: 1.0,
        },
    );
    assert!(near(s.total, 75.0), "{s:?}");
}

#[test]
fn two_huge_weights_do_not_add_up_to_infinity() {
    let big = Weights {
        length: 1e308,
        mean_q: 1e308,
        window_q: 1.0,
    };
    let same = score(15_000, &m(80.0, 80.0), 60.0, 100.0, &big);
    let plain = score(15_000, &m(80.0, 80.0), 60.0, 100.0, &Weights::default());
    assert!(near(same.total, plain.total), "{same:?} {plain:?}");
    // a huge window weight takes a read with a bad window to 0 and leaves one with a good window as it was
    let w = Weights {
        window_q: 1e308,
        ..Weights::default()
    };
    assert_eq!(score(5000, &m(80.0, 40.0), 60.0, 100.0, &w).total, 0.0);
    assert!(near(
        score(5000, &m(80.0, 80.0), 60.0, 100.0, &w).total,
        score(5000, &m(80.0, 80.0), 60.0, 100.0, &Weights::default()).total
    ));
    // the ratio of the two weights is what counts, not their size
    let tiny = Weights {
        length: 3e-300,
        mean_q: 1e-300,
        window_q: 1.0,
    };
    let three = Weights {
        length: 3.0,
        mean_q: 1.0,
        window_q: 1.0,
    };
    assert!(near(
        score(15_000, &m(80.0, 80.0), 60.0, 100.0, &tiny).total,
        score(15_000, &m(80.0, 80.0), 60.0, 100.0, &three).total
    ));
}
