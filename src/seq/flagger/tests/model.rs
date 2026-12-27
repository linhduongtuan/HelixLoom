//! The model, the passes over the windows and the updates, against numbers worked out by hand.

use crate::seq::flagger::cov::Series;
use crate::seq::flagger::em::{fit, maximise, Stats};
use crate::seq::flagger::model::{Model, END};
use crate::seq::flagger::start::{expected_coverage, initial_model};
use crate::seq::flagger::{Options, DUP, ERR, HAP};

/// The model that the numbers below were worked out for: Hap 20 with variance 30, Dup 10 with 15, Err 2 with 4, and Col at 40 (variance 60)
/// and 60 (variance 90), equally; each state stays with probability 0.9 and goes to each other with 0.1/3 (all times 1 - END).
fn worked() -> Model {
    let mut trans = [[0.0; 4]; 4];
    for (i, row) in trans.iter_mut().enumerate() {
        for (j, p) in row.iter_mut().enumerate() {
            *p = if i == j { 0.9 } else { 0.1 / 3.0 } * (1.0 - END);
        }
    }
    Model {
        hap_mean: 20.0,
        dispersion: 1.5,
        err_mean: 2.0,
        err_var: 4.0,
        col_weights: vec![0.5, 0.5],
        trans,
    }
}

fn series(means: &[f64]) -> Series {
    Series {
        name: "c".into(),
        size: means.len(),
        window_len: 1,
        uncovered: 0,
        means: means.to_vec(),
    }
}

fn close(a: f64, b: f64, by: f64) -> bool {
    (a - b).abs() <= by
}

#[test]
fn the_density_of_a_window_under_each_state_is_the_gaussian_of_the_ties() {
    let m = worked();
    let cases: [(f64, [f64; 4]); 4] = [
        (
            20.0,
            [
                -42.11208571376462,
                -5.606296967089111,
                -2.61953722403575,
                -6.989439788953887,
            ],
        ),
        (
            50.0,
            [
                -289.6120857137646,
                -55.606296967089115,
                -17.61953722403575,
                -3.761217727717501,
            ],
        ),
        (
            0.0,
            [
                -2.112085713764618,
                -5.606296967089111,
                -9.286203890702417,
                -16.991552766553337,
            ],
        ),
        (
            10.0,
            [
                -9.612085713764618,
                -2.272963633755778,
                -4.286203890702417,
                -11.157887121111163,
            ],
        ),
    ];
    for (x, want) in cases {
        let got = m.log_emissions(x);
        for s in 0..4 {
            assert!(
                close(got[s], want[s], 1e-9),
                "x {x} state {s}: {} not {}",
                got[s],
                want[s]
            );
        }
    }
    // the components: Dup at half, Col at 2 and 3 times the haploid mean
    assert_eq!(
        (
            m.component_mean(1),
            m.component_mean(2),
            m.component_mean(3),
            m.component_mean(4)
        ),
        (10.0, 20.0, 40.0, 60.0)
    );
    assert_eq!((m.component_var(1), m.component_var(3)), (15.0, 60.0));
}

#[test]
fn the_largest_change_of_a_parameter_is_the_measure_of_convergence() {
    let a = worked();
    assert_eq!(a.max_change(&a), 0.0);
    let mut b = a.clone();
    b.hap_mean += 0.3;
    b.trans[1][2] -= 0.1;
    assert!(close(a.max_change(&b), 0.3, 1e-12));
    b.col_weights[1] = 0.25;
    b.err_var = 4.6;
    assert!(close(b.max_change(&a), 0.6, 1e-12), "{}", b.max_change(&a));
}

fn one_pass(means: &[&[f64]]) -> f64 {
    let all: Vec<Series> = means.iter().map(|m| series(m)).collect();
    let o = Options {
        iterations: 1,
        ..Options::default()
    };
    fit(&all, &worked(), &o).loglik[0]
}

#[test]
fn the_forward_pass_gives_the_log_likelihood_worked_out_by_hand() {
    // one window: ln of (1/4 of the four densities, summed) and END
    assert!(close(one_pass(&[&[20.0]]), -13.154979855404068, 1e-9));
    // two windows, the stay and the change of state between them
    assert!(close(one_pass(&[&[20.0, 60.0]]), -20.105905908343342, 1e-9));
    assert!(close(
        one_pass(&[&[20.0, 20.0, 0.0, 50.0]]),
        -28.55665122415953,
        1e-9
    ));
    // contigs are separate: the sum
    let two = one_pass(&[&[20.0], &[20.0, 60.0]]);
    assert!(
        close(two, -13.154979855404068 - 20.105905908343342, 1e-9),
        "{two}"
    );
}

fn exact_moments(n: f64, mean: f64, dispersion: f64) -> [f64; 3] {
    // the sums of a sample whose mean is `mean` and whose variance is dispersion times it, exactly
    [n, n * mean, n * (mean * mean + dispersion * mean)]
}

fn stats_of_truth(mu: f64, v: f64) -> Stats {
    let mut s = Stats::zero(2);
    s.comp[0] = [50.0, 50.0 * 2.0, 50.0 * (4.0 + 3.0)];
    s.comp[1] = exact_moments(100.0, mu / 2.0, v);
    s.comp[2] = exact_moments(100.0, mu, v);
    s.comp[3] = exact_moments(100.0, 2.0 * mu, v);
    s.comp[4] = exact_moments(60.0, 3.0 * mu, v);
    s
}

#[test]
fn the_update_recovers_the_parameters_from_the_exact_moments_of_the_tied_components() {
    let mut start = worked();
    start.hap_mean = 25.0;
    start.dispersion = 1.2;
    let m = maximise(&start, &stats_of_truth(30.0, 1.2));
    assert!(close(m.hap_mean, 30.0, 1e-9), "{}", m.hap_mean);
    assert!(close(m.dispersion, 1.2, 1e-9), "{}", m.dispersion);
    // Err is free: mean 2, variance 7 - 4 = 3
    assert!(
        close(m.err_mean, 2.0, 1e-12) && close(m.err_var, 3.0, 1e-12),
        "{} {}",
        m.err_mean,
        m.err_var
    );
    // the parts of Col: weights in proportion to their windows, 100 : 60
    assert!(
        close(m.col_weights[0], 0.625, 1e-12) && close(m.col_weights[1], 0.375, 1e-12),
        "{:?}",
        m.col_weights
    );
}

#[test]
fn a_wrong_dispersion_is_put_right_by_repeating_the_update_on_the_same_moments() {
    let stats = stats_of_truth(30.0, 1.2);
    let mut m = worked();
    m.dispersion = 5.0;
    for _ in 0..200 {
        m = maximise(&m, &stats);
    }
    assert!(
        close(m.hap_mean, 30.0, 1e-6) && close(m.dispersion, 1.2, 1e-6),
        "{} {}",
        m.hap_mean,
        m.dispersion
    );
}

#[test]
fn the_transitions_are_the_expected_counts_made_to_sum_to_one_less_end_and_a_row_never_seen_stays()
{
    let mut stats = stats_of_truth(30.0, 1.2);
    stats.xi[HAP] = [1.0, 2.0, 95.0, 2.0];
    stats.xi[ERR] = [3.0, 0.0, 1.0, 0.0];
    stats.xi[DUP] = [0.0; 4];
    let before = worked();
    let m = maximise(&before, &stats);
    let want = [0.01, 0.02, 0.95, 0.02].map(|p| p * (1.0 - END));
    for j in 0..4 {
        assert!(close(m.trans[HAP][j], want[j], 1e-12), "{:?}", m.trans[HAP]);
    }
    // a transition that never happened is not zero: its probability has a floor, and the row still sums to 1 - END
    assert!(m.trans[ERR][1] > 0.0 && m.trans[ERR][1] < 1e-5);
    assert!(close(m.trans[ERR].iter().sum::<f64>(), 1.0 - END, 1e-9));
    assert_eq!(m.trans[DUP], before.trans[DUP]);
}

#[test]
fn a_state_with_no_windows_keeps_its_parameters_and_err_cannot_take_the_place_of_dup() {
    let mut stats = Stats::zero(2);
    stats.comp[2] = exact_moments(100.0, 30.0, 1.2);
    let mut before = worked();
    before.dispersion = 1.2;
    let m = maximise(&before, &stats);
    // Err, Dup and Col had nothing: Err and the weights stay
    assert_eq!((m.err_mean, m.err_var), (before.err_mean, before.err_var));
    assert_eq!(m.col_weights, before.col_weights);
    assert!(close(m.hap_mean, 30.0, 1e-9));
    // nothing at all for the tied states: the mean and dispersion stay
    let m = maximise(&before, &Stats::zero(2));
    assert_eq!(
        (m.hap_mean, m.dispersion),
        (before.hap_mean, before.dispersion)
    );
    // an Err mean that would be 20 with the haploid mean at 30 is held at a quarter of it
    let mut stats = stats_of_truth(30.0, 1.2);
    stats.comp[0] = [50.0, 50.0 * 20.0, 50.0 * (400.0 + 4.0)];
    let m = maximise(&before, &stats);
    assert!(close(m.err_mean, 7.5, 1e-6), "{}", m.err_mean);
}

#[test]
fn the_expected_coverage_is_the_mode_of_the_window_means_and_not_the_mean() {
    // 200 windows near 30, 20 at 15, 30 at 60, and 100 with none: the mode is 30, the mean is not
    let mut means = Vec::new();
    for i in 0..200 {
        means.push(30.0 + ((i % 7) as f64 - 3.0) * 0.8);
    }
    means.extend([15.0; 20]);
    means.extend([60.0; 30]);
    means.extend([0.0; 100]);
    let got = expected_coverage(&[series(&means)]).unwrap();
    assert!(close(got, 30.0, 1.5), "{got}");
    // no coverage at all: nothing to estimate
    assert_eq!(expected_coverage(&[series(&[0.0; 50])]), None);
    // one window is its own mode
    assert!(close(
        expected_coverage(&[series(&[17.0])]).unwrap(),
        17.0,
        1e-9
    ));
}

#[test]
fn a_few_windows_far_above_the_mode_do_not_make_the_bins_too_wide_to_find_it() {
    // 980 windows near 30 and 20 (2 %) at 3000: the 99th percentile is 3000, the bins of 30 bases hold all the windows at 30, and the
    // answer was 15, the centre of the first bin
    let mut means: Vec<f64> = (0..980)
        .map(|i| 30.0 + ((i % 7) as f64 - 3.0) * 0.8)
        .collect();
    means.extend([3000.0; 20]);
    let got = expected_coverage(&[series(&means)]).unwrap();
    assert!(close(got, 30.0, 1.5), "{got}");
    // without the tail the first answer stands
    let got = expected_coverage(&[series(&means[..980])]).unwrap();
    assert!(close(got, 30.0, 1.5), "{got}");
}

#[test]
fn windows_millions_of_times_the_mode_are_narrowed_away_step_by_step() {
    // 14 % of the windows at 1e9: the first histogram has bins of 1e7 and puts the mode at 5e6, the second at 2e5 wide has it at 1e5, and
    // so on; one more histogram was not enough (the estimate was 100,000 for 30)
    let mut means: Vec<f64> = (0..860)
        .map(|i| 30.0 + ((i % 7) as f64 - 3.0) * 0.8)
        .collect();
    means.extend([1e9; 140]);
    let got = expected_coverage(&[series(&means)]).unwrap();
    assert!(close(got, 30.0, 1.5), "{got}");
}

#[test]
fn the_first_parameters_come_from_the_expected_coverage_and_the_spread_of_the_windows_near_it() {
    // windows alternate 27 and 33: variance 9, so 9 / 30 of the mean
    let means: Vec<f64> = (0..100)
        .map(|i| if i % 2 == 0 { 27.0 } else { 33.0 })
        .collect();
    let m = initial_model(&[series(&means)], 30.0, 4);
    assert_eq!(m.hap_mean, 30.0);
    assert!(
        close(m.dispersion, 9.0 / 30.0 * 100.0 / 99.0, 1e-9),
        "{}",
        m.dispersion
    );
    assert!(close(m.err_mean, 3.0, 1e-12));
    assert_eq!(m.col_weights.len(), 4);
    assert!(close(m.col_weights.iter().sum::<f64>(), 1.0, 1e-12));
    for row in &m.trans {
        assert!(close(row.iter().sum::<f64>(), 1.0 - END, 1e-12));
    }
    assert!((0..4).all(|i| (0..4).all(|j| i == j || m.trans[i][i] > m.trans[i][j])));
    // too few windows near the coverage to say anything of their spread: 1.2, the ratio of variance to mean in the documents' example table
    let few = initial_model(&[series(&[30.0, 31.0, 12.0])], 30.0, 4);
    assert_eq!(few.dispersion, 1.2);
}
