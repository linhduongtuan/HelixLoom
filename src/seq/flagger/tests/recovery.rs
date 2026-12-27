//! The fitting on coverage made from a known truth: the states called against the states that made the coverage.

use super::sim::{col, cov_text, dup, err, hap, simulate, Block, Noise};
use crate::seq::flagger::cov::series_from;
use crate::seq::flagger::output::emission_tsv;
use crate::seq::flagger::{analyse, Analysis, Options, COL, DUP, ERR, HAP};

const HAP_MEAN: f64 = 30.0;
/// The contig that no read touches, in bases.
const EMPTY: usize = 500;

/// Three contigs: a long one with every kind of block, a short one, and one that no read touches.
fn truth_blocks() -> Vec<Vec<Block>> {
    vec![
        vec![
            hap(3000),
            err(300),
            hap(2500),
            dup(700),
            hap(3000),
            col(600, 2),
            hap(2000),
            col(500, 3),
            hap(2500),
            dup(400),
            hap(2500),
            err(500),
            hap(2500),
        ],
        vec![hap(2000), col(800, 2), hap(1500), dup(600), hap(1100)],
    ]
}

struct Run {
    analysis: Analysis,
    truth: Vec<Vec<usize>>,
}

/// Coverage for the blocks, written as `.cov` text, read back with one window to a base, and fitted.
fn fit(noise: Noise, seed: u32, o: &Options) -> Run {
    fit_blocks(&truth_blocks(), HAP_MEAN, EMPTY, noise, seed, o)
}

/// `empty` is the size of one more contig that no read touches (none when 0).
fn fit_blocks(
    contigs: &[Vec<Block>],
    hap_mean: f64,
    empty: usize,
    noise: Noise,
    seed: u32,
    o: &Options,
) -> Run {
    let mut text = String::new();
    let mut truth = Vec::new();
    for (i, blocks) in contigs.iter().enumerate() {
        let (coverage, states) = simulate(blocks, hap_mean, 0.1 * hap_mean, noise, seed + i as u32);
        text.push_str(&cov_text(&format!("ctg{}", i + 1), &coverage));
        truth.push(states);
    }
    // a contig that nothing covers has a header and no run
    if empty > 0 {
        text.push_str(&format!(">ctg{} {empty}\n", contigs.len() + 1));
        truth.push(vec![ERR; empty]);
    }
    let series = series_from(text.as_bytes(), 1).unwrap();
    let o = Options {
        window_len: 1,
        ..o.clone()
    };
    Run {
        analysis: analyse(&series, &o).unwrap(),
        truth,
    }
}

impl Run {
    fn labels(&self, contig: usize) -> Vec<usize> {
        self.analysis.contigs[contig]
            .labels
            .iter()
            .map(|&l| usize::from(l))
            .collect()
    }

    /// The share of bases called as they were made, and for each state the share of its bases that were called so.
    fn agreement(&self) -> (f64, [f64; 4]) {
        let (mut right, mut all) = (0usize, 0usize);
        let (mut hit, mut total) = ([0usize; 4], [0usize; 4]);
        for (c, truth) in self.truth.iter().enumerate() {
            for (called, &made) in self.labels(c).iter().zip(truth) {
                all += 1;
                total[made] += 1;
                if *called == made {
                    right += 1;
                    hit[made] += 1;
                }
            }
        }
        let recall = [0, 1, 2, 3].map(|s| hit[s] as f64 / total[s].max(1) as f64);
        (right as f64 / all as f64, recall)
    }
}

#[test]
fn coverage_made_by_the_model_is_called_as_it_was_made() {
    let run = fit(Noise::Gaussian(1.2), 11, &Options::default());
    let (share, recall) = run.agreement();
    println!(
        "gaussian: share {share:.4}, recall Err {:.4} Dup {:.4} Hap {:.4} Col {:.4}",
        recall[ERR], recall[DUP], recall[HAP], recall[COL]
    );
    println!(
        "hap mean {:.4}, dispersion {:.4}, expected {:.4}",
        run.analysis.fitted.hap_mean, run.analysis.fitted.dispersion, run.analysis.expected
    );
    assert!(share >= 0.995, "{share}");
    assert!(recall.iter().all(|&r| r >= 0.98), "{recall:?}");
    let hap_mean = run.analysis.fitted.hap_mean;
    assert!((hap_mean - HAP_MEAN).abs() <= 0.03 * HAP_MEAN, "{hap_mean}");
    // the dispersion that made it
    assert!(
        (run.analysis.fitted.dispersion - 1.2).abs() <= 0.15,
        "{}",
        run.analysis.fitted.dispersion
    );
    // the haploid coverage that was estimated before the fitting
    assert!(
        run.analysis.estimated && (run.analysis.expected - HAP_MEAN).abs() <= 0.05 * HAP_MEAN,
        "{}",
        run.analysis.expected
    );
    // a contig that nothing covers is Err from end to end
    assert!(run.labels(2).iter().all(|&l| l == ERR));
}

#[test]
fn coverage_with_more_spread_than_the_model_has_is_still_called_mostly_as_it_was_made() {
    let run = fit(Noise::Over(12.0), 21, &Options::default());
    let (share, recall) = run.agreement();
    println!(
        "overdispersed: share {share:.4}, recall Err {:.4} Dup {:.4} Hap {:.4} Col {:.4}",
        recall[ERR], recall[DUP], recall[HAP], recall[COL]
    );
    println!(
        "hap mean {:.4}, dispersion {:.4}, expected {:.4}",
        run.analysis.fitted.hap_mean, run.analysis.fitted.dispersion, run.analysis.expected
    );
    assert!(share >= 0.99, "{share}");
    let hap_mean = run.analysis.fitted.hap_mean;
    assert!((hap_mean - HAP_MEAN).abs() <= 0.05 * HAP_MEAN, "{hap_mean}");
}

/// Blocks of 6 to 40 windows (one base is a window), for a haploid coverage of 10: Dup (5) and Hap (10) are 1.5 spreads apart.
fn short_blocks() -> Vec<Vec<Block>> {
    let unit = [
        hap(40),
        dup(12),
        hap(30),
        err(6),
        hap(40),
        col(8, 2),
        hap(25),
        dup(20),
    ];
    vec![
        unit.iter().cycle().take(8 * 40).copied().collect(),
        unit.iter().rev().cycle().take(8 * 25).copied().collect(),
    ]
}

/// The share of the bases of the first `contigs` contigs called as made, and the share of each state's bases called so.
fn short_agreement(run: &Run, contigs: usize) -> (f64, [f64; 4]) {
    let (mut hit, mut total) = ([0usize; 4], [0usize; 4]);
    for (c, truth) in run.truth.iter().enumerate().take(contigs) {
        for (called, &made) in run.labels(c).iter().zip(truth) {
            total[made] += 1;
            hit[made] += usize::from(*called == made);
        }
    }
    let recall = [0, 1, 2, 3].map(|s| hit[s] as f64 / total[s].max(1) as f64);
    (
        hit.iter().sum::<usize>() as f64 / total.iter().sum::<usize>() as f64,
        recall,
    )
}

#[test]
fn blocks_of_a_few_windows_at_a_low_coverage_are_called_less_well_and_the_shares_are_the_measured_ones(
) {
    let o = Options::default();
    let alone = fit_blocks(&short_blocks(), 10.0, 0, Noise::Gaussian(1.2), 31, &o);
    let (share, recall) = short_agreement(&alone, 2);
    println!(
        "short blocks: share {share:.4}, recall Err {:.4} Dup {:.4} Hap {:.4} Col {:.4}",
        recall[ERR], recall[DUP], recall[HAP], recall[COL]
    );
    println!(
        "hap mean {:.4}, dispersion {:.4}",
        alone.analysis.fitted.hap_mean, alone.analysis.fitted.dispersion
    );
    // measured: share 0.9732, recall Err 0.9872 Dup 0.9433 Hap 0.9811 Col 0.9500; Hap mean 10.0182, dispersion 1.1614
    assert!(share >= 0.95, "{share}");
    assert!(
        recall[ERR] >= 0.95 && recall[DUP] >= 0.9 && recall[HAP] >= 0.95 && recall[COL] >= 0.9,
        "{recall:?}"
    );
    assert!(
        (alone.analysis.fitted.hap_mean - 10.0).abs() <= 0.3,
        "{}",
        alone.analysis.fitted.hap_mean
    );
    assert!(
        (alone.analysis.fitted.dispersion - 1.2).abs() <= 0.15,
        "{}",
        alone.analysis.fitted.dispersion
    );
}

#[test]
fn a_contig_that_no_read_touches_makes_err_a_spike_at_zero_and_short_low_blocks_of_err_are_then_called_haploid_or_dup(
) {
    let o = Options::default();
    let with = fit_blocks(&short_blocks(), 10.0, EMPTY, Noise::Gaussian(1.2), 31, &o);
    // only the two contigs that have blocks are looked at: the empty one is Err by construction
    let (share, recall) = short_agreement(&with, 2);
    println!("short blocks and an empty contig: share {share:.4}, recall Err {:.4} Dup {:.4} Hap {:.4} Col {:.4}", recall[ERR], recall[DUP], recall[HAP], recall[COL]);
    println!(
        "err mean {:.4}, err var {:.4}",
        with.analysis.fitted.err_mean, with.analysis.fitted.err_var
    );
    // A limit of the one Gaussian for Err, measured: share 0.9414 and recall Err 0.3231 (0.9872 without the empty contig), Err mean 0.0000
    // and variance 0.0099, the floor. The documents' default model has a truncated exponential for the low states, which is not built.
    assert!(
        with.analysis.fitted.err_mean < 0.01,
        "{}",
        with.analysis.fitted.err_mean
    );
    assert!(recall[ERR] < 0.5, "{}", recall[ERR]);
    assert!(share >= 0.92, "{share}");
    assert!(
        recall[HAP] >= 0.95 && recall[DUP] >= 0.85 && recall[COL] >= 0.9,
        "{recall:?}"
    );
}

#[test]
fn the_log_likelihood_never_falls_and_the_fit_stops_when_the_parameters_stand_still() {
    let run = fit(Noise::Gaussian(1.2), 11, &Options::default());
    let l = &run.analysis.loglik;
    assert!(l.len() >= 3, "{}", l.len());
    for pair in l.windows(2) {
        assert!(
            pair[1] >= pair[0] - 1e-7 * pair[0].abs(),
            "{} then {}",
            pair[0],
            pair[1]
        );
    }
    assert!(l.last().unwrap() > &l[0]);
    assert!(run.analysis.converged);
    assert!(l.len() <= 101);
    // a single iteration is all that is done when only one is asked for, and it is not converged
    let one = fit(
        Noise::Gaussian(1.2),
        11,
        &Options {
            iterations: 1,
            tolerance: 0.0,
            ..Options::default()
        },
    );
    assert_eq!(one.analysis.loglik.len(), 2);
    assert!(!one.analysis.converged);
}

#[test]
fn the_fit_finds_its_way_from_a_start_that_is_not_exact() {
    for given in [24.0, 36.0] {
        let run = fit(
            Noise::Gaussian(1.2),
            11,
            &Options {
                expected_coverage: Some(given),
                ..Options::default()
            },
        );
        let (share, _) = run.agreement();
        println!(
            "start {given}: share {share:.4}, hap mean {:.4}",
            run.analysis.fitted.hap_mean
        );
        assert!(!run.analysis.estimated && run.analysis.expected == given);
        assert!(share >= 0.95, "start {given}: {share}");
        assert!(
            (run.analysis.fitted.hap_mean - HAP_MEAN).abs() <= 0.04 * HAP_MEAN,
            "start {given}: {}",
            run.analysis.fitted.hap_mean
        );
    }
}

#[test]
fn the_ties_hold_in_the_file_of_parameters_dup_is_half_of_hap_and_col_is_whole_multiples() {
    let run = fit(Noise::Gaussian(1.2), 11, &Options::default());
    let text = emission_tsv(&run.analysis.fitted);
    let values = |state: &str, what: &str| -> Vec<f64> {
        let line = text
            .lines()
            .find(|l| l.starts_with(&format!("{state}\t")) && l.contains(&format!("\t{what}\t")))
            .unwrap();
        line.rsplit('\t')
            .next()
            .unwrap()
            .split(',')
            .map(|v| v.parse().unwrap())
            .collect()
    };
    let hap = values("Hap", "Mean")[0];
    assert!((values("Dup", "Mean")[0] / hap - 0.5).abs() < 1e-3);
    for (i, m) in values("Col", "Mean").iter().enumerate() {
        assert!((m / hap - (i + 2) as f64).abs() < 1e-3, "{m} {hap}");
    }
    let weights = values("Col", "Weight");
    assert_eq!(weights.len(), 4);
    assert!((weights.iter().sum::<f64>() - 1.0).abs() < 1e-3);
    // the variances are in proportion to the means
    let ratio = values("Hap", "Var")[0] / hap;
    assert!((values("Dup", "Var")[0] / values("Dup", "Mean")[0] - ratio).abs() < 1e-3 * ratio);
}

#[test]
fn the_same_input_gives_the_same_answer_every_time() {
    let a = fit(Noise::Gaussian(1.2), 11, &Options::default());
    let b = fit(Noise::Gaussian(1.2), 11, &Options::default());
    assert_eq!(a.analysis.loglik, b.analysis.loglik);
    assert_eq!(a.analysis.fitted, b.analysis.fitted);
    for c in 0..3 {
        assert_eq!(a.labels(c), b.labels(c));
    }
}

#[test]
fn a_run_with_nothing_to_fit_or_options_that_cannot_be_used_is_an_error_and_not_a_panic() {
    let none = series_from(">a 100\n>b 50\n".as_bytes(), 10).unwrap();
    let err = analyse(&none, &Options::default()).err().unwrap();
    assert!(err.contains("--expected-coverage"), "{err}");
    // given a coverage, a track of nothing is Err everywhere
    let given = Options {
        expected_coverage: Some(30.0),
        window_len: 10,
        ..Options::default()
    };
    let all = analyse(&none, &given).unwrap();
    assert!(all
        .contigs
        .iter()
        .all(|c| c.labels.iter().all(|&l| usize::from(l) == ERR)));
    assert!(analyse(&[], &given).is_err());
    for bad in [
        Options {
            window_len: 0,
            ..given.clone()
        },
        Options {
            expected_coverage: Some(0.0),
            ..given.clone()
        },
        Options {
            expected_coverage: Some(f64::NAN),
            ..given.clone()
        },
        Options {
            collapsed_comps: 0,
            ..given.clone()
        },
        Options {
            iterations: 0,
            ..given.clone()
        },
        Options {
            tolerance: -1.0,
            ..given.clone()
        },
        Options {
            label_names: ["A".into(), "A".into(), "B".into(), "C".into()],
            ..given.clone()
        },
        Options {
            label_names: ["A b".into(), "D".into(), "B".into(), "C".into()],
            ..given.clone()
        },
        Options {
            track_name: "a\"b".into(),
            ..given.clone()
        },
    ] {
        assert!(analyse(&none, &bad).is_err(), "{bad:?}");
    }
    // a window far above the highest part of Col counts as one multiple above it: coverage of 1e200 is fitted, not turned into NaN
    let huge = series_from(">a 10\n1 10 1e200\n".as_bytes(), 5).unwrap();
    let r = analyse(&huge, &given).unwrap();
    assert!(r.fitted.hap_mean.is_finite() && r.loglik.iter().all(|l| l.is_finite()));
    // a haploid coverage to start from that no density can be computed from is refused, and so is one that is not a number to divide by
    let small = series_from(">a 10\n1 10 3\n".as_bytes(), 5).unwrap();
    for start in [1e200, 1e-320] {
        let given = Options {
            expected_coverage: Some(start),
            ..given.clone()
        };
        let err = analyse(&small, &given).err().unwrap();
        assert!(err.contains("log-likelihood"), "{start}: {err}");
    }
    // one window of one contig fits
    let one = series_from(">a 5\n1 5 7\n".as_bytes(), 16_000).unwrap();
    let r = analyse(&one, &Options::default()).unwrap();
    assert_eq!(r.contigs[0].labels.len(), 1);
}

#[test]
fn a_collapse_far_above_the_highest_part_of_col_does_not_make_the_haploid_windows_dup() {
    // 100 blocks of 20 windows at 20 times the haploid coverage (600, where Col has parts up to 5 times: 150) between stretches of 2,000
    // haploid windows: 1 % of the windows. Without the limit on the means the shared mean and spread went to 65 and 3.6 times it, and 99 % of
    // the windows (the haploid ones) were called Dup.
    let unit = [hap(2000), col(20, 20)];
    let blocks = vec![unit.iter().cycle().take(200).copied().collect::<Vec<_>>()];
    let run = fit_blocks(
        &blocks,
        HAP_MEAN,
        0,
        Noise::Gaussian(1.2),
        41,
        &Options::default(),
    );
    let (share, recall) = run.agreement();
    println!(
        "collapse at 20 times: share {share:.4}, recall Hap {:.4} Col {:.4}; hap mean {:.4}, dispersion {:.4}",
        recall[HAP], recall[COL], run.analysis.fitted.hap_mean, run.analysis.fitted.dispersion
    );
    assert!(recall[HAP] >= 0.99 && recall[COL] >= 0.9, "{recall:?}");
    let fitted = &run.analysis.fitted;
    assert!(
        (fitted.hap_mean - HAP_MEAN).abs() <= 0.05 * HAP_MEAN,
        "{}",
        fitted.hap_mean
    );
    assert!(fitted.dispersion < 2.0, "{}", fitted.dispersion);
}
