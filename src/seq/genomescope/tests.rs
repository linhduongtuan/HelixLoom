mod hostile;

use super::model::{nbinom, predict, unique, Params};
use super::report::{bases, percent, summary, text};
use super::*;
use crate::seq::dna::revcom;
use crate::seq::kmer::{spectrum, Counts};
use crate::seq::minimap::sim::{genome, noisy, Rng};

fn near(value: f64, wanted: f64, share: f64) -> bool {
    (value - wanted).abs() <= share * wanted.abs()
}

#[test]
fn the_negative_binomial_is_that_of_the_textbook() {
    // size 2 and mean 3: P(x) = (x + 1) p^2 (1 - p)^x with p = 0.4
    let got = nbinom(2.0, 3.0, 30);
    for (x, &p) in got.iter().enumerate() {
        let wanted = (x + 1) as f64 * 0.16 * 0.6f64.powi(x as i32);
        assert!(near(p, wanted, 1e-12), "{x}: {p} {wanted}");
    }
    // a size without end is the Poisson distribution
    let got = nbinom(1e15, 4.0, 10);
    assert!(near(got[0], (-4f64).exp(), 1e-9) && near(got[4], (-4f64).exp() * 256.0 / 24.0, 1e-9));
    assert!(nbinom(-1.0, 3.0, 2)[1].is_nan() && nbinom(1.0, 0.0, 2)[1].is_nan());
    // far past the peak there is nothing, also for the widest spectrum
    assert_eq!(nbinom(100.0, 20.0, 200_000)[199_999], 0.0);
}

#[test]
fn a_spectrum_is_read_without_its_nought_and_its_last_line() {
    let jellyfish = "0 7\n1 100\n2 20\n5 9\n6 1000\n";
    let got = Spectrum::parse(jellyfish).unwrap();
    // coverages that are left out have no k-mers
    assert_eq!(got.counts, [100.0, 20.0, 0.0, 0.0, 9.0]);
    let kat = "# k: 21\n# distinct k-mers: 3\n###\n1\t100\n2\t20\n3\t5\n";
    assert_eq!(Spectrum::parse(kat).unwrap().counts, [100.0, 20.0]);
    for bad in ["1 2 3\n", "1\n", "a 2\n", "1 -2\n", "2 1\n2 1\n"] {
        assert!(Spectrum::parse(bad).is_err(), "{bad}");
    }
    let said = Spectrum::parse("1 1\n2000000 1\n3000000 1\n").unwrap_err();
    assert!(said.contains("2000000"), "{said}");
}

/// The spectrum of a model, with errors at the low coverages.
fn made_up(p: &Params, k: usize, n: usize) -> Spectrum {
    let mut counts: Vec<f64> = predict(p, k, n)[1..].iter().map(|v| v.round()).collect();
    for (i, wrong) in [2e6, 3e5, 4e4, 5e3, 600.0, 70.0, 8.0].iter().enumerate() {
        counts[i] += wrong;
    }
    Spectrum { counts }
}

const K: usize = 21;
const TRUTH: Params = [0.1, 0.01, 40.0, 0.5, 1e6];

#[test]
fn the_model_that_a_spectrum_was_made_from_is_found_again() {
    let analysis = analyze(
        &made_up(&TRUTH, K, 400),
        Settings {
            k: K,
            read_length: 150,
            max_coverage: None,
        },
    )
    .unwrap();
    let model = analysis.best.as_ref().unwrap();
    for (found, truth) in model.fit.params.iter().zip(TRUTH) {
        assert!(near(*found, truth, 0.02), "{:?}", model.fit.params);
    }
    let (s, curves) = summary(&analysis, K);
    let mean = |p: [f64; 2]| (p[0] + p[1]) / 2.0;
    assert!(near(mean(s.heterozygosity), 0.01, 0.02), "{s:?}");
    // the haploid length of this model is (1 + d) times its length
    assert!(near(mean(s.haploid), 1.1e6, 0.03), "{s:?}");
    assert!(near(mean(s.unique) + mean(s.repeat), mean(s.haploid), 1e-9));
    assert!(
        s.haploid[0] <= s.haploid[1] && s.model_fit[0] > 0.99,
        "{s:?}"
    );
    // the errors that were put in: so many k-mers among all, from so many wrong bases
    let wrong: f64 = [2e6, 3e5, 4e4, 5e3, 600.0, 70.0, 8.0]
        .iter()
        .enumerate()
        .map(|(i, n)| (i + 1) as f64 * n)
        .sum();
    let total: f64 = analysis
        .counts
        .iter()
        .enumerate()
        .map(|(i, n)| (i + 1) as f64 * n)
        .sum();
    let share = 1.0 - (1.0 - s.error_rate).powi(K as i32);
    assert!(
        near(share, wrong / total, 0.02),
        "{share} {}",
        wrong / total
    );
    assert_eq!(curves.unwrap().full.len(), 401);
}

#[test]
fn the_unique_curve_is_the_model_without_its_duplications() {
    let none: Params = [0.0, 0.01, 40.0, 0.5, 1e6];
    assert_eq!(unique(&none, K, 200), predict(&none, K, 200));
    let some = unique(&TRUTH, K, 200)[160];
    assert!(some < predict(&TRUTH, K, 200)[160]);
}

/// A model with the given score and heterozygosity.
fn scored(squares: f64, het: f64) -> Model {
    Model {
        fit: Fit {
            params: [0.0, het, 20.0, 0.5, 1.0],
            errors: [0.0; 5],
            sigma: 0.0,
            freedom: 1,
        },
        score: Score {
            squares,
            all: 0.0,
            full: 0.0,
        },
    }
}

#[test]
fn a_far_higher_heterozygosity_wins_over_a_score_that_is_a_little_better() {
    // within a fifth of each other, the heterozygosities more than ten times apart
    assert!(beats(&scored(110.0, 0.02), &scored(100.0, 0.001)));
    assert!(!beats(&scored(100.0, 0.001), &scored(110.0, 0.02)));
    // not ten times apart, or not so near: the better score wins
    assert!(!beats(&scored(110.0, 0.009), &scored(100.0, 0.001)));
    assert!(!beats(&scored(130.0, 0.02), &scored(100.0, 0.001)));
    assert!(beats(&scored(99.0, 0.001), &scored(100.0, 0.001)));
    assert!(!beats(&scored(100.0, 0.001), &scored(100.0, 0.001)));
}

#[test]
fn a_spectrum_without_a_peak_gives_the_failure_that_genomescope_writes() {
    let flat = Spectrum {
        counts: vec![0.0; 40],
    };
    let settings = Settings {
        k: K,
        read_length: 100,
        max_coverage: None,
    };
    let analysis = analyze(&flat, settings).unwrap();
    assert!(analysis.best.is_none());
    let (s, curves) = summary(&analysis, K);
    assert!(curves.is_none());
    let said = text(&s, K);
    assert!(said.contains("Heterozygosity                -100%             -100%"));
    assert!(said.contains("Genome Haploid Length         -1 bp             -1 bp"));
    let short = Spectrum {
        counts: vec![1.0; 14],
    };
    assert!(analyze(&short, settings).is_err());
    let wrong = Settings { k: 100, ..settings };
    assert!(analyze(&flat, wrong).is_err());
}

#[test]
fn numbers_are_written_as_the_script_writes_them() {
    assert_eq!(percent(0.005_001_234_56), "0.500123%");
    assert_eq!(percent(0.969_999_99), "97%");
    assert_eq!(percent(-1.0), "-100%");
    assert_eq!(percent(f64::NAN), "NA%");
    assert_eq!(bases(1_234_567.4), "1,234,567 bp");
    assert_eq!(bases(999.5), "1,000 bp");
    assert_eq!(bases(-1.0), "-1 bp");
    assert_eq!(bases(-0.2), "0 bp");
}

/// Reads of 100 bases, with errors, from two copies of a genome that differ at the share `het` of their places.
pub(super) fn diploid_reads(
    size: usize,
    het: f64,
    depth: usize,
    wrong: f64,
    seed: u32,
) -> Vec<Vec<u8>> {
    let mut r = Rng::new(seed + 1);
    let one = genome(size, seed);
    let other = noisy(&one, het, 0.0, 0.0, &mut r);
    let mut reads = Vec::new();
    for i in 0..size * depth / 100 {
        let copy = if i % 2 == 0 { &one } else { &other };
        let start = r.below(size - 99);
        let read = noisy(&copy[start..start + 100], wrong, 0.0, 0.0, &mut r);
        reads.push(if r.chance(0.5) { revcom(&read) } else { read });
    }
    reads
}

#[test]
fn size_heterozygosity_and_errors_of_a_simulated_diploid_genome_are_found() {
    let reads = diploid_reads(100_000, 0.01, 60, 0.005, 7);
    let seqs: Vec<&[u8]> = reads.iter().map(Vec::as_slice).collect();
    let counts = Counts::count(&seqs, K).unwrap();
    let bins = spectrum(&counts, 1, 1000);
    let spectrum = Spectrum {
        counts: bins[1..1000].iter().map(|&n| n as f64).collect(),
    };
    let settings = Settings {
        k: K,
        read_length: 100,
        max_coverage: None,
    };
    let analysis = analyze(&spectrum, settings).unwrap();
    let (s, _) = summary(&analysis, K);
    let mean = |p: [f64; 2]| (p[0] + p[1]) / 2.0;
    // a random genome has hardly a repeat of 21 bases
    println!("{}", text(&s, K));
    assert!(near(mean(s.haploid), 100_000.0, 0.05), "{s:?}");
    assert!(near(mean(s.heterozygosity), 0.01, 0.15), "{s:?}");
    assert!(near(s.error_rate, 0.005, 0.2), "{s:?}");
    assert!(mean(s.repeat).abs() < 5000.0, "{s:?}");
}

#[test]
fn peaks_narrower_than_poisson_are_fitted_at_the_least_overdispersion() {
    // each peak a binomial of half its trials: the variance is half the mean, which no negative binomial has
    let peak = |trials: u32, weight: f64| {
        let mut p = 0.5f64.powi(trials as i32);
        let mut out = Vec::new();
        for x in 0..=trials {
            out.push(weight * p);
            p *= f64::from(trials - x) / f64::from(x + 1);
        }
        out
    };
    let (one, two) = (peak(40, 4_000.0), peak(80, 8_000.0));
    let y: Vec<f64> = (5..=100)
        .map(|x| one.get(x).unwrap_or(&0.0) + two.get(x).unwrap_or(&0.0))
        .collect();
    let fitted = super::fit::fit(&y, 5, K, [0.0, 0.0, 20.0, 0.5, 20_000.0]);
    let fitted = fitted.expect("a fit at the edge is a fit");
    let [_, _, kmercov, bias, _] = fitted.params;
    assert!(near(kmercov, 20.0, 0.02), "{fitted:?}");
    // on the floor, not somewhere on the way to nought
    assert!((1e-6..1e-3).contains(&bias), "{fitted:?}");
    assert!(fitted.errors.iter().all(|e| e.is_finite()), "{fitted:?}");
}
