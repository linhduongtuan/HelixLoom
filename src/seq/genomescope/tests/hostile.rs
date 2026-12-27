//! Spectra that a diploid model can be wrong about, and outputs that must stay usable.

use super::super::model::{predict, Params};
use super::super::report::{percent, summary};
use super::super::*;
use super::diploid_reads;
use crate::seq::kmer::{spectrum, Counts};
use crate::seq::minimap::sim::Rng;

const K: usize = 21;

fn analysed(counts: Vec<f64>) -> Analysis {
    let s = Settings {
        k: K,
        read_length: 100,
        max_coverage: None,
    };
    analyze(&Spectrum { counts }, s).unwrap()
}

/// A genome of one copy (or two alike) with the k-mer coverage `p[2]`, counting noise and errors.
fn noisy_model(p: &Params, n: usize, seed: u32) -> Vec<f64> {
    let mut r = Rng::new(seed);
    let mut out: Vec<f64> = predict(p, K, n)[1..]
        .iter()
        .map(|&v| {
            let z: f64 = (0..12)
                .map(|_| f64::from(r.next()) / 4_294_967_296.0)
                .sum::<f64>()
                - 6.0;
            (v + z * v.sqrt()).round().max(0.0)
        })
        .collect();
    let mut wrong = 2e6;
    for v in out.iter_mut() {
        *v += f64::round(wrong);
        wrong /= 8.0;
    }
    out
}

fn homozygous_reads() -> Vec<f64> {
    let reads = diploid_reads(100_000, 0.0, 60, 0.005, 7);
    let seqs: Vec<&[u8]> = reads.iter().map(Vec::as_slice).collect();
    let counts = Counts::count(&seqs, K).unwrap();
    spectrum(&counts, 1, 1000)[1..1000]
        .iter()
        .map(|&n| n as f64)
        .collect()
}

fn whole_size(counts: Vec<f64>, size: f64) {
    let (s, _) = summary(&analysed(counts), K);
    let mean = (s.haploid[0] + s.haploid[1]) / 2.0;
    assert!((mean / size - 1.0).abs() < 0.05, "{s:?}");
    assert!(
        s.heterozygosity[0] > -0.5 && s.heterozygosity[1] < 0.5,
        "{s:?}"
    );
}

#[test]
fn simulated_reads_without_heterozygosity_give_the_whole_size() {
    whole_size(homozygous_reads(), 100_000.0);
}

#[test]
fn an_overdispersed_single_peak_gives_the_whole_size() {
    whole_size(noisy_model(&[0.0, 0.0, 20.0, 0.5, 1e6], 600, 1), 1e6);
}

#[test]
fn a_fit_on_the_floor_that_explains_nothing_is_not_taken() {
    let mut counts = vec![0.0; 100];
    (counts[0], counts[19], counts[39]) = (5000.0, 1000.0, 1000.0);
    let a = analysed(counts);
    if let Some(m) = &a.best {
        assert!(m.score.all >= 0.0, "{m:?}");
    }
}

#[test]
fn small_percentages_are_written_as_r_writes_them() {
    // R: paste(signif(1e-6, 6) * 100, "%", sep = "") is "1e-04%" (R's as.character; R was not run here)
    assert_eq!(percent(1e-6), "1e-04%");
}

#[test]
fn the_plot_of_a_wide_spectrum_can_be_opened() {
    // as `jellyfish histo -h 1000000` gives, with a thin tail
    let mut counts = noisy_model(&[0.1, 0.01, 40.0, 0.5, 1e6], 1_000_000, 3);
    counts.iter_mut().skip(1000).for_each(|v| *v += 1.0);
    let files = super::super::cli::files(&analysed(counts), K);
    assert!(files[3].1.len() < 5_000_000, "{} bytes", files[3].1.len());
}

#[test]
fn a_low_coverage_that_needs_many_steps_still_gives_the_size() {
    let reads = diploid_reads(100_000, 0.02, 14, 0.005, 3);
    let seqs: Vec<&[u8]> = reads.iter().map(Vec::as_slice).collect();
    let counts = Counts::count(&seqs, K).unwrap();
    let bins = spectrum(&counts, 1, 1000);
    let analysis = analysed(bins[1..1000].iter().map(|&n| n as f64).collect());
    let (s, _) = summary(&analysis, K);
    let size = (s.haploid[0] + s.haploid[1]) / 2.0;
    assert!((size - 100_000.0).abs() < 15_000.0, "{s:?}");
}
