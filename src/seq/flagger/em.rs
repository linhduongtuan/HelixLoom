//! Baum-Welch with the ties: the passes over the windows (in log space), and the updates.
//!
//! One iteration is a pass that adds up, over every window of every contig, how much of it each state (and each part of Col) is
//! responsible for (`Stats`), and an update of the parameters from those sums (`maximise`). The parts of Dup, Hap and Col share two
//! parameters, `mu` (the Hap mean) and `v` (the variance in units of the mean), which are updated one after the other: `mu` by the
//! root of a quadratic with `v` as it was, then `v` by its closed form with the new `mu` (a generalised EM: the likelihood does not fall).
//! Contigs are independent, so the passes over them run side by side and their sums are put together in the order of the contigs, which
//! makes the answer the same for any number of cores.

use super::cov::Series;
use super::model::{log_sum_exp, Model, END, ERR_MEAN_MAX, P_MIN, REL_SD_MIN, START};
use super::Options;
use crate::seq::par::par_map;

/// Less than this many windows of expected mass in a state is too little to update it from: its parameters stay.
const MIN_MASS: f64 = 1e-3;

pub struct Fit {
    pub model: Model,
    /// The log-likelihood under the parameters after 0, 1, 2, ... updates.
    pub loglik: Vec<f64>,
    pub converged: bool,
}

/// What the passes over the windows add up to.
#[derive(Clone, Debug, PartialEq)]
pub struct Stats {
    pub loglik: f64,
    /// The expected number of transitions from each state to each.
    pub xi: [[f64; 4]; 4],
    /// For Err, Dup, Hap and each part of Col: the expected number of windows, the sum of their means, and of the squares of their means.
    pub comp: Vec<[f64; 3]>,
}

impl Stats {
    pub fn zero(parts: usize) -> Stats {
        Stats {
            loglik: 0.0,
            xi: [[0.0; 4]; 4],
            comp: vec![[0.0; 3]; 3 + parts],
        }
    }

    fn add(&mut self, other: &Stats) {
        self.loglik += other.loglik;
        for (a, b) in self.xi.iter_mut().flatten().zip(other.xi.iter().flatten()) {
            *a += b;
        }
        for (a, b) in self.comp.iter_mut().zip(&other.comp) {
            for (x, y) in a.iter_mut().zip(b) {
                *x += y;
            }
        }
    }
}

fn log_trans(m: &Model) -> [[f64; 4]; 4] {
    m.trans.map(|row| row.map(f64::ln))
}

/// The passes over one contig.
fn contig_stats(means: &[f64], m: &Model, lt: &[[f64; 4]; 4]) -> Stats {
    let mut stats = Stats::zero(m.col_weights.len());
    let n = means.len();
    if n == 0 {
        return stats;
    }
    let em: Vec<[f64; 4]> = means.iter().map(|&x| m.log_emissions(x)).collect();
    let (log_start, log_end) = (START.ln(), END.ln());
    let mut alpha = vec![[0.0f64; 4]; n];
    for s in 0..4 {
        alpha[0][s] = log_start + em[0][s];
    }
    for t in 1..n {
        for s in 0..4 {
            let from: [f64; 4] = std::array::from_fn(|i| alpha[t - 1][i] + lt[i][s]);
            alpha[t][s] = log_sum_exp(&from) + em[t][s];
        }
    }
    stats.loglik = log_sum_exp(&alpha[n - 1].map(|a| a + log_end));
    let mut beta = vec![[log_end; 4]; n];
    for t in (0..n - 1).rev() {
        for i in 0..4 {
            let to: [f64; 4] = std::array::from_fn(|j| lt[i][j] + em[t + 1][j] + beta[t + 1][j]);
            beta[t][i] = log_sum_exp(&to);
        }
    }
    for t in 0..n {
        let gamma: [f64; 4] =
            std::array::from_fn(|s| (alpha[t][s] + beta[t][s] - stats.loglik).exp());
        let x = means[t];
        let mut put = |j: usize, share: f64| {
            let c = &mut stats.comp[j];
            c[0] += share;
            c[1] += share * x;
            c[2] += share * x * x;
        };
        (0..3).for_each(|s| put(s, gamma[s]));
        let parts = m.col_parts(x);
        let total = log_sum_exp(&parts);
        for (k, p) in parts.iter().enumerate() {
            put(3 + k, gamma[3] * (p - total).exp());
        }
        if t + 1 < n {
            for i in 0..4 {
                for j in 0..4 {
                    let at = alpha[t][i] + lt[i][j] + em[t + 1][j] + beta[t + 1][j] - stats.loglik;
                    stats.xi[i][j] += at.exp();
                }
            }
        }
    }
    stats
}

/// The pass over every contig.
fn expect(series: &[Series], m: &Model) -> Stats {
    let lt = log_trans(m);
    let parts = par_map(series, |s| contig_stats(&s.means, m, &lt));
    let mut all = Stats::zero(m.col_weights.len());
    for p in &parts {
        all.add(p);
    }
    all
}

/// The parameters that the sums make most likely, with the ties; a state that has too little in the sums keeps what it had.
pub fn maximise(model: &Model, s: &Stats) -> Model {
    let mut m = model.clone();
    let tied = &s.comp[1..];
    let multiple = |i: usize| Model::multiple(i + 1);
    let n: f64 = tied.iter().map(|c| c[0]).sum();
    if n >= MIN_MASS {
        let a: f64 = tied
            .iter()
            .enumerate()
            .map(|(i, c)| multiple(i) * c[0])
            .sum();
        let b: f64 = tied
            .iter()
            .enumerate()
            .map(|(i, c)| c[2] / multiple(i))
            .sum();
        let v = model.dispersion;
        let mu = (-n * v + (n * n * v * v + 4.0 * a * b).sqrt()) / (2.0 * a);
        if mu.is_finite() && mu > 0.0 {
            m.hap_mean = mu;
            let spread: f64 = tied
                .iter()
                .enumerate()
                .map(|(i, c)| {
                    let mean = multiple(i) * mu;
                    (c[2] - 2.0 * mean * c[1] + mean * mean * c[0]) / mean
                })
                .sum();
            m.dispersion = (spread / n).max(REL_SD_MIN * REL_SD_MIN * mu);
        }
    }
    update_err(&mut m, &s.comp[0]);
    update_weights(&mut m, &s.comp[3..]);
    update_transitions(&mut m, &s.xi);
    m
}

fn update_err(m: &mut Model, e: &[f64; 3]) {
    if e[0] < MIN_MASS {
        return;
    }
    let mean = (e[1] / e[0]).min(ERR_MEAN_MAX * m.hap_mean);
    let var = (e[2] - 2.0 * mean * e[1] + mean * mean * e[0]) / e[0];
    m.err_mean = mean;
    m.err_var = var.max((REL_SD_MIN * m.hap_mean).powi(2));
}

fn update_weights(m: &mut Model, parts: &[[f64; 3]]) {
    let total: f64 = parts.iter().map(|c| c[0]).sum();
    if total < MIN_MASS {
        return;
    }
    let raw: Vec<f64> = parts.iter().map(|c| (c[0] / total).max(P_MIN)).collect();
    let sum: f64 = raw.iter().sum();
    m.col_weights = raw.iter().map(|w| w / sum).collect();
}

fn update_transitions(m: &mut Model, xi: &[[f64; 4]; 4]) {
    for (row, counts) in m.trans.iter_mut().zip(xi) {
        let total: f64 = counts.iter().sum();
        if total < MIN_MASS {
            continue;
        }
        let raw = counts.map(|c| (c / total).max(P_MIN));
        let sum: f64 = raw.iter().sum();
        *row = raw.map(|p| p / sum * (1.0 - END));
    }
}

/// Fits the model: passes and updates until no parameter moves by the tolerance or more, or the iterations given are done.
pub fn fit(series: &[Series], start: &Model, o: &Options) -> Fit {
    let mut model = start.clone();
    let mut stats = expect(series, &model);
    let mut loglik = vec![stats.loglik];
    let mut converged = false;
    for _ in 0..o.iterations {
        let next = maximise(&model, &stats);
        let change = next.max_change(&model);
        model = next;
        stats = expect(series, &model);
        loglik.push(stats.loglik);
        if change < o.tolerance {
            converged = true;
            break;
        }
    }
    Fit {
        model,
        loglik,
        converged,
    }
}
