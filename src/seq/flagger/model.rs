//! The parameters of the model and the density of a window under each state.
//!
//! Four states. Each window's mean coverage `x` is Gaussian under each of them:
//!
//! * **Err**: its own mean and variance (free, but the mean is held to a quarter of the haploid mean at most);
//! * **Dup**: mean `mu / 2`; **Hap**: mean `mu`; **Col**: a mixture of `K` components of mean `2 mu`, `3 mu`, ... `(K+1) mu`, with weights;
//! * the variance of Dup, Hap and each part of Col is `v` times its mean (one `v` for all). That tie is this program's choice: the document
//!   of the negative binomial mixture ties the variances like the means, and the example emission table of the HMM has variances 1.2
//!   times the means, but the five documents do not say what the HMM itself does.
//!
//! Between windows the states follow a transition matrix whose rows sum to `1 - END`; a contig ends after its last window with
//! probability `END` and starts in each state with probability `START` (both fixed, as in the documents' tables).

/// The probability that a contig ends after a window, fixed (the documents' transition tables have an `End` column of 1e-4).
pub const END: f64 = 1e-4;
/// The probability of each state at the first window of a contig, fixed (the documents' `Start` row of 0.25).
pub const START: f64 = 0.25;
/// The smallest relative standard deviation of a state: a state does not shrink to a spike on windows that are all alike.
pub const REL_SD_MIN: f64 = 0.01;
/// The smallest probability of a transition or a weight: nothing is made impossible by the data of one run.
pub const P_MIN: f64 = 1e-6;
/// Err may not have a mean above this share of the haploid mean, so that it cannot take the place of Dup.
pub const ERR_MEAN_MAX: f64 = 0.25;

#[derive(Clone, Debug, PartialEq)]
pub struct Model {
    /// `mu`, the mean of Hap.
    pub hap_mean: f64,
    /// `v`, the variance of Dup, Hap and the parts of Col in units of their means.
    pub dispersion: f64,
    pub err_mean: f64,
    pub err_var: f64,
    /// The weights of the parts of Col (which sum to 1).
    pub col_weights: Vec<f64>,
    /// `trans[i][j]`: from state `i` to state `j`.
    pub trans: [[f64; 4]; 4],
}

fn log_normal(x: f64, mean: f64, var: f64) -> f64 {
    -0.5 * ((x - mean).powi(2) / var + (2.0 * std::f64::consts::PI * var).ln())
}

/// `ln(sum(exp(v)))` of the numbers, without overflow.
pub fn log_sum_exp(values: &[f64]) -> f64 {
    let top = values.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    if top == f64::NEG_INFINITY {
        return top;
    }
    top + values.iter().map(|v| (v - top).exp()).sum::<f64>().ln()
}

impl Model {
    /// How many times the haploid mean the mean of component `j` is. The components are counted as the sums of the passes have them:
    /// 0 is Err (no multiple), 1 is Dup (1/2), 2 is Hap, and 3 on are the parts of Col (2, 3, ...).
    pub fn multiple(j: usize) -> f64 {
        match j {
            1 => 0.5,
            2 => 1.0,
            _ => (j - 1) as f64,
        }
    }

    pub fn component_mean(&self, j: usize) -> f64 {
        Model::multiple(j) * self.hap_mean
    }

    pub fn component_var(&self, j: usize) -> f64 {
        self.dispersion * self.component_mean(j)
    }

    /// The natural log of the density of each part of Col at `x`, with its weight.
    pub fn col_parts(&self, x: f64) -> Vec<f64> {
        self.col_weights
            .iter()
            .enumerate()
            .map(|(k, w)| {
                w.ln() + log_normal(x, self.component_mean(3 + k), self.component_var(3 + k))
            })
            .collect()
    }

    /// The natural log of the density of a window of mean `x` under each state.
    pub fn log_emissions(&self, x: f64) -> [f64; 4] {
        [
            log_normal(x, self.err_mean, self.err_var),
            log_normal(x, self.component_mean(1), self.component_var(1)),
            log_normal(x, self.component_mean(2), self.component_var(2)),
            log_sum_exp(&self.col_parts(x)),
        ]
    }

    /// The largest change of any parameter from `other` to `self` (the weights and probabilities as they are, the means and variances in
    /// the units of coverage).
    pub fn max_change(&self, other: &Model) -> f64 {
        let singles = [
            (self.hap_mean, other.hap_mean),
            (self.dispersion, other.dispersion),
            (self.err_mean, other.err_mean),
            (self.err_var, other.err_var),
        ];
        let weights = self
            .col_weights
            .iter()
            .zip(&other.col_weights)
            .map(|(a, b)| (*a, *b));
        let trans = self
            .trans
            .iter()
            .flatten()
            .zip(other.trans.iter().flatten())
            .map(|(a, b)| (*a, *b));
        singles
            .into_iter()
            .chain(weights)
            .chain(trans)
            .map(|(a, b)| (a - b).abs())
            .fold(0.0, f64::max)
    }
}
