//! The numbers: the 2 x 2 table of a gene and a trait, Fisher's exact test, the exact binomial test and the corrections for many tests.

/// A gene against a trait, counted in isolates.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Table {
    pub with_present: u32,
    pub without_present: u32,
    pub with_absent: u32,
    pub without_absent: u32,
}

impl Table {
    /// Counts the isolates that have a value for the trait.
    pub fn count(present: &[bool], measured: impl IntoIterator<Item = Option<bool>>) -> Table {
        let mut t = Table::default();
        for (&has, value) in present.iter().zip(measured) {
            let Some(with) = value else { continue };
            *match (has, with) {
                (true, true) => &mut t.with_present,
                (true, false) => &mut t.without_present,
                (false, true) => &mut t.with_absent,
                (false, false) => &mut t.without_absent,
            } += 1;
        }
        t
    }

    /// The percentage of the isolates with the trait that have the gene.
    pub fn sensitivity(&self) -> f64 {
        100.0 * f64::from(self.with_present) / f64::from(self.with_present + self.with_absent)
    }

    /// The percentage of the isolates without the trait that lack the gene.
    pub fn specificity(&self) -> f64 {
        100.0 * f64::from(self.without_absent)
            / f64::from(self.without_present + self.without_absent)
    }

    /// Over 1 when the gene goes with the trait; infinite when no isolate breaks that.
    pub fn odds_ratio(&self) -> f64 {
        (f64::from(self.with_present) * f64::from(self.without_absent))
            / (f64::from(self.without_present) * f64::from(self.with_absent))
    }
}

/// The natural logarithms of the factorials up to a number.
pub struct LnFactorials(Vec<f64>);

impl LnFactorials {
    pub fn new(up_to: usize) -> LnFactorials {
        let mut sum = 0.0;
        let all = std::iter::once(0.0)
            .chain((1..=up_to).map(|i| {
                sum += (i as f64).ln();
                sum
            }))
            .collect();
        LnFactorials(all)
    }

    fn choose(&self, n: u32, k: u32) -> f64 {
        self.0[n as usize] - self.0[k as usize] - self.0[(n - k) as usize]
    }
}

/// The natural logarithm of the two-sided p value of Fisher's exact test: of all tables with the same margins, the share of those no more
/// likely than this one. As a logarithm, since in thousands of isolates the p value can be too small for a number.
pub fn ln_fisher(f: &LnFactorials, t: &Table) -> f64 {
    let present = t.with_present + t.without_present;
    let with = t.with_present + t.with_absent;
    let all = present + t.with_absent + t.without_absent;
    // how likely it is that `x` of the isolates with the gene have the trait
    let ln_p =
        |x: u32| f.choose(with, x) + f.choose(all - with, present - x) - f.choose(all, present);
    // a table as likely as the observed one counts, so there is room for the rounding of its logarithm
    let most = ln_p(t.with_present) + 1e-7;
    let counted: Vec<f64> = ((present + with).saturating_sub(all)..=present.min(with))
        .map(ln_p)
        .filter(|&l| l <= most)
        .collect();
    let top = counted.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let sum: f64 = counted.iter().map(|l| (l - top).exp()).sum();
    (top + sum.ln()).min(0.0)
}

/// The two-sided exact binomial test of `k` in `n` against a half: the chance of a count at least as far from `n / 2`.
pub fn binomial(f: &LnFactorials, k: u32, n: u32) -> f64 {
    let tail = k.min(n - k);
    let sum: f64 = (0..=n)
        .filter(|&i| i.min(n - i) <= tail)
        .map(|i| (f.choose(n, i) - f64::from(n) * std::f64::consts::LN_2).exp())
        .sum();
    sum.min(1.0)
}

/// The logarithm of a p value times the number of tests, and no more than that of 1.
pub fn ln_bonferroni(ln_p: f64, tests: usize) -> f64 {
    (ln_p + (tests as f64).ln()).min(0.0)
}

/// The logarithm of the Benjamini-Hochberg adjusted value of each p value (given as logarithms), in the order given.
pub fn ln_benjamini_hochberg(ln_p: &[f64]) -> Vec<f64> {
    let mut order: Vec<usize> = (0..ln_p.len()).collect();
    order.sort_by(|&a, &b| ln_p[a].total_cmp(&ln_p[b]));
    let mut adjusted = vec![0.0; ln_p.len()];
    let mut least: f64 = 0.0;
    for (rank, &i) in order.iter().enumerate().rev() {
        least = least.min(ln_p[i] + (ln_p.len() as f64 / (rank + 1) as f64).ln());
        adjusted[i] = least;
    }
    adjusted
}

#[cfg(test)]
mod tests;
