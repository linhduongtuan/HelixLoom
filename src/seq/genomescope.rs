//! The size, heterozygosity and repeats of a genome from the k-mer spectrum of its short reads, after GenomeScope 1.0 (Vurture et al.,
//! *Bioinformatics* 2017, 33:2202; github.com/schatzlab/genomescope, Apache-2.0, whose `genomescope.R` this follows). `helixloom
//! genomescope`.
//!
//! The model (`model`) is fitted (`fit`) from two first guesses of the coverage, the highest point of the spectrum and half of it, and in
//! four rounds that leave out more and more of the low coverages where the errors are; the best of all is reported (`report`, `plot`).
//!
//! Where this differs from `genomescope.R`:
//! - the fit is by Levenberg and Marquardt with at most 200 steps (50 over more than 10,000 coverages), where the script uses R's `nls`
//!   with at most 20 (its second try, with `port`, is never reached: a failed `try` leaves the model unset). The two need not stop at the same numbers, nor fail on the same
//!   data. The script was not run (that needs R, which is not installed);
//! - a fit whose standard error of the heterozygosity is above 50 % (or whose heterozygosity is 100 % or more) is not used: without it a
//!   genome with no heterozygosity was reported at half its size, with bounds of thousands of percent;
//! - the overdispersion has a floor just above nought, and a fit that ends on it is taken when it accounts for half of the k-mers;
//! - the read error rate is the exact root of the script's equation (its `uniroot` stops within about 0.0001 of it);
//! - a spectrum with coverages left out (jellyfish without `--full`) has them as noughts, where the script counts rows;
//! - a fit whose lower bound of the coverage is below 1 is not used (the script stops there);
//! - reads may be given in the place of a spectrum: they are counted here, and their mean length is the read length;
//! - `model.txt` is this program's own table, not R's print of the fit; the first line of `summary.txt` says that it was rebuilt here;
//! - `-m` below 15 is refused, as is a k that is not below the read length, and a spectrum without a `# k:` line is taken as k = 21 (the
//!   script is always told k); under `-m` the plots show the coverages that were kept;
//! - the plots are SVG; there is no `progress.txt`, no web page, and no GenomeScope 2.0 (polyploid genomes).

pub mod cli;
mod fit;
mod model;
mod plot;
mod report;

pub use fit::Fit;

/// Rounds, and how many more low coverages each leaves out.
const ROUNDS: usize = 4;
const SHIFT: usize = 5;
/// The lowest point of the first coverages parts the errors from the genome.
const TYPICAL_ERROR: usize = 15;
/// Two scores this near are taken as one, and the fit with the far higher heterozygosity (this many times) is then kept.
const SCORE_CLOSE: f64 = 0.20;
const HET_FOLD: f64 = 10.0;
/// A fit says something of the heterozygosity only when its standard error is no larger than this (and it is below one); and a fit that
/// ended with the least overdispersion must account for this share of the k-mers.
const MOST_HET_ERROR: f64 = 0.5;
const LEAST_EXPLAINED: f64 = 0.5;
/// The highest coverage a spectrum may have.
pub const MOST_COVERAGE: usize = 1_000_000;

/// A k-mer spectrum: `counts[i]` distinct k-mers were seen `i + 1` times.
#[derive(Debug, PartialEq)]
pub struct Spectrum {
    pub counts: Vec<f64>,
}

impl Spectrum {
    /// Lines of a coverage and a number of k-mers, as `jellyfish histo` or `helixloom kat hist` write them (`#` lines are passed over).
    /// A line of coverage 0 is left out, and so is the last line, which holds everything higher.
    pub fn parse(text: &str) -> Result<Spectrum, String> {
        let mut rows: Vec<(usize, f64)> = Vec::new();
        for (i, line) in text.lines().enumerate() {
            let line = line.trim();
            if line.is_empty() || line.starts_with('#') {
                continue;
            }
            let bad = || {
                format!(
                    "line {}: a coverage and a number of k-mers are expected, not {line:?}",
                    i + 1
                )
            };
            let mut words = line.split_whitespace();
            let (Some(x), Some(n), None) = (words.next(), words.next(), words.next()) else {
                return Err(bad());
            };
            let x: usize = x.parse().map_err(|_| bad())?;
            let n: u64 = n.parse().map_err(|_| bad())?;
            if rows.last().is_some_and(|&(before, _)| before >= x) {
                return Err(format!("line {}: the coverages must rise", i + 1));
            }
            rows.push((x, n as f64));
        }
        rows.pop();
        rows.retain(|r| r.0 > 0);
        let most = rows.last().map_or(0, |r| r.0);
        if most > MOST_COVERAGE {
            return Err(format!(
                "a coverage of {most} is more than the {MOST_COVERAGE} that is taken"
            ));
        }
        let mut counts = vec![0.0; most];
        for (x, n) in rows {
            counts[x - 1] = n;
        }
        Ok(Spectrum { counts })
    }
}

/// How well a fit explains the spectrum, errors left out.
#[derive(Clone, Copy, Debug)]
pub struct Score {
    /// The sum of the squares of what is left over.
    pub squares: f64,
    /// The share of the k-mers that the model accounts for: over all coverages, and up to five times that of one copy (not a number
    /// when the spectrum does not reach so far).
    pub all: f64,
    pub full: f64,
}

#[derive(Clone, Debug)]
pub struct Model {
    pub fit: Fit,
    pub score: Score,
}

/// The error k-mers at each coverage up to `floor`, the coverage of one copy at its lowest: what the model does not account for, from
/// coverage 1 up to the first place where there is less than one k-mer of it. The second answer is that place.
fn errors(counts: &[f64], predicted: &[f64], floor: usize) -> (Vec<f64>, usize) {
    let mut left: Vec<f64> = (1..=floor).map(|x| counts[x - 1] - predicted[x]).collect();
    let first = left.iter().position(|&e| e < 1.0).map_or(floor, |i| i + 1);
    for e in left.iter_mut().skip(first) {
        *e = 0.0;
    }
    (left, first)
}

/// The lowest likely coverage of one copy as a whole number, when it lies in the spectrum.
fn floor_of(fit: &Fit, n: usize) -> Option<usize> {
    let floor = (fit.params[2] - 2.0 * fit.errors[2]).floor();
    (floor >= 1.0 && floor <= n as f64).then_some(floor as usize)
}

fn score(fit: &Fit, counts: &[f64], k: usize) -> Option<Score> {
    // without heterozygosity a genome has one peak, and a fit that puts it at one copy leaves the heterozygosity anywhere at all
    let told = fit.errors[1] <= MOST_HET_ERROR && fit.params[1] < 1.0;
    if !told {
        return None;
    }
    let n = counts.len();
    let floor = floor_of(fit, n)?;
    let predicted = model::predict(&fit.params, k, n);
    let (_, first) = errors(counts, &predicted, floor);
    // what is left over and what there is, from `first` up to `last`
    let over = |last: usize| {
        let (mut squares, mut apart, mut there) = (0.0, 0.0, 0.0);
        for x in first..=last {
            let d = counts[x - 1] - predicted[x];
            (squares, apart, there) = (squares + d * d, apart + d.abs(), there + counts[x - 1]);
        }
        (squares, 1.0 - apart / there)
    };
    let (squares, all) = over(n);
    let explains = all >= LEAST_EXPLAINED;
    if fit.params[3] <= fit::LEAST_BIAS && !explains {
        return None;
    }
    let full = match 5 * floor <= n {
        true => over(5 * floor).1,
        false => f64::NAN,
    };
    Some(Score { squares, all, full })
}

/// Whether `a` is to be taken rather than `b`.
fn beats(a: &Model, b: &Model) -> bool {
    let (x, y) = (a.score.squares, b.score.squares);
    let close = (x - y).abs() / x.max(y) < SCORE_CLOSE;
    let (one, other) = (a.fit.params[1], b.fit.params[1]);
    (close && other * HET_FOLD < one) || (!(close && one * HET_FOLD < other) && x < y)
}

/// One round: the coverages from `from` on, fitted from both first guesses.
fn round(counts: &[f64], from: usize, k: usize, read_length: usize) -> Option<Model> {
    let y = &counts[from - 1..];
    let kmers: f64 = y
        .iter()
        .enumerate()
        .map(|(i, n)| (from + i) as f64 * n)
        .sum();
    // the first highest point
    let top = y
        .iter()
        .enumerate()
        .fold(0, |best, (i, &n)| match n > y[best] {
            true => i,
            false => best,
        });
    let reads = kmers / (read_length - k + 1) as f64;
    let [one, half] = [1.0, 0.5].map(|share| {
        let coverage = (from + top) as f64 * share;
        let length = reads * (read_length - k) as f64 / coverage;
        let fitted = fit::fit(y, from, k, [0.0, 0.0, coverage, 0.5, length])?;
        let score = score(&fitted, counts, k)?;
        Some(Model { fit: fitted, score })
    });
    match (one, half) {
        (Some(a), Some(b)) => Some(if beats(&a, &b) { a } else { b }),
        (a, b) => a.or(b),
    }
}

/// What to analyse the spectrum with.
#[derive(Clone, Copy, Debug)]
pub struct Settings {
    pub k: usize,
    /// Only the first guesses depend on it.
    pub read_length: usize,
    /// Coverages above this are left out.
    pub max_coverage: Option<usize>,
}

/// The answer: the coverages that were looked at, and the best model, if any converged.
pub struct Analysis {
    pub counts: Vec<f64>,
    pub best: Option<Model>,
}

pub fn analyze(spectrum: &Spectrum, s: Settings) -> Result<Analysis, String> {
    if s.k == 0 || s.k >= s.read_length {
        return Err(format!(
            "k must be from 1 to less than the read length ({}), not {}.",
            s.read_length, s.k
        ));
    }
    let n = spectrum
        .counts
        .len()
        .min(s.max_coverage.unwrap_or(usize::MAX));
    let counts = spectrum.counts[..n].to_vec();
    if n < TYPICAL_ERROR {
        return Err(format!(
            "The spectrum has {n} coverages: at least {TYPICAL_ERROR} are needed."
        ));
    }
    let start = (0..TYPICAL_ERROR).fold(0, |best, i| match counts[i] < counts[best] {
        true => i,
        false => best,
    }) + 1;
    let mut best: Option<Model> = None;
    for from in (0..ROUNDS)
        .map(|r| start + SHIFT * r)
        .filter(|&from| from < n)
    {
        if let Some(found) = round(&counts, from, s.k, s.read_length) {
            if best.as_ref().is_none_or(|b| beats(&found, b)) {
                best = Some(found);
            }
        }
    }
    Ok(Analysis { counts, best })
}

#[cfg(test)]
mod tests;
