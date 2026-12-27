//! What the best model says of the genome: `summary.txt` as GenomeScope writes it, and `model.txt` as a table of this program's own.

use super::model::{predict, unique, NAMES};
use super::{errors, floor_of, Analysis, Model};

/// The numbers of the report. Pairs are the lowest and the highest likely value (two standard errors either way); all are -1 when no
/// model converged, as the script has it.
#[derive(Debug, PartialEq)]
pub struct Summary {
    pub heterozygosity: [f64; 2],
    pub haploid: [f64; 2],
    pub repeat: [f64; 2],
    pub unique: [f64; 2],
    /// The share of k-mers that the model accounts for, over all coverages and up to five peaks.
    pub model_fit: [f64; 2],
    pub error_rate: f64,
}

/// The curves of the best model at the coverages 0 to the last: for the plots.
pub struct Curves {
    pub full: Vec<f64>,
    pub unique: Vec<f64>,
    /// The k-mers that are errors, from coverage 1.
    pub errors: Vec<f64>,
}

fn curves(model: &Model, counts: &[f64], k: usize) -> Option<Curves> {
    let floor = floor_of(&model.fit, counts.len())?;
    let full = predict(&model.fit.params, k, counts.len());
    let (errors, _) = errors(counts, &full, floor);
    Some(Curves {
        unique: unique(&model.fit.params, k, counts.len()),
        errors: errors.into_iter().map(|e| e.max(1e-10)).collect(),
        full,
    })
}

pub fn summary(a: &Analysis, k: usize) -> (Summary, Option<Curves>) {
    let found = a
        .best
        .as_ref()
        .and_then(|m| Some((m, curves(m, &a.counts, k)?)));
    let Some((model, curves)) = found else {
        let none = [-1.0; 2];
        let summary = Summary {
            heterozygosity: none,
            haploid: none,
            repeat: none,
            unique: none,
            model_fit: [0.0; 2],
            error_rate: -1.0,
        };
        return (summary, None);
    };
    let bounds = |i: usize| {
        let (value, error) = (model.fit.params[i], model.fit.errors[i]);
        [value - 2.0 * error, value + 2.0 * error]
    };
    let weighted = |y: &[f64], from: usize| -> f64 {
        y.iter()
            .enumerate()
            .map(|(i, n)| (from + i) as f64 * n)
            .sum()
    };
    let total = weighted(&a.counts, 1);
    let wrong = weighted(&curves.errors, 1);
    let unique_kmers = weighted(&curves.unique, 0);
    // a longer genome goes with a lower coverage, so the lowest length is from the highest coverage
    let [low, high] = bounds(2);
    let per = |kmers: f64| [kmers / (2.0 * high), kmers / (2.0 * low)];
    let summary = Summary {
        heterozygosity: bounds(1),
        haploid: per(total - wrong),
        repeat: per(total - unique_kmers - wrong),
        unique: per(unique_kmers),
        model_fit: [model.score.all, model.score.full],
        // the share of wrong bases that leaves this share of k-mers wrong
        error_rate: match wrong <= total {
            true => -(((-wrong / total).ln_1p()) / k as f64).exp_m1(),
            false => wrong / total / k as f64,
        },
    };
    (summary, Some(curves))
}

/// A number to 15 figures at most, without noughts at the end, written out or with a power of ten, whichever is shorter (as R prints it).
fn plain(v: f64) -> String {
    if v == 0.0 || !v.is_finite() {
        return if v.is_nan() {
            "NA".into()
        } else {
            format!("{v}")
        };
    }
    let decimals = (14 - v.abs().log10().floor() as i32).clamp(0, 300) as usize;
    let text = format!("{v:.decimals$}");
    let trimmed = |t: &str| match t.contains('.') {
        true => t.trim_end_matches('0').trim_end_matches('.').to_string(),
        false => t.to_string(),
    };
    let long = trimmed(&text);
    let raised = format!("{v:.14e}");
    let power = raised.split_once('e').and_then(|(m, e)| {
        let e: i32 = e.parse().ok()?;
        let sign = if e < 0 { '-' } else { '+' };
        Some(format!("{}e{sign}{:02}", trimmed(m), e.abs()))
    });
    match power {
        Some(short) if short.len() < long.len() => short,
        _ => long,
    }
}

/// A share as a percentage of six figures.
pub fn percent(v: f64) -> String {
    let rounded: f64 = format!("{v:.5e}").parse().unwrap_or(v);
    format!("{}%", plain(rounded * 100.0))
}

/// A length in bases, with commas between the thousands.
pub fn bases(v: f64) -> String {
    let digits = format!("{:.0}", v.abs());
    let mut grouped = String::new();
    for (i, c) in digits.chars().enumerate() {
        if i > 0 && (digits.len() - i) % 3 == 0 {
            grouped.push(',');
        }
        grouped.push(c);
    }
    let sign = if v < 0.0 && digits != "0" { "-" } else { "" };
    format!("{sign}{grouped} bp")
}

/// `summary.txt`.
pub fn text(s: &Summary, k: usize) -> String {
    let row = |name: &str, a: String, b: String| format!("{name:<30}{a:<18}{b:<18}\n");
    let lengths = |name: &str, pair: [f64; 2]| row(name, bases(pair[0]), bases(pair[1]));
    let shares = |name: &str, pair: [f64; 2]| row(name, percent(pair[0]), percent(pair[1]));
    let mut out = format!(
        "GenomeScope version 1.0 (rebuilt in helixloom {})\nk = {k}\n\n",
        env!("CARGO_PKG_VERSION")
    );
    out += &row("property", "min".into(), "max".into());
    out += &shares("Heterozygosity", s.heterozygosity);
    out += &lengths("Genome Haploid Length", s.haploid);
    out += &lengths("Genome Repeat Length", s.repeat);
    out += &lengths("Genome Unique Length", s.unique);
    out += &shares("Model Fit ", s.model_fit);
    out += &shares("Read Error Rate", [s.error_rate; 2]);
    out
}

/// `model.txt`: the fitted parameters.
pub fn parameters(model: Option<&Model>) -> String {
    let Some(m) = model else {
        return "No model converged.\n".into();
    };
    let mut out = format!("{:<10}{:>18}{:>18}\n", "", "Estimate", "Std. Error");
    for (i, name) in NAMES.iter().enumerate() {
        out += &format!(
            "{name:<10}{:>18.6e}{:>18.6e}\n",
            m.fit.params[i], m.fit.errors[i]
        );
    }
    out += &format!(
        "\nResidual standard error: {:.4e} on {} degrees of freedom\n",
        m.fit.sigma, m.fit.freedom
    );
    out
}
