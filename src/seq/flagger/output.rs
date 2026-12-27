//! The text of the files, in the shapes that the documents show where they show one. Where they do not (the BED colours, the heading of
//! the summary, the log-likelihood table) the shape is this program's own.

use super::call::{counts, Called};
use super::model::{Model, END, START};
use super::LABELS;

/// The documents' notation of a number: `2.0000e+00`.
fn sci(x: f64) -> String {
    let text = format!("{x:.4e}");
    match text.split_once('e') {
        Some((mantissa, exponent)) => {
            let e: i32 = exponent.parse().unwrap_or(0);
            format!("{mantissa}e{}{:02}", if e < 0 { '-' } else { '+' }, e.abs())
        }
        None => text,
    }
}

fn list(values: impl Iterator<Item = f64>) -> String {
    values.map(sci).collect::<Vec<_>>().join(",")
}

/// `emission_*.tsv`: for each state, the mean, variance and weight of its Gaussian components (Region 0 is the only region).
pub fn emission_tsv(m: &Model) -> String {
    let mut text = String::from("#State\tDistribution\tComponents\tParameter\tValues_Region_0\n");
    let mut row = |state: &str, parts: usize, what: &str, values: String| {
        text.push_str(&format!("{state}\tGaussian\t{parts}\t{what}\t{values}\n"));
    };
    row("Err", 1, "Mean", sci(m.err_mean));
    row("Err", 1, "Var", sci(m.err_var));
    row("Err", 1, "Weight", sci(1.0));
    for (state, j) in [("Dup", 1), ("Hap", 2)] {
        row(state, 1, "Mean", sci(m.component_mean(j)));
        row(state, 1, "Var", sci(m.component_var(j)));
        row(state, 1, "Weight", sci(1.0));
    }
    let parts = m.col_weights.len();
    row(
        "Col",
        parts,
        "Mean",
        list((0..parts).map(|k| m.component_mean(3 + k))),
    );
    row(
        "Col",
        parts,
        "Var",
        list((0..parts).map(|k| m.component_var(3 + k))),
    );
    row("Col", parts, "Weight", list(m.col_weights.iter().copied()));
    text
}

/// `transition_*.tsv`: a row for each state, then the fixed start row.
pub fn transition_tsv(m: &Model) -> String {
    let mut text = String::from("#Region\tState\tErr\tDup\tHap\tCol\tEnd\n");
    for (name, row) in LABELS.iter().zip(&m.trans) {
        text.push_str(&format!(
            "0\t{name}\t{}\t{}\n",
            list(row.iter().copied()).replace(',', "\t"),
            sci(END)
        ));
    }
    text.push_str(&format!(
        "0\tStart\t{}\t{}\n",
        list([START; 4].into_iter()).replace(',', "\t"),
        sci(0.0)
    ));
    text
}

/// `loglikelihood.tsv`: the log-likelihood under the parameters after each number of updates.
pub fn loglik_tsv(loglik: &[f64]) -> String {
    let mut text = String::from("#Iteration\tLogLikelihood\n");
    for (i, l) in loglik.iter().enumerate() {
        text.push_str(&format!("{i}\t{l:.4}\n"));
    }
    text
}

/// The colour of each label in the BED (red, orange, green, purple, as the documents say; the numbers are this program's).
const COLOURS: [&str; 4] = ["255,0,0", "255,165,0", "0,170,0", "128,0,128"];

/// `final_flagger_prediction.bed`: a track line, then a row for each block (BED9, 0-based and open at the end).
pub fn bed(contigs: &[Called], names: &[String; 4], track: &str) -> String {
    let mut text = format!("track name=\"{track}\" visibility=2 itemRgb=\"On\"\n");
    for c in contigs {
        for b in c.blocks() {
            text.push_str(&format!(
                "{}\t{}\t{}\t{}\t0\t.\t{}\t{}\t{}\n",
                c.name, b.start, b.end, names[b.label], b.start, b.end, COLOURS[b.label]
            ));
        }
    }
    text
}

fn percent(n: u64, total: u64) -> String {
    format!(
        "{:.2}",
        if total == 0 {
            0.0
        } else {
            n as f64 * 100.0 / total as f64
        }
    )
}

/// `prediction_summary_final.tsv`: counts and percentages of bases and of windows for each label (and `Unk`, which is always 0 here:
/// every window has a label).
pub fn summary(contigs: &[Called], names: &[String; 4]) -> String {
    let mut text = format!(
        "#Type\tLevel\tMeasure\tAnnotation\tName\tSize\tLabels\t{}\tUnk\n",
        names.join("\t")
    );
    let (bases, windows) = counts(contigs);
    for (level, n) in [("base_level", bases), ("window_level", windows)] {
        let total: u64 = n.iter().sum();
        let count = n.map(|x| x.to_string()).join("\t");
        let share = n.map(|x| percent(x, total)).join("\t");
        let head = |measure: &str| {
            format!(
                "PREDICTION\t{level}\t{measure}\tannotation\twhole_genome\tALL_SIZES\tALL_LABELS"
            )
        };
        text.push_str(&format!("{}\t{count}\t0\n", head("count")));
        text.push_str(&format!("{}\t{share}\t0.00\n", head("percentage")));
    }
    text
}
