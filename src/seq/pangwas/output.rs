//! The results table of a trait, with the columns of Scoary's results file as its README lists them.

use super::Hit;

pub const COLUMNS: [&str; 19] = [
    "Gene",
    "Non-unique gene name",
    "Annotation",
    "Number_pos_present_in",
    "Number_neg_present_in",
    "Number_pos_not_present_in",
    "Number_neg_not_present_in",
    "Sensitivity",
    "Specificity",
    "Odds_ratio",
    "p_value",
    "Bonferroni_p",
    "Benjamini_H_p",
    "Max_pairwise_comparisons",
    "Max_supporting_pairs",
    "Max_opposing_pairs",
    "Best_pairwise_comp_p",
    "Worst_pairwise_comp_p",
    "Empirical_p",
];

/// A field of text, quoted where it holds the delimiter, a quote or an end of line.
fn quoted(text: &str, delimiter: char) -> String {
    if text.contains([delimiter, '"', '\n', '\r']) {
        format!("\"{}\"", text.replace('"', "\"\""))
    } else {
        text.to_string()
    }
}

/// A p value: with an exponent when it is small.
fn p_value(p: f64) -> String {
    if p > 0.0 && p < 0.001 {
        format!("{p:.6e}")
    } else {
        format!("{p:.6}")
    }
}

/// A p value given as its logarithm, written as `p_value` does, and still written when it is too small for a number.
fn ln_p_value(ln: f64) -> String {
    let p = ln.exp();
    if p > 1e-300 || !ln.is_finite() {
        return p_value(p);
    }
    let power = ln / std::f64::consts::LN_10;
    let mut exponent = power.floor();
    let mut mantissa = 10f64.powf(power - exponent);
    // what would be written as 10.000000 is 1 times ten more
    if mantissa >= 9.999_999_5 {
        (mantissa, exponent) = (1.0, exponent + 1.0);
    }
    format!("{mantissa:.6}e{exponent:.0}")
}

fn cells(h: &Hit, delimiter: char) -> Vec<String> {
    let t = &h.table;
    let odds = t.odds_ratio();
    let mut cells: Vec<String> = [&h.gene, &h.other, &h.annotation]
        .map(|text| quoted(text, delimiter))
        .into();
    cells.extend(
        [
            t.with_present,
            t.without_present,
            t.with_absent,
            t.without_absent,
        ]
        .map(|n| n.to_string()),
    );
    cells.push(format!("{:.2}", t.sensitivity()));
    cells.push(format!("{:.2}", t.specificity()));
    // an infinite ratio is written "inf"
    cells.push(format!("{odds:.4}"));
    cells.extend([h.ln_p, h.ln_bonferroni, h.ln_benjamini].map(ln_p_value));
    match &h.pairwise {
        Some(w) => {
            cells.extend(
                [w.pairs.total, w.pairs.supporting, w.pairs.opposing].map(|n| n.to_string()),
            );
            cells.extend([w.best_p, w.worst_p].map(p_value));
        }
        None => cells.extend(std::iter::repeat_n(String::new(), 5)),
    }
    cells.push(h.empirical.map(p_value).unwrap_or_default());
    cells
}

/// The header and a line for each hit.
pub fn table(hits: &[Hit], delimiter: char) -> String {
    let between = delimiter.to_string();
    let mut out = COLUMNS
        .map(|column| quoted(column, delimiter))
        .join(&between);
    out.push('\n');
    for h in hits {
        out.push_str(&cells(h, delimiter).join(&between));
        out.push('\n');
    }
    out
}

/// A trait's name as a file name: letters, digits, `.`, `_` and `-` only, and no dot first, so that no name leaves the folder or hides.
pub fn file_name(name: &str) -> String {
    let plain: String = name
        .chars()
        .map(|c| {
            if c.is_ascii_alphanumeric() || "._-".contains(c) {
                c
            } else {
                '_'
            }
        })
        .collect();
    // a file's name has a limit of its own (255 bytes on most computers), and the ending and a number are added
    let plain = &plain[..plain.len().min(200)];
    let dots = plain.len() - plain.trim_start_matches('.').len();
    let safe = "_".repeat(dots) + &plain[dots..];
    if safe.is_empty() {
        "trait".into()
    } else {
        safe
    }
}

#[cfg(test)]
mod tests;
