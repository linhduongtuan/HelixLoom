//! Trimming an alignment: take out the columns that are mostly gaps or little conserved, and the sequences that cover too few of the
//! columns kept. The idea is that of trimAl (Capella-Gutiérrez, Silla-Martínez and Gabaldón, *Bioinformatics* 25:1972, 2009), which
//! trims by a gap threshold, a similarity threshold, a minimum share of columns to keep and a minimum overlap of sequences; **trimAl is
//! GPL and its source was not read**, so the rules below are this program's own, made from that paper's description, and none of its
//! automated thresholds (`-gappyout`, `-strict`) is reproduced. Conservation is scored as the Alignment viewer does
//! (`conservation`: one minus the entropy of the column over its largest value, so that 1 is a column of one residue and 0 an even
//! mix; the residues are weighted so that near copies count less; no window and no gap penalty, because gaps are a rule of their own here).
//!
//! The order is: columns are judged (too many gaps, too little conserved), then, if fewer than the share asked for are left, the best of
//! the dropped ones are taken back (fewest gaps first, then the most conserved), then sequences that have a residue in too few of the
//! kept columns are taken out and, if any went, the columns in which no sequence now has a residue.

use super::alnstats::{is_gap, is_protein};
use super::conservation::{scores, symbol, Method, Settings};
use super::msa::Msa;

pub mod cli;

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Rules {
    /// A column in which more than this share of the sequences have a gap is dropped (1: none is, for its gaps).
    pub max_gaps: f64,
    /// A column whose conservation score (0 to 1) is below this is dropped (0: none is).
    pub min_conservation: f64,
    /// At least this share of the columns is kept: the best of the dropped ones come back (0: no minimum).
    pub keep_at_least: f64,
    /// A sequence with a residue in a smaller share than this of the kept columns is taken out (0: none is).
    pub min_coverage: f64,
}

impl Rules {
    /// The rules that change nothing.
    pub const NONE: Rules = Rules {
        max_gaps: 1.0,
        min_conservation: 0.0,
        keep_at_least: 0.0,
        min_coverage: 0.0,
    };

    fn check(&self) -> Result<(), String> {
        let shares = [
            ("max_gaps", self.max_gaps),
            ("min_conservation", self.min_conservation),
            ("keep_at_least", self.keep_at_least),
            ("min_coverage", self.min_coverage),
        ];
        match shares.iter().find(|(_, v)| !(0.0..=1.0).contains(v)) {
            Some((name, v)) => Err(format!("{name} is a share from 0 to 1, not {v}.")),
            None => Ok(()),
        }
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct Trimmed {
    pub msa: Msa,
    /// The columns kept, counted from 0 in the alignment given.
    pub columns: Vec<usize>,
    /// The names of the sequences taken out, in their order.
    pub removed: Vec<String>,
}

/// The share of the sequences that have a gap, for each column.
fn gap_shares(msa: &Msa) -> Vec<f64> {
    (0..msa.columns())
        .map(|c| msa.rows.iter().filter(|r| is_gap(r[c])).count() as f64 / msa.rows.len() as f64)
        .collect()
}

/// Whether the residues of a column are all the same one (gaps and unknown letters aside). Such a column scores 1, which the shared
/// scorer, that adds a little to every count, misses by a hair.
fn one_residue(msa: &Msa, column: usize, protein: bool) -> bool {
    let mut found = msa.rows.iter().filter_map(|r| symbol(r[column], protein));
    found
        .next()
        .is_some_and(|first| found.all(|other| other == first))
}

/// Which columns of `msa` the rules keep, before any sequence is taken out.
fn keep_columns(msa: &Msa, rules: &Rules) -> Result<Vec<usize>, String> {
    let gaps = gap_shares(msa);
    let wanted_score = rules.min_conservation > 0.0 || rules.keep_at_least > 0.0;
    if wanted_score && msa.rows.len() < 2 {
        return Err("Conservation needs at least two sequences.".into());
    }
    let conserved: Vec<f64> = if wanted_score {
        let settings = Settings {
            method: Method::Entropy,
            window: 0,
            gap_penalty: false,
            max_gaps: 1.0,
            ..Settings::default()
        };
        let protein = is_protein(&msa.rows);
        scores(&msa.rows, protein, &settings)
            .into_iter()
            .enumerate()
            .map(|(c, s)| {
                if one_residue(msa, c, protein) {
                    1.0
                } else {
                    f64::from(s.unwrap_or(0.0))
                }
            })
            .collect()
    } else {
        vec![0.0; gaps.len()]
    };
    let (mut kept, mut dropped): (Vec<usize>, Vec<usize>) = (0..gaps.len())
        .partition(|&c| gaps[c] <= rules.max_gaps && conserved[c] >= rules.min_conservation);
    let least = (rules.keep_at_least * gaps.len() as f64).ceil() as usize;
    if kept.len() < least {
        // the best of the dropped: fewest gaps, then most conserved, then the first
        dropped.sort_by(|&a, &b| {
            gaps[a]
                .total_cmp(&gaps[b])
                .then(conserved[b].total_cmp(&conserved[a]))
        });
        kept.extend(&dropped[..least - kept.len()]);
        kept.sort_unstable();
    }
    Ok(kept)
}

pub fn trim(msa: &Msa, rules: &Rules) -> Result<Trimmed, String> {
    rules.check()?;
    if msa.rows.is_empty() || msa.columns() == 0 {
        return Err("The alignment is empty.".into());
    }
    if msa.rows.iter().any(|r| r.len() != msa.columns()) {
        return Err("The sequences are not all the same length.".into());
    }
    let mut columns = keep_columns(msa, rules)?;
    if columns.is_empty() {
        return Err("No column is kept: loosen the rules.".into());
    }
    let has_residue = |row: &[u8], c: usize| !is_gap(row[c]);
    let covered = |row: &Vec<u8>, columns: &[usize]| {
        columns.iter().filter(|&&c| has_residue(row, c)).count() as f64 / columns.len() as f64
    };
    let stay: Vec<bool> = msa
        .rows
        .iter()
        .map(|r| covered(r, &columns) >= rules.min_coverage)
        .collect();
    if !stay.iter().any(|&s| s) {
        return Err("No sequence is kept: loosen --min-coverage.".into());
    }
    let (mut names, mut rows, mut removed) = (Vec::new(), Vec::new(), Vec::new());
    for ((name, row), &stays) in msa.names.iter().zip(&msa.rows).zip(&stay) {
        if stays {
            names.push(name.clone());
            rows.push(row);
        } else {
            removed.push(name.clone());
        }
    }
    if !removed.is_empty() {
        columns.retain(|&c| rows.iter().any(|r| has_residue(r, c)));
    }
    if columns.is_empty() {
        return Err("No column is kept: the sequences left have no residue in any.".into());
    }
    Ok(Trimmed {
        msa: Msa {
            names,
            rows: rows
                .iter()
                .map(|r| columns.iter().map(|&c| r[c]).collect())
                .collect(),
        },
        columns,
        removed,
    })
}

#[cfg(test)]
mod tests;
