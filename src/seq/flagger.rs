//! Judging a genome assembly by the read coverage along it, after **HMM-Flagger** (Asri, Eizenga, Lucas, Paten and others;
//! github.com/mobinasri/flagger, MIT licence as the notes of this project say; its `LICENSE` file was not read). Written from five of its
//! documents only, read as text: `README.md`, `docs/flagger/README.md`, `docs/hmm_test/README.md`, `docs/nbmm/README.md` and
//! `docs/small_test/README.md`. **None of its source (C or Python) was read**, nor its paper, nor its WDL files, and it was not run beside this program: no number of Flagger's is claimed
//! here. Where those documents say nothing the rule is this program's own, and `docs/FLAGGER.md` lists each one.
//!
//! The input is the read coverage of every base of the assembly (a `.cov` file, or the alignments of reads that are turned into one). The
//! assembly is cut into windows; the mean coverage of a window is one observation. A hidden Markov model with four states says what
//! each window is: **Err** (very low coverage: erroneous), **Dup** (about half the haploid coverage: falsely duplicated), **Hap** (the
//! haploid coverage: as it should be) and **Col** (two, three or more times the haploid coverage: collapsed). Emissions are Gaussian;
//! the mean of Dup is half that of Hap and the means of the components of Col are whole multiples of it, and the variances are tied in the
//! same way (the tie of the variances is this program's choice: `docs/FLAGGER.md`); the parameters are fitted by Baum-Welch
//! (expectation maximisation with those ties), and the answer is the most probable state path (Viterbi), written as a BED of runs, with
//! the files that the documents name.
//!
//! * `cov`: the `.cov` text, read as it streams, and the windows;
//! * `depth`: the coverage of alignments (SAM or BAM, or reads mapped here), one contig's array at a time;
//! * `model`, `start`: the parameters, the emission densities, the first parameters from the expected coverage;
//! * `em`: forward and backward passes, the updates with ties, the loop;
//! * `call`: Viterbi, the minimum block lengths, the runs;
//! * `output`: the text of every file.
//!
//! Not done (`docs/FLAGGER.md`): the dependency factors between neighbouring emissions, the truncated exponential and negative binomial
//! emissions, the high-MAPQ ratio constraints, coverage-bias annotations and their projection, regions with parameters of their own, the
//! self-alignment filter of the conservative BED, and Secphase.

mod call;
pub mod cli;
mod cov;
mod depth;
mod em;
mod model;
mod output;
mod start;
#[cfg(test)]
mod tests;

use cov::Series;
use model::Model;

/// The states, in the order that the files have them.
pub const LABELS: [&str; 4] = ["Err", "Dup", "Hap", "Col"];
pub const ERR: usize = 0;
pub const DUP: usize = 1;
pub const HAP: usize = 2;
pub const COL: usize = 3;

/// The window length of each preset, in bases. (A preset sets nothing else here: the documents' presets also choose dependency factors,
/// which are not built.)
pub const PRESETS: [(&str, usize); 3] = [("hifi", 16_000), ("ont-r9", 16_000), ("ont-r10", 8_000)];

/// The window length of a preset.
pub fn preset_window_len(name: &str) -> Option<usize> {
    PRESETS.iter().find(|p| p.0 == name).map(|p| p.1)
}

#[derive(Clone, Debug, PartialEq)]
pub struct Options {
    /// Bases in a window; the last window of a contig takes what is left over (so it holds up to twice this many).
    pub window_len: usize,
    /// The haploid coverage to start from; `None`: estimated from the windows.
    pub expected_coverage: Option<f64>,
    /// The number of components of Col, at 2, 3, ... times the haploid coverage.
    pub collapsed_comps: usize,
    pub iterations: usize,
    /// Stop when no parameter has changed by this much (or more) between two iterations.
    pub tolerance: f64,
    /// A block of Err, of Dup and of Col shorter than this many bases becomes Hap.
    pub min_block_len: [usize; 3],
    pub label_names: [String; 4],
    pub track_name: String,
}

impl Default for Options {
    fn default() -> Self {
        Options {
            window_len: PRESETS[0].1,
            expected_coverage: None,
            collapsed_comps: 4,
            iterations: 100,
            tolerance: 0.001,
            min_block_len: [0; 3],
            label_names: LABELS.map(String::from),
            track_name: "hmm_flagger".to_string(),
        }
    }
}

/// What a run found.
pub struct Analysis {
    /// The haploid coverage that the fitting started from, and whether it was estimated from the windows.
    pub expected: f64,
    pub estimated: bool,
    pub initial: Model,
    pub fitted: Model,
    /// The log-likelihood of the windows under the parameters after 0, 1, 2, ... updates.
    pub loglik: Vec<f64>,
    pub converged: bool,
    pub contigs: Vec<call::Called>,
    /// Bases that the minimum block lengths made Hap.
    pub min_block_bases: u64,
}

/// Fits the model to the windows and labels each of them.
pub fn analyse(series: &[Series], o: &Options) -> Result<Analysis, String> {
    check_options(o)?;
    if series.iter().all(|s| s.means.is_empty()) {
        return Err("There are no windows to fit.".into());
    }
    let (expected, estimated) = match o.expected_coverage {
        Some(x) => (x, false),
        None => (
            start::expected_coverage(series).ok_or(
                "No window has any coverage, so the haploid coverage cannot be estimated: give --expected-coverage.",
            )?,
            true,
        ),
    };
    // windows far above the highest part of Col are seen as that high (`start::clip`); the windows given are not changed
    let seen = start::clip(series, expected, o.collapsed_comps);
    let initial = start::initial_model(&seen, expected, o.collapsed_comps);
    let fit = em::fit(&seen, &initial, o);
    if fit.loglik.iter().any(|l| !l.is_finite()) {
        return Err("The coverage and the haploid coverage to start from are not numbers that a density can be computed for: the log-likelihood is out of range of a number.".into());
    }
    let (contigs, min_block_bases) = call::call_counted(&seen, &fit.model, o);
    Ok(Analysis {
        expected,
        estimated,
        initial,
        fitted: fit.model,
        loglik: fit.loglik,
        converged: fit.converged,
        contigs,
        min_block_bases,
    })
}

/// The options that the fitting cannot work with.
pub fn check_options(o: &Options) -> Result<(), String> {
    if o.window_len == 0 {
        return Err("The window length must be at least 1.".into());
    }
    if o.expected_coverage
        .is_some_and(|x| !(x.is_finite() && x > 0.0))
    {
        return Err("The expected coverage must be a number above 0.".into());
    }
    if !(1..=64).contains(&o.collapsed_comps) {
        return Err("The number of collapsed components must be from 1 to 64.".into());
    }
    if o.iterations == 0 {
        return Err("The number of iterations must be at least 1.".into());
    }
    if !(o.tolerance.is_finite() && o.tolerance >= 0.0) {
        return Err("The tolerance must be a number that is not below 0.".into());
    }
    check_names(&o.label_names, &o.track_name)
}

/// Names go into tab-separated and track lines: no blanks, no quotes, and four different labels.
fn check_names(labels: &[String; 4], track: &str) -> Result<(), String> {
    let bad = |s: &str| {
        s.is_empty()
            || s.chars()
                .any(|c| c.is_whitespace() || c.is_control() || c == '"')
    };
    if let Some(name) = labels.iter().find(|s| bad(s)) {
        return Err(format!(
            "The label name '{name}' is empty or holds a blank, a quote or a control character."
        ));
    }
    if bad(track) {
        return Err(format!(
            "The track name '{track}' is empty or holds a blank, a quote or a control character."
        ));
    }
    for (i, a) in labels.iter().enumerate() {
        if labels[..i].contains(a) {
            return Err(format!("The label name {a} is given twice."));
        }
    }
    Ok(())
}
