//! The steps for reads, alignments and sequences, as steps of a pipeline file (`docs/PIPELINES.md`): the reports of stages 2 and 3 of roadmap
//! 2.9, the mapper and the caller of stage 1, the selection of long reads after Filtlong, and the gap closing after TGS-GapCloser.
//!
//! | step | takes | gives | what does it |
//! |------|-------|-------|--------------|
//! | `qc` | reads | report | `helixloom qc` (`seq::qc`) |
//! | `filtlong` | reads | reads | `helixloom filtlong` (`seq::filtlong`) |
//! | `map` | reads | sam | `helixloom map -a` (`seq::variants`), to the sequences of `ref=` |
//! | `variants` | reads | vcf | `helixloom variants`, against `ref=` |
//! | `verify` | reads | report | `helixloom verify` (`seq::verify`), against the expected sequence of `ref=` |
//! | `verify-assembly` | sequences | report | the same for assembled sequences: each is taken for a consensus |
//! | `gapclose` | sequences | sequences | `helixloom gapclose` (`seq::gapclose`), with the long reads of `reads=` |
//! | `trim-alignment` | alignment | alignment | `helixloom trim` (`seq::trim`) |
//! | `severus` | sam | vcf | `helixloom severus` (`seq::severus`), against the matched normal of `control=` when there is one |
//!
//! A step that needs more than what flows to it names a file or a folder in a setting (`ref=`, `reads=`, `control=`): a folder holds, for each input
//! file, a file of the same name before the dot (as `hybrid` takes its long reads). `filtlong` takes `ref=` only when it is to judge reads
//! by an assembly. A report keeps the form that `format=` says (`html` for `qc`, `text` for the verification).

mod work;

use super::asm::find_side_file;
use super::flow::{digest_file, Kind, Value};
use crate::seq::filtlong::{self, units::parse_size};
use crate::seq::gapclose::{self, ReadType};
use crate::seq::trim;
use std::path::PathBuf;
use std::str::FromStr;

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum SeqStep {
    Severus {
        /// The alignments of the matched normal (SAM or BAM); empty for none.
        control: String,
        /// `all` or `somatic`.
        calls: String,
        min_support: u32,
        min_sv_size: u32,
        min_reference_flank: u32,
        vaf_thr: String,
    },
    TrimAlignment {
        /// The rules of `helixloom trim`, each a share from 0 to 1.
        max_gaps: String,
        min_conservation: String,
        min_coverage: String,
        keep_at_least: String,
    },
    Qc {
        /// `html`, `text`, `tsv` or `json`.
        format: String,
    },
    Filtlong {
        /// Each of these is `none` or a number (a size, with k, m or g, for the lengths and the target).
        min_length: String,
        max_length: String,
        min_mean_q: String,
        min_window_q: String,
        target_bases: String,
        keep_percent: String,
        window_size: usize,
        length_weight: String,
        mean_q_weight: String,
        window_q_weight: String,
        /// An assembly to judge the reads by; empty to judge them by their Phred scores.
        reference: String,
        trim: String,
        split: String,
    },
    Map {
        reference: String,
    },
    Variants {
        reference: String,
        min_depth: usize,
        min_quality: String,
    },
    Verify {
        reference: String,
        circular: String,
        min_depth: usize,
        /// A share in percent.
        min_coverage: String,
        max_differences: usize,
        end_margin: usize,
        format: String,
        /// `report` (the verdict is in the report and the note) or `stop` (a failed verification fails the step).
        on_fail: String,
    },
    VerifyAssembly {
        reference: String,
        circular: String,
        min_coverage: String,
        max_differences: usize,
        end_margin: usize,
        format: String,
        on_fail: String,
    },
    Gapclose {
        /// The long reads.
        reads: String,
        tgstype: String,
        /// `auto` (by the kind of read) or a number.
        min_idy: String,
        min_match: String,
        max_candidate: usize,
        min_nread: usize,
        /// `-1` for no limit, or a number.
        max_nread: String,
        correct: String,
        g_check: String,
    },
}

fn number<T: FromStr>(step: &str, key: &str, value: &str) -> Result<T, String> {
    value
        .parse()
        .map_err(|_| format!("{step}: {key} must be a number, not {value}"))
}

fn one_of(step: &str, key: &str, value: &str, words: &[&str]) -> Result<String, String> {
    if words.contains(&value) {
        Ok(value.to_string())
    } else {
        Err(format!(
            "{step}: {key} is {}, not {value}",
            words.join(", ")
        ))
    }
}

fn yes_no(step: &str, key: &str, value: &str) -> Result<String, String> {
    one_of(step, key, value, &["yes", "no"])
}

/// A number that `ok` accepts, kept as it is written; `said` names what is accepted.
fn real(
    step: &str,
    key: &str,
    value: &str,
    ok: impl Fn(f64) -> bool,
    said: &str,
) -> Result<String, String> {
    if value.parse::<f64>().is_ok_and(|n| n.is_finite() && ok(n)) {
        Ok(value.to_string())
    } else {
        Err(format!("{step}: {key} is {said}, not {value}"))
    }
}

/// `word` itself, or a number that `ok` accepts.
fn word_or(
    step: &str,
    key: &str,
    value: &str,
    word: &str,
    ok: impl Fn(f64) -> bool,
    said: &str,
) -> Result<String, String> {
    if value == word {
        return Ok(value.to_string());
    }
    real(step, key, value, ok, &format!("{word} or {said}"))
}

/// `none`, or a size such as 500, 20kb or 1.5g.
fn size_or_none(step: &str, key: &str, value: &str) -> Result<String, String> {
    if value == "none" || parse_size(value).is_ok() {
        Ok(value.to_string())
    } else {
        Err(format!(
            "{step}: {key} is none or a size such as 1000, 20kb or 1.5g, not {value}"
        ))
    }
}

/// A setting that is `none` or a size.
fn size(v: &str) -> Result<Option<u64>, String> {
    if v == "none" {
        return Ok(None);
    }
    parse_size(v).map(Some)
}

/// A setting that is `none` or a number.
fn float(v: &str) -> Result<Option<f64>, String> {
    if v == "none" {
        return Ok(None);
    }
    v.parse()
        .map(Some)
        .map_err(|_| format!("{v} is not a number"))
}

/// The options of a `filtlong` step.
fn filtlong_options(step: &SeqStep) -> Result<filtlong::Options, String> {
    let SeqStep::Filtlong {
        min_length,
        max_length,
        min_mean_q,
        min_window_q,
        target_bases,
        keep_percent,
        window_size,
        length_weight,
        mean_q_weight,
        window_q_weight,
        trim,
        split,
        ..
    } = step
    else {
        return Err("not a filtlong step".into());
    };
    let weight = |v: &str| v.parse::<f64>().map_err(|_| format!("{v} is not a number"));
    let o = filtlong::Options {
        target_bases: size(target_bases)?,
        keep_percent: float(keep_percent)?,
        min_length: size(min_length)?,
        max_length: size(max_length)?,
        min_mean_q: float(min_mean_q)?,
        min_window_q: float(min_window_q)?,
        weights: filtlong::score::Weights {
            length: weight(length_weight)?,
            mean_q: weight(mean_q_weight)?,
            window_q: weight(window_q_weight)?,
        },
        window_size: *window_size,
        trim: trim == "yes",
        split: size(split)?,
    };
    Ok(o)
}

/// The options of a `gapclose` step.
fn gapclose_options(step: &SeqStep) -> Result<gapclose::Options, String> {
    let SeqStep::Gapclose {
        tgstype,
        min_idy,
        min_match,
        max_candidate,
        min_nread,
        max_nread,
        correct,
        g_check,
        ..
    } = step
    else {
        return Err("not a gapclose step".into());
    };
    let mut o = gapclose::Options::for_type(if tgstype == "pb" {
        ReadType::Pb
    } else {
        ReadType::Ont
    });
    if min_idy != "auto" {
        o.min_idy = min_idy
            .parse()
            .map_err(|_| format!("{min_idy} is not a number"))?;
    }
    if min_match != "auto" {
        o.min_match = min_match
            .parse()
            .map_err(|_| format!("{min_match} is not a number"))?;
    }
    o.max_candidate = *max_candidate;
    o.min_nread = *min_nread;
    o.max_nread = max_nread
        .parse::<i64>()
        .ok()
        .and_then(|n| usize::try_from(n).ok());
    o.correct = correct == "yes";
    o.g_check = g_check == "yes";
    Ok(o)
}

const FASTA: &[&str] = &["fasta", "fa", "fna"];
const READS: &[&str] = &["fastq", "fq", "fasta", "fa"];
const REPORT_FORMATS: &[&str] = &["text", "tsv", "json"];
const ALIGNMENTS: &[&str] = &["sam", "bam"];

/// The rules of a `trim-alignment` step.
fn trim_rules(step: &SeqStep) -> Result<trim::Rules, String> {
    let SeqStep::TrimAlignment {
        max_gaps,
        min_conservation,
        min_coverage,
        keep_at_least,
    } = step
    else {
        return Err("not a trim-alignment step".into());
    };
    let share = |v: &str| v.parse::<f64>().map_err(|e| format!("{v}: {e}"));
    Ok(trim::Rules {
        max_gaps: share(max_gaps)?,
        min_conservation: share(min_conservation)?,
        min_coverage: share(min_coverage)?,
        keep_at_least: share(keep_at_least)?,
    })
}

impl SeqStep {
    pub fn name(&self) -> &'static str {
        match self {
            SeqStep::Qc { .. } => "qc",
            SeqStep::Severus { .. } => "severus",
            SeqStep::TrimAlignment { .. } => "trim-alignment",
            SeqStep::Filtlong { .. } => "filtlong",
            SeqStep::Map { .. } => "map",
            SeqStep::Variants { .. } => "variants",
            SeqStep::Verify { .. } => "verify",
            SeqStep::VerifyAssembly { .. } => "verify-assembly",
            SeqStep::Gapclose { .. } => "gapclose",
        }
    }

    pub fn takes(&self) -> Kind {
        match self {
            SeqStep::VerifyAssembly { .. } | SeqStep::Gapclose { .. } => Kind::Sequences,
            SeqStep::TrimAlignment { .. } => Kind::Alignment,
            SeqStep::Severus { .. } => Kind::Sam,
            _ => Kind::Reads,
        }
    }

    pub fn gives(&self) -> Kind {
        match self {
            SeqStep::Qc { .. } | SeqStep::Verify { .. } | SeqStep::VerifyAssembly { .. } => {
                Kind::Report
            }
            SeqStep::Filtlong { .. } => Kind::Reads,
            SeqStep::Map { .. } => Kind::Sam,
            SeqStep::Variants { .. } | SeqStep::Severus { .. } => Kind::Vcf,
            SeqStep::Gapclose { .. } => Kind::Sequences,
            SeqStep::TrimAlignment { .. } => Kind::Alignment,
        }
    }

    /// All the settings, in the order they are written.
    pub fn params(&self) -> Vec<(&'static str, String)> {
        let s = |v: &str| v.to_string();
        match self {
            SeqStep::Qc { format } => vec![("format", s(format))],
            SeqStep::Severus {
                control,
                calls,
                min_support,
                min_sv_size,
                min_reference_flank,
                vaf_thr,
            } => vec![
                ("control", s(control)),
                ("calls", s(calls)),
                ("min-support", min_support.to_string()),
                ("min-sv-size", min_sv_size.to_string()),
                ("min-reference-flank", min_reference_flank.to_string()),
                ("vaf-thr", s(vaf_thr)),
            ],
            SeqStep::TrimAlignment {
                max_gaps,
                min_conservation,
                min_coverage,
                keep_at_least,
            } => vec![
                ("max-gaps", s(max_gaps)),
                ("min-conservation", s(min_conservation)),
                ("min-coverage", s(min_coverage)),
                ("keep-at-least", s(keep_at_least)),
            ],
            SeqStep::Filtlong {
                min_length,
                max_length,
                min_mean_q,
                min_window_q,
                target_bases,
                keep_percent,
                window_size,
                length_weight,
                mean_q_weight,
                window_q_weight,
                reference,
                trim,
                split,
            } => vec![
                ("min-length", s(min_length)),
                ("max-length", s(max_length)),
                ("min-mean-q", s(min_mean_q)),
                ("min-window-q", s(min_window_q)),
                ("target-bases", s(target_bases)),
                ("keep-percent", s(keep_percent)),
                ("window-size", window_size.to_string()),
                ("length-weight", s(length_weight)),
                ("mean-q-weight", s(mean_q_weight)),
                ("window-q-weight", s(window_q_weight)),
                ("ref", s(reference)),
                ("trim", s(trim)),
                ("split", s(split)),
            ],
            SeqStep::Map { reference } => vec![("ref", s(reference))],
            SeqStep::Variants {
                reference,
                min_depth,
                min_quality,
            } => vec![
                ("ref", s(reference)),
                ("min-depth", min_depth.to_string()),
                ("min-quality", s(min_quality)),
            ],
            SeqStep::Verify {
                reference,
                circular,
                min_depth,
                min_coverage,
                max_differences,
                end_margin,
                format,
                on_fail,
            } => vec![
                ("ref", s(reference)),
                ("circular", s(circular)),
                ("min-depth", min_depth.to_string()),
                ("min-coverage", s(min_coverage)),
                ("max-differences", max_differences.to_string()),
                ("end-margin", end_margin.to_string()),
                ("format", s(format)),
                ("on-fail", s(on_fail)),
            ],
            SeqStep::VerifyAssembly {
                reference,
                circular,
                min_coverage,
                max_differences,
                end_margin,
                format,
                on_fail,
            } => vec![
                ("ref", s(reference)),
                ("circular", s(circular)),
                ("min-coverage", s(min_coverage)),
                ("max-differences", max_differences.to_string()),
                ("end-margin", end_margin.to_string()),
                ("format", s(format)),
                ("on-fail", s(on_fail)),
            ],
            SeqStep::Gapclose {
                reads,
                tgstype,
                min_idy,
                min_match,
                max_candidate,
                min_nread,
                max_nread,
                correct,
                g_check,
            } => vec![
                ("reads", s(reads)),
                ("tgstype", s(tgstype)),
                ("min-idy", s(min_idy)),
                ("min-match", s(min_match)),
                ("max-candidate", max_candidate.to_string()),
                ("min-nread", min_nread.to_string()),
                ("max-nread", s(max_nread)),
                ("correct", s(correct)),
                ("g-check", s(g_check)),
            ],
        }
    }

    /// The step of this name with its settings; `None` when no step here has the name.
    pub fn parse(name: &str, params: &[(String, String)]) -> Result<Option<SeqStep>, String> {
        let none = || "none".to_string();
        let mut step = match name {
            "qc" => SeqStep::Qc {
                format: "html".into(),
            },
            "severus" => SeqStep::Severus {
                control: String::new(),
                calls: "all".into(),
                min_support: 3,
                min_sv_size: 50,
                min_reference_flank: 10_000,
                vaf_thr: "0.05".into(),
            },
            "trim-alignment" => SeqStep::TrimAlignment {
                max_gaps: "1".into(),
                min_conservation: "0".into(),
                min_coverage: "0".into(),
                keep_at_least: "0".into(),
            },
            "filtlong" => SeqStep::Filtlong {
                min_length: none(),
                max_length: none(),
                min_mean_q: none(),
                min_window_q: none(),
                target_bases: none(),
                keep_percent: none(),
                window_size: 250,
                length_weight: "1".into(),
                mean_q_weight: "1".into(),
                window_q_weight: "1".into(),
                reference: String::new(),
                trim: "no".into(),
                split: none(),
            },
            "map" => SeqStep::Map {
                reference: String::new(),
            },
            "variants" => SeqStep::Variants {
                reference: String::new(),
                min_depth: 5,
                min_quality: "20".into(),
            },
            "verify" => SeqStep::Verify {
                reference: String::new(),
                circular: "no".into(),
                min_depth: 5,
                min_coverage: "100".into(),
                max_differences: 0,
                end_margin: 30,
                format: "text".into(),
                on_fail: "report".into(),
            },
            "verify-assembly" => SeqStep::VerifyAssembly {
                reference: String::new(),
                circular: "no".into(),
                min_coverage: "100".into(),
                max_differences: 0,
                end_margin: 30,
                format: "text".into(),
                on_fail: "report".into(),
            },
            "gapclose" => SeqStep::Gapclose {
                reads: String::new(),
                tgstype: "ont".into(),
                min_idy: "auto".into(),
                min_match: "auto".into(),
                max_candidate: 10,
                min_nread: 1,
                max_nread: "-1".into(),
                correct: "no".into(),
                g_check: "no".into(),
            },
            _ => return Ok(None),
        };
        for (key, value) in params {
            step.set(name, key, value)?;
        }
        match &step {
            SeqStep::Map { reference }
            | SeqStep::Variants { reference, .. }
            | SeqStep::Verify { reference, .. }
            | SeqStep::VerifyAssembly { reference, .. }
                if reference.is_empty() =>
            {
                return Err(format!("{name} needs ref=FILE or ref=FOLDER: the sequence to use as the reference"))
            }
            SeqStep::TrimAlignment { .. } if trim_rules(&step)? == trim::Rules { keep_at_least: trim_rules(&step)?.keep_at_least, ..trim::Rules::NONE } => {
                return Err("trim-alignment needs a rule to trim by: max-gaps, min-conservation or min-coverage".into())
            }
            SeqStep::Severus { control, calls, .. } if control.is_empty() && calls == "somatic" => {
                return Err("severus: calls=somatic needs control=FILE or control=FOLDER: the matched normal".into())
            }
            SeqStep::Gapclose { reads, .. } if reads.is_empty() => {
                return Err("gapclose needs reads=FILE or reads=FOLDER: the long reads that close the gaps".into())
            }
            SeqStep::Filtlong { reference, trim, split, .. } if reference.is_empty() && (trim == "yes" || split != "none") => {
                return Err("filtlong: trim and split need ref=FILE: the assembly that says which bases are good".into())
            }
            _ => {}
        }
        // what the commands behind the steps refuse is refused here, when the file is read, not after the work before the step
        let checked = match &step {
            SeqStep::Filtlong { reference, .. } => {
                filtlong_options(&step).and_then(|o| o.check(!reference.is_empty()))
            }
            SeqStep::Gapclose { .. } => gapclose_options(&step).and_then(|o| o.check()),
            _ => Ok(()),
        };
        // the commands name an option `--min_nread`; here it is the setting `min-nread`
        checked.map_err(|why| format!("{name}: {}", why.replace("--", "").replace('_', "-")))?;
        Ok(Some(step))
    }

    fn set(&mut self, name: &str, key: &str, v: &str) -> Result<(), String> {
        let pct = || {
            word_or(
                name,
                key,
                v,
                "none",
                |n| (0.0..=100.0).contains(&n),
                "a number from 0 to 100",
            )
        };
        let weight = || real(name, key, v, |n| n >= 0.0, "a number that is not negative");
        let share = || {
            real(
                name,
                key,
                v,
                |n| (0.0..=1.0).contains(&n),
                "a share from 0 to 1",
            )
        };
        match (self, key) {
            (SeqStep::Severus { control, .. }, "control") => *control = v.to_string(),
            (SeqStep::Severus { calls, .. }, "calls") => {
                *calls = one_of(name, key, v, &["all", "somatic"])?
            }
            (SeqStep::Severus { min_support, .. }, "min-support") => {
                *min_support = number(name, key, v)?;
                if *min_support == 0 {
                    return Err("severus: min-support must be at least 1".into());
                }
            }
            (SeqStep::Severus { min_sv_size, .. }, "min-sv-size") => {
                *min_sv_size = number(name, key, v)?
            }
            (
                SeqStep::Severus {
                    min_reference_flank,
                    ..
                },
                "min-reference-flank",
            ) => *min_reference_flank = number(name, key, v)?,
            (SeqStep::Severus { vaf_thr, .. }, "vaf-thr") => *vaf_thr = share()?,
            (SeqStep::TrimAlignment { max_gaps, .. }, "max-gaps") => *max_gaps = share()?,
            (
                SeqStep::TrimAlignment {
                    min_conservation, ..
                },
                "min-conservation",
            ) => *min_conservation = share()?,
            (SeqStep::TrimAlignment { min_coverage, .. }, "min-coverage") => {
                *min_coverage = share()?
            }
            (SeqStep::TrimAlignment { keep_at_least, .. }, "keep-at-least") => {
                *keep_at_least = share()?
            }
            (SeqStep::Qc { format }, "format") => {
                *format = one_of(name, key, v, &["html", "text", "tsv", "json"])?
            }
            (SeqStep::Filtlong { min_length, .. }, "min-length") => {
                *min_length = size_or_none(name, key, v)?
            }
            (SeqStep::Filtlong { max_length, .. }, "max-length") => {
                *max_length = size_or_none(name, key, v)?
            }
            (SeqStep::Filtlong { target_bases, .. }, "target-bases") => {
                *target_bases = size_or_none(name, key, v)?
            }
            (SeqStep::Filtlong { min_mean_q, .. }, "min-mean-q") => *min_mean_q = pct()?,
            (SeqStep::Filtlong { min_window_q, .. }, "min-window-q") => *min_window_q = pct()?,
            (SeqStep::Filtlong { keep_percent, .. }, "keep-percent") => {
                *keep_percent = word_or(
                    name,
                    key,
                    v,
                    "none",
                    |n| n > 0.0 && n <= 100.0,
                    "a number above 0 and at most 100",
                )?
            }
            (SeqStep::Filtlong { window_size, .. }, "window-size") => {
                *window_size = number(name, key, v)?;
                if *window_size == 0 {
                    return Err("filtlong: window-size must be at least 1".into());
                }
            }
            (SeqStep::Filtlong { length_weight, .. }, "length-weight") => {
                *length_weight = weight()?
            }
            (SeqStep::Filtlong { mean_q_weight, .. }, "mean-q-weight") => {
                *mean_q_weight = weight()?
            }
            (
                SeqStep::Filtlong {
                    window_q_weight, ..
                },
                "window-q-weight",
            ) => *window_q_weight = weight()?,
            (SeqStep::Filtlong { reference, .. }, "ref")
            | (SeqStep::Map { reference }, "ref")
            | (SeqStep::Variants { reference, .. }, "ref")
            | (SeqStep::Verify { reference, .. }, "ref")
            | (SeqStep::VerifyAssembly { reference, .. }, "ref") => *reference = v.to_string(),
            (SeqStep::Filtlong { trim, .. }, "trim") => *trim = yes_no(name, key, v)?,
            (SeqStep::Filtlong { split, .. }, "split") => *split = size_or_none(name, key, v)?,
            (SeqStep::Variants { min_depth, .. }, "min-depth")
            | (SeqStep::Verify { min_depth, .. }, "min-depth") => {
                *min_depth = number(name, key, v)?;
                if *min_depth == 0 {
                    return Err(format!("{name}: min-depth must be at least 1"));
                }
            }
            (SeqStep::Variants { min_quality, .. }, "min-quality") => *min_quality = weight()?,
            (SeqStep::Verify { circular, .. }, "circular")
            | (SeqStep::VerifyAssembly { circular, .. }, "circular") => {
                *circular = yes_no(name, key, v)?
            }
            (SeqStep::Verify { min_coverage, .. }, "min-coverage")
            | (SeqStep::VerifyAssembly { min_coverage, .. }, "min-coverage") => {
                *min_coverage = real(
                    name,
                    key,
                    v,
                    |n| n > 0.0 && n <= 100.0,
                    "a percentage above 0 and at most 100",
                )?
            }
            (
                SeqStep::Verify {
                    max_differences, ..
                },
                "max-differences",
            )
            | (
                SeqStep::VerifyAssembly {
                    max_differences, ..
                },
                "max-differences",
            ) => *max_differences = number(name, key, v)?,
            (SeqStep::Verify { end_margin, .. }, "end-margin")
            | (SeqStep::VerifyAssembly { end_margin, .. }, "end-margin") => {
                *end_margin = number(name, key, v)?
            }
            (SeqStep::Verify { format, .. }, "format")
            | (SeqStep::VerifyAssembly { format, .. }, "format") => {
                *format = one_of(name, key, v, REPORT_FORMATS)?
            }
            (SeqStep::Verify { on_fail, .. }, "on-fail")
            | (SeqStep::VerifyAssembly { on_fail, .. }, "on-fail") => {
                *on_fail = one_of(name, key, v, &["report", "stop"])?
            }
            (SeqStep::Gapclose { reads, .. }, "reads") => *reads = v.to_string(),
            (SeqStep::Gapclose { tgstype, .. }, "tgstype") => {
                *tgstype = one_of(name, key, v, &["ont", "pb"])?
            }
            (SeqStep::Gapclose { min_idy, .. }, "min-idy") => {
                *min_idy = word_or(
                    name,
                    key,
                    v,
                    "auto",
                    |n| (0.0..=1.0).contains(&n),
                    "a number from 0 to 1",
                )?
            }
            (SeqStep::Gapclose { min_match, .. }, "min-match") => {
                if v != "auto" {
                    number::<usize>(name, key, v)?;
                }
                *min_match = v.to_string()
            }
            (SeqStep::Gapclose { max_candidate, .. }, "max-candidate") => {
                *max_candidate = number(name, key, v)?
            }
            (SeqStep::Gapclose { min_nread, .. }, "min-nread") => {
                *min_nread = number(name, key, v)?
            }
            (SeqStep::Gapclose { max_nread, .. }, "max-nread") => {
                let n: i64 = number(name, key, v)?;
                if n < -1 {
                    return Err(format!(
                        "{name}: max-nread is -1 (no limit) or a number of reads, not {v}"
                    ));
                }
                *max_nread = n.to_string();
            }
            (SeqStep::Gapclose { correct, .. }, "correct") => *correct = yes_no(name, key, v)?,
            (SeqStep::Gapclose { g_check, .. }, "g-check") => *g_check = yes_no(name, key, v)?,
            (_, other) => return Err(format!("{name} has no setting called {other}")),
        }
        Ok(())
    }

    /// The file or folder that a setting names for the step to read besides what flows to it (none for a setting left empty, for the
    /// optional reference of `filtlong`).
    fn side(&self) -> Option<(&str, &[&'static str])> {
        match self {
            SeqStep::Filtlong { reference, .. } if !reference.is_empty() => {
                Some((reference, FASTA))
            }
            SeqStep::Map { reference }
            | SeqStep::Variants { reference, .. }
            | SeqStep::Verify { reference, .. }
            | SeqStep::VerifyAssembly { reference, .. } => Some((reference, FASTA)),
            SeqStep::Gapclose { reads, .. } => Some((reads, READS)),
            SeqStep::Severus { control, .. } if !control.is_empty() => Some((control, ALIGNMENTS)),
            _ => None,
        }
    }

    /// The key of the setting that names that file or folder.
    pub fn side_key(&self) -> Option<&'static str> {
        self.side().map(|_| match self {
            SeqStep::Gapclose { .. } => "reads",
            SeqStep::Severus { .. } => "control",
            _ => "ref",
        })
    }

    /// The file that the step reads for the input called `name`.
    pub fn side_file(&self, name: &str) -> Result<Option<PathBuf>, String> {
        let Some((setting, endings)) = self.side() else {
            return Ok(None);
        };
        find_side_file(self.name(), setting, endings, name).map(Some)
    }

    /// What is added to the key of an answer besides the settings and the input: a checksum of the side file, so that a changed file is not
    /// read from the cache.
    pub fn context(&self, name: &str) -> String {
        match self.side_file(name) {
            Ok(Some(p)) => digest_file(&p).unwrap_or_else(|_| "unreadable".to_string()),
            Ok(None) => String::new(),
            Err(_) => "missing".to_string(),
        }
    }

    /// Do the step on `input`, which is the input called `name`.
    pub fn work(&self, input: &Value, name: &str) -> Result<(Value, String), String> {
        let side = self.side_file(name)?;
        work::run(self, input, side.as_deref())
    }
}

#[cfg(test)]
mod tests;
