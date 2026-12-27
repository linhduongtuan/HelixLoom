//! `helixloom flagger`: the options, the checks of the files before any work, and the files that the answer is put in.

use super::call::counts;
use super::cov::{read_series, Series};
use super::depth::{from_file, from_records, Counting, Coverage};
use super::output::{bed, emission_tsv, loglik_tsv, summary, transition_tsv};
use super::{analyse, check_options, preset_window_len, Analysis, Options, LABELS, PRESETS};
use crate::seq::gfastats::cli::{can_be_put, put, same_file};
use crate::seq::minimap::Options as MapOptions;
use crate::seq::variants::cli::targets_of;
use crate::seq::variants::mapped::map_to_sam;
use crate::seq::variants::reads;
use std::path::Path;

pub const USAGE: &str = "\
Usage: helixloom flagger (--cov FILE.cov[.gz] | --bam FILE | --sam FILE | --assembly FASTA --reads READS) --output-dir DIR [options]

  Judge a genome assembly by the read coverage along it, after HMM-Flagger (Asri, Eizenga, Lucas, Paten et al.; github.com/mobinasri/flagger,
  MIT; docs/FLAGGER.md), written from five of its documents: none of its source was read, and it was not run. The assembly is cut into
  windows; the mean coverage of each is one observation; a hidden Markov model with four states (Err: very low coverage, Dup: about half
  the haploid coverage, Hap: the haploid coverage, Col: two, three, ... times it), Gaussian emissions with Dup at half and Col at whole multiples of the Hap mean, and
  parameters fitted by Baum-Welch, gives each window its most probable state (Viterbi).

  Input (one of):
  --cov FILE               coverage as `.cov` text (>contig SIZE, then `start end coverage` from 1, closed), packed with gzip or not
  --bam FILE, --sam FILE   alignments, sorted so that each contig's are together (samtools sort); the coverage is counted here, one
                           contig's array at a time. Unmapped reads and secondary alignments are not counted
  --assembly FASTA --reads READS   map READS (FASTA or FASTQ, gzip or not, joined with commas) to the assembly with this program's own
                           mapper (minimap2-style, -c), then as --sam. For small genomes: the alignments are held in memory
  --write-cov FILE         with --bam, --sam or --assembly: also write the coverage as `.cov` (held in memory until written)
  --count-secondary        count secondary alignments too (they put a read on every copy it fits, which hides a false duplication)

  --output-dir DIR         where the answer goes: final_flagger_prediction.bed, prediction_summary_final.tsv, emission_initial.tsv,
                           emission_final.tsv, transition_initial.tsv, transition_final.tsv and loglikelihood.tsv
  --preset NAME            hifi (window 16000, the default), ont-r9 (16000) or ont-r10 (8000); sets the window length only
  --window-len N           bases in a window (replaces the preset's); the last window of a contig takes what is left over
  --expected-coverage X    the haploid coverage to start from (default: estimated from the windows, as the mode of their means)
  --label-names A,B,C,D    names of Err, Dup, Hap and Col in the BED and the summary [Err,Dup,Hap,Col]
  --collapsed-comps N      parts of Col, at 2, 3, ... N+1 times the haploid coverage (1 to 64) [4]
  --iterations N           most iterations of Baum-Welch [100]
  --tolerance X            stop when no parameter has moved by X or more in one iteration [0.001]
  --min-block-len E,D,C    a block of Err, Dup or Col shorter than this many bases becomes Hap [0,0,0]
  --track-name S           the name on the track line of the BED [hmm_flagger]
  --threads N              taken and not used: every core works on the contigs, and the answer is the same for any number of them
  -h, --help               this text

  Files are never written over when this run reads them; the answer is written beside its places and then put in them (a failure
  before the putting leaves none of it). Exit status: 0 done, 1 the work failed, 2 the options are wrong.
";

/// The files of the answer.
const ANSWER: [&str; 7] = [
    "final_flagger_prediction.bed",
    "prediction_summary_final.tsv",
    "emission_initial.tsv",
    "emission_final.tsv",
    "transition_initial.tsv",
    "transition_final.tsv",
    "loglikelihood.tsv",
];

#[derive(Clone, Debug, PartialEq)]
enum Input {
    Cov(String),
    Alignments(String),
    Assembly { assembly: String, reads: String },
}

#[derive(Debug)]
pub struct Args {
    input: Input,
    output_dir: String,
    options: Options,
    /// How the window length came to be, for the log.
    window_from: String,
    write_cov: Option<String>,
    count_secondary: bool,
    threads: Option<usize>,
}

fn number<T: std::str::FromStr>(flag: &str, value: &str) -> Result<T, String> {
    value
        .parse()
        .map_err(|_| format!("{flag} needs a whole number, not {value}."))
}

fn real(flag: &str, value: &str) -> Result<f64, String> {
    value
        .parse::<f64>()
        .ok()
        .filter(|x| x.is_finite())
        .ok_or_else(|| format!("{flag} needs a number, not {value}."))
}

fn name_list(flag: &str, value: &str, n: usize) -> Result<Vec<String>, String> {
    let parts: Vec<String> = value.split(',').map(str::to_string).collect();
    if parts.len() != n {
        return Err(format!(
            "{flag} needs {n} values separated by commas, not {value}."
        ));
    }
    Ok(parts)
}

/// The path that a flag was given; it must not be empty.
fn path(flag: &str, value: String) -> Result<String, String> {
    if value.is_empty() {
        return Err(format!("{flag} needs a file name."));
    }
    Ok(value)
}

/// What the flags that name inputs were given.
#[derive(Default)]
struct Given {
    cov: Option<String>,
    alignments: Option<String>,
    assembly: Option<String>,
    reads: Option<String>,
}

impl Given {
    fn input(self) -> Result<Input, String> {
        let kinds = [
            self.cov.is_some(),
            self.alignments.is_some(),
            self.assembly.is_some() || self.reads.is_some(),
        ];
        match (self.cov, self.alignments, self.assembly, self.reads) {
            _ if kinds.iter().filter(|k| **k).count() > 1 => Err("Give one input: --cov, --bam or --sam, or --assembly with --reads.".into()),
            (Some(c), None, None, None) => Ok(Input::Cov(c)),
            (None, Some(a), None, None) => Ok(Input::Alignments(a)),
            (None, None, Some(assembly), Some(reads)) => Ok(Input::Assembly { assembly, reads }),
            (None, None, Some(_), None) | (None, None, None, Some(_)) => Err("--assembly and --reads go together.".into()),
            _ => Err("Give the coverage or the alignments: --cov, --bam, --sam, or --assembly with --reads.".into()),
        }
    }
}

pub fn parse(args: &[String]) -> Result<Args, String> {
    let mut o = Options::default();
    let (mut given, mut dir, mut write_cov) = (Given::default(), String::new(), None);
    let (mut preset, mut window, mut secondary, mut threads) = (None, None, false, None);
    let mut rest = args.iter();
    while let Some(arg) = rest.next() {
        let (flag, inline) = match arg.split_once('=') {
            Some((flag, value)) if flag.starts_with("--") => (flag, Some(value.to_string())),
            _ => (arg.as_str(), None),
        };
        let mut value = || {
            let found = inline.clone().or_else(|| rest.next().cloned());
            found.ok_or(format!("{flag} needs a value."))
        };
        match flag {
            "--cov" => given.cov = Some(path(flag, value()?)?),
            "--bam" | "--sam" => {
                if given.alignments.replace(path(flag, value()?)?).is_some() {
                    return Err("Give one alignment file: --bam or --sam, once.".into());
                }
            }
            "--assembly" => given.assembly = Some(path(flag, value()?)?),
            "--reads" => given.reads = Some(path(flag, value()?)?),
            "--output-dir" => dir = path(flag, value()?)?,
            "--write-cov" => write_cov = Some(path(flag, value()?)?),
            "--count-secondary" if inline.is_none() => secondary = true,
            "--preset" => preset = Some(value()?),
            "--window-len" => window = Some(number::<usize>(flag, &value()?)?),
            "--expected-coverage" => o.expected_coverage = Some(real(flag, &value()?)?),
            "--label-names" => {
                let names = name_list(flag, &value()?, 4)?;
                o.label_names = std::array::from_fn(|i| names[i].clone());
            }
            "--collapsed-comps" => o.collapsed_comps = number(flag, &value()?)?,
            "--iterations" => o.iterations = number(flag, &value()?)?,
            "--tolerance" => o.tolerance = real(flag, &value()?)?,
            "--min-block-len" => {
                let lens = name_list(flag, &value()?, 3)?;
                for (slot, text) in o.min_block_len.iter_mut().zip(&lens) {
                    *slot = number(flag, text)?;
                }
            }
            "--track-name" => o.track_name = value()?,
            "--threads" => {
                let n: usize = number(flag, &value()?)?;
                if n == 0 {
                    return Err("--threads needs a number from 1.".into());
                }
                threads = Some(n);
            }
            _ => {
                return Err(format!(
                    "{arg} is not an option here (`helixloom flagger --help`)."
                ))
            }
        }
    }
    let input = given.input()?;
    if dir.is_empty() {
        return Err("--output-dir is needed.".into());
    }
    if write_cov.is_some() && matches!(input, Input::Cov(_)) {
        return Err("--write-cov is for the inputs that are alignments or reads: --cov is a coverage file already.".into());
    }
    if secondary && matches!(input, Input::Cov(_)) {
        return Err("--count-secondary is for the inputs that are alignments or reads.".into());
    }
    let from_preset = match &preset {
        Some(name) => Some(preset_window_len(name).ok_or_else(|| {
            let names: Vec<&str> = PRESETS.iter().map(|p| p.0).collect();
            format!("--preset is one of {}, not {name}.", names.join(", "))
        })?),
        None => None,
    };
    o.window_len = window.or(from_preset).unwrap_or(PRESETS[0].1);
    let window_from = match (window, &preset) {
        (Some(_), _) => "--window-len".to_string(),
        (None, Some(name)) => format!("preset {name}"),
        (None, None) => format!("the default preset {}", PRESETS[0].0),
    };
    check_options(&o)?;
    Ok(Args {
        input,
        output_dir: dir,
        options: o,
        window_from,
        write_cov,
        count_secondary: secondary,
        threads,
    })
}

fn join(folder: &str, file: &str) -> String {
    Path::new(folder).join(file).to_string_lossy().into_owned()
}

impl Input {
    /// The files that the run reads.
    fn paths(&self) -> Vec<String> {
        match self {
            Input::Cov(p) | Input::Alignments(p) => vec![p.clone()],
            Input::Assembly { assembly, reads } => {
                let mut all = vec![assembly.clone()];
                all.extend(
                    reads
                        .split(',')
                        .filter(|r| !r.is_empty())
                        .map(str::to_string),
                );
                all
            }
        }
    }
}

/// The nearest folder above `path` (or `path` itself) that is there: what a folder of that name would be made in.
fn nearest_folder(path: &Path) -> Result<&Path, String> {
    for place in path.ancestors() {
        if place.as_os_str().is_empty() {
            break;
        }
        match std::fs::metadata(place) {
            Ok(m) if m.is_dir() => return Ok(place),
            Ok(_) => return Err(format!("{} is not a folder.", place.display())),
            Err(_) => {}
        }
    }
    Ok(Path::new("."))
}

/// Whether a file can be made in `folder`: one is made and taken away. A folder that is read-only, or on a disk that is, is found out
/// here and not after the hours that the run may take.
fn can_make_a_file_in(folder: &Path) -> Result<(), String> {
    static PROBES: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
    let n = PROBES.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
    let probe = folder.join(format!(
        ".helixloom-flagger-{}-{n}.probe",
        std::process::id()
    ));
    std::fs::File::create_new(&probe)
        .map_err(|e| format!("Could not write in the folder {}: {e}", folder.display()))?;
    std::fs::remove_file(&probe)
        .map_err(|e| format!("Could not take away {}: {e}", probe.display()))
}

/// The path without the `.` parts, so that `./out` and `out` are one folder.
fn plain(path: &Path) -> std::path::PathBuf {
    path.components()
        .filter(|c| !matches!(c, std::path::Component::CurDir))
        .collect()
}

/// Before any work: no output is a file that the run reads, none is another's name, every one can be put where it goes, and the folders
/// that they go in are there (`--output-dir` may be made) and take a file. Found out after the work, such a mistake would have cost it.
fn check_outputs(dir: &str, outputs: &[String], inputs: &[String]) -> Result<(), String> {
    if Path::new(dir).exists() && !Path::new(dir).is_dir() {
        return Err(format!("{dir} is not a folder."));
    }
    can_make_a_file_in(nearest_folder(Path::new(dir))?)?;
    let answer_folder = plain(Path::new(dir));
    for (i, out) in outputs.iter().enumerate() {
        if inputs.iter().any(|input| same_file(out, input)) {
            return Err(format!(
                "{out} is read by this run: it is not written over."
            ));
        }
        if outputs[..i].iter().any(|other| same_file(other, out)) {
            return Err(format!(
                "{out} is both --write-cov and an answer file of --output-dir: one would be written over the other."
            ));
        }
        can_be_put(out)?;
        let folder = Path::new(out).parent().unwrap_or(Path::new(""));
        if plain(folder) != answer_folder {
            // --write-cov elsewhere: its folder is not made by the run
            let folder = if folder.as_os_str().is_empty() {
                Path::new(".")
            } else {
                folder
            };
            if !folder.is_dir() {
                return Err(format!(
                    "Could not write {out}: the folder {} is not there (only --output-dir is made).",
                    folder.display()
                ));
            }
            can_make_a_file_in(folder)?;
        }
    }
    Ok(())
}

/// The windows of the input, and the coverage text when it was asked for, and what was counted.
fn windows(a: &Args, said: &mut Vec<String>) -> Result<(Vec<Series>, Option<String>), String> {
    let how = Counting {
        window_len: a.options.window_len,
        want_cov: a.write_cov.is_some(),
        count_secondary: a.count_secondary,
    };
    let covered: Coverage = match &a.input {
        Input::Cov(p) => {
            let series = read_series(p, a.options.window_len)?;
            let gaps: Vec<&Series> = series.iter().filter(|s| s.uncovered > 0).collect();
            if !gaps.is_empty() {
                said.push(format!(
                    "{} bases of {} contigs are in no run of the .cov file and are taken as coverage 0 (a .cov file made by leaving regions out is read here as zero coverage there, and such windows are likely to be called Err).",
                    gaps.iter().map(|s| s.uncovered).sum::<usize>(),
                    gaps.len()
                ));
            }
            return Ok((series, None));
        }
        Input::Alignments(p) => from_file(p, how)?,
        Input::Assembly {
            assembly,
            reads: spec,
        } => {
            let targets = targets_of(reads::load(assembly)?)?;
            let loaded = reads::load(spec)?;
            let mapping = MapOptions {
                cigar: true,
                ..MapOptions::default()
            };
            let sam = map_to_sam(&targets, &loaded, &mapping)?;
            said.push(format!(
                "{} reads mapped to {} contigs by this program's mapper (the defaults for noisy long reads, with the alignment of bases).",
                loaded.len(),
                targets.len()
            ));
            from_records(&sam.targets, &sam.records, how)?
        }
    };
    let t = &covered.tally;
    let secondary = if a.count_secondary {
        "secondary alignments were counted".to_string()
    } else {
        format!(
            "{} secondary alignments were not counted (--count-secondary counts them)",
            t.secondary
        )
    };
    said.push(format!(
        "{} alignments counted over {} bases; {} reads without an alignment; {secondary}.",
        t.counted, t.bases, t.unmapped
    ));
    Ok((covered.series, covered.cov_text))
}

/// The lines that say what the fit did.
fn report(a: &Args, series: &[Series], r: &Analysis, said: &mut Vec<String>) {
    let (bases, _) = counts(&r.contigs);
    let total: u64 = bases.iter().sum();
    let windows: usize = series.iter().map(|s| s.means.len()).sum();
    said.push(format!(
        "{} contigs, {windows} windows (window length {}, from {}); haploid coverage to start from {:.4} ({}).",
        series.len(),
        a.options.window_len,
        a.window_from,
        r.expected,
        if r.estimated { "estimated from the windows" } else { "given" }
    ));
    let iterations = r.loglik.len().saturating_sub(1);
    let ends = if r.converged {
        "converged"
    } else {
        "did not converge"
    };
    said.push(format!(
        "Baum-Welch {ends} in {iterations} iterations (log-likelihood {:.4} to {:.4}); haploid mean {:.4}, variance {:.4} times the mean.",
        r.loglik.first().copied().unwrap_or(0.0),
        r.loglik.last().copied().unwrap_or(0.0),
        r.fitted.hap_mean,
        r.fitted.dispersion
    ));
    let shares: Vec<String> = LABELS
        .iter()
        .zip(&bases)
        .map(|(name, &n)| {
            format!(
                "{name} {:.2} %",
                if total == 0 {
                    0.0
                } else {
                    n as f64 * 100.0 / total as f64
                }
            )
        })
        .collect();
    said.push(format!("Of the bases: {}.", shares.join(", ")));
    if a.options.min_block_len != [0; 3] {
        let [e, d, c] = a.options.min_block_len;
        said.push(format!(
            "--min-block-len {e},{d},{c}: {} bases of shorter blocks of Err, Dup and Col were made Hap.",
            r.min_block_bases
        ));
    }
    if a.threads.is_some() {
        said.push("--threads is not used: every core works on the contigs, whatever --threads says, and the answer is the same.".into());
    }
}

/// Runs what the arguments say; the lines it says.
pub fn execute(a: &Args) -> Result<Vec<String>, String> {
    let mut files: Vec<String> = ANSWER.iter().map(|f| join(&a.output_dir, f)).collect();
    files.extend(a.write_cov.clone());
    check_outputs(&a.output_dir, &files, &a.input.paths())?;
    let mut said = Vec::new();
    let (series, cov_text) = windows(a, &mut said)?;
    let r = analyse(&series, &a.options)?;
    report(a, &series, &r, &mut said);
    let names = &a.options.label_names;
    let mut bytes: Vec<Vec<u8>> = vec![
        bed(&r.contigs, names, &a.options.track_name).into_bytes(),
        summary(&r.contigs, names).into_bytes(),
        emission_tsv(&r.initial).into_bytes(),
        emission_tsv(&r.fitted).into_bytes(),
        transition_tsv(&r.initial).into_bytes(),
        transition_tsv(&r.fitted).into_bytes(),
        loglik_tsv(&r.loglik).into_bytes(),
    ];
    if let Some(text) = cov_text {
        bytes.push(text.into_bytes());
    }
    std::fs::create_dir_all(&a.output_dir)
        .map_err(|e| format!("Could not make the folder {}: {e}", a.output_dir))?;
    let all: Vec<(&str, Vec<u8>)> = files.iter().map(String::as_str).zip(bytes).collect();
    put(&all)?;
    said.push(format!("Wrote {} files to {}.", ANSWER.len(), a.output_dir));
    Ok(said)
}

/// Parses and runs; the arguments' errors and the work's are both `Err`.
#[cfg(test)]
pub fn run_inner(args: &[String]) -> Result<Vec<String>, String> {
    execute(&parse(args)?)
}

pub fn run(args: &[String]) -> i32 {
    if args.is_empty() || args.iter().any(|a| a == "-h" || a == "--help") {
        print!("{USAGE}");
        return 0;
    }
    let parsed = match parse(args) {
        Ok(a) => a,
        Err(e) => {
            eprintln!("error: {e}");
            return 2;
        }
    };
    match execute(&parsed) {
        Ok(said) => {
            for line in said {
                eprintln!("{line}");
            }
            0
        }
        Err(e) => {
            eprintln!("error: {e}");
            1
        }
    }
}
