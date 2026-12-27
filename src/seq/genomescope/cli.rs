//! `helixloom genomescope`.

use super::{analyze, plot, report, Analysis, Settings, Spectrum};
use crate::seq::gfastats::cli::same_file;
use crate::seq::gzip;
use crate::seq::kmer::{spectrum, Counts};
use crate::seq::variants::reads;
use std::io::Write;

pub const USAGE: &str = "\
Usage: helixloom genomescope [options] SPECTRUM
       helixloom genomescope [options] READS...

  The size, heterozygosity, repeats and error rate of a genome from the k-mer spectrum of its short reads, after GenomeScope 1.0
  (github.com/schatzlab/genomescope, Apache-2.0; docs/GENOMESCOPE.md). For a diploid genome: one with next to no heterozygosity has a
  single peak, which can be taken for that of one copy and give half the length. The fit is this program's own, in the place of R's, and
  was not compared with a run of GenomeScope.

  SPECTRUM is a file of lines `coverage number-of-k-mers`, as `jellyfish histo` or `helixloom kat hist` write it. READS are FASTA or
  FASTQ files, whose k-mers are counted here (in memory: small genomes). Both may be packed with gzip.

  -k N        the length of the k-mers [21; for a spectrum, what its `# k:` line says]
  -l N        the length of the reads [for reads, their mean length; else 100: only the first guesses depend on it]
  -m N        leave out the coverages above N
  -o DIR      write summary.txt, model.txt, plot.svg and plot.log.svg into DIR; without it the summary goes to the standard output
  -h, --help  this text
";

/// The highest coverage that is counted by itself, as `jellyfish histo` has it; all higher ones are one more.
const HIGH: u32 = 10_001;

#[derive(Default)]
struct Args {
    inputs: Vec<String>,
    k: Option<usize>,
    read_length: Option<usize>,
    max_coverage: Option<usize>,
    out: Option<String>,
}

fn parse(args: &[String]) -> Result<Args, String> {
    let mut a = Args::default();
    let mut rest = args.iter();
    while let Some(arg) = rest.next() {
        if !arg.starts_with('-') || arg == "-" {
            a.inputs.push(arg.clone());
            continue;
        }
        if !["-k", "-l", "-m", "-o"].contains(&arg.as_str()) {
            return Err(format!("There is no option {arg}."));
        }
        let value = rest.next().ok_or(format!("{arg} needs a value."))?;
        let number = || {
            value
                .parse::<usize>()
                .ok()
                .filter(|&n| n > 0)
                .ok_or(format!(
                    "{arg} is a whole number above nought, not {value}."
                ))
        };
        match arg.as_str() {
            "-k" => a.k = Some(number()?),
            "-l" => a.read_length = Some(number()?),
            "-m" => a.max_coverage = Some(number()?),
            _ => a.out = Some(value.clone()),
        }
    }
    if a.inputs.is_empty() {
        return Err("Name a spectrum or the reads.".into());
    }
    Ok(a)
}

/// What the `# k: N` line of `helixloom kat hist` says.
fn said_k(text: &str) -> Option<usize> {
    text.lines()
        .find_map(|l| l.strip_prefix("# k:")?.trim().parse().ok())
}

/// The spectrum of the inputs, and the settings that follow from them.
fn load(a: &Args) -> Result<(Spectrum, Settings), String> {
    let mut texts = Vec::new();
    for path in &a.inputs {
        let text = gzip::read_to_string(path).map_err(|e| format!("Could not read {path}: {e}"))?;
        texts.push((path, text));
    }
    let are_reads = |t: &str| t.trim_start().starts_with(['>', '@']);
    let settings = |k, read_length| Settings {
        k,
        read_length,
        max_coverage: a.max_coverage,
    };
    if !are_reads(&texts[0].1) {
        let [(path, text)] = texts.as_slice() else {
            return Err("One spectrum at a time: several files are taken as reads only.".into());
        };
        let k = match (a.k, said_k(text)) {
            (Some(asked), Some(said)) if asked != said => {
                return Err(format!(
                    "{path} says that it was counted with k = {said}, not {asked}."
                ))
            }
            (asked, said) => asked.or(said).unwrap_or(21),
        };
        let spectrum = Spectrum::parse(text).map_err(|e| format!("{path}: {e}"))?;
        return Ok((spectrum, settings(k, a.read_length.unwrap_or(100))));
    }
    let mut all = Vec::new();
    for (path, text) in &texts {
        all.extend(reads::from_text(text).map_err(|e| format!("{path}: {e}"))?);
    }
    let k = a.k.unwrap_or(21);
    let mean = all.iter().map(|r| r.seq.len()).sum::<usize>() / all.len().max(1);
    let seqs: Vec<&[u8]> = all.iter().map(|r| r.seq.as_slice()).collect();
    let counts = Counts::count(&seqs, k)?;
    let bins = spectrum(&counts, 1, HIGH);
    // the last bin holds everything higher, as the last line of a spectrum does
    let counts = bins[1..HIGH as usize].iter().map(|&n| n as f64).collect();
    Ok((
        Spectrum { counts },
        settings(k, a.read_length.unwrap_or(mean)),
    ))
}

/// The files that `-o` writes, with what goes into each.
pub(crate) fn files(analysis: &Analysis, k: usize) -> [(&'static str, String); 4] {
    let (summary, curves) = report::summary(analysis, k);
    let coverage = analysis.best.as_ref().map_or(0.0, |m| m.fit.params[2]);
    let picture = |log| {
        plot::svg(
            &analysis.counts,
            curves.as_ref(),
            &summary,
            coverage,
            k,
            log,
        )
    };
    [
        ("summary.txt", report::text(&summary, k)),
        ("model.txt", report::parameters(analysis.best.as_ref())),
        ("plot.svg", picture(false)),
        ("plot.log.svg", picture(true)),
    ]
}

fn run_inner(args: &[String]) -> Result<(String, Option<&'static str>), String> {
    let a = parse(args)?;
    if let Some(dir) = &a.out {
        for name in ["summary.txt", "model.txt", "plot.svg", "plot.log.svg"] {
            let to = std::path::Path::new(dir).join(name);
            let to = to.to_string_lossy();
            if a.inputs.iter().any(|input| same_file(&to, input)) {
                return Err(format!("{to} is an input: it would be written over."));
            }
        }
    }
    let (spectrum, s) = load(&a)?;
    let analysis = analyze(&spectrum, s)?;
    let failed = analysis.best.is_none().then_some(
        "No model converged: too little coverage, or a spectrum that is not that of a diploid genome.",
    );
    let files = files(&analysis, s.k);
    let Some(dir) = &a.out else {
        return Ok((files[0].1.clone(), failed));
    };
    std::fs::create_dir_all(dir).map_err(|e| format!("Could not make {dir}: {e}"))?;
    for (name, text) in files {
        let to = std::path::Path::new(dir).join(name);
        std::fs::write(&to, text).map_err(|e| format!("Could not write {}: {e}", to.display()))?;
    }
    Ok((String::new(), failed))
}

pub fn run(args: &[String]) -> i32 {
    if args.is_empty() || args.iter().any(|a| a == "-h" || a == "--help") {
        print!("{USAGE}");
        return 0;
    }
    match run_inner(args) {
        Ok((shown, warning)) => {
            if let Some(warning) = warning {
                eprintln!("{warning}");
            }
            match std::io::stdout().write_all(shown.as_bytes()) {
                Ok(()) => 0,
                // a reader that stopped reading is not a failure
                Err(e) if e.kind() == std::io::ErrorKind::BrokenPipe => 0,
                Err(e) => {
                    eprintln!("error: could not write: {e}");
                    1
                }
            }
        }
        Err(e) => {
            eprintln!("error: {e}");
            1
        }
    }
}

#[cfg(test)]
mod tests;
