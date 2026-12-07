//! `helixloom longasm`: assemble long reads and join the contigs with the raw reads.

use super::{assemble, parse_size, Assembly, Params};
use crate::seq::correct;
use crate::seq::variants::reads;

pub const USAGE: &str = "\
Usage: helixloom longasm [options] CORRECTED...
       helixloom longasm [options] --raw RAW...      (the raw reads are corrected first, as `helixloom correct` does)

  Assemble corrected long reads (nanopore) and join the contigs with the raw reads, after NECAT (Chen et al., Nature Communications 2021),
  written from its paper (docs/ASSEMBLY.md). The reads are FASTA or FASTQ files (packed with gzip or not). The contigs are FASTA, circles marked
  circular=true. For plasmids and small genomes: everything is held in memory. NECAT was not run, and no accuracy is claimed.

  -o FILE               where to write the contigs (the standard output when left out)
  --raw FILE            raw reads that join contigs (may be given more than once)
  --no-bridge           do not join contigs with the raw reads
  --genome-size SIZE    with it, only the longest reads to --coverage times the genome are assembled (5000, 60k, 4.6m)
  --coverage N          (default 40)
  --min-overlap N       the shortest overlap that counts (default 500)
  --min-identity P      the lowest identity of an overlap, in percent (default 90)
  --max-overhang N      the most that may hang over unaligned where two reads join (default 200)
  --min-coverage N      leave out a read that has a stretch covered by fewer overlaps (default 1)
  --max-coverage N      or covered by more
  --max-diff N          or whose most and least covered differ by more
  --fuzz N              how far two ways may differ in length and say the same edge (default 200)
  --max-tip N           the longest dead end cut, in reads (default 4)
  --max-bubble N        the longest second way over one stretch that is cut, in reads (default 10)
  --min-reads N         the fewest reads of a contig that is written, those inside others counted (default 3)
  --min-links N         the fewest raw reads that join two contigs (default 2)
  -k N, -w N            the minimizers of the overlaps (default 15 and 5)
  -h, --help            this text
";

struct Args {
    params: Params,
    output: Option<String>,
    corrected: Vec<String>,
    raw: Vec<String>,
    bridge: bool,
}

fn number<T: std::str::FromStr>(flag: &str, value: &str) -> Result<T, String> {
    value
        .parse()
        .map_err(|_| format!("{flag} needs a whole number, not {value}."))
}

fn parse(args: &[String]) -> Result<Args, String> {
    let mut a = Args {
        params: Params::default(),
        output: None,
        corrected: Vec::new(),
        raw: Vec::new(),
        bridge: true,
    };
    let mut it = args.iter();
    while let Some(flag) = it.next() {
        let mut value = || {
            it.next()
                .cloned()
                .ok_or_else(|| format!("{flag} needs a value."))
        };
        let p = &mut a.params;
        match flag.as_str() {
            "-o" | "--output" => a.output = Some(value()?),
            "--raw" => a.raw.push(value()?),
            "--no-bridge" => a.bridge = false,
            "--genome-size" => {
                let v = value()?;
                p.genome_size = Some(parse_size(&v).ok_or_else(|| {
                    format!("--genome-size needs a size such as 5000, 60k or 4.6m, not {v}.")
                })?);
            }
            "--coverage" => p.coverage = number(flag, &value()?)?,
            "--min-overlap" => p.min_overlap = number(flag, &value()?)?,
            "--min-identity" => {
                let v = value()?;
                p.min_identity = v
                    .parse::<f64>()
                    .ok()
                    .filter(|x| (0.0..=100.0).contains(x))
                    .map(|x| x / 100.0)
                    .ok_or_else(|| {
                        format!("--min-identity needs a percentage between 0 and 100, not {v}.")
                    })?;
            }
            "--max-overhang" => p.max_overhang = number(flag, &value()?)?,
            "--min-coverage" => p.min_coverage = number(flag, &value()?)?,
            "--max-coverage" => p.max_coverage = Some(number(flag, &value()?)?),
            "--max-diff" => p.max_diff = Some(number(flag, &value()?)?),
            "--fuzz" => p.fuzz = number(flag, &value()?)?,
            "--max-tip" => p.max_tip = number(flag, &value()?)?,
            "--max-bubble" => p.max_bubble = number(flag, &value()?)?,
            "--min-reads" => p.min_reads = number(flag, &value()?)?,
            "--min-links" => p.bridge.min_links = number(flag, &value()?)?,
            "-k" => p.k = number(flag, &value()?)?,
            "-w" => p.w = number(flag, &value()?)?,
            other if other.starts_with('-') && other.len() > 1 => {
                return Err(format!(
                    "{other} is not an option (`helixloom longasm --help`)."
                ))
            }
            path => a.corrected.push(path.to_string()),
        }
    }
    let p = &a.params;
    if a.corrected.is_empty() && a.raw.is_empty() {
        return Err("Name the corrected reads, or give the raw reads with --raw.".into());
    }
    if p.coverage == 0 || p.min_reads == 0 || p.bridge.min_links == 0 {
        return Err("--coverage, --min-reads and --min-links must be at least 1.".into());
    }
    if !(1..=32).contains(&p.k) {
        return Err(format!("k must be from 1 to 32, not {}.", p.k));
    }
    if p.w == 0 {
        return Err("w must be 1 or more.".into());
    }
    Ok(a)
}

/// FASTA of the contigs, in lines of 80.
pub fn fasta(found: &Assembly) -> String {
    let mut out = String::new();
    for (i, c) in found.contigs.iter().enumerate() {
        let circle = if c.circular { " circular=true" } else { "" };
        out += &format!(
            ">contig_{} length={} reads={}{circle}\n",
            i + 1,
            c.seq.len(),
            c.reads
        );
        for line in c.seq.chunks(80) {
            out += &String::from_utf8_lossy(line);
            out.push('\n');
        }
    }
    out
}

pub fn summary(found: &Assembly) -> String {
    let s = &found.stats;
    let circles = found.contigs.iter().filter(|c| c.circular).count();
    let bases: usize = found.contigs.iter().map(|c| c.seq.len()).sum();
    let plural = |n: usize| if n == 1 { "" } else { "s" };
    format!(
        "{} reads, {} assembled; {} cut to what others cover, {} left out with nothing covered, {} for their coverage, {} inside others.\n\
         {} link{} of raw reads between contigs.\n{} contig{} ({circles} circular) of {bases} bases.\n",
        s.reads,
        s.used,
        s.trimmed,
        s.uncovered,
        s.filtered,
        s.contained,
        s.bridged,
        plural(s.bridged),
        found.contigs.len(),
        plural(found.contigs.len()),
    )
}

/// Reads, assembles and writes; the answer is what to tell the user.
fn run_inner(args: &[String]) -> Result<String, String> {
    let a = parse(args)?;
    let raw = if a.raw.is_empty() {
        Vec::new()
    } else {
        reads::load_files(&a.raw)?
    };
    let mut log = String::new();
    let corrected = if a.corrected.is_empty() {
        let corrected = correct::correct(&raw, &correct::Params::default())?;
        log += &format!(
            "{} raw reads corrected into {} reads.\n",
            raw.len(),
            corrected.len()
        );
        if corrected.is_empty() {
            return Err("The correction left no read: is there depth enough?".into());
        }
        corrected
    } else {
        reads::load_files(&a.corrected)?
    };
    let joining: &[_] = if a.bridge { &raw } else { &[] };
    let found = assemble(&corrected, joining, &a.params)?;
    log += &summary(&found);
    if found.contigs.is_empty() {
        return Err(format!(
            "No contig was made: the reads do not overlap enough.\n{}",
            log.trim_end()
        ));
    }
    let text = fasta(&found);
    match &a.output {
        Some(path) => {
            std::fs::write(path, text).map_err(|e| format!("Could not write {path}: {e}"))?
        }
        None => print!("{text}"),
    }
    Ok(log)
}

pub fn run(args: &[String]) -> i32 {
    if args.is_empty() || args.iter().any(|a| a == "-h" || a == "--help") {
        print!("{USAGE}");
        return 0;
    }
    match run_inner(args) {
        Ok(log) => {
            eprint!("{log}");
            0
        }
        Err(why) => {
            eprintln!("{why}");
            1
        }
    }
}

#[cfg(test)]
mod tests;
