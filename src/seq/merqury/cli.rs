//! `helixloom merqury`: what `merqury.sh` and `best_k.sh` do, from FASTA and FASTQ files instead of meryl databases.

use super::{best_k, cutoff, eval, g6, trio, Assembly, Files};
use crate::seq::gfastats::cli::{put, same_file};
use crate::seq::kmer::cli::{read_file, read_input};
use crate::seq::kmer::{check_k, Counts};
use std::collections::HashSet;
use std::path::Path;

pub const USAGE: &str = "\
Usage: helixloom merqury [options] READS ASSEMBLY [ASSEMBLY2] OUT
       helixloom merqury [options] READS MOTHER FATHER ASSEMBLY [ASSEMBLY2] OUT      (a trio; READS are the child's)
       helixloom merqury best-k [-c] GENOME_SIZE [COLLISION_RATE]

  The quality (QV), completeness and phasing of an assembly by the k-mers of reads, a port of merqury (github.com/marbl/merqury,
  public domain; Rhie et al., Genome Biology 2020; docs/MERQURY.md), written anew from its scripts and never compared with a run of it.
  READS, MOTHER and FATHER are FASTA or FASTQ files, gzip or not; the files of one set are joined with commas: a.fq.gz,b.fq.gz.
  An assembly is a FASTA file; two are the two haplotypes of a diploid. OUT is the start of the names of the files written, which are
  merqury's: OUT.qv, OUT.completeness.stats, OUT.ASSEMBLY.qv, the spectra as tables and SVG pictures, and so on. ASSEMBLY_only.bed
  (the k-mers no read has) and, for a trio, cutoffs.txt and inherited_hapmers.* go in the folder of OUT (those with no OUT in their
  name replace those of an earlier run there). K-mers are counted in memory, about 30 bytes for each base of the reads (5 Mb of genome
  at 30x: 4.4 GB): for bacteria and small genomes. A set of reads of over 1,000,000,000 bases, or files of over 2 GB, is refused.

  -k N                   the length of the k-mer, 1 to 32 (default 21; best-k says what suits a size of genome)
      --cutoff N         a k-mer of the reads is solid, and counts for completeness, when seen more than N times
                         (default: where the histogram of the reads first rises; this rule is this program's)
  Trio
      --parent-cutoffs M,P   keep what one parent only has when seen more than M (mother) and P (father) times (default: first rise)
      --hapmer-cutoffs M,P   the same, by the child's counts, for what the child has of those: the hap-mers (default: first rise)
      --num-switch N     N hap-mers of the other parent, or more, in a stretch start a new phase block (default 100)
      --short-range N    and so does a stretch of them over N bases (default 20000)
      --break-at-gaps    end phase blocks at gaps (runs of N)
      -g, --genome-size N   the size of one copy of the genome, for NG50
  -h, --help             this text

  best-k: the k at which a k-mer collides by chance with probability COLLISION_RATE (default 0.001); -c for reads whose homopolymers
  are compressed.
";

const DEFAULT_K: usize = 21;

#[derive(Debug, PartialEq)]
pub struct Args {
    pub k: usize,
    pub cutoff: Option<u32>,
    pub trio: trio::Settings,
    pub reads: String,
    pub parents: Option<[String; 2]>,
    pub assemblies: Vec<String>,
    pub out: String,
}

fn number<T: std::str::FromStr>(flag: &str, value: &str) -> Result<T, String> {
    value
        .parse()
        .map_err(|_| format!("{flag} needs a whole number, not {value}."))
}

fn pair(flag: &str, value: &str) -> Result<[u32; 2], String> {
    let (m, p) = value.split_once(',').ok_or_else(|| {
        format!("{flag} needs two numbers, mother's and father's: M,P (not {value}).")
    })?;
    Ok([number(flag, m)?, number(flag, p)?])
}

pub fn parse(args: &[String]) -> Result<Args, String> {
    let mut k = DEFAULT_K;
    let mut solid = None;
    let mut s = trio::Settings::default();
    let mut words = Vec::new();
    // the last option given that only a trio has a use for
    let mut of_trio = None;
    let mut it = args.iter();
    while let Some(arg) = it.next() {
        if !arg.starts_with('-') {
            words.push(arg.clone());
            continue;
        }
        let flag = arg.as_str();
        let mut value = || it.next().ok_or(format!("{flag} needs a value."));
        match flag {
            "-k" => k = number(flag, value()?)?,
            "--cutoff" => solid = Some(number(flag, value()?)?),
            "--parent-cutoffs" => s.parent_cutoffs = Some(pair(flag, value()?)?),
            "--hapmer-cutoffs" => s.hapmer_cutoffs = Some(pair(flag, value()?)?),
            "--num-switch" => s.rules.num_switch = number(flag, value()?)?,
            "--short-range" => s.rules.short_range = number(flag, value()?)?,
            "--break-at-gaps" => s.rules.break_at_gaps = true,
            "-g" | "--genome-size" => s.genome_size = Some(number(flag, value()?)?),
            _ => {
                return Err(format!(
                    "The option {flag} is not known; `helixloom merqury --help` lists them."
                ))
            }
        }
        if !matches!(flag, "-k" | "--cutoff") {
            of_trio = Some(flag);
        }
    }
    check_k(k)?;
    if s.rules.num_switch == 0 || s.genome_size == Some(0) {
        return Err("--num-switch and --genome-size need at least 1.".into());
    }
    let wrong = format!(
        "Give READS ASSEMBLY [ASSEMBLY2] OUT, or for a trio READS MOTHER FATHER ASSEMBLY [ASSEMBLY2] OUT: that is 3 to 6 words, not {}.",
        words.len()
    );
    if !(3..=6).contains(&words.len()) {
        return Err(wrong);
    }
    let out = words.pop().ok_or(wrong)?;
    let reads = words.remove(0);
    let parents = (words.len() >= 3).then(|| [words.remove(0), words.remove(0)]);
    if let (None, Some(flag)) = (&parents, of_trio) {
        return Err(format!(
            "{flag} is for a trio: READS MOTHER FATHER ASSEMBLY [ASSEMBLY2] OUT."
        ));
    }
    Ok(Args {
        k,
        cutoff: solid,
        trio: s,
        reads,
        parents,
        assemblies: words,
        out,
    })
}

/// OUT must be the start of new file names in a folder that is there. As `merqury.sh`, a run is refused when OUT itself is there: it is
/// most often an assembly, with the name of the outputs forgotten.
fn check_out(out: &str) -> Result<(), String> {
    let path = Path::new(out);
    if out.ends_with(std::path::is_separator) || path.file_name().is_none() {
        return Err(format!(
            "OUT is the start of the names of the files, not a folder: not \"{out}\"."
        ));
    }
    if path.exists() {
        return Err(format!(
            "{out} is there already. The last word, OUT, is the start of the names of new files: is it missing?"
        ));
    }
    let folder = path.parent().filter(|f| !f.as_os_str().is_empty());
    match folder {
        Some(f) if !f.is_dir() => Err(format!("There is no folder {} to write in.", f.display())),
        _ => Ok(()),
    }
}

/// What one set of reads may be: counting is in memory, at about 30 bytes for each base (measured on made-up reads: 27 for 1 Mb of
/// genome at 40x, 29 for 5 Mb at 30x, 15 for 5 Mb at 100x). The files are looked at before they are read, the bases after.
const MOST_FILE_BYTES: u64 = 2_000_000_000;
const MOST_BASES: u64 = 1_000_000_000;
const BYTES_PER_BASE: u64 = 30;
/// From this many bases on, the run says how much memory it expects.
const SAY_FROM_BASES: u64 = 100_000_000;

pub(super) fn too_big(set: &str, amount: u64, most: u64, unit: &str) -> Result<(), String> {
    if amount <= most {
        return Ok(());
    }
    Err(format!(
        "{set} holds {amount} {unit}, more than the {most} that one set of reads may: its k-mers are counted in memory, at about {BYTES_PER_BASE} bytes for each base. Use a part of the reads (30x of the genome is plenty)."
    ))
}

/// The k-mers of a set of reads (FASTA or FASTQ files joined with commas), after the size of the set has been found fit.
fn load(set: &str, k: usize, notes: &mut Vec<String>) -> Result<Counts, String> {
    let on_disk: u64 = set
        .split(',')
        .filter_map(|path| std::fs::metadata(path).ok())
        .map(|m| m.len())
        .sum();
    too_big(set, on_disk, MOST_FILE_BYTES, "bytes")?;
    let seqs = read_input(set)?;
    let bases = seqs.iter().map(|(_, s)| s.len() as u64).sum();
    too_big(set, bases, MOST_BASES, "bases")?;
    if bases >= SAY_FROM_BASES {
        notes.push(format!(
            "{set}: {bases} bases, about {:.1} GB of memory to count them.",
            (bases * BYTES_PER_BASE) as f64 / 1e9
        ));
    }
    count(&seqs, k)
}

/// K-mers shorter than the genome needs collide by chance: more than 5 in 100 of them, by `best-k`'s formula.
pub(super) fn small_k_note(k: usize, bases: u64) -> Option<String> {
    let enough = best_k(bases as f64, 0.05, false);
    (bases > 0 && (k as f64) < enough).then(|| {
        format!(
            "k = {k} is small for an assembly of {bases} bases: k-mers collide by chance, and QV and completeness mean little. `merqury best-k {bases}` says {} for a collision rate of 0.001.",
            g6(best_k(bases as f64, 0.001, false))
        )
    })
}

/// A cut-off that the rule took, when the solid k-mers of the reads are over three times the distinct k-mers of the assembly: the
/// cut-off may lie inside the errors of a deep run of a small genome (or the assembly is a small part of what the reads cover).
pub(super) fn solid_note(solid_kmers: usize, assembled: usize, cutoff: u32) -> Option<String> {
    (solid_kmers > 3 * assembled).then(|| {
        format!(
            "{solid_kmers} solid k-mers (seen more than {cutoff} times) in the reads are over three times the {assembled} distinct k-mers of the assembly: either the assembly is a small part of what the reads cover, or the cut-off that the rule took lies inside the errors and completeness is too low. Set one with --cutoff (the picture of the spectra shows where the errors end)."
        )
    })
}

fn count(seqs: &[(String, Vec<u8>)], k: usize) -> Result<Counts, String> {
    let slices: Vec<&[u8]> = seqs.iter().map(|(_, s)| s.as_slice()).collect();
    Counts::count(&slices, k)
}

fn assembly(path: &str, k: usize) -> Result<Assembly, String> {
    let file = Path::new(path)
        .file_name()
        .map(|n| n.to_string_lossy().into_owned())
        .unwrap_or_default();
    let name = file.strip_suffix(".gz").unwrap_or(&file);
    let name = name
        .strip_suffix(".fasta")
        .or_else(|| name.strip_suffix(".fa"))
        .unwrap_or(name);
    let mut seqs = read_file(path)?;
    if name.is_empty() || name.contains(char::is_control) {
        return Err(format!("{path}: no output can be named after this file."));
    }
    let mut seen = HashSet::new();
    for (header, _) in &mut seqs {
        // the name of a sequence ends at the first blank, as in a BED file
        let first = header
            .split_whitespace()
            .next()
            .ok_or_else(|| format!("{path} has a sequence with no name."))?
            .to_string();
        if !seen.insert(first.clone()) {
            return Err(format!("{path} has two sequences named {first}."));
        }
        *header = first;
    }
    Ok(Assembly {
        name: name.to_string(),
        kmers: count(&seqs, k)?,
        seqs,
    })
}

/// Reads, works everything out and writes the files; gives what to say on the standard error.
pub fn run_inner(args: &[String]) -> Result<Vec<String>, String> {
    let a = parse(args)?;
    check_out(&a.out)?;
    let sets = std::iter::once(&a.reads).chain(a.parents.iter().flatten());
    let inputs: Vec<&str> = sets
        .flat_map(|set| set.split(','))
        .chain(a.assemblies.iter().map(String::as_str))
        .filter(|p| !p.is_empty())
        .collect();
    // a file of the parents that is not there should not be found out after the long part
    for path in &inputs {
        std::fs::File::open(path).map_err(|e| format!("Could not read {path}: {e}"))?;
    }
    let assemblies = a
        .assemblies
        .iter()
        .map(|path| assembly(path, a.k))
        .collect::<Result<Vec<_>, _>>()?;
    if let [first, second] = assemblies.as_slice() {
        // some disks do not tell cases apart
        if first.name.eq_ignore_ascii_case(&second.name) {
            return Err(format!(
                "Both assemblies are named {}: their files would be one. Rename one.",
                first.name
            ));
        }
    }
    let mut notes = Vec::new();
    let reads = load(&a.reads, a.k, &mut notes)?;
    if reads.distinct() == 0 {
        return Err(format!(
            "The reads have no k-mer of {} bases: they are shorter than that, or all N.",
            a.k
        ));
    }
    let solid = cutoff(&reads, a.cutoff, "the reads", "--cutoff")?;
    notes.push(format!(
        "k = {}: {} distinct k-mers in the reads; solid are those seen more than {solid} times.",
        a.k,
        reads.distinct()
    ));
    let longest = |x: &Assembly| x.seqs.iter().map(|(_, s)| s.len() as u64).sum::<u64>();
    notes.extend(small_k_note(
        a.k,
        assemblies.iter().map(longest).max().unwrap_or(0),
    ));
    if a.cutoff.is_none() {
        let solid_kmers = reads.iter().filter(|&(_, n)| n > solid).count();
        let assembled = assemblies.iter().map(|x| x.kmers.distinct()).sum();
        notes.extend(solid_note(solid_kmers, assembled, solid));
    }
    let mut files = Files::new(&a.out);
    let (qv, mut completeness) = eval::evaluate(&reads, &assemblies, solid, &mut files)?;
    if let Some([mother, father]) = &a.parents {
        let parents = [
            load(mother, a.k, &mut notes)?,
            load(father, a.k, &mut notes)?,
        ];
        trio::run(
            &reads,
            parents,
            &assemblies,
            &a.trio,
            &mut files,
            &mut completeness,
            &mut notes,
        )?;
    }
    notes.push(format!(
        "QV (assembly, k-mers no read has, k-mers, QV, error rate):\n{qv}Completeness (assembly, set, found, of, percent):\n{completeness}"
    ));
    files.add("qv", qv);
    files.add("completeness.stats", completeness);
    for (path, _) in &files.list {
        if inputs.iter().any(|input| same_file(path, input)) {
            return Err(format!(
                "{path} is read by this run: it is not written over. Give another OUT."
            ));
        }
    }
    let made: Vec<(&str, Vec<u8>)> = files
        .list
        .iter_mut()
        .map(|(path, bytes)| (path.as_str(), std::mem::take(bytes)))
        .collect();
    put(&made)?;
    notes.push(format!("{} files written.", made.len()));
    Ok(notes)
}

/// `best_k.sh`.
pub fn best(args: &[String]) -> Result<String, String> {
    let compressed = args.first().is_some_and(|a| a == "-c");
    let (size, rate) = match &args[usize::from(compressed)..] {
        [size] => (size.as_str(), "0.001"),
        [size, rate] => (size.as_str(), rate.as_str()),
        _ => return Err("best-k [-c] GENOME_SIZE [COLLISION_RATE].".into()),
    };
    let value = |text: &str| text.parse::<f64>().ok().filter(|x| x.is_finite());
    let bases = value(size)
        .filter(|&g| g >= 1.0)
        .ok_or_else(|| format!("The genome size is a number of bases, not {size}."))?;
    let p = value(rate)
        .filter(|&p| p > 0.0 && p < 1.0)
        .ok_or_else(|| format!("The collision rate is between 0 and 1, not {rate}."))?;
    let k = best_k(bases, p, compressed);
    if !k.is_finite() || k < 1.0 {
        return Err(format!(
            "A genome of {size} bases at a collision rate of {rate} gives no k ({}): the rate is too high for the size.",
            g6(k)
        ));
    }
    Ok(format!(
        "genome: {size}\ntolerable collision rate: {rate}\n{}\n",
        g6(k)
    ))
}

pub fn run(args: &[String]) -> i32 {
    if args.is_empty() || args.iter().any(|a| a == "-h" || a == "--help") {
        print!("{USAGE}");
        return 0;
    }
    let done = match args.first().map(String::as_str) {
        Some("best-k") => best(&args[1..]).map(|text| print!("{text}")),
        _ => run_inner(args).map(|notes| {
            for note in notes {
                eprintln!("{}", note.trim_end());
            }
        }),
    };
    match done {
        Ok(()) => 0,
        Err(why) => {
            eprintln!("error: {why}");
            1
        }
    }
}
