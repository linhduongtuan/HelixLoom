//! `helixloom t1k`: the command line.

use super::extract;
use super::geno::Params;
use super::run::{genotype, parse_reference};
use crate::seq::variants::reads::{self, Read};
use std::path::Path;

pub const USAGE: &str = "\
Usage: helixloom t1k -f ALLELES.fa (-1 R1.fq -2 R2.fq | -u READS.fq) [-o PREFIX] [options]

  Genotype the genes of a family with many alleles (HLA, KIR) from reads, after T1K (Song et al., Genome Research 2023), written anew in
  Rust (docs/T1K.md). The reads are FASTA or FASTQ (packed with gzip or not); more files after one flag, or joined with commas. The
  alleles are a FASTA file whose header starts with GENE*ALLELE (as T1K's t1k-build writes them; a name with no `*` is refused, and the
  files of IPD-IMGT/HLA and IPD-KIR have the name in the second word of the header, so their headers need rewriting); the gene is what
  comes before the `*`. Candidate reads are picked first, then the alleles of each gene are chosen. The reads and alleles are held in
  memory. The mates of a pair are the reads at the same place in the two lists (only the numbers of reads are compared). Written:
    PREFIX_genotype.tsv   a line for each gene: its name, the number of alleles called (0 to 2), then for each of the two alleles
                          the allele series, the abundance and the quality (`.`, 0, -1 when there is none), then the alleles
                          after those, each `series;abundance;quality`, joined with `|`
    PREFIX_allele.tsv     up to two alleles for each gene: the name and the quality
    PREFIX_aligned.fa     the reads that were used (`_aligned_1.fa` and `_aligned_2.fa` for pairs)
    PREFIX_candidate.fq   the candidate reads (`_candidate_1.fq` and `_candidate_2.fq` for pairs), unless --noExtraction; `.fa` for
                          reads that have no qualities
  T1K was not run, and no agreement with it is claimed.

  -f FILE               the alleles (required)
  -1 FILE... -2 FILE... the reads in pairs: the first and the second mates, in the same order
  -u FILE...            the reads, not in pairs
  -o PREFIX             the prefix of the files (default T1K_ and the name of the first reads file up to its first dot)
  --od DIR              the directory of the files (made if it is missing, as are the folders of a prefix that holds a path; default the
                        current one; a prefix that is an absolute path is used as it is, without DIR)
  -s X                  the least similarity of a read to an allele, 0 to 1 (default 0.8)
  --frac X              an allele with less than this share of the main allele of its gene is left out (default 0.15)
  --cov X               a call needs at least this abundance for a quality above 0 (default 1)
  --crossGeneRate X     the share of another gene's abundance that is taken for noise from it (default 0.04)
  -n N                  a read that fits more than N alleles is not used; 0 for no limit (default 2000)
  --alleleDigitUnits N  the fields (with --alleleDelimiter) or digits of an allele name that make the series that is reported
                        (default: from the names, 3 digits, or 3 fields when the name has a colon)
  --alleleDelimiter C   the character that parts the fields of a name, as `:` in HLA-A*01:01:01:01
  --preset NAME         hla: -s 0.97; hla-wgs: -s 0.97, and 0.97 for picking the candidates too; kir-wgs: -s 0.9 and --relaxIntronAlign;
                        kir-wes: --relaxIntronAlign (an explicit -s overrides the preset's -s, but picking the candidates
                        always uses 0.8, or 0.97 with hla-wgs)
  --relaxIntronAlign    a difference in an intron does not count against an allele (alleles that have the exons in the header)
  --noExtraction        use the reads as they are, without picking the candidates
  -t N                  accepted and ignored: the work is done on one thread
  -h, --help            this text

  Not done: BAM input (-b, -c), interleaved files (-i), barcodes and single cells, the analysis of new variants (the `analyzer`),
  --alleleWhitelist, --outputReadAssignment, the abundance file (-a), and the selection of a stage; they are refused.
";

const REFUSED: &[&str] = &[
    "-b",
    "-c",
    "-i",
    "-a",
    "--barcode",
    "--barcodeRange",
    "--barcodeWhitelist",
    "--UMI",
    "--stage",
    "--skipPostAnalysis",
    "--post-varMaxGroup",
    "--alleleWhitelist",
    "--outputReadAssignment",
    "--squaremMinAlpha",
    "--read1Range",
    "--read2Range",
    "--mateIdSuffixLen",
    "--abnormalUnmapFlag",
];

struct Args {
    reference: String,
    first: Vec<String>,
    second: Vec<String>,
    single: Vec<String>,
    prefix: Option<String>,
    dir: Option<String>,
    params: Params,
    sim_given: bool,
    preset: Option<String>,
    relax: bool,
    no_extraction: bool,
}

fn number<T: std::str::FromStr>(flag: &str, value: &str) -> Result<T, String> {
    value
        .parse()
        .map_err(|_| format!("{flag} needs a number, not {value}."))
}

fn parse(args: &[String]) -> Result<Args, String> {
    let mut a = Args {
        reference: String::new(),
        first: Vec::new(),
        second: Vec::new(),
        single: Vec::new(),
        prefix: None,
        dir: None,
        params: Params::default(),
        sim_given: false,
        preset: None,
        relax: false,
        no_extraction: false,
    };
    let mut i = 0;
    while i < args.len() {
        let flag = args[i].as_str();
        let value = |i: &mut usize| -> Result<String, String> {
            *i += 1;
            args.get(*i)
                .cloned()
                .ok_or_else(|| format!("{flag} needs a value."))
        };
        // A name or a word, which is not the next option.
        let text = |i: &mut usize| -> Result<String, String> {
            let v = value(i)?;
            if v.starts_with('-') {
                Err(format!("{flag} needs a value, not {v}."))
            } else {
                Ok(v)
            }
        };
        // The files after a flag, up to the next flag.
        let files = |i: &mut usize| -> Result<Vec<String>, String> {
            let mut out = Vec::new();
            while let Some(f) = args.get(*i + 1).filter(|f| !f.starts_with('-')) {
                out.extend(f.split(',').filter(|p| !p.is_empty()).map(str::to_string));
                *i += 1;
            }
            if out.is_empty() {
                return Err(format!("{flag} needs a file."));
            }
            Ok(out)
        };
        match flag {
            "-f" => a.reference = text(&mut i)?,
            "-1" => a.first.extend(files(&mut i)?),
            "-2" => a.second.extend(files(&mut i)?),
            "-u" => a.single.extend(files(&mut i)?),
            "-o" => a.prefix = Some(text(&mut i)?),
            "--od" => a.dir = Some(text(&mut i)?),
            "-s" => {
                a.params.ref_sim = number(flag, &value(&mut i)?)?;
                a.sim_given = true;
            }
            "--frac" => a.params.frac = number(flag, &value(&mut i)?)?,
            "--cov" => a.params.cov = number(flag, &value(&mut i)?)?,
            "--crossGeneRate" => a.params.cross_gene_rate = number(flag, &value(&mut i)?)?,
            "-n" => a.params.max_assign = number(flag, &value(&mut i)?)?,
            "--alleleDigitUnits" => a.params.digit_units = number(flag, &value(&mut i)?)?,
            "--alleleDelimiter" => {
                let v = value(&mut i)?;
                let mut c = v.chars();
                a.params.delimiter = match (c.next(), c.next()) {
                    (Some(d), None) => Some(d),
                    _ => return Err(format!("--alleleDelimiter needs one character, not {v:?}.")),
                };
            }
            "--preset" => a.preset = Some(text(&mut i)?),
            "--relaxIntronAlign" => a.relax = true,
            "--noExtraction" => a.no_extraction = true,
            "-t" => {
                value(&mut i)?;
            }
            _ if REFUSED.contains(&flag) => {
                return Err(format!(
                    "{flag} is not done here; see `helixloom t1k --help`."
                ));
            }
            _ => return Err(format!("Unknown option {flag}.")),
        }
        i += 1;
    }
    if a.reference.is_empty() {
        return Err("Need -f to name the file of alleles.".to_string());
    }
    if a.single.is_empty() && a.first.is_empty() {
        return Err("Need -1 and -2, or -u, to name the reads.".to_string());
    }
    if !a.single.is_empty() && (!a.first.is_empty() || !a.second.is_empty()) {
        return Err("Use -u, or -1 and -2, not both.".to_string());
    }
    if a.single.is_empty() && a.first.len() != a.second.len() {
        return Err("-1 and -2 need the same number of files.".to_string());
    }
    let p = &a.params;
    if !(0.0..=1.0).contains(&p.ref_sim) {
        return Err("-s needs a number from 0 to 1.".to_string());
    }
    for (flag, x) in [
        ("--frac", p.frac),
        ("--cov", p.cov),
        ("--crossGeneRate", p.cross_gene_rate),
    ] {
        if !x.is_finite() || x < 0.0 {
            return Err(format!("{flag} needs a number of 0 or more."));
        }
    }
    if p.digit_units < -1 || p.digit_units == 0 {
        return Err("--alleleDigitUnits needs -1 (from the names) or a number from 1.".to_string());
    }
    Ok(a)
}

/// The similarity for the candidates and for the genotype, and whether to relax introns, once the preset is applied.
fn apply_preset(a: &mut Args) -> Result<f64, String> {
    let mut extract_sim = 0.8;
    let (sim, relax) = match a.preset.as_deref() {
        None => (None, false),
        Some("hla") => (Some(0.97), false),
        Some("hla-wgs") => {
            extract_sim = 0.97;
            (Some(0.97), false)
        }
        Some("kir-wgs") => (Some(0.9), true),
        Some("kir-wes") => (None, true),
        Some(other) => {
            return Err(format!(
                "Unknown preset {other}; use hla, hla-wgs, kir-wgs or kir-wes."
            ))
        }
    };
    if let (Some(s), false) = (sim, a.sim_given) {
        a.params.ref_sim = s;
    }
    a.relax |= relax;
    Ok(extract_sim)
}

fn fastq_or_fasta(r: &Read, fastq: bool) -> String {
    if !fastq {
        format!(">{}\n{}\n", r.name, String::from_utf8_lossy(&r.seq))
    } else {
        let q: String = r
            .qual
            .iter()
            .map(|&q| char::from(q.saturating_add(33)))
            .collect();
        format!("@{}\n{}\n+\n{q}\n", r.name, String::from_utf8_lossy(&r.seq))
    }
}

fn fasta(r: &Read) -> String {
    format!(">{}\n{}\n", r.name, String::from_utf8_lossy(&r.seq))
}

fn pick(reads: &[Read], keep: &[bool]) -> Vec<Read> {
    reads
        .iter()
        .zip(keep)
        .filter(|(_, &k)| k)
        .map(|(r, _)| r.clone())
        .collect()
}

/// Do two paths name the same file?
fn same_file(a: &Path, b: &Path) -> bool {
    match (a.canonicalize(), b.canonicalize()) {
        (Ok(x), Ok(y)) => x == y,
        _ => a == b,
    }
}

fn run_inner(args: &[String]) -> Result<Vec<String>, String> {
    let mut a = parse(args)?;
    let extract_sim = apply_preset(&mut a)?;
    let paired = a.single.is_empty();
    let first_files = if paired { &a.first } else { &a.single };
    let ref_text = crate::seq::gzip::read_to_string(&a.reference)
        .map_err(|e| format!("Could not read {}: {e}", a.reference))?;
    let refs = parse_reference(&ref_text)?;
    let first = reads::load_files(first_files)?;
    let second = if paired {
        Some(reads::load_files(&a.second)?)
    } else {
        None
    };
    if second.as_ref().is_some_and(|s| s.len() != first.len()) {
        return Err("The two files of mates have different numbers of reads.".to_string());
    }

    let stem = Path::new(&first_files[0])
        .file_name()
        .and_then(|n| n.to_str())
        .and_then(|n| n.split('.').next())
        .unwrap_or("");
    let name = a.prefix.clone().unwrap_or_else(|| format!("T1K_{stem}"));
    let dir = a.dir.clone().unwrap_or_default();
    let path = |suffix: &str| Path::new(&dir).join(format!("{name}{suffix}"));
    // FASTQ when every read has its qualities (an empty read has none to have), else FASTA.
    let fastq = first
        .iter()
        .chain(second.iter().flatten())
        .all(|r| !r.qual.is_empty() || r.seq.is_empty());
    let ext = if fastq { "fq" } else { "fa" };
    let (cand, aligned_name): (Vec<String>, Vec<String>) = if paired {
        (
            vec![format!("_candidate_1.{ext}"), format!("_candidate_2.{ext}")],
            vec!["_aligned_1.fa".into(), "_aligned_2.fa".into()],
        )
    } else {
        (
            vec![format!("_candidate.{ext}")],
            vec!["_aligned.fa".into()],
        )
    };
    let mut outputs: Vec<String> = vec!["_genotype.tsv".into(), "_allele.tsv".into()];
    outputs.extend(aligned_name.iter().cloned());
    if !a.no_extraction {
        outputs.extend(cand.iter().cloned());
    }
    let inputs: Vec<&String> = first_files
        .iter()
        .chain(&a.second)
        .chain([&a.reference])
        .collect();
    for o in &outputs {
        if let Some(i) = inputs
            .iter()
            .find(|i| same_file(&path(o), Path::new(i.as_str())))
        {
            return Err(format!(
                "{} is also an input: {i}. Choose another -o or --od.",
                path(o).display()
            ));
        }
    }
    // The folders of every file, before the work and not after it.
    for o in &outputs {
        if let Some(parent) = path(o).parent().filter(|p| !p.as_os_str().is_empty()) {
            std::fs::create_dir_all(parent)
                .map_err(|e| format!("Could not make {}: {e}", parent.display()))?;
        }
    }
    let write = |suffix: &str, text: String| {
        std::fs::write(path(suffix), text)
            .map_err(|e| format!("Could not write {}: {e}", path(suffix).display()))
    };

    let mut log = Vec::new();
    let (mut r1, mut r2) = (first, second);
    if !a.no_extraction {
        let ref_pairs: Vec<(String, Vec<u8>)> = refs
            .iter()
            .map(|r| (r.name.clone(), r.seq.clone()))
            .collect();
        let set = extract::index(&ref_pairs, &r1, paired, extract_sim);
        let keep = extract::candidates(&set, &r1, r2.as_deref());
        let kept = keep.iter().filter(|&&k| k).count();
        log.push(format!(
            "{kept} of {} reads (pairs) are candidates.",
            keep.len()
        ));
        r1 = pick(&r1, &keep);
        r2 = r2.map(|s| pick(&s, &keep));
        write(
            &cand[0],
            r1.iter().map(|r| fastq_or_fasta(r, fastq)).collect(),
        )?;
        if let Some(s) = &r2 {
            write(
                &cand[1],
                s.iter().map(|r| fastq_or_fasta(r, fastq)).collect(),
            )?;
        }
    }
    let out = genotype(&refs, &r1, r2.as_deref(), a.params.clone(), a.relax)?;
    log.extend(out.log.iter().cloned());
    write("_genotype.tsv", out.genotype)?;
    write("_allele.tsv", out.alleles)?;
    let hit = |reads: &[Read]| -> String {
        reads
            .iter()
            .zip(&out.aligned)
            .filter(|(_, &h)| h)
            .map(|(r, _)| fasta(r))
            .collect()
    };
    write(&aligned_name[0], hit(&r1))?;
    if let Some(s) = &r2 {
        write(&aligned_name[1], hit(s))?;
    }
    log.push(format!(
        "Wrote {}_genotype.tsv and {}_allele.tsv.",
        path("").display(),
        path("").display()
    ));
    Ok(log)
}

pub fn run(args: &[String]) -> i32 {
    if args.is_empty() || args.iter().any(|a| a == "-h" || a == "--help") {
        println!("{USAGE}");
        return i32::from(args.is_empty());
    }
    match run_inner(args) {
        Ok(log) => {
            for l in log {
                eprintln!("{l}");
            }
            0
        }
        Err(e) => {
            eprintln!("{e}");
            1
        }
    }
}
