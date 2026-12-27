//! `helixloom jasmine`: the structural variants of several VCF files merged into one (see the module above).

use super::{merge, Input, Settings};
use crate::seq::gfastats::cli::{can_be_put, put, same_file};
use crate::seq::gzip;
use std::io::Write as _;

pub const USAGE: &str = "\
Usage: helixloom jasmine [options] VCF... [-o OUT]

  Merge the structural variants of several VCF files (of several samples, or of several callers) into one, by the method of Jasmine
  (Kirsche et al., Nature Methods 2023; MIT, whose source was read for the rules). Records of one chromosome, type and strands are
  merged when their start and length are near enough, one record of each input to a set. Each set is written as the line of its first
  record, with SUPP_VEC (which inputs have it), SUPP, IDLIST and where its records are on average. The inputs are counted from 0 in
  the order they are named; they may be gzipped. The merged VCF goes to the standard output or to -o, and is not sorted by position;
  what was read goes to the standard error. A caller that writes no STRANDS merges with one that does only with --ignore-strand.

  -o, --out FILE            write the merged VCF here instead
  --file-list FILE          the VCF files, one path a line, instead of naming them

 How near two records must be (distances in bases)
  --max-dist-linear F       the distance a record allows is this share of its length (default 0.5)
  --min-dist N              but at least this (default 100; -1 for no least)
  --max-dist N              and at most this, when it is given; it is the distance itself with --nonlinear-dist (default 1000)
  --nonlinear-dist          one distance for all records, whatever their length
  --sample-dists FILE       a distance for each input, one whole number a line, instead of the share of the length
  --kd-tree-norm P          the power of the distance: 1 for Manhattan, 2 for Euclidean (default 2)
  --non-mutual-distance     within either record's distance, not within both

 What else must agree
  --min-seq-id F            how alike two inserted sequences must be, from 0 to 1 (default 0: not compared)
  --k-jaccard K             the sequences are compared by the k-mers they share, of this length, 1 to 31 (default 9)
  --use-edit-dist           compare them by edit distance instead (a pair of very long ones is refused)
  --min-overlap F           DEL, INV and DUP must overlap by this share of the longer one (default 0: no overlap asked)
  --ignore-strand           merge records whatever their strands
  --ignore-type             merge records whatever their type
  --normalize-type          first rewrite every type as INS, DEL, DUP, INV or TRA
  --use-end                 compare start and end, not start and length

 How sets are made and written
  --min-support N           write only the sets that at least this many inputs have (default 1)
  --require-first-sample    write only the sets that the first input has
  --allow-intrasample       records of one input may be merged with each other
  --centroid-merging        every record of a set must be within its distance of the set's mean point
  --clique-merging          every two records of a set must be near enough
  --keep-var-ids            keep the ID of the first record (default <input>_<ID>)
  --leave-breakpoints       do not make END and SVLEN of the line agree with its type and alleles
  --ignore-merged-inputs    do not add up SUPP_VEC_EXT, SUPP_EXT and IDLIST_EXT of inputs that are merges themselves; a line
                            keeps what its first record had of them
  --normalize-chrs          name the chromosomes chr1 to chr22, chrX, chrY and chrM as 1 to 22, X, Y and MT
  --chr-norm-file FILE      other names: on each line the name to give, then the names it stands for, with spaces between
  --output-genotypes        one column for every sample of every input, GT:IS:OT:DV:DR
  --default-zero-genotype   write 0|0, not ./., for a sample whose input does not have the variant
  --mark-specific           set IS_SPECIFIC=1 on records with enough reads that are long enough
  --spec-reads N            the reads that takes (default 10)
  --spec-len N              the length that takes (default 30)
  -h, --help                this text

  Not here: Iris, the IGV screenshots, dup_to_ins and splitting. A group with more than 50 million pairs near enough is refused.
";

#[derive(Default)]
struct Args {
    files: Vec<String>,
    file_list: Option<String>,
    out: Option<String>,
    sample_dists: Option<String>,
    chr_norm_file: Option<String>,
    normalize_chrs: bool,
    settings: Settings,
}

fn whole(flag: &str, value: &str, least: i64, most: i64) -> Result<i64, String> {
    value
        .parse::<i64>()
        .ok()
        .filter(|n| (least..=most).contains(n))
        .ok_or_else(|| format!("{flag} is a whole number from {least} to {most}, not {value}."))
}

fn decimal(flag: &str, value: &str, most: f64) -> Result<f64, String> {
    value
        .parse::<f64>()
        .ok()
        .filter(|p| (0.0..=most).contains(p))
        .ok_or_else(|| format!("{flag} is a number from 0 to {most}, not {value}."))
}

/// The largest distance, length or count that an option takes.
const FAR: i64 = 100_000_000_000;

/// Sets what a flag that takes no value asks for; false when the flag is not one of those.
fn switch(a: &mut Args, flag: &str) -> bool {
    let s = &mut a.settings;
    let field = match flag {
        "--nonlinear-dist" => &mut s.nonlinear_dist,
        "--non-mutual-distance" => &mut s.non_mutual,
        "--use-edit-dist" => &mut s.use_edit_dist,
        "--ignore-strand" => &mut s.ignore_strand,
        "--ignore-type" => &mut s.ignore_type,
        "--normalize-type" => &mut s.normalize_type,
        "--use-end" => &mut s.use_end,
        "--require-first-sample" => &mut s.require_first_sample,
        "--allow-intrasample" => &mut s.allow_intrasample,
        "--centroid-merging" => &mut s.centroid,
        "--clique-merging" => &mut s.clique,
        "--keep-var-ids" => &mut s.keep_var_ids,
        "--leave-breakpoints" => &mut s.leave_breakpoints,
        "--ignore-merged-inputs" => &mut s.ignore_merged_inputs,
        "--normalize-chrs" => &mut a.normalize_chrs,
        "--output-genotypes" => &mut s.genotypes,
        "--default-zero-genotype" => &mut s.default_zero_genotype,
        "--mark-specific" => &mut s.mark_specific,
        _ => return false,
    };
    *field = true;
    true
}

/// Sets what a flag with a value asks for; `value` takes it from the arguments.
fn option(
    a: &mut Args,
    flag: &str,
    value: impl FnOnce() -> Result<String, String>,
) -> Result<(), String> {
    let s = &mut a.settings;
    match flag {
        "-o" | "--out" => a.out = Some(value()?),
        "--file-list" => a.file_list = Some(value()?),
        "--sample-dists" => a.sample_dists = Some(value()?),
        "--chr-norm-file" => a.chr_norm_file = Some(value()?),
        "--max-dist" => s.max_dist = Some(whole(flag, &value()?, 0, FAR)?),
        "--max-dist-linear" => s.max_dist_linear = decimal(flag, &value()?, 1e6)?,
        "--min-dist" => s.min_dist = whole(flag, &value()?, -1, FAR)?,
        "--kd-tree-norm" => s.norm = whole(flag, &value()?, 1, 1000)? as u32,
        "--min-seq-id" => s.min_seq_id = decimal(flag, &value()?, 1.0)?,
        "--k-jaccard" => s.k = whole(flag, &value()?, 1, 31)? as usize,
        "--min-overlap" => s.min_overlap = decimal(flag, &value()?, 1.0)?,
        "--min-support" => s.min_support = whole(flag, &value()?, 0, FAR)? as usize,
        "--spec-reads" => s.spec_reads = whole(flag, &value()?, 0, FAR)?,
        "--spec-len" => s.spec_len = whole(flag, &value()?, 0, FAR)?,
        _ => {
            return Err(format!(
                "{flag} is not an option (`helixloom jasmine --help`)."
            ))
        }
    }
    Ok(())
}

fn parse(args: &[String]) -> Result<Args, String> {
    let mut a = Args::default();
    let mut it = args.iter();
    let mut options_end = false;
    while let Some(arg) = it.next() {
        // `--` ends the options, so that a file named like one can be given
        if arg == "--" && !options_end {
            options_end = true;
            continue;
        }
        if options_end || !arg.starts_with('-') {
            a.files.push(arg.clone());
            continue;
        }
        let (flag, inline) = match arg.split_once('=') {
            Some((flag, value)) => (flag, Some(value.to_string())),
            None => (arg.as_str(), None),
        };
        if switch(&mut a, flag) {
            if inline.is_some() {
                return Err(format!("{flag} takes no value."));
            }
            continue;
        }
        let value = || {
            inline
                .or_else(|| it.next().cloned())
                .ok_or_else(|| format!("{flag} needs a value."))
        };
        option(&mut a, flag, value)?;
    }
    if a.file_list.is_some() && !a.files.is_empty() {
        return Err("Name the VCF files or give --file-list, not both.".into());
    }
    if a.file_list.is_none() && a.files.is_empty() {
        return Err("Name the VCF files to merge.".into());
    }
    Ok(a)
}

fn text(path: &str) -> Result<String, String> {
    gzip::read_to_string(path).map_err(|e| format!("Could not read {path}: {e}"))
}

/// `chr1` to `chr22`, `chrX` and `chrY` without the `chr`, and `chrM` as `MT`.
fn plain_names(s: &mut Settings) {
    let numbered = (1..=22).map(|i| i.to_string());
    for short in numbered.chain(["X".into(), "Y".into()]) {
        s.names.insert(format!("chr{short}"), short);
    }
    s.names.insert("chrM".into(), "MT".into());
}

/// The files that the settings come from.
fn side_files(a: &mut Args) -> Result<(), String> {
    if let Some(path) = &a.sample_dists {
        for (n, line) in text(path)?.lines().enumerate() {
            if line.trim().is_empty() {
                continue;
            }
            let what = format!("{path}, line {}: a distance", n + 1);
            let distance = whole(&what, line.trim(), 0, FAR)?;
            a.settings.sample_dists.push(distance);
        }
    }
    if a.normalize_chrs {
        // as in Jasmine, this comes before a file of names
        plain_names(&mut a.settings);
    } else if let Some(path) = &a.chr_norm_file {
        for line in text(path)?.lines() {
            let mut words = line.split_whitespace();
            if let Some(name) = words.next() {
                for other in words {
                    a.settings.names.insert(other.into(), name.into());
                }
            }
        }
    }
    Ok(())
}

/// The inputs named in `--file-list`, and the refusal of an output that is a file the run reads or cannot be put.
fn files(a: &mut Args) -> Result<(), String> {
    if let Some(list) = &a.file_list {
        let named = text(list)?;
        a.files = named
            .lines()
            .filter(|l| !l.trim().is_empty())
            .map(str::to_string)
            .collect();
        if a.files.is_empty() {
            return Err(format!("{list} names no file."));
        }
    }
    let Some(out) = &a.out else {
        return Ok(());
    };
    let others = [&a.file_list, &a.sample_dists, &a.chr_norm_file];
    let mut read = a.files.iter().chain(others.into_iter().flatten());
    if read.any(|path| same_file(out, path)) {
        return Err(format!(
            "{out} is read by this run: it is not written over."
        ));
    }
    can_be_put(out)
}

fn run_inner(args: &[String]) -> Result<(String, Vec<String>), String> {
    let mut a = parse(args)?;
    files(&mut a)?;
    side_files(&mut a)?;
    let inputs = a
        .files
        .iter()
        .map(|name| {
            Ok(Input {
                name: name.clone(),
                text: text(name)?,
            })
        })
        .collect::<Result<Vec<_>, String>>()?;
    let (vcf, said) = merge(&inputs, &a.settings)?;
    match &a.out {
        Some(path) => {
            put(&[(path.as_str(), vcf.into_bytes())])?;
            Ok((String::new(), said))
        }
        None => Ok((vcf, said)),
    }
}

pub fn run(args: &[String]) -> i32 {
    if args.is_empty() || args.iter().any(|a| a == "-h" || a == "--help") {
        print!("{USAGE}");
        return 0;
    }
    match run_inner(args) {
        Ok((shown, said)) => {
            for line in said {
                eprintln!("{line}");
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
