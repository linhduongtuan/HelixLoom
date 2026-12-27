//! `helixloom severus`: structural variants of long reads (see the module above).

use super::{call, call_sources, input, output, Calls, Kind, Options, PASS};
use crate::seq::gfastats::cli::{can_be_put, put, same_file};
use std::io::Write as _;
use std::path::Path;

pub const USAGE: &str = "\
Usage: helixloom severus [options] TUMOUR... [--control NORMAL] [-o all.vcf] [--somatic somatic.vcf] [--table events.tsv]

  Structural variants (deletions, insertions, duplications, inversions and breakends) of long reads aligned to a reference, after
  Severus (github.com/KolmogorovLab/Severus, BSD-3-Clause), written from reading it and not compared with a run of it.
  TUMOUR and NORMAL are SAM or BAM files, one sample each, in any order and without an index, with @SQ lines (the same in all) and
  the NM tag, as `helixloom map -a` or minimap2 write them. Reads are told apart by name, and need no SA tag. HP tags of 1 and 2
  are used. A sample is named after its file. The VCF of all calls goes to the standard output; only calls that pass are in it.

  --control NORMAL           the normal sample of the same person
  -o, --out FILE             write the VCF of all calls here
  --somatic FILE             write the VCF of the somatic calls: needs --control or --pon
  --table FILE               write every event, also those that failed a filter, one line each (see below)
  --pon FILE                 a panel of normals: lines chr1,pos1,chr2,pos2,ci1,ci2,SVTYPE[,fraction] (INS: the 4th is the length);
                             a call that is in it is not somatic
  --min-support N            the fewest reads of a call in some sample [3]. --vaf-thr still applies: in Severus, giving
                             --min-support switches that one off, as --vaf-thr 0 does here
  --vaf-thr F                the lowest share of reads with the variant in some sample [0.05]
  --tin-ratio F              the highest share in the control of a somatic call [0.01]
  --control-cov-thr N        a call that the control lacks needs more than N control reads there [3]
  --min-sv-size N            the shortest variant [50]
  --bp-cluster-size N        breakpoints this close are one [50]
  --min-mapq N               reads mapped with less are not believed [10]
  --min-reference-flank N    no breakpoint this close to the end of a contig [10000]
  --min-aligned-length N     reads with fewer aligned bases are not believed [7000, or the N90 of the reads when that is less; without
                             this option a read must also be more than half aligned]
  --max-unmapped-seq N       the most unaligned bases of a read between the two sides of a junction [1000]
  --no-ins-seq               write <INS> in place of the inserted bases
  -h, --help                 this text

  The table's columns: chrom1 pos1 strand1 chrom2 pos2 strand2 type svlen id filter set, then DV, DR and VAF of each sample.
  The type of an event that failed is its kind of junction (DEL_LIKE, DUP_LIKE, INV_LIKE, INTER_CHR). The second junction of an
  inversion has no id. Filters: PASS; FAIL (under two believed reads of one sample); FAIL_MAP_CONS, FAIL_CONN_CONS, FAIL_SEC_CONS
  (the reads there are poorly mapped, go to too many places, or have secondary alignments ending there); FAIL_LOWCOV_NORMAL;
  FAIL_LOWSUPP and FAIL_LOWVAF (--min-support, --vaf-thr); FAIL_LONG (explained by an insertion or a duplication); FAIL_IMPREC_DEL
  and FAIL_MERGED (the same variant as another line).

  What never becomes an event is not in the table: an insertion that fewer than two believed reads of a sample have, or fewer than
  --min-support reads with the long clips; and a junction with a breakpoint that only one read shows, that no believed piece shows,
  that is within --min-reference-flank of the end of its contig or whose reads mostly lead nowhere or to too many places, and one
  that is shorter than --min-sv-size or that no read has with both pieces believed.

  In the VCF, as Severus writes it and not as VCF 4.2 has it, SVLEN of a deletion is positive and the two lines of a breakend name
  each other with MATE_ID. A record that is in a file twice counts once; an insertion in a record with SEQ * is left out.

  Not built: VNTR resolution, the breakpoint graph and cluster ids, complex and templated or reciprocal translocation types,
  foldback inversions, --single-bp, --whitelist, --low-quality, LOH, collapsed duplications, germline genotypes (GT is 0/1 for
  any support), a phasing VCF, and the bases inserted between the two sides of a junction (only their number, INSLEN).
";

#[derive(Default)]
struct Args {
    tumours: Vec<String>,
    control: Option<String>,
    out: Option<String>,
    somatic: Option<String>,
    table: Option<String>,
    panel: Option<String>,
    no_ins_seq: bool,
    o: Options,
}

fn whole(flag: &str, value: &str) -> Result<u32, String> {
    value
        .parse()
        .map_err(|_| format!("{flag} is a whole number, not {value}."))
}

fn share(flag: &str, value: &str) -> Result<f64, String> {
    value
        .parse::<f64>()
        .ok()
        .filter(|p| (0.0..=1.0).contains(p))
        .ok_or(format!("{flag} is a number from 0 to 1, not {value}."))
}

/// Sets one option that has a value.
fn set(a: &mut Args, flag: &str, value: String) -> Result<(), String> {
    let o = &mut a.o;
    let number = || whole(flag, &value);
    match flag {
        "--control" if a.control.is_some() => return Err("Give one control.".into()),
        "--control" => a.control = Some(value),
        "-o" | "--out" => a.out = Some(value),
        "--somatic" => a.somatic = Some(value),
        "--table" => a.table = Some(value),
        "--pon" => a.panel = Some(value),
        "--min-support" => {
            o.min_support = number()?;
            if o.min_support == 0 {
                return Err("--min-support is 1 or more.".into());
            }
        }
        "--vaf-thr" => o.vaf_thr = share(flag, &value)?,
        "--tin-ratio" => o.tin_ratio = share(flag, &value)?,
        "--control-cov-thr" => o.control_cov_thr = number()?,
        "--min-sv-size" => o.min_sv_size = number()?,
        "--bp-cluster-size" => o.bp_cluster_size = number()?,
        "--min-mapq" => {
            o.min_mapq = u8::try_from(number()?)
                .map_err(|_| format!("{flag} is at most 255, not {value}."))?;
        }
        "--min-reference-flank" => o.flank = number()?,
        "--min-aligned-length" => o.min_aligned_length = Some(number()?),
        "--max-unmapped-seq" => o.max_unmapped_seq = number()?,
        _ => {
            return Err(format!(
                "{flag} is not an option (`helixloom severus --help`)."
            ))
        }
    }
    Ok(())
}

fn parse(args: &[String]) -> Result<Args, String> {
    let mut a = Args::default();
    let mut it = args.iter();
    while let Some(arg) = it.next() {
        if !arg.starts_with('-') {
            a.tumours.push(arg.clone());
            continue;
        }
        if arg == "--no-ins-seq" {
            a.no_ins_seq = true;
            continue;
        }
        let (flag, inline) = match arg.split_once('=') {
            Some((flag, value)) => (flag, Some(value.to_string())),
            None => (arg.as_str(), None),
        };
        let valued = [
            "--control",
            "-o",
            "--out",
            "--somatic",
            "--table",
            "--pon",
            "--min-support",
            "--vaf-thr",
            "--tin-ratio",
            "--control-cov-thr",
            "--min-sv-size",
            "--bp-cluster-size",
            "--min-mapq",
            "--min-reference-flank",
            "--min-aligned-length",
            "--max-unmapped-seq",
        ];
        if !valued.contains(&flag) {
            return Err(format!(
                "{flag} is not an option (`helixloom severus --help`)."
            ));
        }
        let value = inline
            .or_else(|| it.next().cloned())
            .ok_or_else(|| format!("{flag} needs a value."))?;
        set(&mut a, flag, value)?;
    }
    if a.tumours.is_empty() {
        return Err("Name the alignments of a sample (SAM or BAM).".into());
    }
    if a.somatic.is_some() && a.control.is_none() && a.panel.is_none() {
        return Err("--somatic needs --control or --pon to tell the somatic calls apart.".into());
    }
    Ok(a)
}

/// Refuses, before any work, a file given twice and an output that cannot be put or that is read by the run.
fn check_places(a: &Args, alignments: &[String]) -> Result<(), String> {
    if alignments.len() > usize::from(u16::MAX) {
        return Err("There are too many alignment files.".into());
    }
    for (i, x) in alignments.iter().enumerate() {
        if alignments[..i].iter().any(|y| same_file(x, y)) {
            return Err(format!("{x} is given twice."));
        }
    }
    let outputs: Vec<&String> = [&a.out, &a.somatic, &a.table]
        .into_iter()
        .flatten()
        .collect();
    for (i, path) in outputs.iter().enumerate() {
        let mut read = alignments.iter().chain(&a.panel);
        if read.any(|input| same_file(path, input)) {
            return Err(format!(
                "{path} is read by this run: it is not written over."
            ));
        }
        if outputs[..i].iter().any(|other| same_file(path, other)) {
            return Err(format!("{path} is asked for twice."));
        }
        can_be_put(path)?;
    }
    Ok(())
}

/// Each file's name without `.gz`, `.bam` and `.sam`; the whole paths when two files would have one name.
fn sample_names(paths: &[String]) -> Vec<String> {
    let clean = |name: &str| name.replace(char::is_control, "_");
    let short: Vec<String> = paths
        .iter()
        .map(|path| {
            let file = Path::new(path).file_name().unwrap_or_default();
            let file = file.to_string_lossy();
            let mut name: &str = &file;
            for ending in [".gz", ".bam", ".sam"] {
                let cut = name.len().saturating_sub(ending.len());
                let tail = name.get(cut..);
                if cut > 0 && tail.is_some_and(|t| t.eq_ignore_ascii_case(ending)) {
                    name = &name[..cut];
                }
            }
            clean(name)
        })
        .collect();
    let mut unique = short.clone();
    unique.sort();
    unique.dedup();
    match unique.len() == short.len() {
        true => short,
        false => paths.iter().map(|p| clean(p)).collect(),
    }
}

/// What the run says about itself on the standard error. `compared`: there is a control or a panel to be somatic against.
fn summary(calls: &Calls, compared: bool, flank: u32, files: usize) -> Vec<String> {
    let mut said = vec![format!(
        "Read {} alignments of {files} samples; mismatches above {:.1} in 1000 are unusual, and a read needs {} aligned bases.",
        calls.records, calls.background, calls.min_aligned
    )];
    let written = || {
        let all = calls.events.iter();
        all.filter(|e| e.filter == PASS && !e.hidden)
    };
    let count = |kind: Kind| written().filter(|e| e.kind == kind).count();
    let mut line = format!(
        "{} calls: {} DEL, {} INS, {} DUP, {} INV, {} BND",
        written().count(),
        count(Kind::Del),
        count(Kind::Ins),
        count(Kind::Dup),
        count(Kind::Inv),
        count(Kind::Bnd)
    );
    if compared {
        let somatic = written().filter(|e| e.somatic).count();
        line.push_str(&format!("; {somatic} somatic"));
    }
    line.push('.');
    said.push(line);
    if calls.twice > 0 {
        said.push(format!(
            "Note: {} records were there twice and counted once.",
            calls.twice
        ));
    }
    if calls.no_bases > 0 {
        said.push(format!(
            "Note: {} large insertions are in records without bases (SEQ is *) and are left out.",
            calls.no_bases
        ));
    }
    let flank = u64::from(flank);
    if calls.targets.iter().all(|t| (t.1 as u64) < 2 * flank) {
        said.push(format!(
            "Note: every target is shorter than twice --min-reference-flank ({flank}), so nothing can be called."
        ));
    }
    said
}

fn run_inner(args: &[String]) -> Result<(String, Vec<String>), String> {
    let a = parse(args)?;
    let alignments: Vec<String> = a.tumours.iter().chain(&a.control).cloned().collect();
    check_places(&a, &alignments)?;
    let calls = call(&alignments, a.control.is_some(), a.panel.as_deref(), &a.o)?;
    let names = sample_names(&alignments);
    let compared = a.control.is_some() || a.panel.is_some();
    let all = output::vcf(&calls, &names, false, !a.no_ins_seq);
    let mut written = Vec::new();
    let mut shown = String::new();
    match &a.out {
        Some(path) => written.push((path.as_str(), all.into_bytes())),
        None => shown = all,
    }
    if let Some(path) = &a.somatic {
        // the control, which is last, has no column
        let tumours = &names[..a.tumours.len()];
        let text = output::vcf(&calls, tumours, true, !a.no_ins_seq);
        written.push((path.as_str(), text.into_bytes()));
    }
    if let Some(path) = &a.table {
        let text = output::table(&calls, &names, compared);
        written.push((path.as_str(), text.into_bytes()));
    }
    put(&written)?;
    Ok((
        shown,
        summary(&calls, compared, a.o.flank, alignments.len()),
    ))
}

/// The VCF and what the run says, for the SAM text of one sample and, perhaps, the file of its matched control: the step of a
/// pipeline. The columns are `sample` and `control`, so that the answer does not depend on the names of files.
pub fn from_sam(
    sam: &str,
    control: Option<&str>,
    somatic: bool,
    o: &Options,
) -> Result<(String, Vec<String>), String> {
    let mut sources = vec![input::Source::Text(sam)];
    sources.extend(control.map(input::Source::File));
    let calls = call_sources(&sources, control.is_some(), None, o)?;
    let names = ["sample", "control"].map(String::from);
    // the file of somatic calls has no column for the control
    let columns = if somatic { 1 } else { sources.len() };
    let vcf = output::vcf(&calls, &names[..columns], somatic, true);
    let said = summary(&calls, control.is_some(), o.flank, sources.len());
    Ok((vcf, said))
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
