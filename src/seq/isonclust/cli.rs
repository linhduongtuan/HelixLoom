//! `helixloom isonclust`: the clustering of long transcriptome reads, and `write_fastq`, the reads of each cluster as a file.

use super::{check_k_and_w, cluster, Options, ISOSEQ, ONT};
use crate::seq::fastq::{parse_fastq, to_fastq, FastqRead};
use crate::seq::gfastats::cli::{can_be_put, put, same_file};
use crate::seq::gzip;
use std::collections::{BTreeMap, HashMap, HashSet};
use std::path::Path;

pub const USAGE: &str = "\
Usage: helixloom isonclust (--ont | --isoseq) --fastq READS --outfolder DIR [options]
       helixloom isonclust write_fastq --clusters DIR/final_clusters.tsv --fastq READS --outfolder FQDIR [--N N]

  Cluster long transcriptome reads by gene, after isONclust (Sahlin and Medvedev, J Comput Biol 2020; docs/ISONCLUST.md), written from
  its paper and README: none of its source was read, and it was not run. READS is FASTQ (packed with gzip or not) with barcodes and
  primers taken off and every read turned the same way, since no reverse complement is looked at. The answer is
  DIR/final_clusters.tsv, a line for each read: the number of its cluster (0 is the largest), a tab, and its name.

  --ont                    k 13, w 20
  --isoseq                 k 15, w 50 (also when neither preset is given)
  --k N, --w N             the length of a minimizer (1 to 32) and the k-mers of its window (at least k); they replace the preset's, wherever they stand
  --mapped_threshold F     a read joins when more than this share of it is covered by shared minimizers [0.7]
  --aligned_threshold F    or, failing that, when more than this share of the windows of its alignment are good [0.4]
  --min_fraction F         try clusters while they share this part of what the first one shares [0.8]
  --min_shared N           and at least this many minimizers [5]
  --min_prob_no_hits F     count a stretch without shared minimizers when errors give it with more than this probability [0.1]
  --t N                    taken and not used: all the cores prepare the reads and align, and the answer is always the same
  -h, --help               this text

  write_fastq writes the reads of each cluster of at least N reads (--N, default 1) to FQDIR/<number>.fastq.
";

#[derive(Debug, Default)]
pub(super) struct Args {
    fastq: String,
    outfolder: String,
    clusters: String,
    least: usize,
    pub(super) options: Options,
    threads_given: bool,
}

fn number<T: std::str::FromStr>(flag: &str, value: &str) -> Result<T, String> {
    value
        .parse()
        .map_err(|_| format!("{flag} needs a whole number, not {value}."))
}

fn share(flag: &str, value: &str) -> Result<f64, String> {
    let x = value.parse::<f64>().ok();
    x.filter(|x| (0.0..=1.0).contains(x))
        .ok_or(format!("{flag} is a number from 0 to 1, not {value}."))
}

/// The arguments of the clustering, or (`writing`) those of `write_fastq`.
pub(super) fn parse(args: &[String], writing: bool) -> Result<Args, String> {
    let mut a = Args {
        least: 1,
        ..Args::default()
    };
    let (mut preset, mut k, mut w) = (None, None, None);
    let mut rest = args.iter();
    while let Some(arg) = rest.next() {
        let (flag, inline) = match arg.split_once('=') {
            Some((flag, value)) if flag.starts_with("--") => (flag, Some(value.to_string())),
            _ => (arg.as_str(), None),
        };
        let mut value = || {
            let given = inline.clone().or_else(|| rest.next().cloned());
            given.ok_or(format!("{flag} needs a value."))
        };
        let o = &mut a.options;
        match flag {
            "--fastq" => a.fastq = value()?,
            "--outfolder" => a.outfolder = value()?,
            "--clusters" if writing => a.clusters = value()?,
            "--N" if writing => a.least = number(flag, &value()?)?,
            "--ont" | "--isoseq" if !writing && inline.is_none() => {
                let chosen = if flag == "--ont" { ONT } else { ISOSEQ };
                if preset.replace(chosen).is_some_and(|old| old != chosen) {
                    return Err("Give --ont or --isoseq, not both.".into());
                }
            }
            "--k" if !writing => k = Some(number(flag, &value()?)?),
            "--w" if !writing => w = Some(number(flag, &value()?)?),
            "--mapped_threshold" if !writing => o.mapped_threshold = share(flag, &value()?)?,
            "--aligned_threshold" if !writing => o.aligned_threshold = share(flag, &value()?)?,
            "--min_fraction" if !writing => o.min_fraction = share(flag, &value()?)?,
            "--min_prob_no_hits" if !writing => o.min_prob_no_hits = share(flag, &value()?)?,
            "--min_shared" if !writing => o.min_shared = number(flag, &value()?)?,
            "--t" if !writing => {
                number::<usize>(flag, &value()?)?;
                a.threads_given = true;
            }
            _ => {
                return Err(format!(
                    "{arg} is not an option here (`helixloom isonclust --help`)."
                ))
            }
        }
    }
    let (preset_k, preset_w) = preset.unwrap_or(ISOSEQ);
    (a.options.k, a.options.w) = (k.unwrap_or(preset_k), w.unwrap_or(preset_w));
    // before the reads are read and the folder is made
    if !writing {
        check_k_and_w(&a.options)?;
    }
    for (flag, given) in [("--fastq", &a.fastq), ("--outfolder", &a.outfolder)] {
        if given.is_empty() {
            return Err(format!("{flag} is needed."));
        }
    }
    if writing && a.clusters.is_empty() {
        return Err("--clusters is needed.".into());
    }
    Ok(a)
}

/// The name of a read as the clusters file has it: the header up to the first blank.
fn name(read: &FastqRead) -> &str {
    read.name.split_whitespace().next().unwrap_or("")
}

fn load(path: &str) -> Result<Vec<FastqRead>, String> {
    let text = gzip::read_to_string(path).map_err(|e| format!("Could not read {path}: {e}"))?;
    if text.trim_start().starts_with('>') {
        return Err(format!(
            "{path} is FASTA: the quality values of FASTQ are needed."
        ));
    }
    let reads = parse_fastq(&text).map_err(|e| format!("{path}: {e}"))?;
    let mut seen = HashSet::new();
    for (n, read) in reads.iter().enumerate() {
        let (number, name) = (n + 1, name(read));
        if name.is_empty() {
            return Err(format!("{path}: record {number} has no name."));
        }
        if !seen.insert(name) {
            return Err(format!(
                "{path}: two reads are called {name}; the clusters file could not tell them apart."
            ));
        }
        if read.qual.iter().any(|&q| q > b'~' - b'!') {
            return Err(format!(
                "{path}: record {number} has quality characters above '~' (not Phred+33)."
            ));
        }
    }
    Ok(reads)
}

fn join(folder: &str, file: &str) -> String {
    Path::new(folder).join(file).to_string_lossy().into_owned()
}

/// Makes the folder and checks that every file can be put in it, none over a file that the run reads.
fn prepare_outputs(folder: &str, files: &[String], inputs: &[&str]) -> Result<(), String> {
    std::fs::create_dir_all(folder)
        .map_err(|e| format!("Could not make the folder {folder}: {e}"))?;
    for file in files {
        if inputs.iter().any(|input| same_file(file, input)) {
            return Err(format!(
                "{file} is read by this run: it is not written over."
            ));
        }
        can_be_put(file)?;
    }
    Ok(())
}

fn clusters(a: &Args) -> Result<Vec<String>, String> {
    let reads = load(&a.fastq)?;
    let out = join(&a.outfolder, "final_clusters.tsv");
    // before the work, so that a run is not lost for want of a place
    prepare_outputs(&a.outfolder, std::slice::from_ref(&out), &[&a.fastq])?;
    let done = cluster(&reads, &a.options)?;
    let mut table = String::new();
    for (id, members) in done.clusters.iter().enumerate() {
        for &read in members {
            table.push_str(&format!("{id}\t{}\n", name(&reads[read])));
        }
    }
    put(&[(out.as_str(), table.into_bytes())])?;
    let alone = done.clusters.iter().filter(|c| c.len() == 1).count();
    let mut said = vec![
        format!(
            "{} reads in {} clusters, {alone} of them of one read (k {}, w {}).",
            reads.len(),
            done.clusters.len(),
            a.options.k,
            a.options.w
        ),
        format!(
            "{} reads joined a cluster by shared minimizers, {} by alignment.",
            done.by_minimizers, done.by_alignment
        ),
    ];
    if done.too_large > 0 {
        said.push(format!(
            "{} pairs of reads were too long to align (over about 6,000 x 6,000 bases) and were not joined that way.",
            done.too_large
        ));
    }
    if done.short > 0 {
        said.push(format!(
            "{} reads are shorter than k once compressed: each is a cluster of its own.",
            done.short
        ));
    }
    if done.other_letters > 0 {
        said.push(format!(
            "{} bases that are not A, C, G, T or U were read as A.",
            done.other_letters
        ));
    }
    if a.threads_given {
        said.push("--t is not used: all the cores prepare the reads and align, whatever --t says; the clusters are made one read after the other.".into());
    }
    Ok(said)
}

fn write_fastq(a: &Args) -> Result<Vec<String>, String> {
    let table = gzip::read_to_string(&a.clusters)
        .map_err(|e| format!("Could not read {}: {e}", a.clusters))?;
    let reads = load(&a.fastq)?;
    let by_name: HashMap<&str, &FastqRead> = reads.iter().map(|r| (name(r), r)).collect();
    let mut members: BTreeMap<u64, Vec<&FastqRead>> = BTreeMap::new();
    let mut listed = HashSet::new();
    for (n, line) in table.lines().enumerate() {
        if line.is_empty() {
            continue;
        }
        let at = format!("{}, line {}", a.clusters, n + 1);
        let (id, wanted) = line
            .split_once('\t')
            .and_then(|(id, wanted)| Some((id.parse().ok()?, wanted)))
            .ok_or(format!(
                "{at}: it is not a cluster number, a tab and a read name."
            ))?;
        let read = by_name
            .get(wanted)
            .ok_or(format!("{at}: the read {wanted} is not in {}.", a.fastq))?;
        if !listed.insert(wanted) {
            return Err(format!("{at}: the read {wanted} is there a second time."));
        }
        members.entry(id).or_default().push(read);
    }
    if members.is_empty() {
        return Err(format!("{} holds no clusters.", a.clusters));
    }
    let all = members.len();
    members.retain(|_, reads| reads.len() >= a.least);
    let files: Vec<String> = members
        .keys()
        .map(|id| join(&a.outfolder, &format!("{id}.fastq")))
        .collect();
    prepare_outputs(&a.outfolder, &files, &[&a.fastq, &a.clusters])?;
    // one at a time: `put` looks at each pair of the files it is given together, and there may be very many
    for (file, reads) in files.iter().zip(members.values()) {
        let text: String = reads
            .iter()
            .map(|&r| to_fastq(std::slice::from_ref(r)))
            .collect();
        put(&[(file.as_str(), text.into_bytes())])?;
    }
    let mut said = vec![format!(
        "Wrote {} of {all} clusters (at least {} reads) to {}.",
        files.len(),
        a.least,
        a.outfolder
    )];
    if listed.len() < reads.len() {
        said.push(format!(
            "{} reads of {} are in no line of {}.",
            reads.len() - listed.len(),
            a.fastq,
            a.clusters
        ));
    }
    Ok(said)
}

/// What the run says; the answers are files.
pub fn run_inner(args: &[String]) -> Result<Vec<String>, String> {
    match args.split_first() {
        Some((command, rest)) if command == "write_fastq" => write_fastq(&parse(rest, true)?),
        _ => clusters(&parse(args, false)?),
    }
}

pub fn run(args: &[String]) -> i32 {
    if args.is_empty() || args.iter().any(|a| a == "-h" || a == "--help") {
        print!("{USAGE}");
        return 0;
    }
    match run_inner(args) {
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
