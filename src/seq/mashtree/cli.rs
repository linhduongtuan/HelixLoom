//! `helixloom mashtree`: a tree from files of reads or assemblies, written as Newick, with the distances if asked.

use super::{
    bootstrap, distances, jackknife, name_of, order, sketch_all, tree_of, Kind, Options, Order,
    Sketched,
};
use crate::seq::gfastats::cli::{put, same_file};
use crate::seq::kmer::check_k;
use std::collections::HashMap;
use std::fmt::Write as _;
use std::io::Write as _;
use std::path::Path;

pub const USAGE: &str = "\
Usage: helixloom mashtree [options] GENOME...

  A tree from raw reads or assemblies by their MinHash (Mash) distances and neighbour-joining, after mashtree (Katz et al., JOSS 2019),
  written from its paper and documentation (docs/MASHTREE.md). A GENOME is a FASTA, GenBank or EMBL file (an assembly) or a FASTQ file
  (raw reads), packed with gzip or not; which it is, is read from how it begins. Its name in the tree is the file's name without folders,
  .gz and a sequence ending. The tree is written as Newick to the standard output.

  --outtree FILE       write the tree here instead
  --outmatrix FILE     write the distances, tab-separated
  --file-of-files FILE more genomes: one file name a line
  --kmerlength N       the length of a k-mer, 1 to 32 (default 21)
  --sketch-size N      hashes kept of each genome (default 10000)
  --mindepth N         reads: how often a k-mer must occur to count (default 5; 0: found for each file from its counts)
  --genomesize N       for the warning that k is too short (default 5000000)
  --truncLength N      characters of a file name kept as its name (default 250)
  --sort-order ORDER   ABC (default), random or input-order
  --bootstrap N        support of the branches from N more runs, each with another hash seed
  --jackknife N        support of the branches from N draws of half of each sketch
  --seed N             of the hash, the draws and a random order (default 42)
  --numcpus N          threads (default: one for each core)
  -h, --help           this text
";

/// Chance that two random genomes of the size given share a k-mer by luck, above which Mash warns.
const CHANCE_WARNING: f64 = 0.01;

struct Args {
    files: Vec<String>,
    lists: Vec<String>,
    options: Options,
    genome_size: u64,
    trunc: usize,
    order: Order,
    outtree: Option<String>,
    outmatrix: Option<String>,
    bootstrap: usize,
    jackknife: usize,
}

fn number<T: std::str::FromStr>(flag: &str, value: &str) -> Result<T, String> {
    value
        .parse()
        .map_err(|_| format!("{flag}: {value} is not a whole number it can take."))
}

fn above_0(flag: &str, value: &str) -> Result<usize, String> {
    match number(flag, value)? {
        0 => Err(format!("{flag} needs a number above 0.")),
        n => Ok(n),
    }
}

fn parse(args: &[String]) -> Result<Args, String> {
    let mut a = Args {
        files: Vec::new(),
        lists: Vec::new(),
        options: Options::default(),
        genome_size: 5_000_000,
        trunc: 250,
        order: Order::Abc,
        outtree: None,
        outmatrix: None,
        bootstrap: 0,
        jackknife: 0,
    };
    let mut it = args.iter();
    while let Some(arg) = it.next() {
        if !arg.starts_with('-') {
            a.files.push(arg.clone());
            continue;
        }
        let (flag, inline) = match arg.split_once('=') {
            Some((flag, value)) => (flag, Some(value.to_string())),
            None => (arg.as_str(), None),
        };
        let mut value = || {
            inline
                .clone()
                .or_else(|| it.next().cloned())
                .ok_or_else(|| format!("{flag} needs a value."))
        };
        match flag {
            "--outtree" => a.outtree = Some(value()?),
            "--outmatrix" => a.outmatrix = Some(value()?),
            "--file-of-files" => a.lists.push(value()?),
            "--kmerlength" => a.options.k = number(flag, &value()?)?,
            "--sketch-size" => a.options.size = above_0(flag, &value()?)?,
            "--mindepth" => a.options.min_depth = number(flag, &value()?)?,
            "--genomesize" => a.genome_size = above_0(flag, &value()?)? as u64,
            "--truncLength" => a.trunc = above_0(flag, &value()?)?,
            "--sort-order" => {
                let given = value()?;
                a.order = match given.to_ascii_lowercase().as_str() {
                    "abc" => Order::Abc,
                    "random" => Order::Random,
                    "input-order" => Order::Input,
                    _ => {
                        return Err(format!(
                            "--sort-order is ABC, random or input-order, not {given}."
                        ))
                    }
                };
            }
            "--bootstrap" => a.bootstrap = above_0(flag, &value()?)?,
            "--jackknife" => a.jackknife = above_0(flag, &value()?)?,
            "--seed" => a.options.seed = number(flag, &value()?)?,
            "--numcpus" => a.options.threads = above_0(flag, &value()?)?,
            _ => {
                return Err(format!(
                    "{flag} is not an option (`helixloom mashtree --help`)."
                ))
            }
        }
    }
    check_k(a.options.k)?;
    if a.bootstrap > 0 && a.jackknife > 0 {
        return Err(
            "A branch has one support: ask for --bootstrap or --jackknife, not both.".into(),
        );
    }
    Ok(a)
}

/// Every genome's file: those named, then those the lists name.
fn files(a: &Args) -> Result<Vec<String>, String> {
    let mut all = a.files.clone();
    for list in &a.lists {
        let text =
            std::fs::read_to_string(list).map_err(|e| format!("Could not read {list}: {e}"))?;
        all.extend(
            text.trim_start_matches('\u{feff}')
                .lines()
                .map(str::trim)
                .filter(|l| !l.is_empty())
                .map(String::from),
        );
    }
    if all.len() < 2 {
        return Err("A tree needs two genomes or more.".into());
    }
    Ok(all)
}

/// The name of each file, no two the same.
fn names(files: &[String], trunc: usize) -> Result<Vec<String>, String> {
    let mut taken: HashMap<String, &str> = HashMap::new();
    files
        .iter()
        .map(|f| {
            let name = name_of(f, trunc);
            match taken.insert(name.clone(), f) {
                Some(other) => Err(format!(
                    "{other} and {f} would both be named {name} in the tree: rename one (or raise --truncLength)."
                )),
                None => Ok(name),
            }
        })
        .collect()
}

/// Whether two outputs would be one file: the same one when they are there; when neither is, the same folder and name, case apart,
/// since some disks do not tell cases apart.
fn one_file(a: &str, b: &str) -> bool {
    let place = |p: &str| {
        let p = Path::new(p);
        let folder = p.parent().filter(|f| !f.as_os_str().is_empty());
        let folder = folder.unwrap_or(Path::new("."));
        let folder = std::fs::canonicalize(folder).unwrap_or_else(|_| folder.to_path_buf());
        let name = folder.join(p.file_name().unwrap_or_default());
        name.to_string_lossy().to_lowercase()
    };
    let there = |p: &str| Path::new(p).exists();
    same_file(a, b) || (!there(a) && !there(b) && place(a) == place(b))
}

/// An output may not be a file that the run reads, nor the other output, nor anything that is not a plain file.
fn may_write(a: &Args, inputs: &[String]) -> Result<(), String> {
    if let (Some(tree), Some(matrix)) = (&a.outtree, &a.outmatrix) {
        if one_file(tree, matrix) {
            return Err("--outtree and --outmatrix name one file.".into());
        }
    }
    for path in a.outtree.iter().chain(&a.outmatrix) {
        if inputs.iter().chain(&a.lists).any(|i| same_file(path, i)) {
            return Err(format!(
                "{path} is read by this run: it is not written over."
            ));
        }
        if std::fs::metadata(path).is_ok_and(|m| !m.is_file()) {
            return Err(format!("Could not write {path}: it is not a plain file."));
        }
    }
    Ok(())
}

fn warnings(a: &Args, files: &[String], found: &[Sketched]) -> Vec<String> {
    let mut said = Vec::new();
    let o = &a.options;
    let chance = 1.0 / (4f64.powi(o.k as i32) / a.genome_size as f64 + 1.0);
    if chance > CHANCE_WARNING {
        said.push(format!(
            "warning: k = {} is short for genomes of {} bases: {:.1}% of the k-mers of one could be in another by chance.",
            o.k,
            a.genome_size,
            100.0 * chance
        ));
    }
    for (file, s) in files.iter().zip(found) {
        if s.kind != Kind::Reads {
            continue;
        }
        if s.no_valley {
            said.push(format!(
                "warning: {file}: the counts of its k-mers show no valley, so every k-mer is taken, errors too."
            ));
        } else if o.min_depth == 0 {
            said.push(format!(
                "{file}: k-mers seen fewer than {} times are left out (found from the counts).",
                s.depth
            ));
        }
        if s.hashes.len() < o.size {
            said.push(format!(
                "warning: {file}: only {} k-mers occur {} times or more, fewer than the sketch size {} (too few reads for this depth?).",
                s.hashes.len(),
                s.depth,
                o.size
            ));
        }
    }
    said
}

/// The distances as a square table: a first line of names, then each name and its row.
pub fn matrix_text(names: &[String], dist: &[Vec<f64>]) -> String {
    let mut out = String::new();
    for name in names {
        out.push('\t');
        out.push_str(name);
    }
    out.push('\n');
    for (name, row) in names.iter().zip(dist) {
        out.push_str(name);
        for d in row {
            let _ = write!(out, "\t{d:.8}");
        }
        out.push('\n');
    }
    out
}

fn run_inner(args: &[String]) -> Result<(Vec<u8>, Vec<String>), String> {
    let a = parse(args)?;
    let given = files(&a)?;
    may_write(&a, &given)?;
    let given_names = names(&given, a.trunc)?;
    let places = order(&given_names, a.order, a.options.seed);
    let paths: Vec<String> = places.iter().map(|&i| given[i].clone()).collect();
    let names: Vec<String> = places.iter().map(|&i| given_names[i].clone()).collect();

    let found = sketch_all(&paths, &a.options)?;
    let said = warnings(&a, &paths, &found);
    let sketches: Vec<&[u64]> = found.iter().map(|s| s.hashes.as_slice()).collect();
    let dist = distances(&sketches, &a.options);
    let mut tree = tree_of(&names, &dist)?;
    if a.bootstrap > 0 {
        bootstrap(&mut tree, &names, &paths, &found, &a.options, a.bootstrap)?;
    } else if a.jackknife > 0 {
        jackknife(&mut tree, &names, &found, &a.options, a.jackknife)?;
    }

    let newick = format!("{}\n", tree.newick()).into_bytes();
    let mut written = Vec::new();
    if let Some(path) = &a.outmatrix {
        written.push((path.as_str(), matrix_text(&names, &dist).into_bytes()));
    }
    let mut out = Vec::new();
    match &a.outtree {
        Some(path) => written.push((path.as_str(), newick)),
        None => out = newick,
    }
    put(&written)?;
    Ok((out, said))
}

pub fn run(args: &[String]) -> i32 {
    if args.is_empty() || args.iter().any(|a| a == "-h" || a == "--help") {
        print!("{USAGE}");
        return 0;
    }
    match run_inner(args) {
        Ok((out, said)) => {
            for line in said {
                eprintln!("{line}");
            }
            match std::io::stdout().write_all(&out) {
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
