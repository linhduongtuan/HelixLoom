//! A tree of genomes from their raw reads or assemblies, by Mash distances and neighbour-joining, after mashtree (Katz et al., Journal
//! of Open Source Software 4(44):1762, 2019), written from its paper and README and from the documentation of Mash (Ondov et al., Genome
//! Biology 2016). mashtree is GPL-3.0 and its source was not read. See `docs/MASHTREE.md` for what differs.
//!
//! Every genome is reduced to a sketch (see [`sketch`]), every pair of sketches gives a distance, and the distances give a tree. The
//! support of a branch is asked for in one of mashtree's two ways: [`bootstrap`] runs it all again with other hash seeds, and
//! [`jackknife`] makes the distances again from half of each sketch.

use crate::seq::filtlong::records::Input;
use crate::seq::gzip;
use crate::seq::minimap::sketch::mix;
use crate::seq::par::par_queue_on;
use crate::seq::tree::{neighbor_joining, set_support, splits, Node, Rng};
use sketch::{distance, hashes, window, Bottom, Sample};
use std::collections::HashMap;
use std::io::Read as _;
use std::path::Path;

pub mod cli;
pub mod sketch;
#[cfg(test)]
mod tests;

/// What mashtree's options set, with its defaults.
#[derive(Clone, Debug)]
pub struct Options {
    pub k: usize,
    /// Hashes kept of each genome.
    pub size: usize,
    /// How often a k-mer of raw reads must occur to take part; 0: found for each file from its counts.
    pub min_depth: u32,
    /// Of the hash, the jackknife and a random order.
    pub seed: u64,
    /// 0: one for each core.
    pub threads: usize,
}

impl Default for Options {
    fn default() -> Options {
        Options {
            k: 21,
            size: 10_000,
            min_depth: 5,
            seed: 42,
            threads: 0,
        }
    }
}

/// What a file holds, from how it begins.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Kind {
    /// FASTQ: raw reads.
    Reads,
    Fasta,
    GenBank,
    Embl,
}

pub fn kind(path: &str) -> Result<Kind, String> {
    let bad = |e: std::io::Error| format!("Could not read {path}: {e}");
    let file = std::fs::File::open(path).map_err(bad)?;
    let reader = gzip::reader(std::io::BufReader::new(file)).map_err(bad)?;
    let mut start = Vec::new();
    reader.take(1 << 16).read_to_end(&mut start).map_err(bad)?;
    let text = start.strip_prefix(&[0xEF, 0xBB, 0xBF]).unwrap_or(&start);
    let text = text.trim_ascii_start();
    match text.first() {
        Some(b'@') => Ok(Kind::Reads),
        Some(b'>') => Ok(Kind::Fasta),
        _ if text.starts_with(b"LOCUS") => Ok(Kind::GenBank),
        _ if text.starts_with(b"ID ") => Ok(Kind::Embl),
        None => Err(format!("{path} is empty.")),
        _ if text.starts_with(b"BZh") || text.starts_with(b"PK\x03\x04") => Err(format!(
            "{path} is packed with bzip2 or zip, which are not read here: unpack it, or pack it with gzip."
        )),
        _ => Err(format!(
            "{path} is not FASTA, FASTQ, GenBank or EMBL (a Mash .msh sketch is not read)."
        )),
    }
}

/// The sequences of a GenBank or EMBL file: of each record, which begins with a line that starts with `head` and ends with `//`, the
/// letters after its line that starts with `start`. A record without its end or without a sequence is a fault: a genome is not taken in
/// part. (Not `io::parse_genbank`, which the editor needs lenient: it takes what there is.)
fn flat_sequences(text: &str, head: &str, start: &str) -> Result<Vec<Vec<u8>>, String> {
    let mut all = Vec::new();
    // none between records; of a record, none until its sequence begins
    let mut open: Option<Option<Vec<u8>>> = None;
    let cut_short = || "a record is cut short: it has no // line.".to_string();
    for line in text.trim_start_matches('\u{feff}').lines() {
        if line.trim_end() == "//" {
            match open.take() {
                Some(Some(seq)) => all.push(seq),
                Some(None) => {
                    return Err(format!(
                        "a record has no sequence (no {} line).",
                        start.trim()
                    ))
                }
                None => {}
            }
        } else if line.starts_with(head) {
            if open.replace(None).is_some() {
                return Err(cut_short());
            }
        } else if let Some(record) = &mut open {
            match record {
                Some(seq) => seq.extend(line.bytes().filter(u8::is_ascii_alphabetic)),
                None if line.starts_with(start) => *record = Some(Vec::new()),
                None => {}
            }
        }
    }
    match open {
        Some(_) => Err(cut_short()),
        None => Ok(all),
    }
}

/// Calls `each` with every sequence of the file.
fn sequences(path: &str, kind: Kind, mut each: impl FnMut(&[u8])) -> Result<(), String> {
    match kind {
        // one record at a time: a set of reads is not held
        Kind::Reads | Kind::Fasta => {
            let input = Input::Path(path.to_string());
            for record in input.records()? {
                each(&record?.seq);
            }
        }
        Kind::GenBank | Kind::Embl => {
            let text =
                gzip::read_to_string(path).map_err(|e| format!("Could not read {path}: {e}"))?;
            let (head, start) = if kind == Kind::GenBank {
                ("LOCUS", "ORIGIN")
            } else {
                ("ID ", "SQ ")
            };
            let all = flat_sequences(&text, head, start).map_err(|e| format!("{path}: {e}"))?;
            all.iter().for_each(|s| each(s));
        }
    }
    Ok(())
}

/// The sketch of one file and how it was made.
#[derive(Clone, Debug)]
pub struct Sketched {
    /// Ascending, no more than the size asked for.
    pub hashes: Vec<u64>,
    pub kind: Kind,
    /// How often a k-mer had to occur (1 for an assembly).
    pub depth: u32,
    /// The depth was to be found from the counts, and they show no valley: 1 was taken.
    pub no_valley: bool,
}

/// How many distinct k-mers are counted to find the depth of a set of reads.
const SAMPLE: usize = 1 << 20;

fn sketch_at(
    path: &str,
    kind: Kind,
    depth: u32,
    o: &Options,
    seed: u64,
) -> Result<Vec<u64>, String> {
    let mut bottom = Bottom::new(o.size, depth);
    sequences(path, kind, |s| hashes(s, o.k, seed, |h| bottom.add(h)))?;
    let found = bottom.finish();
    if found.is_empty() {
        return Err(if depth > 1 {
            format!(
                "{path}: no k-mer of {} bases occurs {depth} times or more (lower --mindepth, or give it 0).",
                o.k
            )
        } else {
            format!("{path} holds no k-mer of {} bases of A, C, G and T.", o.k)
        });
    }
    Ok(found)
}

pub fn sketch_one(path: &str, o: &Options) -> Result<Sketched, String> {
    let kind = kind(path)?;
    let (depth, no_valley) = match (kind, o.min_depth) {
        (Kind::Reads, 0) => {
            let mut sample = Sample::new(SAMPLE);
            sequences(path, kind, |s| hashes(s, o.k, o.seed, |h| sample.add(h)))?;
            sample.valley().map_or((1, true), |v| (v, false))
        }
        (Kind::Reads, depth) => (depth, false),
        _ => (1, false),
    };
    Ok(Sketched {
        hashes: sketch_at(path, kind, depth, o, o.seed)?,
        kind,
        depth,
        no_valley,
    })
}

/// A sketch of each file, on the cores. The fault given is that of the first file with one.
pub fn sketch_all(paths: &[String], o: &Options) -> Result<Vec<Sketched>, String> {
    par_queue_on(paths, o.threads, |p| sketch_one(p, o))
        .into_iter()
        .collect()
}

/// The symmetric matrix, 0 on the diagonal, of what `of` gives for each pair.
fn pairs(n: usize, threads: usize, of: impl Fn(usize, usize) -> f64 + Sync) -> Vec<Vec<f64>> {
    let rows: Vec<usize> = (0..n).collect();
    let upper = par_queue_on(&rows, threads, |&i| {
        (i + 1..n).map(|j| of(i, j)).collect::<Vec<f64>>()
    });
    let mut all = vec![vec![0.0; n]; n];
    for (i, row) in upper.into_iter().enumerate() {
        for (j, d) in (i + 1..n).zip(row) {
            all[i][j] = d;
            all[j][i] = d;
        }
    }
    all
}

/// The Mash distance of every pair of sketches.
pub fn distances(sketches: &[&[u64]], o: &Options) -> Vec<Vec<f64>> {
    pairs(sketches.len(), o.threads, |i, j| {
        let mut shared = 0;
        let of = window(sketches[i], sketches[j], o.size, |_, _| shared += 1);
        distance(shared, of, o.k)
    })
}

/// The neighbour-joining tree of the distances.
pub fn tree_of(names: &[String], dist: &[Vec<f64>]) -> Result<Node, String> {
    neighbor_joining(names, dist).ok_or_else(|| "A tree needs two genomes or more.".to_string())
}

/// Writes on each inner branch of `tree` the percent of `reps` trees (made by `replicate`, numbered from 1) that have its split.
fn support(
    tree: &mut Node,
    names: &[String],
    reps: usize,
    mut replicate: impl FnMut(usize) -> Result<Node, String>,
) -> Result<(), String> {
    let mut counts: HashMap<Vec<usize>, f64> =
        splits(tree, names).into_iter().map(|s| (s, 0.0)).collect();
    for r in 1..=reps {
        for split in splits(&replicate(r)?, names) {
            if let Some(n) = counts.get_mut(&split) {
                *n += 1.0;
            }
        }
    }
    counts
        .values_mut()
        .for_each(|n| *n *= 100.0 / reps.max(1) as f64);
    let index = names
        .iter()
        .enumerate()
        .map(|(i, n)| (n.as_str(), i))
        .collect();
    set_support(tree, &index, names.len(), &counts);
    Ok(())
}

/// mashtree's bootstrap: the whole run again `reps` times, each with another hash seed. `found` is what the first run made of the files
/// (their kind and depth are kept).
pub fn bootstrap(
    tree: &mut Node,
    names: &[String],
    paths: &[String],
    found: &[Sketched],
    o: &Options,
    reps: usize,
) -> Result<(), String> {
    let files: Vec<usize> = (0..paths.len()).collect();
    // ponytail: every file is read again for each replicate; keeping the k-mers would cost the memory of all the reads
    support(tree, names, reps, |r| {
        let seed = o.seed.wrapping_add(r as u64);
        let again = par_queue_on(&files, o.threads, |&i| {
            sketch_at(&paths[i], found[i].kind, found[i].depth, o, seed)
        });
        let again: Vec<Vec<u64>> = again.into_iter().collect::<Result<_, _>>()?;
        let views: Vec<&[u64]> = again.iter().map(Vec::as_slice).collect();
        tree_of(names, &distances(&views, o))
    })
}

/// Which of `n` places are in a half drawn without replacement (half of `n` rounded up).
fn half(n: usize, rng: &mut Rng) -> Vec<bool> {
    let mut need = n.div_ceil(2);
    (0..n)
        .map(|i| {
            let take = rng.below(n - i) < need;
            need -= usize::from(take);
            take
        })
        .collect()
}

/// The distances of one jackknife draw, `halves[i]` saying which hashes of genome `i` are in its half: from a genome to another, the shared
/// hashes that are in its half over half as many hashes as were walked (rounded up); a pair takes the mean of its two ways.
fn halved(found: &[Sketched], halves: &[Vec<bool>], o: &Options) -> Vec<Vec<f64>> {
    pairs(found.len(), o.threads, |i, j| {
        let (mut a, mut b) = (0, 0);
        let of = window(&found[i].hashes, &found[j].hashes, o.size, |x, y| {
            a += usize::from(halves[i][x]);
            b += usize::from(halves[j][y]);
        });
        let of = of.div_ceil(2);
        (distance(a, of, o.k) + distance(b, of, o.k)) / 2.0
    })
}

/// mashtree's jackknife: `reps` times, half the hashes of each genome are drawn and the tree is made again from the distances of the halves.
pub fn jackknife(
    tree: &mut Node,
    names: &[String],
    found: &[Sketched],
    o: &Options,
    reps: usize,
) -> Result<(), String> {
    let mut rng = Rng::new(mix(o.seed));
    support(tree, names, reps, |_| {
        let halves: Vec<Vec<bool>> = found
            .iter()
            .map(|s| half(s.hashes.len(), &mut rng))
            .collect();
        tree_of(names, &halved(found, &halves, o))
    })
}

/// Endings of a file name that say how sequences are written, and are not part of the name of a genome.
const ENDINGS: [&str; 15] = [
    "fa", "fasta", "fna", "ffn", "fas", "fsa", "fq", "fastq", "gb", "gbk", "gbff", "genbank",
    "embl", "ebl", "seq",
];

/// The name of a genome in the tree: the file's name without its folders, `.gz` and an ending that names a way of writing sequences,
/// cut at `most` characters; what Newick would take for its own becomes `_`.
pub fn name_of(path: &str, most: usize) -> String {
    let mut p = gzip::without_gz(Path::new(path));
    if p.extension()
        .is_some_and(|x| ENDINGS.iter().any(|e| x.eq_ignore_ascii_case(e)))
    {
        p = p.with_extension("");
    }
    p.file_name()
        .map_or_else(|| path.into(), |n| n.to_string_lossy())
        .chars()
        .take(most)
        .map(|c| {
            if c.is_whitespace() || c.is_control() || "()[]:;,'".contains(c) {
                '_'
            } else {
                c
            }
        })
        .collect()
}

/// How the genomes are ordered before they are joined (it can change which of two equal joins is made).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Order {
    /// By name.
    Abc,
    Random,
    /// As given.
    Input,
}

/// The places in `names` of the genomes, in the order asked for.
pub fn order(names: &[String], how: Order, seed: u64) -> Vec<usize> {
    let mut places: Vec<usize> = (0..names.len()).collect();
    match how {
        Order::Input => {}
        Order::Abc => places.sort_by(|&a, &b| names[a].cmp(&names[b])),
        Order::Random => {
            let mut rng = Rng::new(mix(seed));
            for i in (1..places.len()).rev() {
                places.swap(i, rng.below(i + 1));
            }
        }
    }
    places
}
