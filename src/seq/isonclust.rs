//! Clustering long transcriptome reads (nanopore cDNA, PacBio Iso-Seq) by the gene they come from, after **isONclust** (Sahlin and
//! Medvedev, *J Comput Biol* 2020, 27:472, doi:10.1089/cmb.2019.0299). isONclust is under the GPL: **none of its source was read**, nor
//! that of its Rust port. This is written from notes on the paper, its appendix and the README, and where they say nothing the rule is
//! this program's own (`docs/ISONCLUST.md` lists them). isONclust was not run.
//!
//! One greedy pass: reads are taken from the best to the worst (by the number of their k-mers expected to be free of errors), and each
//! either joins a cluster whose first read, its representative, it resembles, or becomes the representative of a new one:
//!
//! * first by shared **minimizers** of the reads with each run of one base made one base; a stretch with none shared counts as shared when
//!   errors would explain it (`table`: how often a minimizer is lost, found by simulation);
//! * failing that, by an **alignment** to the representatives that share the most (`fallback`).
//!
//! Reads are compared as they are written, not as reverse complements. The pass is one after the other, so a run always gives one answer.

pub mod cli;
mod fallback;
mod table;

use crate::seq::fastq::FastqRead;
use crate::seq::kmer::check_k;
use crate::seq::par::par_map;
use std::cmp::Reverse;
use std::collections::{HashMap, HashSet, VecDeque};

#[derive(Clone, Debug, PartialEq)]
pub struct Options {
    /// The length of a minimizer, and the number of k-mers in the window it is the smallest of.
    pub k: usize,
    pub w: usize,
    /// A read joins a cluster when more than this share of it is covered by shared minimizers,
    pub mapped_threshold: f64,
    /// or, failing that, when more than this share of the windows of its alignment are good.
    pub aligned_threshold: f64,
    /// A stretch without shared minimizers counts as shared when errors give such a stretch with more than this probability.
    pub min_prob_no_hits: f64,
    /// Clusters are tried while they share at least this share of what the first shares, and at least `min_shared` minimizers.
    pub min_fraction: f64,
    pub min_shared: usize,
}

/// `(k, w)` of the presets.
pub const ONT: (usize, usize) = (13, 20);
pub const ISOSEQ: (usize, usize) = (15, 50);

impl Default for Options {
    fn default() -> Self {
        Options {
            k: ISOSEQ.0,
            w: ISOSEQ.1,
            mapped_threshold: 0.7,
            aligned_threshold: 0.4,
            min_prob_no_hits: 0.1,
            min_fraction: 0.8,
            min_shared: 5,
        }
    }
}

pub struct Clustering {
    /// The reads (by their place in the input) of each cluster, the largest first; in a cluster the representative comes first.
    pub clusters: Vec<Vec<usize>>,
    pub by_minimizers: usize,
    pub by_alignment: usize,
    /// Alignments that were not made because the two reads are too long for the aligner's table.
    pub too_large: usize,
    /// Reads shorter than `k` once compressed: each is a cluster of its own.
    pub short: usize,
    /// Bases other than A, C, G, T and U, which were read as A.
    pub other_letters: usize,
}

/// What the pass needs of a read.
struct Prepared {
    bases: Vec<u8>,
    /// The mean probability that a base is wrong, by the qualities.
    error: f64,
    /// The expected number of k-mers without an error, of the compressed read.
    score: f64,
    /// The length of the compressed read, and its minimizers with their places.
    length: usize,
    minimizers: Vec<(u64, usize)>,
}

fn error_of(quality: u8) -> f64 {
    10f64.powf(-f64::from(quality) / 10.0)
}

/// Each run of one base as one base, with the best quality of the run.
fn compress(bases: &[u8], quality: &[u8]) -> (Vec<u8>, Vec<u8>) {
    let (mut short, mut best): (Vec<u8>, Vec<u8>) = (Vec::new(), Vec::new());
    for (&b, &q) in bases.iter().zip(quality) {
        match best.last_mut() {
            Some(last) if short.last() == Some(&b) => *last = (*last).max(q),
            _ => {
                short.push(b);
                best.push(q);
            }
        }
    }
    (short, best)
}

fn expected_right(quality: &[u8], k: usize) -> f64 {
    let right: Vec<f64> = quality.iter().map(|&q| 1.0 - error_of(q)).collect();
    // ponytail: each window is multiplied out anew (k times the length), which needs no care for a quality of 0
    right.windows(k).map(|w| w.iter().product::<f64>()).sum()
}

/// The smallest k-mer (A < C < G < T, the leftmost of equals) of each window of `w` k-mers, once for each place: `(k-mer, place)`.
/// A sequence with fewer than `w` k-mers is one window. `k` is 1 to 32.
fn minimizers(bases: &[u8], k: usize, w: usize) -> Vec<(u64, usize)> {
    let mask = u64::MAX >> (64 - 2 * k);
    let mut code = 0u64;
    let kmers: Vec<u64> = bases
        .iter()
        .map(|&b| {
            let number = match b {
                b'C' => 1,
                b'G' => 2,
                b'T' => 3,
                _ => 0,
            };
            code = ((code << 2) | number) & mask;
            code
        })
        .skip(k - 1)
        .collect();
    let window = w.min(kmers.len());
    let mut out: Vec<(u64, usize)> = Vec::new();
    // the places that may still be the smallest of a window, their k-mers ascending
    let mut queue: VecDeque<usize> = VecDeque::new();
    for (i, &kmer) in kmers.iter().enumerate() {
        while queue.back().is_some_and(|&j| kmers[j] > kmer) {
            queue.pop_back();
        }
        queue.push_back(i);
        if queue[0] + window <= i {
            queue.pop_front();
        }
        if i + 1 >= window && out.last().map(|&(_, at)| at) != Some(queue[0]) {
            out.push((kmers[queue[0]], queue[0]));
        }
    }
    out
}

fn prepare(read: &FastqRead, k: usize, w: usize) -> Prepared {
    let bases: Vec<u8> = read
        .seq
        .iter()
        .map(|&b| match b {
            b'A' | b'C' | b'G' | b'T' => b,
            b'U' => b'T',
            _ => b'A',
        })
        .collect();
    let (short, best) = compress(&bases, &read.qual);
    let error = read.qual.iter().map(|&q| error_of(q)).sum::<f64>() / read.qual.len().max(1) as f64;
    Prepared {
        error,
        score: expected_right(&best, k),
        length: short.len(),
        minimizers: minimizers(&short, k, w),
        bases,
    }
}

/// The share of a compressed read of `length` bases that is shared with a representative. `found` are the read's minimizers (by their
/// number, ascending) that the representative has. The stretches between them, and between them and the ends, count when they hold no
/// minimizer that was not found, or `i` of them and `missed^i > least`.
fn shared_fraction(
    minimizers: &[(u64, usize)],
    found: &[usize],
    length: usize,
    missed: f64,
    least: f64,
) -> f64 {
    let ends = found
        .iter()
        .map(|&n| (n, minimizers[n].1))
        .chain([(minimizers.len(), length)]);
    let (mut next, mut from, mut counted) = (0, 0, 0);
    for (n, place) in ends {
        let lost = n - next;
        if lost == 0 || missed.powf(lost as f64) > least {
            counted += place - from;
        }
        (next, from) = (n + 1, place);
    }
    counted as f64 / length.max(1) as f64
}

/// The representatives that share a minimizer with the read, with the numbers of the read's minimizers that they have: the most first,
/// the older cluster first among equals.
fn candidates(
    index: &HashMap<u64, Vec<usize>>,
    minimizers: &[(u64, usize)],
) -> Vec<(usize, Vec<usize>)> {
    let mut found: HashMap<usize, Vec<usize>> = HashMap::new();
    for (n, (kmer, _)) in minimizers.iter().enumerate() {
        for &cluster in index.get(kmer).into_iter().flatten() {
            found.entry(cluster).or_default().push(n);
        }
    }
    let mut out: Vec<_> = found.into_iter().collect();
    out.sort_by_key(|(cluster, shared)| (Reverse(shared.len()), *cluster));
    out
}

/// The first of the `candidates` that `passes`, looking no further than those that share enough with the read.
fn first_that_passes(
    candidates: &[(usize, Vec<usize>)],
    o: &Options,
    mut passes: impl FnMut(usize, &[usize]) -> bool,
) -> Option<usize> {
    let top = candidates.first()?.1.len();
    candidates
        .iter()
        .take_while(|(_, found)| {
            found.len() >= o.min_shared && found.len() as f64 / top as f64 >= o.min_fraction
        })
        .find(|(c, found)| passes(*c, found))
        .map(|&(c, _)| c)
}

/// The oldest of the `tied` clusters whose share of good windows is above `threshold`, and how many pairs on the way were too long to
/// align. They are aligned a few at a time, on as many cores.
fn first_that_aligns(
    tied: &[usize],
    threshold: f64,
    share: impl Fn(usize) -> Option<f64> + Sync,
) -> (Option<usize>, usize) {
    let mut too_large = 0;
    for group in tied.chunks(8) {
        let shares = par_map(group, |&c| share(c));
        too_large += shares.iter().filter(|s| s.is_none()).count();
        let passes = |s: &Option<f64>| s.is_some_and(|s| s > threshold);
        if let Some(n) = shares.iter().position(passes) {
            return (Some(group[n]), too_large);
        }
    }
    (None, too_large)
}

/// `k` is 1 to 32 and `w` at least `k`.
pub(super) fn check_k_and_w(o: &Options) -> Result<(), String> {
    check_k(o.k)?;
    if o.w < o.k {
        return Err(format!("w ({}) must be at least k ({}).", o.w, o.k));
    }
    Ok(())
}

/// Puts the reads in clusters. `k` is 1 to 32 and `w` at least `k`.
pub fn cluster(reads: &[FastqRead], o: &Options) -> Result<Clustering, String> {
    check_k_and_w(o)?;
    // ponytail: all reads are held twice; drop the caller's copy of the bases if memory runs short
    let prepared = par_map(reads, |r| prepare(r, o.k, o.w));
    let mut order: Vec<usize> = (0..reads.len()).collect();
    // a stable sort: equal scores keep the order of the input
    order.sort_by(|&a, &b| prepared[b].score.total_cmp(&prepared[a].score));
    let mut out = Clustering {
        clusters: Vec::new(),
        by_minimizers: 0,
        by_alignment: 0,
        too_large: 0,
        short: prepared.iter().filter(|p| p.minimizers.is_empty()).count(),
        other_letters: reads
            .iter()
            .flat_map(|r| &r.seq)
            .filter(|b| !b"ACGTU".contains(b))
            .count(),
    };
    let mut index: HashMap<u64, Vec<usize>> = HashMap::new();
    let mut table = table::Table::new(o.k, o.w);
    for &i in &order {
        let read = &prepared[i];
        let candidates = candidates(&index, &read.minimizers);
        let mut joined = first_that_passes(&candidates, o, |c, found| {
            let missed = table.get(read.error, prepared[out.clusters[c][0]].error);
            let share = shared_fraction(
                &read.minimizers,
                found,
                read.length,
                missed,
                o.min_prob_no_hits,
            );
            share > o.mapped_threshold
        });
        if joined.is_some() {
            out.by_minimizers += 1;
        } else {
            let top = candidates.first().map_or(0, |(_, found)| found.len());
            let tied: Vec<usize> = candidates
                .iter()
                .take_while(|(_, found)| found.len() == top)
                .map(|&(c, _)| c)
                .collect();
            let (found, too_large) = first_that_aligns(&tied, o.aligned_threshold, |c| {
                let other = &prepared[out.clusters[c][0]];
                let error = read.error + other.error;
                fallback::aligned_fraction(&read.bases, &other.bases, error, o.k)
            });
            out.too_large += too_large;
            out.by_alignment += usize::from(found.is_some());
            joined = found;
        }
        match joined {
            Some(c) => out.clusters[c].push(i),
            None => {
                let new = out.clusters.len();
                out.clusters.push(vec![i]);
                let kmers: HashSet<u64> = read.minimizers.iter().map(|&(kmer, _)| kmer).collect();
                for kmer in kmers {
                    index.entry(kmer).or_default().push(new);
                }
            }
        }
    }
    // a stable sort: clusters of one size stay in the order they were founded
    out.clusters.sort_by_key(|c| Reverse(c.len()));
    Ok(out)
}

#[cfg(test)]
mod tests;
