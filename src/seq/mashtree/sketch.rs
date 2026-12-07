//! The MinHash bottom sketch of a genome and the Mash distance of two sketches, from the documentation of Mash.
//!
//! A k-mer is canonical (the smaller of it and its reverse complement) and holds only A, C, G and T. Its hash is a mixing of its two-bit
//! number that no two k-mers share a result of (for any one seed), so hashes never collide. The sketch of a genome is its `size` smallest
//! hashes; of raw reads, only k-mers that occur at least `min_depth` times take part.
//!
//! The hash is not that of Mash, so a sketch and a distance made here are not those that Mash makes, only close to them.

use crate::seq::kmer::{summarize, windows};
use crate::seq::minimap::sketch::mix;
use std::collections::{BinaryHeap, HashMap};

/// Bases hashed at a time, so that a long sequence needs no table of its own length.
const STEP: usize = 1 << 20;

/// Calls `each` with the hash of every k-mer of `seq`.
pub fn hashes(seq: &[u8], k: usize, seed: u64, mut each: impl FnMut(u64)) {
    let salt = mix(seed);
    for at in (0..seq.len()).step_by(STEP) {
        let end = at.saturating_add(STEP + k - 1).min(seq.len());
        for kmer in windows(&seq[at..end], k).into_iter().flatten() {
            each(mix(kmer ^ salt));
        }
    }
}

/// The `size` smallest of the hashes that are added `min` times or more: the same whatever the order they come in.
///
/// A hash above the largest of a full sketch can never be in it (that largest only falls), so it is not counted; the counts that fell
/// above it since are thrown out now and then.
// ponytail: until `size` hashes have come `min` times, every distinct k-mer is counted, so a large set of reads that never gets there
// (little depth over much sequence, or a huge --mindepth) costs memory in proportion to its distinct k-mers. A Bloom filter in front
// of the counts would bound it.
pub struct Bottom {
    size: usize,
    min: u32,
    /// How often each hash that may still matter has come, up to `min`.
    counts: HashMap<u64, u32>,
    /// The hashes that have come `min` times: the `size` smallest.
    kept: BinaryHeap<u64>,
    limit: u64,
    prune_at: usize,
}

impl Bottom {
    pub fn new(size: usize, min: u32) -> Bottom {
        Bottom {
            size,
            min: min.max(1),
            counts: HashMap::new(),
            kept: BinaryHeap::new(),
            limit: u64::MAX,
            prune_at: Bottom::floor(size),
        }
    }

    fn floor(size: usize) -> usize {
        size.saturating_mul(4).max(64)
    }

    pub fn add(&mut self, hash: u64) {
        if hash > self.limit || self.size == 0 {
            return;
        }
        let seen = self.counts.entry(hash).or_insert(0);
        if *seen >= self.min {
            return;
        }
        *seen += 1;
        if *seen == self.min {
            self.kept.push(hash);
            if self.kept.len() > self.size {
                self.kept.pop();
            }
            if self.kept.len() == self.size {
                self.limit = self.kept.peek().copied().unwrap_or(u64::MAX);
            }
        }
        if self.counts.len() >= self.prune_at {
            let limit = self.limit;
            self.counts.retain(|&h, _| h <= limit);
            self.prune_at = (self.counts.len() * 2).max(Bottom::floor(self.size));
        }
    }

    /// The sketch, ascending.
    pub fn finish(self) -> Vec<u64> {
        self.kept.into_sorted_vec()
    }
}

/// How many times the k-mers of a set of reads occur, for the k-mers with the smallest hashes: no more than `most` of them are held, so
/// the sample is a share of all that grows smaller the more there are. The counts of those held are whole.
pub struct Sample {
    most: usize,
    counts: HashMap<u64, u32>,
    limit: u64,
}

/// The last entry of the spectrum holds the k-mers that occur this often or more.
const HIGH: usize = 1000;
/// The share of all occurrences of k-mers that those from the valley on must hold for it to be a valley: a few repeats or a
/// sticky k-mer far out in the tail of reads that are too few are not a genome.
const GENOME_SHARE: f64 = 0.05;

impl Sample {
    pub fn new(most: usize) -> Sample {
        Sample {
            most: most.max(1),
            counts: HashMap::new(),
            limit: u64::MAX,
        }
    }

    pub fn add(&mut self, hash: u64) {
        if hash > self.limit {
            return;
        }
        let seen = self.counts.entry(hash).or_insert(0);
        *seen = seen.saturating_add(1);
        while self.counts.len() > self.most {
            self.limit /= 2;
            let limit = self.limit;
            self.counts.retain(|&h, _| h <= limit);
        }
    }

    /// How many of the k-mers held occur 0, 1, 2 ... times.
    pub fn spectrum(&self) -> Vec<u64> {
        let mut bins = vec![0u64; HIGH + 1];
        for &n in self.counts.values() {
            bins[(n as usize).min(HIGH)] += 1;
        }
        bins
    }

    /// The multiplicity at the bottom of the valley between the errors and the genome, none when the counts show no such valley.
    pub fn valley(&self) -> Option<u32> {
        let spec = self.spectrum();
        let mut valley = summarize(&spec).valley?;
        // of a flat bottom (often empty bins) the first, not the far end beside whatever comes next
        while valley > 2 && spec[valley - 1] == spec[valley] {
            valley -= 1;
        }
        let from = |low: usize| -> f64 {
            let all = spec.iter().enumerate().skip(low);
            all.map(|(m, &n)| m as f64 * n as f64).sum()
        };
        (from(valley) >= GENOME_SHARE * from(1)).then_some(valley as u32)
    }
}

/// Walks the `most` smallest hashes of the union of two sketches (both ascending) and calls `shared` with the places in the two of every
/// hash that both hold. Returns how many hashes were walked.
pub fn window(a: &[u64], b: &[u64], most: usize, mut shared: impl FnMut(usize, usize)) -> usize {
    let (mut i, mut j, mut walked) = (0, 0, 0);
    while walked < most && (i < a.len() || j < b.len()) {
        match (a.get(i), b.get(j)) {
            (Some(x), Some(y)) if x == y => {
                shared(i, j);
                i += 1;
                j += 1;
            }
            (Some(x), Some(y)) if x < y => i += 1,
            (Some(_), None) => i += 1,
            _ => j += 1,
        }
        walked += 1;
    }
    walked
}

/// The Mash distance from the number of hashes two sketches share among `of`: -ln(2j / (1 + j)) / k with j the share, and 1 when nothing
/// is shared (or the formula gives more).
pub fn distance(shared: usize, of: usize, k: usize) -> f64 {
    if shared == 0 || of == 0 {
        return 1.0;
    }
    let j = shared as f64 / of as f64;
    // (the 0.0 makes the -0.0 of two sketches that are the same a plain 0)
    (-(2.0 * j / (1.0 + j)).ln() / k as f64).clamp(0.0, 1.0) + 0.0
}

#[cfg(test)]
mod tests;
