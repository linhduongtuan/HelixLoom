//! A quality report on a set of reads, in the manner of fastp's (fastp is MIT) and FastQC's (FastQC is GPL: only what its manual says
//! of what it measures was used): stage 3 of roadmap 2.9, `helixloom qc`. It counts what `seq::fastq::stats` counts (length, GC, mean
//! quality, the shares at Q20 and Q30) and adds the distributions of length and of the mean quality of a read, the quality and the
//! bases by position, the adapters found in the reads and the exact duplicates. The page (`html`) has the tables and charts in one file
//! with no script and nothing loaded from outside; the other forms are text, a table of the numbers and JSON.
//!
//! The choices that are this program's own: a **position** of a read longer than 100 times the bin is binned (at most 100 bins along the
//! longest read); **length bins** are 20 equal ones (one for each length when there are fewer); an **adapter** is looked for as fastp does
//! for trimming (`fastq::adapter_start`: at least five bases of overlap, one difference in eight) and, in a read of more than 300 bases, in its
//! first and last 150 only; **duplicates** are reads of exactly the same bases (the other strand is not looked at).

pub mod cli;
pub mod html;
pub mod report;

use crate::seq::fastq::{adapter_start, FastqRead};
use std::collections::HashSet;

/// An adapter to look for.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Adapter {
    pub name: String,
    pub seq: Vec<u8>,
}

/// The adapters that are looked for when none is given.
pub fn default_adapters() -> Vec<Adapter> {
    [
        (
            "Illumina TruSeq read 1",
            "AGATCGGAAGAGCACACGTCTGAACTCCAGTCA",
        ),
        (
            "Illumina TruSeq read 2",
            "AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT",
        ),
        ("Nextera transposase", "CTGTCTCTTATACACATCT"),
        ("Illumina small RNA", "TGGAATTCTCGGGTGCCAAGG"),
    ]
    .iter()
    .map(|&(name, seq)| Adapter {
        name: name.into(),
        seq: seq.bytes().collect(),
    })
    .collect()
}

#[derive(Clone, Debug, PartialEq)]
pub struct Options {
    pub adapters: Vec<Adapter>,
    /// The bins of the length distribution (20).
    pub length_bins: usize,
    /// The most bins along the longest read (100).
    pub position_bins: usize,
}

impl Default for Options {
    fn default() -> Self {
        Options {
            adapters: default_adapters(),
            length_bins: 20,
            position_bins: 100,
        }
    }
}

/// How many reads have a length in `from..to`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Bin {
    pub from: usize,
    pub to: usize,
    pub count: usize,
}

/// The reads at the positions `from..to` of a read (counted from 0, the end not included): their mean quality and the share of each base.
#[derive(Clone, Debug, PartialEq)]
pub struct PositionBin {
    pub from: usize,
    pub to: usize,
    pub bases: u64,
    /// The mean quality; none when no read there has qualities.
    pub quality: Option<f64>,
    /// The percentages of A, C, G, T and of any other letter.
    pub content: [f64; 5],
}

#[derive(Clone, Debug, PartialEq)]
pub struct AdapterContent {
    pub name: String,
    pub reads: usize,
    pub percent: f64,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Qc {
    pub reads: usize,
    pub bases: u64,
    pub min_length: usize,
    pub max_length: usize,
    pub mean_length: f64,
    pub median_length: f64,
    pub n50: usize,
    pub gc_percent: f64,
    pub n_percent: f64,
    /// Whether any read has qualities (reads of FASTA have none).
    pub has_quality: bool,
    pub mean_quality: f64,
    pub q20_percent: f64,
    pub q30_percent: f64,
    pub length_histogram: Vec<Bin>,
    /// The number of reads at each mean quality, rounded, from 0 to the highest found.
    pub quality_histogram: Vec<usize>,
    pub positions: Vec<PositionBin>,
    pub adapters: Vec<AdapterContent>,
    /// Reads that are copies of a read before them, and their share.
    pub duplicate_reads: usize,
    pub duplicate_percent: f64,
}

fn percent(part: u64, whole: u64) -> f64 {
    if whole == 0 {
        0.0
    } else {
        100.0 * part as f64 / whole as f64
    }
}

/// The length at which half of the bases are in reads of that length or more.
fn n50(sorted_desc: &[usize]) -> usize {
    let half = sorted_desc.iter().sum::<usize>().div_ceil(2);
    let mut sum = 0;
    for &l in sorted_desc {
        sum += l;
        if sum >= half {
            return l;
        }
    }
    0
}

fn median(sorted: &[usize]) -> f64 {
    match sorted.len() {
        0 => 0.0,
        n if n % 2 == 1 => sorted[n / 2] as f64,
        n => (sorted[n / 2 - 1] + sorted[n / 2]) as f64 / 2.0,
    }
}

fn length_histogram(lengths: &[usize], bins: usize) -> Vec<Bin> {
    let (Some(&min), Some(&max)) = (lengths.iter().min(), lengths.iter().max()) else {
        return Vec::new();
    };
    let width = (max - min + 1).div_ceil(bins.max(1)).max(1);
    let count = (max - min) / width + 1;
    let mut out: Vec<Bin> = (0..count)
        .map(|i| Bin {
            from: min + i * width,
            to: (min + (i + 1) * width).min(max + 1),
            count: 0,
        })
        .collect();
    for &l in lengths {
        out[(l - min) / width].count += 1;
    }
    out
}

/// Whether the adapter is in the read, looked for in the whole of a short read and the ends of a long one.
fn has_adapter(seq: &[u8], adapter: &[u8]) -> bool {
    const WHOLE: usize = 300;
    const END: usize = 150;
    if seq.len() <= WHOLE {
        adapter_start(seq, adapter).is_some()
    } else {
        // only the ends of the read are ends: a few bases of the adapter at the 150th base of a long read are not at an end of it
        let head = &seq[..(END + adapter.len()).min(seq.len())];
        adapter_start(head, adapter).is_some_and(|at| at < END as isize)
            || adapter_start(&seq[seq.len() - END..], adapter).is_some()
    }
}

/// A hash of the bases of a read (FNV-1a over the bytes, capitals), to find the reads that are the same.
fn fingerprint(seq: &[u8]) -> u64 {
    seq.iter().fold(0xcbf2_9ce4_8422_2325u64, |h, &b| {
        (h ^ u64::from(b.to_ascii_uppercase())).wrapping_mul(0x100_0000_01b3)
    }) ^ seq.len() as u64
}

/// The report of the reads.
pub fn analyze(reads: &[FastqRead], o: &Options) -> Qc {
    let lengths: Vec<usize> = reads.iter().map(|r| r.seq.len()).collect();
    let bases: u64 = lengths.iter().map(|&l| l as u64).sum();
    let longest = lengths.iter().copied().max().unwrap_or(0);
    let bin_width = longest.div_ceil(o.position_bins.max(1)).max(1);
    let bins = longest.div_ceil(bin_width);
    // by position bin: bases, quality sum and bases with a quality, and the counts of A, C, G, T, other
    let mut per_bin = vec![(0u64, 0u64, 0u64, [0u64; 5]); bins];
    let (mut quality_sum, mut quality_bases) = (0u64, 0u64);
    let (mut q20, mut q30, mut gc, mut n) = (0u64, 0u64, 0u64, 0u64);
    let mut by_mean: Vec<usize> = Vec::new();
    let mut seen: HashSet<u64> = HashSet::new();
    let mut duplicate_reads = 0;
    let mut adapter_reads = vec![0usize; o.adapters.len()];
    for r in reads {
        let with_quality = r.qual.len() == r.seq.len() && !r.seq.is_empty();
        let mut read_sum = 0u64;
        for (i, &b) in r.seq.iter().enumerate() {
            let slot = &mut per_bin[i / bin_width];
            slot.0 += 1;
            let kind = match b.to_ascii_uppercase() {
                b'A' => 0,
                b'C' => 1,
                b'G' => 2,
                b'T' | b'U' => 3,
                _ => 4,
            };
            slot.3[kind] += 1;
            gc += u64::from(kind == 1 || kind == 2);
            n += u64::from(b.eq_ignore_ascii_case(&b'N'));
            if with_quality {
                let q = u64::from(r.qual[i]);
                slot.1 += q;
                slot.2 += 1;
                read_sum += q;
                q20 += u64::from(q >= 20);
                q30 += u64::from(q >= 30);
            }
        }
        if with_quality {
            quality_sum += read_sum;
            quality_bases += r.seq.len() as u64;
            let mean = ((read_sum as f64 / r.seq.len() as f64).round()) as usize;
            if by_mean.len() <= mean {
                by_mean.resize(mean + 1, 0);
            }
            by_mean[mean] += 1;
        }
        if !seen.insert(fingerprint(&r.seq)) {
            duplicate_reads += 1;
        }
        for (k, a) in o.adapters.iter().enumerate() {
            adapter_reads[k] += usize::from(has_adapter(&r.seq, &a.seq));
        }
    }
    let mut sorted = lengths.clone();
    sorted.sort_unstable();
    let positions: Vec<PositionBin> = per_bin
        .iter()
        .enumerate()
        .map(|(i, (count, q, with_q, content))| PositionBin {
            from: i * bin_width,
            to: ((i + 1) * bin_width).min(longest),
            bases: *count,
            quality: (*with_q > 0).then(|| *q as f64 / *with_q as f64),
            content: content.map(|c| percent(c, *count)),
        })
        .collect();
    sorted.reverse();
    let n50 = n50(&sorted);
    sorted.reverse();
    Qc {
        reads: reads.len(),
        bases,
        min_length: sorted.first().copied().unwrap_or(0),
        max_length: longest,
        mean_length: if reads.is_empty() {
            0.0
        } else {
            bases as f64 / reads.len() as f64
        },
        median_length: median(&sorted),
        n50,
        gc_percent: percent(gc, bases),
        n_percent: percent(n, bases),
        has_quality: quality_bases > 0,
        mean_quality: if quality_bases == 0 {
            0.0
        } else {
            quality_sum as f64 / quality_bases as f64
        },
        q20_percent: percent(q20, quality_bases),
        q30_percent: percent(q30, quality_bases),
        length_histogram: length_histogram(&lengths, o.length_bins),
        quality_histogram: by_mean,
        positions,
        adapters: o
            .adapters
            .iter()
            .zip(adapter_reads)
            .map(|(a, found)| AdapterContent {
                name: a.name.clone(),
                reads: found,
                percent: percent(found as u64, reads.len() as u64),
            })
            .collect(),
        duplicate_reads,
        duplicate_percent: percent(duplicate_reads as u64, reads.len() as u64),
    }
}

#[cfg(test)]
mod tests;
