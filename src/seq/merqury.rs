//! How good, how complete and how well phased an assembly is, by the k-mers of reads: a port of **merqury**
//! (github.com/marbl/merqury, public domain, a work of the United States Government; Rhie, Walenz, Koren and Phillippy,
//! *Genome Biology* 2020, 21:245, doi 10.1186/s13059-020-02134-9). Its scripts and `MerToPhaseBlock.java` were read (through a fetcher
//! that sums up a page, not the raw text); the program here is written anew. meryl, with which merqury counts, was not read: k-mers are
//! counted here by this program's own counter (`seq::kmer`), canonical, in memory. merqury was not run (`docs/MERQURY.md` says where
//! the two are known to differ).
//!
//! * **`eval`** (`eval/spectra-cn.sh`): QV of each assembly and sequence, completeness, the spectra-cn and spectra-asm histograms, the
//!   BED of the assembly k-mers that no read has;
//! * **`trio`** (`trio/hapmers.sh`, `spectra-hap.sh`, `block_n_stats.sh`): the hap-mers of the parents, their completeness, and the N50
//!   of contigs, scaffolds and phase blocks;
//! * **`phase`** (`trio/hap_blob.sh`, `phase_block.sh`, `MerToPhaseBlock.java`, `switch_error.sh`): phase blocks and switch errors;
//! * **`plot`**: the spectra as SVG, in place of R's PNG.
//!
//! The solid k-mer cut-off of merqury is worked out by a jar without source. The rule here, the first rise of the histogram, is this
//! program's reading of the paper.

use crate::seq::kmer::Counts;
use std::collections::BTreeMap;

pub mod cli;
mod eval;
mod phase;
mod plot;
mod trio;

#[cfg(test)]
mod tests;

/// How many distinct k-mers occur once, twice and so on (only the multiplicities that some k-mer has).
pub type Hist = BTreeMap<u32, u64>;

pub struct Assembly {
    /// The file's name without `.fa`, `.fasta` and `.gz`, as merqury names its outputs.
    pub name: String,
    pub seqs: Vec<(String, Vec<u8>)>,
    pub kmers: Counts,
}

/// The files of a run, held until all are made.
pub struct Files {
    /// OUT: the start of the names of most files.
    prefix: String,
    pub list: Vec<(String, Vec<u8>)>,
}

impl Files {
    pub fn new(prefix: &str) -> Files {
        Files {
            prefix: prefix.to_string(),
            list: Vec::new(),
        }
    }

    /// The start of the names: OUT.
    pub fn prefix(&self) -> &str {
        &self.prefix
    }

    /// The file `OUT.suffix`.
    pub fn add(&mut self, suffix: &str, text: String) {
        let path = format!("{}.{suffix}", self.prefix);
        self.list.push((path, text.into_bytes()));
    }

    /// A file that merqury names without OUT, in the folder of OUT.
    pub fn beside(&mut self, name: &str, text: String) {
        let path = std::path::Path::new(&self.prefix).with_file_name(name);
        let path = path.to_string_lossy().into_owned();
        self.list.push((path, text.into_bytes()));
    }
}

pub fn histogram(c: &Counts) -> Hist {
    let mut h = Hist::new();
    for (_, n) in c.iter() {
        *h.entry(n).or_insert(0) += 1;
    }
    h
}

/// The lines of a histogram file for one class.
pub fn hist_rows(out: &mut String, label: &str, h: &Hist) {
    for (x, n) in h {
        *out += &format!("{label}\t{x}\t{n}\n");
    }
}

/// The cut-off by this program's rule: one less than the first multiplicity that more k-mers have than the nearest smaller multiplicity
/// that any k-mer has (so a multiplicity with no k-mers is passed over, not counted as 0: reads listed twice have no odd one).
/// K-mers seen **more** often than that are kept. None when the histogram never rises.
pub fn first_rise(h: &Hist) -> Option<u32> {
    let mut before: Option<u64> = None;
    for (&x, &n) in h {
        if x >= 2 && before.is_some_and(|p| n > p) {
            return Some(x - 1);
        }
        before = Some(n);
    }
    None
}

/// The cut-off asked for, or that of the histogram of `c`.
pub fn cutoff(c: &Counts, asked: Option<u32>, what: &str, option: &str) -> Result<u32, String> {
    asked.or_else(|| first_rise(&histogram(c))).ok_or_else(|| {
        format!(
            "The histogram of {what} never rises after its start, so it gives no cut-off (too few reads, or too small a k?). Set one with {option}."
        )
    })
}

/// A number as awk prints it (`%.6g`).
pub fn g6(x: f64) -> String {
    if !x.is_finite() {
        return format!("{x}");
    }
    if x == 0.0 {
        return "0".into();
    }
    let sci = format!("{x:.5e}");
    let (digits, power) = sci.split_once('e').unwrap_or((&sci, "0"));
    let power: i32 = power.parse().unwrap_or(0);
    let trim = |s: &str| match s.contains('.') {
        true => s.trim_end_matches('0').trim_end_matches('.').to_string(),
        false => s.to_string(),
    };
    if (-4..6).contains(&power) {
        trim(&format!("{x:.*}", (5 - power) as usize))
    } else {
        let sign = if power < 0 { '-' } else { '+' };
        format!("{}e{sign}{:02}", trim(digits), power.abs())
    }
}

/// `QV<tab>error rate` for `absent` of `total` k-mers that no read has: E = 1 - (1 - absent/total)^(1/k), QV = -10 log10 E.
pub fn qv_fields(absent: u64, total: u64, k: usize) -> String {
    if total == 0 {
        return "na\tna".into();
    }
    let error = 1.0 - (1.0 - absent as f64 / total as f64).powf(1.0 / k as f64);
    // adding 0 makes the -0 of an error rate of 1 a 0
    format!("{}\t{}", g6(-10.0 * error.log10() + 0.0), g6(error))
}

/// The k at which a k-mer of a genome of `size` bases collides by chance with probability `rate` (`best_k.sh`); 3 letters instead of
/// 4 for reads whose homopolymers are compressed.
pub fn best_k(size: f64, rate: f64, compressed: bool) -> f64 {
    let letters: f64 = if compressed { 3.0 } else { 4.0 };
    (size * (1.0 - rate) / rate).ln() / letters.ln()
}
