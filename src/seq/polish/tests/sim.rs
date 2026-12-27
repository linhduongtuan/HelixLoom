//! A small seeded generator for the tests: genomes, reads with errors, and the edit distance that says how far a contig is from the truth.

use crate::seq::dna::revcom;
use crate::seq::minimap::{map_text, Options as MapOptions};
use crate::seq::polish::Seq;
use crate::seq::wfa::{align, Limits, Penalties};
use std::path::PathBuf;

/// SplitMix64, so that a test gives the same data on every run.
pub struct Rng(u64);

impl Rng {
    pub fn new(seed: u32) -> Rng {
        let mut z = u64::from(seed) ^ 0x2545_F491_4F6C_DD1D;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        Rng(z ^ (z >> 31))
    }

    pub fn next(&mut self) -> u32 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        ((z ^ (z >> 31)) >> 32) as u32
    }

    pub fn below(&mut self, n: usize) -> usize {
        self.next() as usize % n.max(1)
    }

    pub fn chance(&mut self, p: f64) -> bool {
        f64::from(self.next() % 1_000_000) < p * 1_000_000.0
    }
}

pub fn genome(n: usize, seed: u32) -> Vec<u8> {
    let mut r = Rng::new(seed);
    (0..n).map(|_| b"ACGT"[r.below(4)]).collect()
}

/// `seq` with errors: of every `rate` of bases, a third are replaced, a third dropped, and a third followed by an extra base.
pub fn with_errors(seq: &[u8], rate: f64, r: &mut Rng) -> Vec<u8> {
    let each = rate / 3.0;
    let mut out = Vec::with_capacity(seq.len() + seq.len() / 20);
    for &b in seq {
        if r.chance(each) {
            continue;
        }
        if r.chance(each) {
            let other = b"ACGT"
                .iter()
                .copied()
                .filter(|&c| c != b)
                .collect::<Vec<_>>();
            out.push(other[r.below(3)]);
        } else {
            out.push(b);
        }
        if r.chance(each) {
            out.push(b"ACGT"[r.below(4)]);
        }
    }
    out
}

/// A read taken from a genome: where from, on which strand, and what it reads (with errors).
pub struct Sample {
    pub name: String,
    pub start: usize,
    pub end: usize,
    pub rev: bool,
    pub bases: Vec<u8>,
}

/// Reads of `lo..=hi` bases from random places of `genome`, on either strand, to `coverage` times its length.
pub fn samples(
    genome: &[u8],
    coverage: usize,
    lo: usize,
    hi: usize,
    rate: f64,
    r: &mut Rng,
) -> Vec<Sample> {
    let mut out = Vec::new();
    let mut bases = 0;
    while bases < coverage * genome.len() {
        let len = lo + r.below(hi - lo + 1);
        let start = r.below(genome.len() - len + 1);
        let mut part = with_errors(&genome[start..start + len], rate, r);
        let rev = r.chance(0.5);
        if rev {
            part = revcom(&part);
        }
        bases += len;
        out.push(Sample {
            name: format!("read{}", out.len() + 1),
            start,
            end: start + len,
            rev,
            bases: part,
        });
    }
    out
}

/// Reads of `lo..=hi` bases laid over `genome` so that every base is covered alike, the ends too: a read may hang off an end and is then
/// cut there (so some are short). On either strand, to `coverage` times the length of the genome.
pub fn samples_flat(
    genome: &[u8],
    coverage: usize,
    lo: usize,
    hi: usize,
    rate: f64,
    r: &mut Rng,
) -> Vec<Sample> {
    let n = genome.len();
    let (mut out, mut bases) = (Vec::new(), 0);
    while bases < coverage * n {
        let len = lo + r.below(hi - lo + 1);
        // where the read begins, from len - 1 before the start to the last base: a base is under as many reads wherever it is
        let at = r.below(n + len - 1) as isize - (len as isize - 1);
        let (start, end) = (
            at.max(0) as usize,
            (at + len as isize).min(n as isize) as usize,
        );
        let mut part = with_errors(&genome[start..end], rate, r);
        let rev = r.chance(0.5);
        if rev {
            part = revcom(&part);
        }
        bases += end - start;
        out.push(Sample {
            name: format!("read{}", out.len() + 1),
            start,
            end,
            rev,
            bases: part,
        });
    }
    out
}

pub fn seq(name: &str, bases: &[u8]) -> Seq {
    Seq {
        name: name.to_string(),
        bases: bases.to_vec(),
        qual: None,
    }
}

pub fn seq_q(name: &str, bases: &[u8], qual: &[u8]) -> Seq {
    Seq {
        name: name.to_string(),
        bases: bases.to_vec(),
        qual: Some(qual.to_vec()),
    }
}

pub fn of_samples(samples: &[Sample]) -> Vec<Seq> {
    samples.iter().map(|s| seq(&s.name, &s.bases)).collect()
}

fn named(seqs: &[Seq]) -> Vec<(String, Vec<u8>)> {
    seqs.iter()
        .map(|s| (s.name.clone(), s.bases.clone()))
        .collect()
}

/// What the program's own mapper says of `reads` against `targets`, as PAF, with the CIGAR or without.
pub fn paf(targets: &[Seq], reads: &[Seq], cigar: bool) -> String {
    let o = MapOptions {
        cigar,
        split: true,
        ..MapOptions::default()
    };
    map_text(&named(targets), &named(reads), &o).unwrap()
}

/// What the mapper says of reads against themselves (the overlaps in both directions), as PAF with the CIGAR.
pub fn paf_overlaps(reads: &[Seq]) -> String {
    let o = MapOptions {
        cigar: true,
        ..MapOptions::preset("ava-ont").unwrap()
    };
    map_text(&named(reads), &named(reads), &o).unwrap()
}

/// A PAF line of an exact match of a whole read to a whole target of the same length.
pub fn exact_line(read: &str, target: &str, len: usize, strand: char) -> String {
    format!(
        "{read}\t{len}\t0\t{len}\t{strand}\t{target}\t{len}\t0\t{len}\t{len}\t{len}\t60\ttp:A:P\tcg:Z:{len}M\n"
    )
}

/// Pieces of text as files, in a folder of their own that goes when the test ends.
pub struct Folder(PathBuf);

impl Folder {
    pub fn new(name: &str) -> Folder {
        let dir =
            std::env::temp_dir().join(format!("helixloom-polish-{name}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        Folder(dir)
    }

    pub fn path(&self, name: &str) -> String {
        self.0.join(name).to_string_lossy().into_owned()
    }

    pub fn put(&self, name: &str, bytes: impl AsRef<[u8]>) -> String {
        std::fs::write(self.path(name), bytes).unwrap();
        self.path(name)
    }

    pub fn text(&self, name: &str) -> String {
        std::fs::read_to_string(self.path(name)).unwrap()
    }
}

impl Drop for Folder {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

pub fn gzip(text: &str) -> Vec<u8> {
    use std::io::Write as _;
    let mut packed = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
    packed.write_all(text.as_bytes()).unwrap();
    packed.finish().unwrap()
}

pub fn fasta(records: &[(&str, &[u8])]) -> String {
    records
        .iter()
        .map(|(n, b)| format!(">{n}\n{}\n", String::from_utf8_lossy(b)))
        .collect()
}

pub fn fastq_of(seqs: &[Seq], quality: char) -> String {
    seqs.iter()
        .map(|s| {
            let q: String = std::iter::repeat_n(quality, s.bases.len()).collect();
            format!(
                "@{}\n{}\n+\n{q}\n",
                s.name,
                String::from_utf8_lossy(&s.bases)
            )
        })
        .collect()
}

/// The fewest substitutions, insertions and deletions that turn `a` into `b`.
pub fn edit_distance(a: &[u8], b: &[u8]) -> usize {
    let unit = Penalties {
        mismatch: 1,
        gap_open: 0,
        gap_extend: 1,
    };
    align(a, b, &unit, &Limits::default()).unwrap().cost
}
