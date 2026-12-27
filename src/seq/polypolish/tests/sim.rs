//! A small seeded generator and the shapes the tests share: genomes, SAM records, and the rows of the debug table.

use crate::seq::dna::revcom;
use crate::seq::minimap::Named;
use crate::seq::variants::sam::{parse_cigar, Record};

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
}

pub fn genome(n: usize, seed: u32) -> Vec<u8> {
    let mut r = Rng::new(seed);
    (0..n).map(|_| b"ACGT"[r.below(4)]).collect()
}

/// A base other than `b`.
pub fn other(b: u8) -> u8 {
    match b {
        b'A' => b'C',
        b'C' => b'G',
        b'G' => b'T',
        _ => b'A',
    }
}

pub fn named(bases: &[u8]) -> Vec<Named> {
    vec![("chr".to_string(), bases.to_vec())]
}

/// A SAM record on the target `chr`; `pos` from 0; no bases when `seq` is empty.
pub fn rec(name: &str, flag: u16, pos: usize, cigar: &str, seq: &[u8]) -> Record {
    Record {
        name: name.to_string(),
        flag,
        target: Some("chr".to_string()),
        pos,
        mapq: 60,
        cigar: parse_cigar(cigar).unwrap_or_default(),
        seq: seq.to_vec(),
        qual: Vec::new(),
        tags: Vec::new(),
    }
}

/// `n` records of the same read at the same place, with names `prefix0`, `prefix1` and so on.
pub fn many(prefix: &str, n: usize, pos: usize, cigar: &str, seq: &[u8]) -> Vec<Record> {
    (0..n)
        .map(|i| rec(&format!("{prefix}{i}"), 0, pos, cigar, seq))
        .collect()
}

/// A read of `len` bases of `bases` from `at`, on the reverse strand when `reverse`: the bases as a SAM line holds them.
pub fn slice(bases: &[u8], at: usize, len: usize, reverse: bool) -> Vec<u8> {
    let part = &bases[at..at + len];
    if reverse {
        revcom(part)
    } else {
        part.to_vec()
    }
}

/// The fields of the row of the debug table for base `pos` (from 0).
pub fn row(debug: &str, pos: usize) -> Vec<String> {
    debug
        .lines()
        .skip(1)
        .map(|l| l.split('\t').map(str::to_string).collect::<Vec<_>>())
        .find(|f| f.get(1).is_some_and(|p| *p == pos.to_string()))
        .unwrap_or_default()
}
