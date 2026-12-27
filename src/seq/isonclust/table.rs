//! `p(read, other)`: the share of the minimizers of a read with one error rate that a read of the same transcript with another error rate
//! does not have. There is no formula for it: it is simulated, as the paper does it. A random transcript of 1,000 bases gives two reads,
//! both are compressed and their minimizers compared; the answer is the mean of 1,000 such. Rates are taken in whole percent (at least 1),
//! and each pair is worked out once, when it is first asked for, from a generator seeded with the pair: the same numbers in every run.

use super::minimizers;
use crate::seq::tree::Rng;
use std::collections::{HashMap, HashSet};

const LENGTH: usize = 1000;
const REPLICATES: usize = 1000;
const BASES: &[u8; 4] = b"ACGT";

pub struct Table {
    k: usize,
    w: usize,
    found: HashMap<(u8, u8), f64>,
}

impl Table {
    pub fn new(k: usize, w: usize) -> Table {
        Table {
            k,
            w,
            found: HashMap::new(),
        }
    }

    pub fn get(&mut self, read: f64, other: f64) -> f64 {
        let percent = |rate: f64| (rate * 100.0).round().clamp(1.0, 100.0) as u8;
        let (k, w) = (self.k, self.w);
        *self
            .found
            .entry((percent(read), percent(other)))
            .or_insert_with_key(|&(a, b)| missed(k, w, a, b))
    }
}

/// A copy of `transcript` in which `percent` of the places have an error: a substitution, an insertion or a deletion, equally often.
fn noisy(transcript: &[u8], percent: u8, rng: &mut Rng) -> Vec<u8> {
    let rate = f64::from(percent) / 100.0;
    let mut out = Vec::with_capacity(transcript.len() + transcript.len() / 8);
    for &base in transcript {
        let draw = rng.unit() / rate;
        if draw >= 1.0 {
            out.push(base);
        } else if draw < 1.0 / 3.0 {
            let at = BASES.iter().position(|&b| b == base).unwrap_or(0);
            out.push(BASES[(at + 1 + rng.below(3)) % 4]);
        } else if draw < 2.0 / 3.0 {
            out.extend([base, BASES[rng.below(4)]]);
        }
    }
    out
}

fn missed(k: usize, w: usize, read: u8, other: u8) -> f64 {
    let seed = u64::from(read) << 8 | u64::from(other);
    let mut rng = Rng::new(0x9E37_79B9_7F4A_7C15 ^ seed);
    let mut sum = 0.0;
    for _ in 0..REPLICATES {
        let transcript: Vec<u8> = (0..LENGTH).map(|_| BASES[rng.below(4)]).collect();
        let mut of = |percent: u8| {
            let mut copy = noisy(&transcript, percent, &mut rng);
            copy.dedup();
            minimizers(&copy, k, w)
        };
        let mine = of(read);
        let theirs: HashSet<u64> = of(other).into_iter().map(|(kmer, _)| kmer).collect();
        let lost = mine.iter().filter(|(kmer, _)| !theirs.contains(kmer));
        sum += lost.count() as f64 / mine.len().max(1) as f64;
    }
    sum / REPLICATES as f64
}
