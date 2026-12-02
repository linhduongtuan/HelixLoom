//! The 16-mers of a reference (an assembly, or short reads) against which long reads are judged: a base of a read is right when it lies in a
//! 16-mer that the reference has. The README of Filtlong says that every 16-mer of an assembly is taken, and that of short reads only
//! those seen "a few times"; it does not say how often, nor whether the other strand counts. **Here** both strands count (a k-mer and its
//! reverse complement are one) and a few is three (`SEEN`).

use std::collections::{HashMap, HashSet};
use std::hash::{BuildHasherDefault, Hasher};

use super::records::Record;

/// The length of the stretches (the README: 16, so that one fits in 32 bits).
pub const K: usize = 16;
/// How many times a 16-mer of short reads must be seen to be taken (this program's reading of "a few times").
pub const SEEN: u8 = 3;

/// A hasher for numbers that are already well mixed (the 16-mers): one multiplication, the high bits kept.
#[derive(Default)]
pub struct Mix(u64);

impl Hasher for Mix {
    fn write(&mut self, bytes: &[u8]) {
        for &b in bytes {
            self.0 = (self.0 ^ u64::from(b)).wrapping_mul(0x100_0000_01B3);
        }
    }

    fn write_u32(&mut self, n: u32) {
        let x = u64::from(n).wrapping_mul(0x9E37_79B9_7F4A_7C15);
        self.0 = x ^ (x >> 29);
    }

    fn finish(&self) -> u64 {
        self.0
    }
}

type Build = BuildHasherDefault<Mix>;

/// The code of a base (A 0, C 1, G 2, T 3, U as T, any case); none for any other letter.
fn code(b: u8) -> Option<u32> {
    match b.to_ascii_uppercase() {
        b'A' => Some(0),
        b'C' => Some(1),
        b'G' => Some(2),
        b'T' | b'U' => Some(3),
        _ => None,
    }
}

/// Every 16-mer of `seq` with the place of its last base, as the smaller of its number and its reverse complement's; a letter that is no
/// base breaks the stretch.
pub fn kmers(seq: &[u8]) -> impl Iterator<Item = (usize, u32)> + '_ {
    let (mut forward, mut backward, mut run) = (0u32, 0u32, 0usize);
    seq.iter().enumerate().filter_map(move |(at, &b)| {
        let Some(c) = code(b) else {
            run = 0;
            return None;
        };
        forward = (forward << 2) | c;
        backward = (backward >> 2) | ((3 - c) << 30);
        run += 1;
        (run >= K).then(|| (at, forward.min(backward)))
    })
}

/// The 16-mers of a reference.
pub struct KmerSet(HashSet<u32, Build>);

impl KmerSet {
    /// Every 16-mer of every sequence of an assembly.
    pub fn from_assembly(
        records: impl Iterator<Item = Result<Record, String>>,
    ) -> Result<KmerSet, String> {
        let mut set = HashSet::default();
        for record in records {
            set.extend(kmers(&record?.seq).map(|k| k.1));
        }
        KmerSet::some(
            set,
            "The assembly has no stretch of 16 bases made of A, C, G and T.",
        )
    }

    /// The 16-mers that short reads have at least `seen` times (a base of a read that is not A, C, G or T breaks the stretch). The counts
    /// are held for every 16-mer, the ones that errors make included: about ten bytes each.
    pub fn from_short_reads(
        records: impl Iterator<Item = Result<Record, String>>,
        seen: u8,
    ) -> Result<KmerSet, String> {
        let mut counts: HashMap<u32, u8, Build> = HashMap::default();
        for record in records {
            for (_, k) in kmers(&record?.seq) {
                let n = counts.entry(k).or_insert(0);
                *n = n.saturating_add(1);
            }
        }
        let set = counts
            .into_iter()
            .filter(|&(_, n)| n >= seen)
            .map(|(k, _)| k)
            .collect();
        KmerSet::some(
            set,
            &format!("No 16-mer was seen {seen} times in the short reads."),
        )
    }

    fn some(set: HashSet<u32, Build>, none: &str) -> Result<KmerSet, String> {
        if set.is_empty() {
            return Err(none.to_string());
        }
        Ok(KmerSet(set))
    }

    /// For each base of `seq`, whether it lies in a 16-mer that the set has.
    pub fn covered(&self, seq: &[u8]) -> Vec<bool> {
        let mut covered = vec![false; seq.len()];
        // the bases before this one are already marked
        let mut marked = 0;
        for (end, k) in kmers(seq) {
            if self.0.contains(&k) {
                let from = (end + 1 - K).max(marked);
                covered[from..=end].fill(true);
                marked = end + 1;
            }
        }
        covered
    }
}

#[cfg(test)]
mod tests;
