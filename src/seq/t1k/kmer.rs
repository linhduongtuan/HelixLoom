//! k-mers of up to 32 bases packed two bits to a base, and the index of the reference's k-mers (`KmerCode.hpp`, `KmerIndex.hpp`).
//! A base other than A, C, G, T acts as an `N`: it takes the bits of A, as in T1K, and a k-mer that holds one is not valid, so it is
//! neither indexed nor looked up.

use std::collections::HashMap;

pub fn nuc(c: u8) -> u64 {
    match c {
        b'C' => 1,
        b'G' => 2,
        b'T' => 3,
        _ => 0,
    }
}

/// The base a read or reference has: capitals, anything but A, C, G, T an `N`.
pub fn clean(seq: &[u8]) -> Vec<u8> {
    seq.iter()
        .map(|&c| match c.to_ascii_uppercase() {
            b'U' => b'T',
            b @ (b'A' | b'C' | b'G' | b'T') => b,
            _ => b'N',
        })
        .collect()
}

pub fn revcom(seq: &[u8]) -> Vec<u8> {
    seq.iter()
        .rev()
        .map(|&c| match c {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            _ => b'N',
        })
        .collect()
}

/// A window of the last `k` bases.
pub struct Kmer {
    k: usize,
    mask: u64,
    pub code: u64,
    /// Bases since the last `N`, up to `k`.
    run: usize,
}

impl Kmer {
    pub fn new(k: usize) -> Kmer {
        let mask = if k >= 32 {
            u64::MAX
        } else {
            (1u64 << (2 * k)) - 1
        };
        Kmer {
            k,
            mask,
            code: 0,
            run: 0,
        }
    }

    pub fn append(&mut self, c: u8) {
        self.code = ((self.code << 2) & self.mask) | nuc(c);
        self.run = if c == b'N' {
            0
        } else {
            (self.run + 1).min(self.k)
        };
    }

    pub fn valid(&self) -> bool {
        self.run >= self.k
    }

    /// The smaller of the code and the code of the reverse complement.
    pub fn canonical(&self) -> u64 {
        let mut rc = 0u64;
        for i in 0..self.k {
            rc = (rc << 2) | (3 - ((self.code >> (2 * i)) & 3));
        }
        self.code.min(rc)
    }
}

/// Where each k-mer of the reference lies: (sequence, offset).
pub struct Index {
    pub k: usize,
    map: HashMap<u64, Vec<(u32, u32)>>,
}

impl Index {
    pub fn new(k: usize) -> Index {
        Index {
            k,
            map: HashMap::new(),
        }
    }

    /// The k-mers of `s`, but a run of the same k-mer twice in a row only once (at its first place).
    pub fn add(&mut self, s: &[u8], id: u32) {
        if s.len() < self.k {
            return;
        }
        let mut km = Kmer::new(self.k);
        for &c in &s[..self.k - 1] {
            km.append(c);
        }
        let mut prev = None;
        for (i, &c) in s.iter().enumerate().skip(self.k - 1) {
            km.append(c);
            if km.valid() && prev != Some(km.code) {
                let offset = (i + 1 - self.k) as u32;
                self.map.entry(km.code).or_default().push((id, offset));
            }
            prev = Some(km.code);
        }
    }

    pub fn get(&self, code: u64) -> &[(u32, u32)] {
        self.map.get(&code).map_or(&[], Vec::as_slice)
    }
}
