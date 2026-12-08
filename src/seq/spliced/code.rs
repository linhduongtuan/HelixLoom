//! Letters, codons and scores: the small tables the aligner reads.

use crate::seq::clustal::{AMINO, BLOSUM62};
use crate::seq::dna::STANDARD_CODE;

/// What a letter that is not one of the twenty amino acids is given as an index.
pub const NO_AA: u8 = 255;

const fn build_aa_index() -> [u8; 256] {
    let mut t = [NO_AA; 256];
    let mut i = 0;
    while i < 20 {
        t[AMINO[i] as usize] = i as u8;
        t[AMINO[i].to_ascii_lowercase() as usize] = i as u8;
        i += 1;
    }
    t
}

/// A letter's place among the twenty amino acids (in the order of the BLOSUM62 table), or `NO_AA`.
pub const AA_INDEX: [u8; 256] = build_aa_index();

/// The bases as 2-bit codes: A, C, G, T are 0 to 3 and anything else 4.
pub fn base_code(b: u8) -> u8 {
    match b {
        b'A' | b'a' => 0,
        b'C' | b'c' => 1,
        b'G' | b'g' => 2,
        b'T' | b't' => 3,
        _ => 4,
    }
}

const fn build_codon_aa() -> [u8; 64] {
    // the genetic code is written in the order T, C, A, G; the codes here are A, C, G, T
    let tcag = [2usize, 1, 3, 0];
    let code = STANDARD_CODE.as_bytes();
    let mut t = [0u8; 64];
    let mut i = 0;
    while i < 64 {
        t[i] = code[16 * tcag[i / 16] + 4 * tcag[(i / 4) % 4] + tcag[i % 4]];
        i += 1;
    }
    t
}

/// The amino acid (a letter, `*` for a stop) of the codon of three base codes `16 a + 4 b + c`.
const CODON_AA: [u8; 64] = build_codon_aa();

/// The amino acid of a codon of three base codes (0 to 3), as an index into the twenty, or `NO_AA` for a stop; none of the three
/// may be an ambiguous base (the caller checks).
pub fn codon_index(a: u8, b: u8, c: u8) -> u8 {
    AA_INDEX[CODON_AA[usize::from(16 * a + 4 * b + c)] as usize]
}

/// The amino acid of three bases as a letter: `*` for a stop and `X` when a base is not A, C, G or T.
pub fn codon_letter(c: &[u8]) -> u8 {
    let codes = [base_code(c[0]), base_code(c[1]), base_code(c[2])];
    if codes.iter().any(|&x| x > 3) {
        return b'X';
    }
    CODON_AA[usize::from(16 * codes[0] + 4 * codes[1] + codes[2])]
}

/// BLOSUM62 for two letters; a stop scores -4 against anything and an unknown letter -1.
pub fn score(a: u8, b: u8) -> i32 {
    match (AA_INDEX[a as usize], AA_INDEX[b as usize]) {
        (NO_AA, _) | (_, NO_AA) => {
            if a == b'*' || b == b'*' {
                -4
            } else {
                -1
            }
        }
        (x, y) => i32::from(BLOSUM62[x as usize][y as usize]),
    }
}
