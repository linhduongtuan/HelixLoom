//! Made-up genes for the tests of the aligner and of what is built on it.

use super::code::codon_letter;
use super::Genome;
use crate::seq::dna::revcom;

/// A small deterministic generator, so that the made-up genes are the same on every run.
pub(crate) struct Rng(pub u64);

impl Rng {
    pub(crate) fn next(&mut self) -> u64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        self.0
    }

    pub(crate) fn below(&mut self, n: usize) -> usize {
        (self.next() >> 11) as usize % n
    }
}

pub(crate) fn random_dna(rng: &mut Rng, n: usize) -> Vec<u8> {
    (0..n).map(|_| b"ACGT"[rng.below(4)]).collect()
}

pub(crate) const AMINO: &[u8] = b"ARNDCQEGHILKMFPSTWYV";

pub(crate) fn random_protein(rng: &mut Rng, n: usize) -> Vec<u8> {
    (0..n).map(|_| AMINO[rng.below(20)]).collect()
}

/// A codon for each amino acid, chosen at random among those that code for it.
pub(crate) fn back_translate(rng: &mut Rng, protein: &[u8]) -> Vec<u8> {
    let all: Vec<[u8; 3]> = (0..64)
        .map(|c| [b"ACGT"[c / 16], b"ACGT"[(c / 4) % 4], b"ACGT"[c % 4]])
        .collect();
    protein
        .iter()
        .flat_map(|&aa| {
            let choices: Vec<&[u8; 3]> =
                all.iter().filter(|c| codon_letter(&c[..]) == aa).collect();
            *choices[rng.below(choices.len())]
        })
        .collect()
}

/// A gene on one contig: its protein, and where its coding stretches lie on the forward strand.
pub(crate) struct Made {
    pub genome: Genome,
    pub protein: Vec<u8>,
    pub exons: Vec<(usize, usize)>,
}

/// A contig with a gene of `residues` residues cut at the bases `cuts` of its coding sequence by introns of the lengths given
/// (`GT` ... `AG`), flanked by random sequence; on the reverse strand when `reverse`.
pub(crate) fn make(
    seed: u64,
    residues: usize,
    cuts: &[usize],
    introns: &[usize],
    reverse: bool,
) -> Made {
    let mut rng = Rng(seed);
    let protein = random_protein(&mut rng, residues);
    let cds = back_translate(&mut rng, &protein);
    let mut contig = random_dna(&mut rng, 3000);
    let mut exons = Vec::new();
    let mut from = 0;
    for (&cut, &intron) in cuts.iter().zip(introns).chain(Some((&cds.len(), &0))) {
        exons.push((contig.len(), contig.len() + cut - from));
        contig.extend_from_slice(&cds[from..cut]);
        if intron > 0 {
            contig.extend_from_slice(b"GT");
            contig.extend(random_dna(&mut rng, intron - 4));
            contig.extend_from_slice(b"AG");
        }
        from = cut;
    }
    contig.extend(random_dna(&mut rng, 3000));
    if reverse {
        let length = contig.len();
        contig = revcom(&contig);
        exons = exons
            .into_iter()
            .rev()
            .map(|(s, e)| (length - e, length - s))
            .collect();
    }
    Made {
        genome: Genome {
            names: vec!["c1".into()],
            seqs: vec![contig],
        },
        protein,
        exons,
    }
}
