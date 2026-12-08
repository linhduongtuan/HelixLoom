//! The genome as six frames of protein, indexed by the short words (k-mers of amino acids) that occur in them.
//!
//! A word is the code of k residues in base 20. For every contig, both strands and the three frames of each, every word that does
//! not run over a stop codon or an unknown base is entered with where it starts: a position in the contig counted in bases along the
//! strand it was read from. The positions are kept in one list sorted by word (counting sort), with a table of where each
//! word's stretch starts, so a word is looked up with two reads. About eight bytes of memory for every base of the genome.

use super::code::{codon_index, NO_AA};
use super::Genome;

/// A genome of this many bases (the sum over its contigs) or more cannot be indexed: a position takes 31 bits.
pub const MAX_BASES: usize = 1_200_000_000;

pub struct Index {
    pub k: usize,
    /// Where each contig starts in the numbering of positions, and where the last ends.
    starts: Vec<u32>,
    /// `offsets[w]..offsets[w + 1]` is the stretch of `entries` of word `w`.
    offsets: Vec<u32>,
    entries: Vec<u32>,
    /// A word that occurs more often than this is not used (it is low complexity or a repeat).
    pub max_occurrence: usize,
}

/// A position on a strand: the contig's start plus the base, with the strand in the top bit.
const STRAND_BIT: u32 = 1 << 31;

/// The memory the index of a genome of `bases` takes, in bytes, for words of `k`: eight for each base, and the table of where the words'
/// stretches start twice over (one is a copy that is used while the positions are put in order).
pub fn memory(bases: usize, k: usize) -> usize {
    8 * bases + 8 * 20usize.pow(k as u32)
}

/// A good length of word for a genome of `bases`: longer words for a bigger genome, which would otherwise match far too often.
pub fn word_length(bases: usize) -> usize {
    if bases <= 150_000_000 {
        5
    } else {
        6
    }
}

/// Every word of the six frames of `genome`, with the position it starts at, in the order of the contigs, strands and frames.
fn for_each_word(genome: &Genome, starts: &[u32], k: usize, mut f: impl FnMut(u32, u32)) {
    let top = 20u32.pow(k as u32 - 1);
    for (c, seq) in genome.seqs.iter().enumerate() {
        let forward: Vec<u8> = seq.iter().map(|&b| super::code::base_code(b)).collect();
        let reverse: Vec<u8> = forward
            .iter()
            .rev()
            .map(|&b| if b > 3 { 4 } else { 3 - b })
            .collect();
        for (strand, bases) in [(0u32, &forward), (STRAND_BIT, &reverse)] {
            for frame in 0..3 {
                let (mut code, mut run, mut x) = (0u32, 0usize, frame);
                while x + 3 <= bases.len() {
                    let (a, b, d) = (bases[x], bases[x + 1], bases[x + 2]);
                    let aa = if a > 3 || b > 3 || d > 3 {
                        NO_AA
                    } else {
                        codon_index(a, b, d)
                    };
                    if aa == NO_AA {
                        (code, run) = (0, 0);
                    } else {
                        code = (code % top) * 20 + u32::from(aa);
                        run += 1;
                        if run >= k {
                            f(code, strand | (starts[c] + (x - 3 * (k - 1)) as u32));
                        }
                    }
                    x += 3;
                }
            }
        }
    }
}

impl Index {
    pub fn build(genome: &Genome, k: usize) -> Result<Index, String> {
        if !(3..=6).contains(&k) {
            return Err(format!(
                "A word of {k} residues is not supported: use 3 to 6."
            ));
        }
        let total: usize = genome.seqs.iter().map(Vec::len).sum();
        if total >= MAX_BASES {
            return Err(format!(
                "The genome has {total} bases; this program indexes at most {MAX_BASES}."
            ));
        }
        let mut starts = Vec::with_capacity(genome.seqs.len() + 1);
        let mut at = 0u32;
        for s in &genome.seqs {
            starts.push(at);
            at += s.len() as u32;
        }
        starts.push(at);
        let slots = 20usize.pow(k as u32);
        let mut offsets = vec![0u32; slots + 1];
        for_each_word(genome, &starts, k, |w, _| offsets[w as usize + 1] += 1);
        for w in 0..slots {
            offsets[w + 1] += offsets[w];
        }
        let mut entries = vec![0u32; offsets[slots] as usize];
        let mut next = offsets.clone();
        for_each_word(genome, &starts, k, |w, pos| {
            entries[next[w as usize] as usize] = pos;
            next[w as usize] += 1;
        });
        let mean = entries.len() / slots.max(1);
        Ok(Index {
            k,
            starts,
            offsets,
            entries,
            max_occurrence: (8 * mean).max(300),
        })
    }

    /// The positions of a word.
    pub fn positions(&self, word: u32) -> &[u32] {
        let w = word as usize;
        &self.entries[self.offsets[w] as usize..self.offsets[w + 1] as usize]
    }

    /// A position as the contig, the strand (0 forward, 1 reverse) and the base along that strand.
    pub fn locate(&self, pos: u32) -> (u32, u8, u32) {
        let strand = u8::from(pos & STRAND_BIT != 0);
        let at = pos & !STRAND_BIT;
        let c = self.starts.partition_point(|&s| s <= at) - 1;
        (c as u32, strand, at - self.starts[c])
    }
}
