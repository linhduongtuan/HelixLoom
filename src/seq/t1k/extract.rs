//! Stage 0, the candidate reads (`FastqExtractor.cpp`): the reads, or pairs of reads, that may come from the genes of the reference, so
//! that the genotyper does not have to look at the rest.

use super::kmer::clean;
use super::seqset::{inferred_k, SeqSet};
use crate::seq::variants::reads::Read;

/// k of the first index of T1K, when the reference is small: it asks for more only when the reference is larger than this.
const MIN_K: usize = 9;

/// A read that is mostly one base, or has many `N`, or has fewer than 3 kinds of base that are more than 2 of: it tells nothing.
pub fn low_complexity(seq: &[u8]) -> bool {
    let n = seq.len();
    let count = |b: u8| seq.iter().filter(|&&c| c == b).count();
    let bases = [count(b'A'), count(b'C'), count(b'G'), count(b'T')];
    if bases.iter().any(|&c| c >= n / 2) || count(b'N') >= n / 10 {
        return true;
    }
    bases.iter().filter(|&&c| c <= 2).count() >= 2
}

/// The index for the candidates: its k grows with the size of the reference, and a hit must cover the larger of 23 bases (27 for
/// pairs) and a fifth of the length of the reads of the first 1000.
pub fn index(refs: &[(String, Vec<u8>)], first: &[Read], paired: bool, ref_sim: f64) -> SeqSet {
    let sample = &first[..first.len().min(1000)];
    let mean_fifth = sample.iter().map(|r| r.seq.len()).sum::<usize>() / (sample.len().max(1) * 5);
    let base = if paired { 27 } else { 23 };
    let total: usize = refs.iter().map(|r| r.1.len()).sum();
    let mut set = SeqSet::new(inferred_k(total).max(MIN_K));
    set.hit_len_required = base.max(mean_fifth);
    set.ref_sim = ref_sim;
    for (name, seq) in refs {
        set.add(name, seq, 1, Vec::new());
    }
    set
}

fn good(set: &SeqSet, seq: &[u8]) -> bool {
    let seq = clean(seq);
    !low_complexity(&seq) && set.has_hit(&seq)
}

/// For each read (or pair, when `second` is given), whether to keep it: the pair is kept if either mate is a candidate.
pub fn candidates(set: &SeqSet, first: &[Read], second: Option<&[Read]>) -> Vec<bool> {
    first
        .iter()
        .enumerate()
        .map(|(i, r)| good(set, &r.seq) || second.is_some_and(|s| good(set, &s[i].seq)))
        .collect()
}
