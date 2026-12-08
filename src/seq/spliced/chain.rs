//! From the words a protein shares with the genome to the places it may lie: anchors, and chains of anchors that run the same way.
//!
//! An anchor is a word of the protein (at residue `i`) that also stands in the genome (at base `x` of a strand of a contig). Two
//! anchors can be neighbours in a gene when both coordinates increase; then `g = (x2 - x1) - 3 (i2 - i1)` is how much more of the
//! genome than of the protein lies between them: 0 on the same diagonal (the same exon), a multiple of 3 for a small insertion in
//! the genome (or, negative, in the protein), anything else a frameshift, and a large positive number an intron. A chain is the
//! set of anchors, one after another, that scores best by dynamic programming, with what each kind of step costs.

use super::code::AA_INDEX;
use super::code::NO_AA;
use super::index::Index;
use super::Params;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Anchor {
    pub contig: u32,
    pub strand: u8,
    /// The base along the strand where the word starts in the genome, and the residue where it starts in the protein.
    pub x: u32,
    pub i: u32,
}

#[derive(Clone, Debug)]
pub struct Chain {
    pub contig: u32,
    pub strand: u8,
    pub score: i32,
    /// In order along the gene.
    pub anchors: Vec<Anchor>,
}

/// The longest stretch of protein, in residues, that a chain may skip over as an insertion in the protein.
const MAX_PROTEIN_INSERT: i64 = 40;
/// How many earlier anchors an anchor looks back to for its predecessor.
const LOOKBACK: usize = 96;
/// A step is an intron when the genome has at least this many more bases than the protein.
pub const MIN_INTRON: i64 = 30;
/// How many chains one stretch of genome may give.
const MAX_CHAINS: usize = 12;

/// All the anchors of `protein` (letters) in the genome, sorted by contig, strand, base and residue. Words that occur more often
/// than the index allows are left out.
pub fn anchors_of(index: &Index, protein: &[u8]) -> Vec<Anchor> {
    let k = index.k;
    let top = 20u32.pow(k as u32 - 1);
    let (mut code, mut run) = (0u32, 0usize);
    let mut out = Vec::new();
    for (i, &letter) in protein.iter().enumerate() {
        let a = AA_INDEX[letter as usize];
        if a == NO_AA {
            (code, run) = (0, 0);
            continue;
        }
        code = (code % top) * 20 + u32::from(a);
        run += 1;
        if run < k {
            continue;
        }
        let at = index.positions(code);
        if at.len() > index.max_occurrence {
            continue;
        }
        for &pos in at {
            let (contig, strand, x) = index.locate(pos);
            out.push(Anchor {
                contig,
                strand,
                x,
                i: (i + 1 - k) as u32,
            });
        }
    }
    out.sort_unstable_by_key(|a| (a.contig, a.strand, a.x, a.i));
    out
}

/// What a step of `g` costs: nothing on a diagonal, a little for a small insertion or deletion, more for a frameshift, and for an
/// intron a price that grows slowly with its length.
fn step_cost(g: i64) -> i32 {
    let size = g.unsigned_abs();
    match g {
        0 => 0,
        _ if g >= MIN_INTRON => 3 + size.ilog2() as i32,
        _ if g % 3 == 0 => 4 + (size / 3) as i32,
        _ => 10 + (size / 3) as i32,
    }
}

/// What step `a` to `b` adds to a chain, or none when they cannot follow each other.
fn step(a: &Anchor, b: &Anchor, k: i64, longest_gap: i64) -> Option<i32> {
    let (di, dx) = (
        i64::from(b.i) - i64::from(a.i),
        i64::from(b.x) - i64::from(a.x),
    );
    if di <= 0 || dx <= 0 {
        return None;
    }
    let g = dx - 3 * di;
    if g < -3 * MAX_PROTEIN_INSERT || g > longest_gap {
        return None;
    }
    Some(di.min(k) as i32 - step_cost(g))
}

/// The chains of one protein, best first. `anchors` is what `anchors_of` gave.
pub fn chains(anchors: &[Anchor], protein_len: usize, k: usize, params: &Params) -> Vec<Chain> {
    let longest_gap = params.max_intron as i64;
    let longest_span = longest_gap + 3 * protein_len as i64;
    let mut found = Vec::new();
    let mut begin = 0;
    while begin < anchors.len() {
        let key = (anchors[begin].contig, anchors[begin].strand);
        let end = begin
            + anchors[begin..]
                .iter()
                .take_while(|a| (a.contig, a.strand) == key)
                .count();
        found.extend(chains_in(
            &anchors[begin..end],
            k as i64,
            longest_gap,
            longest_span,
            params.min_chain,
        ));
        begin = end;
    }
    found.sort_by_key(|c| std::cmp::Reverse(c.score));
    found
}

fn chains_in(a: &[Anchor], k: i64, longest_gap: i64, longest_span: i64, least: i32) -> Vec<Chain> {
    const NONE: usize = usize::MAX;
    let mut score = vec![k as i32; a.len()];
    let mut prev = vec![NONE; a.len()];
    for b in 0..a.len() {
        for c in (b.saturating_sub(LOOKBACK)..b).rev() {
            if i64::from(a[b].x) - i64::from(a[c].x) > longest_span {
                break;
            }
            if let Some(gain) = step(&a[c], &a[b], k, longest_gap) {
                if score[c] + gain > score[b] {
                    score[b] = score[c] + gain;
                    prev[b] = c;
                }
            }
        }
    }
    let mut order: Vec<usize> = (0..a.len()).collect();
    order.sort_by_key(|&b| std::cmp::Reverse(score[b]));
    let mut used = vec![false; a.len()];
    let mut out = Vec::new();
    for &last in &order {
        if score[last] < least || out.len() >= MAX_CHAINS {
            break;
        }
        if used[last] {
            continue;
        }
        let mut path = Vec::new();
        let mut at = last;
        while at != NONE && !used[at] {
            path.push(at);
            at = prev[at];
        }
        path.reverse();
        // a chain cut short by an earlier one is scored again from what is left of it
        let mut total = k as i32;
        for pair in path.windows(2) {
            total += step(&a[pair[0]], &a[pair[1]], k, longest_gap).unwrap_or(0);
        }
        if total < least {
            continue;
        }
        for &p in &path {
            used[p] = true;
        }
        out.push(Chain {
            contig: a[last].contig,
            strand: a[last].strand,
            score: total,
            anchors: path.iter().map(|&p| a[p]).collect(),
        });
    }
    out
}
