//! From a chain to an alignment: the exons, and where each intron lies to the base.
//!
//! The chain gives pieces of diagonal (an exon each, as far as its anchors reach). Between two pieces, A then B, the genome has
//! `g` more bases than the protein. Whatever the place of the cut `q` (a number of bases counted along the protein's own coding
//! sequence, so that its phase is `q % 3`), A is read on its diagonal up to it and B on its own from it. For an intron the two
//! sides meet at `q` and the genome between them is `g` bases long; the cut is put where the score of the residues of A before it,
//! of the residue the cut splits (read from the bases on both sides), of the residues of B after it, and of the splice sites
//! (`GT` before the intron and `AG` after it) is the highest. Both ends are then extended along their diagonal for as long as the
//! score does not fall by more than `X_DROP` from its best.

use super::chain::{Chain, MIN_INTRON};
use super::code::{codon_letter, score, AA_INDEX, NO_AA};
use super::Alignment;
use crate::seq::dna::{revcom, translate, STANDARD_CODE};

/// What a residue scores that lies where there is no genome (past an end of the window).
const NEG: i32 = -1000;
/// How far the score of an extension may fall below its best before it stops.
const X_DROP: i32 = 25;
const DONOR_GT: i32 = 6;
const DONOR_GC: i32 = 3;
const ACCEPTOR_AG: i32 = 6;
const FRAMESHIFT: i32 = 23;
const GAP_OPEN: i32 = 11;
/// Bases of genome kept on both sides of what the chain covers: room for an exon beyond either end.
const PAD: i64 = 3200;
/// How far past either end of the chain an exon is looked for, in bases (never farther than the longest intron asked for).
const MAX_END_INTRON: i64 = 3000;
/// The most diagonals searched between two exons of a chain for one the chain lacks.
const MAX_RESCUE_DIAGONALS: i64 = 50_000;
/// A stretch of protein that the chain leaves out is searched for an exon when it is this long (residues) or longer.
const MIN_RESCUE: usize = 10;

/// A stretch of one diagonal: protein residues `lo..hi` at the genome bases `d + 3 residue` (along the strand).
struct Seg {
    d: i64,
    lo: usize,
    hi: usize,
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Kind {
    Intron,
    InFrame,
    Frameshift,
}

struct Cut {
    /// Where A ends and B starts, in bases along the protein's coding sequence.
    qa: usize,
    qb: usize,
    kind: Kind,
    g: i64,
}

fn segments(chain: &Chain, k: usize) -> Vec<Seg> {
    let mut segs: Vec<Seg> = Vec::new();
    for a in &chain.anchors {
        let d = i64::from(a.x) - 3 * i64::from(a.i);
        let (lo, hi) = (a.i as usize, a.i as usize + k);
        match segs.last_mut() {
            Some(s) if s.d == d => s.hi = s.hi.max(hi),
            _ => segs.push(Seg { d, lo, hi }),
        }
    }
    segs
}

/// The bases of `lo..hi` along a strand (the reverse complement for strand 1).
fn oriented_window(seq: &[u8], strand: u8, lo: usize, hi: usize) -> Vec<u8> {
    if strand == 0 {
        seq[lo..hi].to_vec()
    } else {
        revcom(&seq[seq.len() - hi..seq.len() - lo])
    }
}

/// The score of residue `j` read from the codon at base `d + 3 j` of the window.
fn residue_score(w: &[u8], p: &[u8], d: i64, j: usize) -> i32 {
    let x = d + 3 * j as i64;
    if x < 0 || x as usize + 3 > w.len() {
        return NEG;
    }
    score(p[j], codon_letter(&w[x as usize..x as usize + 3]))
}

/// The codon that an intron splits: `phase` bases from `xa` on and the rest from `xb` on.
fn spliced_codon(w: &[u8], xa: i64, phase: usize, xb: i64) -> Option<u8> {
    let (a, b) = (xa, xb);
    if a < 0 || b < 0 || a as usize + phase > w.len() || b as usize + 3 - phase > w.len() {
        return None;
    }
    let mut codon = [0u8; 3];
    codon[..phase].copy_from_slice(&w[a as usize..a as usize + phase]);
    codon[phase..].copy_from_slice(&w[b as usize..b as usize + 3 - phase]);
    Some(codon_letter(&codon))
}

/// The score of the splice sites of an intron that lies in the window from base `e` (its first) to `s` (the first after it).
fn sites(w: &[u8], e: i64, s: i64) -> i32 {
    if e < 0 || e + 2 > w.len() as i64 || s < 2 || s > w.len() as i64 {
        return NEG;
    }
    let (e, s) = (e as usize, s as usize);
    let donor = match &w[e..e + 2] {
        b"GT" => DONOR_GT,
        b"GC" => DONOR_GC,
        _ => 0,
    };
    donor
        + if &w[s - 2..s] == b"AG" {
            ACCEPTOR_AG
        } else {
            0
        }
}

/// Where to cut between A and B, with A starting at `from` (a base along the protein's coding sequence).
fn find_cut(w: &[u8], p: &[u8], a: &Seg, b: &Seg, wlo: i64, from: usize) -> Option<Cut> {
    let (da, db) = (a.d - wlo, b.d - wlo);
    let g = db - da;
    let lo = from.div_ceil(3);
    let hi = b.hi.min(p.len());
    if hi < lo + 2 {
        return None;
    }
    let span = hi - lo;
    let mut before = vec![0i32; span + 1];
    for t in 0..span {
        before[t + 1] = before[t] + residue_score(w, p, da, lo + t);
    }
    let mut after = vec![0i32; span + 1];
    for t in (0..span).rev() {
        after[t] = after[t + 1] + residue_score(w, p, db, lo + t);
    }
    let kind = if g >= MIN_INTRON {
        Kind::Intron
    } else if g % 3 == 0 {
        Kind::InFrame
    } else {
        Kind::Frameshift
    };
    let skipped = (-g).max(0) as usize;
    let mut best: Option<(i32, usize)> = None;
    for q in (3 * lo + 3)..=(3 * hi) {
        let t = q / 3 - lo;
        let value = if kind == Kind::Intron {
            let site = sites(w, da + q as i64, db + q as i64);
            if q % 3 == 0 {
                before[t] + after[t] + site
            } else if q / 3 >= hi {
                continue;
            } else {
                let j = q / 3;
                let split = spliced_codon(w, da + 3 * j as i64, q % 3, db + q as i64)
                    .map_or(NEG, |c| score(p[j], c));
                before[t] + split + after[t + 1] + site
            }
        } else {
            let tb = (q + skipped).div_ceil(3).min(hi) - lo;
            before[t] + after[tb]
        };
        if best.is_none_or(|(v, _)| value > v) {
            best = Some((value, q));
        }
    }
    let (value, q) = best?;
    if value <= NEG {
        return None;
    }
    Some(Cut {
        qa: q,
        qb: if kind == Kind::Intron { q } else { q + skipped },
        kind,
        g,
    })
}

/// Residue before which the diagonal `d` stops matching, going left from residue `from` (the first residue that is kept).
fn extend_left(w: &[u8], p: &[u8], d: i64, from: usize) -> usize {
    let (mut sum, mut best, mut at) = (0, 0, from);
    for j in (0..from).rev() {
        let x = d + 3 * j as i64;
        if x < 0 || x as usize + 3 > w.len() || codon_letter(&w[x as usize..x as usize + 3]) == b'*'
        {
            break;
        }
        sum += residue_score(w, p, d, j);
        if sum > best {
            (best, at) = (sum, j);
        }
        if sum < best - X_DROP {
            break;
        }
    }
    at
}

/// One past the last residue that the diagonal `d` matches, going right from residue `from` (the first that is not yet kept).
fn extend_right(w: &[u8], p: &[u8], d: i64, from: usize) -> usize {
    let (mut sum, mut best, mut at) = (0, 0, from);
    for j in from..p.len() {
        let x = d + 3 * j as i64;
        if x < 0 || x as usize + 3 > w.len() || codon_letter(&w[x as usize..x as usize + 3]) == b'*'
        {
            break;
        }
        sum += residue_score(w, p, d, j);
        if sum > best {
            (best, at) = (sum, j + 1);
        }
        if sum < best - X_DROP {
            break;
        }
    }
    at
}

/// The best ungapped match of residues `lo..hi` of the protein on any diagonal from `d_lo` to `d_hi` (in the window), as a stretch
/// of residues and its diagonal, when it scores more than a chance match would over that many places (an expected 0.05 such, by
/// the Karlin-Altschul law for BLOSUM62: K = 0.134, lambda = 0.3176).
fn best_exon(
    w: &[u8],
    p: &[u8],
    lo: usize,
    hi: usize,
    d_lo: i64,
    d_hi: i64,
) -> Option<(i64, usize, usize)> {
    let diagonals = d_hi - d_lo + 1;
    if lo >= hi || !(1..=MAX_RESCUE_DIAGONALS).contains(&diagonals) {
        return None;
    }
    let space = diagonals as f64 * (hi - lo) as f64;
    let least = ((0.134 * space / 0.05).ln() / 0.3176).ceil().max(30.0) as i32;
    let mut best = (least - 1, 0i64, 0usize, 0usize);
    for d in d_lo..=d_hi {
        let (mut sum, mut start) = (0, lo);
        for j in lo..hi {
            sum += residue_score(w, p, d, j);
            if sum <= 0 {
                (sum, start) = (0, j + 1);
            } else if sum > best.0 {
                best = (sum, d, start, j + 1);
            }
        }
    }
    (best.3 > 0).then_some((best.1, best.2, best.3))
}

/// The pieces of the chain with the exons that lie between them or past its ends and that no word anchored: a piece of protein of
/// `MIN_RESCUE` residues or more that the chain leaves out is searched for an exon in the genome that lies where it must; past the
/// ends no farther than `reach` bases.
fn rescue(segs: Vec<Seg>, w: &[u8], p: &[u8], wlo: i64, reach: i64) -> Vec<Seg> {
    let found = |m: Option<(i64, usize, usize)>| m.map(|(d, lo, hi)| Seg { d: d + wlo, lo, hi });
    let mut out: Vec<Seg> = Vec::new();
    let first = &segs[0];
    if first.lo >= MIN_RESCUE {
        let d = first.d - wlo;
        out.extend(found(best_exon(
            w,
            p,
            0,
            first.lo,
            d - reach,
            d - MIN_INTRON,
        )));
    }
    let n = segs.len();
    let mut tail = None;
    for (s, seg) in segs.iter().enumerate() {
        if s + 1 == n && seg.hi + MIN_RESCUE <= p.len() {
            let d = seg.d - wlo;
            tail = found(best_exon(w, p, seg.hi, p.len(), d + MIN_INTRON, d + reach));
        }
        let next = segs.get(s + 1);
        let between = next
            .filter(|b| b.d - seg.d >= MIN_INTRON && b.lo >= seg.hi + MIN_RESCUE)
            .and_then(|b| {
                best_exon(
                    w,
                    p,
                    seg.hi,
                    b.lo,
                    seg.d - wlo + MIN_INTRON,
                    b.d - wlo - MIN_INTRON,
                )
            });
        out.push(Seg {
            d: seg.d,
            lo: seg.lo,
            hi: seg.hi,
        });
        out.extend(found(between));
    }
    out.extend(tail);
    out
}

/// The alignment a chain stands for, or none when it comes to nothing (no room for a cut, an exon that has no length).
pub fn refine(
    chain: &Chain,
    seq: &[u8],
    protein: &[u8],
    k: usize,
    max_intron: usize,
) -> Option<Alignment> {
    let segs = segments(chain, k);
    let (first, last) = (chain.anchors.first()?, chain.anchors.last()?);
    let n = protein.len();
    let wlo = (i64::from(first.x) - 3 * i64::from(first.i) - PAD).max(0);
    let whi = (i64::from(last.x) + 3 * (n as i64 - i64::from(last.i)) + PAD).min(seq.len() as i64);
    if wlo >= whi {
        return None;
    }
    let w = oriented_window(seq, chain.strand, wlo as usize, whi as usize);
    let reach = MAX_END_INTRON.min(i64::try_from(max_intron).unwrap_or(i64::MAX));
    let segs = rescue(segs, &w, protein, wlo, reach);

    let mut starts = vec![3 * extend_left(&w, protein, segs[0].d - wlo, segs[0].lo)];
    let mut cuts: Vec<Cut> = Vec::new();
    for pair in segs.windows(2) {
        let cut = find_cut(&w, protein, &pair[0], &pair[1], wlo, *starts.last()?)?;
        starts.push(cut.qb);
        cuts.push(cut);
    }
    let tail = segs.last()?;
    let from = tail.hi.max(starts.last()?.div_ceil(3));
    let q_end = 3 * extend_right(&w, protein, tail.d - wlo, from);

    // the exons, trimmed to whole codons where a run of exons that an intron joins begins and ends
    let mut exons: Vec<(usize, usize)> = Vec::new();
    let mut runs: Vec<(usize, Vec<u8>)> = Vec::new();
    for (s, seg) in segs.iter().enumerate() {
        let d = seg.d - wlo;
        let continues = s > 0 && cuts[s - 1].kind == Kind::Intron;
        let ends = s + 1 == segs.len() || cuts[s].kind != Kind::Intron;
        let mut qs = starts[s];
        let mut qe = if s < cuts.len() { cuts[s].qa } else { q_end };
        if !continues {
            qs = qs.div_ceil(3) * 3;
        }
        if ends {
            qe = qe / 3 * 3;
        }
        if qe <= qs || d + (qs as i64) < 0 || d + qe as i64 > w.len() as i64 {
            return None;
        }
        let (xs, xe) = ((d + qs as i64) as usize, (d + qe as i64) as usize);
        exons.push((xs, xe));
        match runs.last_mut() {
            Some(run) if continues => run.1.extend_from_slice(&w[xs..xe]),
            _ => runs.push((qs / 3, w[xs..xe].to_vec())),
        }
    }

    let (mut total, mut same, mut residues) = (0i32, 0usize, 0usize);
    let mut translated = Vec::new();
    let mut p_end = 0;
    for (first_residue, bases) in &runs {
        let protein_part = translate(bases, STANDARD_CODE);
        for (t, &aa) in protein_part.iter().enumerate() {
            let j = first_residue + t;
            if j >= n {
                break;
            }
            total += score(protein[j], aa);
            same += usize::from(protein[j] == aa);
            residues += 1;
            if AA_INDEX[aa as usize] != NO_AA {
                translated.push(aa);
            }
        }
        p_end = first_residue + protein_part.len();
    }
    if residues == 0 {
        return None;
    }
    let (mut introns, mut frameshifts) = (0, 0);
    for cut in &cuts {
        match cut.kind {
            // an intron is not charged: it is how a gene is made, and a copy of it without introns must not outscore it
            Kind::Intron => introns += 1,
            Kind::Frameshift => {
                frameshifts += 1;
                total -= FRAMESHIFT;
            }
            Kind::InFrame => total -= GAP_OPEN + (cut.g.abs() / 3) as i32,
        }
    }

    // back to the forward strand of the contig
    let length = seq.len() as i64;
    let mut forward: Vec<(usize, usize)> = exons
        .iter()
        .map(|&(s, e)| {
            let (s, e) = (wlo + s as i64, wlo + e as i64);
            if chain.strand == 0 {
                (s as usize, e as usize)
            } else {
                ((length - e) as usize, (length - s) as usize)
            }
        })
        .collect();
    forward.sort_unstable();
    Some(Alignment {
        contig: chain.contig as usize,
        strand: if chain.strand == 0 { '+' } else { '-' },
        start: forward.first()?.0,
        end: forward.last()?.1,
        exons: forward,
        p_start: runs[0].0,
        p_end,
        score: total,
        identity: same as f64 / residues as f64,
        introns,
        frameshifts,
        translated,
    })
}
