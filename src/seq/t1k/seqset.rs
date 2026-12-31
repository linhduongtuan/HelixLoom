//! The reference alleles and what a read does with them: which alleles it fits, and how well (`SeqSet.hpp`).

use super::align::{align, stats, Op, BAND};
use super::chain::{cmp_overlap, hits, overlaps_from_hits, Overlap};
use super::kmer::{nuc, revcom, Index};
use std::collections::HashMap;

/// A reference allele.
pub struct Seq {
    pub name: String,
    pub cons: Vec<u8>,
    /// The length that counts for its abundance: a run of `N` counts once.
    pub eff_len: usize,
    /// How many identical alleles this one stands for.
    pub weight: u32,
    /// -1, the places of an `N`, and the length: a read must not span any of them.
    pub sep: Vec<i32>,
    pub exons: Vec<(i32, i32)>,
    /// How many reads put each base at each place, made when a read first lands on the allele.
    pub pos_weight: Vec<[u32; 4]>,
}

impl Seq {
    fn is_exon(&self, pos: i32) -> bool {
        self.exons.is_empty() || self.exons.iter().any(|&(a, b)| a <= pos && pos <= b)
    }
}

pub struct SeqSet {
    pub k: usize,
    pub radius: i32,
    pub hit_len_required: usize,
    /// Alignments less like the allele than this are dropped (`-s`).
    pub ref_sim: f64,
    /// `--relaxIntronAlign`: differences in an intron do not count.
    pub relax: bool,
    pub seqs: Vec<Seq>,
    index: Index,
    /// False when the alleles have introns (a gap between exons).
    pub rna_data: bool,
}

/// The number of N-runs counted once.
fn effective_len(s: &[u8]) -> usize {
    s.iter()
        .enumerate()
        .filter(|&(i, &c)| c != b'N' || i == 0 || s[i - 1] != b'N')
        .count()
}

/// The k a reference of this total length asks for: the digits of the length in base 4, and one more (at most 32).
pub fn inferred_k(mut total: usize) -> usize {
    let mut digits = 0;
    while total > 0 {
        digits += 1;
        total /= 4;
    }
    (digits + 1).min(32)
}

/// Exons from a header comment that holds only integers: the first (the count) is skipped, the rest are taken in pairs, a start and
/// an end, and a last odd one is left out, as in T1K. A pair that is backwards or negative or too large to add one to is dropped.
pub fn exons_of(comment: &str) -> Vec<(i32, i32)> {
    let nums: Option<Vec<i32>> = comment.split_whitespace().map(|t| t.parse().ok()).collect();
    nums.map_or_else(Vec::new, |v| {
        let (pairs, _) = v.get(1..).unwrap_or_default().as_chunks::<2>();
        pairs
            .iter()
            .map(|&[a, b]| (a, b))
            .filter(|&(a, b)| 0 <= a && a <= b && b < i32::MAX / 2)
            .collect()
    })
}

impl SeqSet {
    pub fn new(k: usize) -> SeqSet {
        SeqSet {
            k,
            radius: 10,
            hit_len_required: 31,
            ref_sim: 0.8,
            relax: false,
            seqs: Vec::new(),
            index: Index::new(k),
            rna_data: true,
        }
    }

    pub fn add(&mut self, name: &str, seq: &[u8], weight: u32, exons: Vec<(i32, i32)>) {
        let cons = super::kmer::clean(seq);
        let mut sep = vec![-1];
        sep.extend(
            cons.iter()
                .enumerate()
                .filter(|&(_, &c)| c == b'N')
                .map(|(i, _)| i as i32),
        );
        sep.push(cons.len() as i32);
        if exons.windows(2).any(|w| w[1].0 > w[0].1 + 1) {
            self.rna_data = false;
        }
        self.index.add(&cons, self.seqs.len() as u32);
        self.seqs.push(Seq {
            name: name.to_string(),
            eff_len: effective_len(&cons),
            cons,
            weight,
            sep,
            exons,
            pos_weight: Vec::new(),
        });
    }

    /// Alleles with the same bases in their exons stand for one another when the alleles have introns: each takes the weight of them all.
    pub fn merge_dna_weights(&mut self) {
        if self.rna_data {
            return;
        }
        let key = |s: &Seq| -> Vec<u8> {
            (0..s.cons.len())
                .filter(|&i| s.is_exon(i as i32))
                .map(|i| s.cons[i])
                .collect()
        };
        let mut total: HashMap<Vec<u8>, u32> = HashMap::new();
        for s in &self.seqs {
            *total.entry(key(s)).or_default() += s.weight;
        }
        for s in &mut self.seqs {
            s.weight = total[&key(s)];
        }
    }

    fn separator_in(&self, s: i32, e: i32, idx: i32) -> bool {
        self.seqs[idx as usize]
            .sep
            .iter()
            .any(|&v| s <= v && v <= e)
    }

    /// Does a stretch of this allele hold an `N`, so that no read can lie over it?
    pub fn has_separator(&self, idx: i32, start: i32, end: i32) -> bool {
        self.separator_in(start, end, idx)
    }

    /// The overlaps of the read with the alleles that are of the same strand as the best, each scored.
    fn candidates(&self, read: &[u8], rc: &[u8]) -> Vec<Overlap> {
        if read.len() < self.k {
            return Vec::new();
        }
        let hs = hits(&self.index, read, rc);
        let mut ov = overlaps_from_hits(&hs, self.k, self.hit_len_required, self.radius);
        let Some(best) = ov.iter().min_by(|a, b| cmp_overlap(a, b)).map(|o| o.strand) else {
            return Vec::new();
        };
        ov.retain(|o| o.strand == best);
        let r = if best == 1 { read } else { rc };
        for o in &mut ov {
            let m = self.score_hits(o, r);
            o.match_cnt = m;
            o.similarity = if !low_complexity(r, o) {
                f64::from(m) / f64::from(o.seq_span() + o.read_span())
            } else {
                0.0
            };
        }
        ov.retain(|o| o.similarity >= self.ref_sim);
        ov
    }

    /// Twice the bases that agree along the hits, the gaps between them aligned.
    fn score_hits(&self, o: &Overlap, r: &[u8]) -> i32 {
        let k = self.k as i32;
        let cons = &self.seqs[o.seq as usize].cons;
        let gap = |b0: i32, b1: i32, a0: i32, a1: i32| -> i32 {
            let ops = align(
                &cons[(b0 + k) as usize..b1 as usize],
                &r[(a0 + k) as usize..a1 as usize],
                BAND,
            );
            2 * stats(&ops).0
        };
        let mut m = 2 * k;
        for w in o.hits.windows(2) {
            let ((a0, b0), (a1, b1)) = (w[0], w[1]);
            let (read_ov, seq_ov) = (a0 + k > a1, b0 + k > b1);
            m += match (read_ov, seq_ov) {
                (true, true) if b1 - a1 == b0 - a0 => 2 * (a1 - a0),
                (true, true) => 2 * (a1 - a0).min(b1 - b0),
                (true, false) => 2 * (a1 - a0),
                (false, true) => 2 * (b1 - b0),
                (false, false) => 2 * k + gap(b0, b1, a0, a1),
            };
        }
        m
    }

    /// Stretch an overlap to both ends of the read as far as the allele goes, aligning the overhangs. A read that runs past an end of
    /// the allele gets credit for the bases past it. `None` if the result is too unlike the allele.
    fn extend(&self, r: &[u8], o: &Overlap) -> Option<Overlap> {
        let cons = &self.seqs[o.seq as usize].cons;
        let len = r.len() as i32;
        let clen = cons.len() as i32;
        let mut l = o.read_start.min(o.seq_start);
        let mut left_clip = (o.read_start - o.seq_start).max(0);
        if let Some(i) = (0..l).find(|&i| cons[(o.seq_start - i - 1) as usize] == b'N') {
            left_clip = l - i;
            l = i;
        }
        let left = align(
            &cons[(o.seq_start - l) as usize..o.seq_start as usize],
            &r[(o.read_start - l) as usize..o.read_start as usize],
            BAND,
        );
        let mut rr = (len - 1 - o.read_end).min(clen - 1 - o.seq_end);
        let mut right_clip = ((len - 1 - o.read_end) - (clen - 1 - o.seq_end)).max(0);
        if let Some(i) = (0..rr).find(|&i| cons[(o.seq_end + 1 + i) as usize] == b'N') {
            right_clip = rr - i;
            rr = i;
        }
        let right = align(
            &cons[(o.seq_end + 1) as usize..(o.seq_end + 1 + rr) as usize],
            &r[(o.read_end + 1) as usize..(o.read_end + 1 + rr) as usize],
            BAND,
        );
        let mut e = Overlap {
            seq: o.seq,
            read_start: o.read_start - l,
            read_end: o.read_end + rr,
            seq_start: o.seq_start - l,
            seq_end: o.seq_end + rr,
            strand: o.strand,
            match_cnt: o.match_cnt + 2 * (stats(&left).0 + stats(&right).0),
            left_clip,
            right_clip,
            ..Overlap::default()
        };
        let spans = e.read_span() + e.seq_span();
        e.similarity = f64::from(e.match_cnt) / f64::from(spans);
        e.relaxed = e.match_cnt;
        if e.similarity < self.ref_sim {
            return None;
        }
        if left_clip > 0 || right_clip > 0 {
            e.match_cnt += 2 * (left_clip + right_clip);
            e.similarity = f64::from(e.match_cnt) / f64::from(spans + 2 * (left_clip + right_clip));
        }
        Some(e)
    }

    /// The alleles a read (`weight` copies of it) fits, each stretched over the whole read.
    pub fn assign_read(&mut self, read: &[u8], weight: u32) -> Vec<Overlap> {
        if read.len() < self.k {
            return Vec::new();
        }
        let rc = revcom(read);
        let cand = self.candidates(read, &rc);
        let Some(first) = cand
            .iter()
            .min_by(|a, b| cmp_overlap(a, b))
            .map(|o| o.strand)
        else {
            return Vec::new();
        };
        let r: &[u8] = if first == 1 { read } else { &rc };
        let mut cand = cand;
        cand.sort_by(cmp_overlap);
        let len = r.len() as i32;
        let (mut only_clip, mut good) = (false, -1);
        let mut ext: Vec<Overlap> = Vec::new();
        for o in &cand {
            if self.separator_in(o.seq_start, o.seq_end, o.seq) {
                continue;
            }
            let need_clip = self.separator_in(
                o.seq_start - o.read_start,
                o.seq_end + (len - o.read_end - 1),
                o.seq,
            );
            if only_clip && o.match_cnt < good && (!need_clip || o.similarity < 0.95) {
                continue;
            }
            match self.extend(r, o) {
                Some(e) => {
                    if !only_clip && (good == -1 || e.match_cnt > good) {
                        good = e.match_cnt;
                    }
                    ext.push(e);
                }
                None => only_clip = true,
            }
        }
        if ext.is_empty() {
            return ext;
        }
        if !self.rna_data {
            let all_intron = ext.iter().all(|e| self.exon_length(e) == 0);
            for e in &mut ext {
                e.in_intron = all_intron;
            }
        }
        let best = ext
            .iter()
            .min_by(|a, b| cmp_overlap(a, b))
            .map_or(0, |b| b.match_cnt);
        for e in &mut ext {
            if e.match_cnt < best - 10 {
                e.relaxed = 0;
                continue;
            }
            let s = e.seq as usize;
            let ops = align(
                &self.seqs[s].cons[e.seq_start as usize..=e.seq_end as usize],
                &r[e.read_start as usize..=e.read_end as usize],
                BAND,
            );
            e.relaxed = if self.relax {
                self.relaxed_count(e, &ops)
            } else {
                e.match_cnt
            };
            self.add_coverage(e, &ops, r, weight);
        }
        if ext.len() > 1000 {
            ext.sort_by(cmp_overlap);
            let floor = ext[0].similarity - 0.1;
            let keep = ext
                .iter()
                .position(|e| e.similarity < floor)
                .unwrap_or(ext.len());
            ext.truncate(keep);
        }
        ext
    }

    fn exon_length(&self, o: &Overlap) -> i32 {
        let s = &self.seqs[o.seq as usize];
        if s.exons.is_empty() {
            return o.seq_span();
        }
        s.exons
            .iter()
            .take_while(|&&(a, _)| a <= o.seq_end)
            .map(|&(a, b)| (o.seq_end.min(b) - o.seq_start.max(a) + 1).max(0))
            .sum()
    }

    /// Twice the columns that agree, a column in an intron counted as agreeing whatever it is.
    fn relaxed_count(&self, o: &Overlap, ops: &[Op]) -> i32 {
        let s = &self.seqs[o.seq as usize];
        let mut pos = o.seq_start;
        let mut count = 0;
        for &op in ops {
            if !s.is_exon(pos) || op == Op::Match {
                count += 1;
            }
            if op != Op::Insert {
                pos += 1;
            }
        }
        2 * count
    }

    fn add_coverage(&mut self, o: &Overlap, ops: &[Op], r: &[u8], weight: u32) {
        let s = &mut self.seqs[o.seq as usize];
        if s.pos_weight.is_empty() {
            s.pos_weight = vec![[0; 4]; s.cons.len()];
        }
        let (mut rp, mut sp) = (o.read_start as usize, o.seq_start as usize);
        for &op in ops {
            if op == Op::Match && r[rp] != b'N' {
                s.pos_weight[sp][nuc(r[rp]) as usize] += weight;
            }
            if op != Op::Delete {
                rp += 1;
            }
            if op != Op::Insert {
                sp += 1;
            }
        }
    }

    /// How many bases of the exons are read far less than the middle of them (a base is "missing" below `ratio` of the median, at
    /// least 1).
    pub fn missing_coverage(&self, idx: usize, ratio: f64) -> i32 {
        let s = &self.seqs[idx];
        let mut vals: Vec<u32> = (0..s.cons.len())
            .filter(|&i| s.is_exon(i as i32) && s.cons[i] != b'N')
            .map(|i| {
                s.pos_weight
                    .get(i)
                    .map_or(0, |w| w[nuc(s.cons[i]) as usize])
            })
            .collect();
        if vals.is_empty() {
            return 0;
        }
        vals.sort_unstable();
        let cutoff = (f64::from(vals[vals.len() / 2]) * ratio).max(1.0);
        vals.iter().take_while(|&&v| f64::from(v) < cutoff).count() as i32
    }

    /// Is there a place for the read in the set at all (the test the extractor makes)?
    pub fn has_hit(&self, read: &[u8]) -> bool {
        if read.len() < self.k {
            return false;
        }
        let rc = revcom(read);
        let hs = hits(&self.index, read, &rc);
        let mut buckets: HashMap<(i8, u32), Vec<super::chain::Hit>> = HashMap::new();
        for h in &hs {
            buckets.entry((h.strand, h.idx)).or_default().push(*h);
        }
        let mut keys: Vec<_> = buckets.keys().copied().collect();
        keys.sort_by_key(|&(s, i)| (s == 1, i));
        let mut best: Option<(i8, u32)> = None;
        for key in keys {
            if best.is_none_or(|b| buckets[&key].len() > buckets[&b].len()) {
                best = Some(key);
            }
        }
        let Some(best) = best else { return false };
        if self.k * buckets[&best].len() < self.hit_len_required {
            return false;
        }
        let allowed = ((read.len() as f64 * (1.0 - self.ref_sim)) as usize * self.k) as i32;
        overlaps_from_hits(&buckets[&best], self.k, self.hit_len_required, self.radius)
            .iter()
            .any(|o| read.len() as i32 - o.match_cnt / 2 <= allowed)
    }
}

/// A stretch of the read that is almost all of one or two kinds of base.
fn low_complexity(r: &[u8], o: &Overlap) -> bool {
    let mut count = [0usize; 4];
    for &c in &r[o.read_start as usize..=o.read_end as usize] {
        if c != b'N' {
            count[nuc(c) as usize] += 1;
        }
    }
    let low: Vec<usize> = count.iter().copied().filter(|&c| c <= 2).collect();
    low.iter().sum::<usize>() * 7 < o.read_span() as usize && low.len() >= 2
}
