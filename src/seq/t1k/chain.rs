//! From a read to the places it may belong: the k-mers of the read that the index holds (`hits`), the hits that line up on one
//! diagonal band and keep their order (`overlaps_from_hits`), after `SeqSet::GetHitsFromRead` and `GetOverlapsFromHits`.

use super::kmer::{Index, Kmer};
use std::cmp::Ordering;
use std::collections::HashMap;

/// A k-mer of the read found in sequence `idx` (`strand` 1 for the read as it is, -1 for its reverse complement, and the offset of
/// the read is then in the reverse complement).
#[derive(Clone, Copy, Debug)]
pub struct Hit {
    pub idx: u32,
    pub read_off: i32,
    pub seq_off: i32,
    pub strand: i8,
}

/// A stretch of the read that lies on a stretch of a reference sequence.
#[derive(Clone, Debug, Default)]
pub struct Overlap {
    pub seq: i32,
    pub read_start: i32,
    pub read_end: i32,
    pub seq_start: i32,
    pub seq_end: i32,
    pub strand: i8,
    /// Twice the bases that agree.
    pub match_cnt: i32,
    pub similarity: f64,
    pub left_clip: i32,
    pub right_clip: i32,
    pub relaxed: i32,
    pub in_intron: bool,
    /// The (read, sequence) offsets of the k-mers that gave it; empty once extended.
    pub hits: Vec<(i32, i32)>,
}

impl Overlap {
    pub fn read_span(&self) -> i32 {
        self.read_end - self.read_start + 1
    }

    pub fn seq_span(&self) -> i32 {
        self.seq_end - self.seq_start + 1
    }
}

/// `Less` when `a` is the better: more matches, then higher similarity, then the longer read span, then the lower sequence, strand,
/// and coordinates.
pub fn cmp_overlap(a: &Overlap, b: &Overlap) -> Ordering {
    b.match_cnt
        .cmp(&a.match_cnt)
        .then(
            b.similarity
                .partial_cmp(&a.similarity)
                .unwrap_or(Ordering::Equal),
        )
        .then((b.read_end - b.read_start).cmp(&(a.read_end - a.read_start)))
        .then(a.seq.cmp(&b.seq))
        .then(a.strand.cmp(&b.strand))
        .then(a.read_start.cmp(&b.read_start))
        .then(a.read_end.cmp(&b.read_end))
        .then(a.seq_start.cmp(&b.seq_start))
        .then(a.seq_end.cmp(&b.seq_end))
}

/// The hits of the read (`strand` 1) and of its reverse complement (`strand` -1), sorted by strand, sequence, read offset, offset.
/// A k-mer that the index holds in 100 places or more is skipped, up to `k / 2` windows in a row, unless it is the first or last.
pub fn hits(index: &Index, read: &[u8], rc: &[u8]) -> Vec<Hit> {
    let mut out = Vec::new();
    for (s, strand) in [(read, 1i8), (rc, -1i8)] {
        hits_of(index, s, strand, &mut out);
    }
    out.sort_by_key(|h| (h.strand, h.idx, h.read_off, h.seq_off));
    out
}

fn hits_of(index: &Index, s: &[u8], strand: i8, out: &mut Vec<Hit>) {
    let k = index.k;
    if s.len() < k {
        return;
    }
    let skip_limit = k / 2;
    let mut skipped = 0;
    let mut km = Kmer::new(k);
    for &c in &s[..k - 1] {
        km.append(c);
    }
    let mut prev = None;
    for i in k - 1..s.len() {
        km.append(s[i]);
        if i == k - 1 || prev != Some(km.code) {
            let list = if km.valid() { index.get(km.code) } else { &[] };
            if list.len() >= 100 && i != k - 1 && i != s.len() - 1 && skipped < skip_limit {
                skipped += 1;
                continue;
            }
            skipped = 0;
            for &(idx, off) in list {
                out.push(Hit {
                    idx,
                    read_off: (i + 1 - k) as i32,
                    seq_off: off as i32,
                    strand,
                });
            }
        }
        prev = Some(km.code);
    }
}

/// The longest run of increasing `a`, taken in the order of the list.
fn longest_increasing(v: &[(i32, i32)]) -> Vec<(i32, i32)> {
    let mut tails: Vec<usize> = Vec::new();
    let mut prev = vec![usize::MAX; v.len()];
    for i in 0..v.len() {
        let pos = tails.partition_point(|&t| v[t].0 < v[i].0);
        if pos > 0 {
            prev[i] = tails[pos - 1];
        }
        if pos == tails.len() {
            tails.push(i);
        } else {
            tails[pos] = i;
        }
    }
    let mut out = Vec::new();
    let mut at = tails.last().copied().unwrap_or(usize::MAX);
    while at != usize::MAX {
        out.push(v[at]);
        at = prev[at];
    }
    out.reverse();
    out
}

/// The bases the k-mers cover: k-mers whose offsets are less than `k` apart count once where they overlap.
fn covered(offsets: impl Iterator<Item = i32>, k: i32) -> i32 {
    let (mut total, mut start, mut prev) = (0, 0, None);
    for o in offsets {
        match prev {
            None => start = o,
            Some(p) if o - p > k - 1 => {
                total += p - start + k;
                start = o;
            }
            Some(_) => {}
        }
        prev = Some(o);
    }
    total + prev.map_or(0, |p| p - start + k)
}

/// Candidate overlaps from hits already sorted as `hits` sorts them. Every sequence is a reference, so hits within `radius` of one
/// another's diagonal belong together. Needs at least 3 hits and `hit_len` bases covered on the read and on the sequence.
pub fn overlaps_from_hits(hits: &[Hit], k: usize, hit_len: usize, radius: i32) -> Vec<Overlap> {
    let mut out = Vec::new();
    let mut s = 0;
    while s < hits.len() {
        let mut e = s + 1;
        while e < hits.len() && hits[e].strand == hits[s].strand && hits[e].idx == hits[s].idx {
            e += 1;
        }
        if e - s >= 3 {
            group(&hits[s..e], k, hit_len, radius, &mut out);
        }
        s = e;
    }
    out
}

fn group(g: &[Hit], k: usize, hit_len: usize, radius: i32, out: &mut Vec<Overlap>) {
    // (read offset, sequence offset, diagonal)
    let mut t: Vec<(i32, i32, i32)> = g
        .iter()
        .map(|h| (h.read_off, h.seq_off, h.read_off - h.seq_off))
        .collect();
    t.sort_by_key(|&(a, b, c)| (c, b, a));
    let mut s = 0;
    while s < t.len() {
        let mut e = s + 1;
        while e < t.len() && (t[e].2 - t[e - 1].2).abs() <= radius {
            e += 1;
        }
        if e - s >= 3 && (e - s) * k >= hit_len {
            if let Some(o) = cluster(&t[s..e], g[0], k, hit_len, radius) {
                out.push(o);
            }
        }
        s = e;
    }
}

fn cluster(
    c: &[(i32, i32, i32)],
    first: Hit,
    k: usize,
    hit_len: usize,
    radius: i32,
) -> Option<Overlap> {
    // The diagonal that most hits lie on (the first, among equals).
    let mut counts: Vec<(i32, usize)> = Vec::new();
    for &(_, _, d) in c {
        match counts.last_mut() {
            Some((x, n)) if *x == d => *n += 1,
            _ => counts.push((d, 1)),
        }
    }
    let dominant = counts
        .iter()
        .fold(
            (0, 0),
            |best, &(d, n)| if n > best.1 { (d, n) } else { best },
        )
        .0;
    // For each read offset keep the hits nearest the dominant diagonal.
    let mut nearest: HashMap<i32, i32> = HashMap::new();
    for &(a, b, _) in c {
        let d = (a - b - dominant).abs();
        nearest
            .entry(a)
            .and_modify(|x| *x = (*x).min(d))
            .or_insert(d);
    }
    let mut pairs: Vec<(i32, i32)> = c
        .iter()
        .filter(|&&(a, b, _)| radius == 0 || (a - b - dominant).abs() == nearest[&a])
        .map(|&(a, b, _)| (a, b))
        .collect();
    pairs.sort_by_key(|&(a, b)| (b, a));
    let mut lis = longest_increasing(&pairs);
    lis.dedup_by_key(|p| p.1);
    if lis.len() * k < hit_len {
        return None;
    }
    let ki = k as i32;
    let on_read = covered(lis.iter().map(|p| p.0), ki);
    let on_seq = covered(lis.iter().map(|p| p.1), ki);
    if (on_read as usize) < hit_len || (on_seq as usize) < hit_len {
        return None;
    }
    let (f, l) = (lis[0], lis[lis.len() - 1]);
    Some(Overlap {
        seq: first.idx as i32,
        read_start: f.0,
        read_end: l.0 + ki - 1,
        seq_start: f.1,
        seq_end: l.1 + ki - 1,
        strand: first.strand,
        match_cnt: 2 * on_read,
        hits: lis,
        ..Overlap::default()
    })
}
