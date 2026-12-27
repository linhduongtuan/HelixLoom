//! Choosing reads and the parts of reads (`hit.c` and `ma_hit2arc` of `miniasm.h`). All places are worked out in signed 64 bits.

use super::input::Hit;
use super::Options;

/// An arc of the string graph: after `len` bases of vertex `from`, vertex `to` begins; they share `overlap` bases of `from`. A vertex is
/// `read << 1 | strand`, strand 1 being the reverse complement.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Arc {
    pub from: u32,
    pub to: u32,
    pub len: u32,
    pub overlap: u32,
    pub removed: bool,
}

impl Arc {
    pub fn new(from: u32, to: u32, len: u32, overlap: u32) -> Arc {
        Arc {
            from,
            to,
            len,
            overlap,
            removed: false,
        }
    }
}

/// What an overlap says about its two reads.
#[derive(Debug, PartialEq)]
pub enum Kind {
    /// It stops short of an end on both reads: a repeat, or chance.
    Internal,
    QueryContained,
    TargetContained,
    /// An overlap of ends, too short to use.
    Short,
    Arc(Arc),
}

pub fn classify(
    h: &Hit,
    qlen: u32,
    tlen: u32,
    max_hang: i64,
    int_frac: f32,
    min_overlap: i64,
) -> Kind {
    let (qlen, qs, qe) = (i64::from(qlen), i64::from(h.qs), i64::from(h.qe));
    let (tlen, ts, te) = (i64::from(tlen), i64::from(h.ts), i64::from(h.te));
    // the unmatched ends of the target, in the query's direction
    let (left, right) = if h.rev {
        (tlen - te, ts)
    } else {
        (ts, tlen - te)
    };
    // the bases that should have matched and did not
    let (ext5, ext3) = (qs.min(left), (qlen - qe).min(right));
    let span = qe - qs;
    if ext5 > max_hang || ext3 > max_hang || (span as f32) < (span + ext5 + ext3) as f32 * int_frac
    {
        return Kind::Internal;
    }
    if qs <= left && qlen - qe <= right {
        return Kind::QueryContained;
    }
    if qs >= left && qlen - qe >= right {
        return Kind::TargetContained;
    }
    let (qstrand, tstrand, len) = if qs > left {
        (0, u32::from(h.rev), qs - left)
    } else {
        (1, u32::from(!h.rev), (qlen - qe) - right)
    };
    if span + ext5 + ext3 < min_overlap || te - ts + ext5 + ext3 < min_overlap {
        return Kind::Short;
    }
    Kind::Arc(Arc::new(
        h.q << 1 | qstrand,
        h.t << 1 | tstrand,
        len as u32,
        (qlen - len) as u32,
    ))
}

/// The part of a read that is kept, on the read itself; after this the places of hits are counted from `start`.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Region {
    pub start: u32,
    pub end: u32,
    pub dropped: bool,
}

impl Region {
    pub fn len(&self) -> u32 {
        self.end - self.start
    }
}

/// For each read that is the query of a hit, the longest stretch that at least `min_cover` hits cover, each hit shortened by `clip` at
/// both ends; the `clip` is given back to the stretch (`ma_hit_sub`). A read with no such stretch is dropped.
pub fn regions(
    hits: &[Hit],
    reads: usize,
    min_cover: u32,
    min_identity: f32,
    clip: u32,
) -> Vec<Region> {
    let mut out = vec![Region::default(); reads];
    // (place, is an end): where one hit ends and another begins, the beginning comes first and the cover does not break
    let mut ends: Vec<(u32, bool)> = Vec::new();
    for of_one in hits.chunk_by(|a, b| a.q == b.q) {
        let read = of_one[0].q;
        ends.clear();
        for h in of_one {
            if h.t == read || (h.matches as f32) < h.block as f32 * min_identity {
                continue;
            }
            let (start, end) = (h.qs + clip, h.qe.saturating_sub(clip));
            if end > start {
                ends.extend([(start, false), (end, true)]);
            }
        }
        ends.sort_unstable();
        let (mut depth, mut since, mut best) = (0u32, 0, (0, 0));
        for &(place, is_end) in &ends {
            let before = depth;
            depth = if is_end { depth - 1 } else { depth + 1 };
            if before < min_cover && depth >= min_cover {
                since = place;
            } else if before >= min_cover && depth < min_cover && place - since > best.1 - best.0 {
                best = (since, place);
            }
        }
        out[read as usize] = if best.1 > best.0 {
            Region {
                start: best.0 - clip,
                end: best.1 + clip,
                dropped: false,
            }
        } else {
            Region {
                dropped: true,
                ..Region::default()
            }
        };
    }
    out
}

/// Cuts every hit to the kept parts of its two reads, taking off one what it takes off the other, and drops those that are left with
/// under `min_span` bases (`ma_hit_cut`).
pub fn cut(hits: &mut Vec<Hit>, kept: &[Region], min_span: u32) {
    hits.retain_mut(|h| {
        let (q, t) = (kept[h.q as usize], kept[h.t as usize]);
        if q.dropped || t.dropped {
            return false;
        }
        let (qs, qe) = (i64::from(h.qs), i64::from(h.qe));
        let (ts, te) = (i64::from(h.ts), i64::from(h.te));
        let (rqs, rqe) = (i64::from(q.start), i64::from(q.end));
        let (rts, rte) = (i64::from(t.start), i64::from(t.end));
        // what the other read's kept part takes off, which is at the other end on the other strand
        let (before_t, after_t) = ((rts - ts).max(0), (te - rte).max(0));
        let (before_q, after_q) = ((rqs - qs).max(0), (qe - rqe).max(0));
        let (a, b, c, d) = if h.rev {
            (qs + after_t, qe - before_t, ts + after_q, te - before_q)
        } else {
            (qs + before_t, qe - after_t, ts + before_q, te - after_q)
        };
        let (qs, qe) = (a.max(rqs) - rqs, b.min(rqe) - rqs);
        let (ts, te) = (c.max(rts) - rts, d.min(rte) - rts);
        let span = i64::from(min_span);
        if qe - qs < span || te - ts < span {
            return false;
        }
        // all four are inside the parts, which are inside the reads
        (h.qs, h.qe, h.ts, h.te) = (qs as u32, qe as u32, ts as u32, te as u32);
        true
    });
}

/// Keeps the hits that are overlaps of ends or containments under lenient limits, and says the rough cover that is left
/// (`ma_hit_flt`).
pub fn filter(hits: &mut Vec<Hit>, kept: &[Region], max_hang: i64, min_overlap: i64) -> f64 {
    let mut covered = 0u64;
    hits.retain(|h| {
        let (q, t) = (kept[h.q as usize], kept[h.t as usize]);
        if q.dropped || t.dropped {
            return false;
        }
        let share = match classify(h, q.len(), t.len(), max_hang, 0.5, min_overlap) {
            Kind::Arc(a) => a.len,
            Kind::QueryContained => q.len(),
            Kind::TargetContained => t.len(),
            Kind::Internal | Kind::Short => return false,
        };
        covered += u64::from(share);
        true
    });
    let bases: u64 = hits
        .chunk_by(|a, b| a.q == b.q)
        .map(|of_one| u64::from(kept[of_one[0].q as usize].len()))
        .sum();
    covered as f64 / bases.max(1) as f64
}

/// The parts of the second pass, which are inside those of the first, as parts of the reads (`ma_sub_merge`).
pub fn merge(first: &mut [Region], second: &[Region]) {
    for (a, b) in first.iter_mut().zip(second) {
        a.end = a.start + b.end;
        a.start += b.start;
    }
}

/// Drops the reads that lie inside another and those that no hit names, and the hits of both (`ma_hit_contained`).
pub fn remove_contained(hits: &mut Vec<Hit>, kept: &mut [Region], o: &Options) {
    let mut named = vec![false; kept.len()];
    let mut inside = vec![false; kept.len()];
    for h in hits.iter() {
        let (q, t) = (h.q as usize, h.t as usize);
        (named[q], named[t]) = (true, true);
        match classify(
            h,
            kept[q].len(),
            kept[t].len(),
            i64::from(o.max_hang),
            o.int_frac,
            i64::from(o.min_overlap()),
        ) {
            Kind::QueryContained => inside[q] = true,
            Kind::TargetContained => inside[t] = true,
            _ => {}
        }
    }
    for (i, region) in kept.iter_mut().enumerate() {
        region.dropped |= inside[i] || !named[i];
    }
    hits.retain(|h| !kept[h.q as usize].dropped && !kept[h.t as usize].dropped);
}

/// The two passes of `main.c`. `None` when neither ran: the reads are then whole, and are written without their parts.
pub fn choose(
    hits: &mut Vec<Hit>,
    reads: usize,
    o: &Options,
    notes: &mut Vec<String>,
) -> Option<Vec<Region>> {
    let mut kept = None;
    if !o.skip_first && o.stage >= 2 {
        let first = regions(hits, reads, o.min_cover, o.min_identity, 0);
        cut(hits, &first, o.min_span);
        if o.stage >= 3 {
            // miniasm's lenient limits here: one and a half times the hang, half the overlap
            let hang = (f64::from(o.max_hang) * 1.5) as i64;
            let overlap = i64::from(o.min_overlap()) / 2;
            let cover = filter(hits, &first, hang, overlap);
            notes.push(format!(
                "First pass: {} overlaps left; rough cover {cover:.1}.",
                hits.len()
            ));
        }
        kept = Some(first);
    }
    if !o.skip_second && o.stage >= 4 {
        let second = regions(hits, reads, o.min_cover, o.min_identity, o.min_span / 2);
        cut(hits, &second, o.min_span);
        let mut parts = match kept.take() {
            Some(mut first) => {
                merge(&mut first, &second);
                first
            }
            None => second,
        };
        if o.stage >= 5 {
            remove_contained(hits, &mut parts, o);
            let left = parts.iter().filter(|r| !r.dropped).count();
            notes.push(format!(
                "Second pass: {left} reads are not inside another, with {} overlaps between them.",
                hits.len()
            ));
        }
        kept = Some(parts);
    }
    kept
}
