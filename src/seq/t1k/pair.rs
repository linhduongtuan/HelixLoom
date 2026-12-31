//! From the places of each mate to the places of the fragment (`SeqSet::ReadAssignmentToFragmentAssignment`): mates must lie on the same
//! allele on opposite strands, facing each other; only the best fragments are kept.

use super::chain::{cmp_overlap, Overlap};
use super::seqset::SeqSet;
use std::cmp::Ordering;
use std::collections::{HashMap, HashSet};

/// The fragment on an allele: both mates, or the only mate that was found.
#[derive(Clone, Debug)]
pub struct Frag {
    pub match_cnt: i32,
    pub similarity: f64,
    pub seq: i32,
    pub start: i32,
    pub end: i32,
    pub has_mate: bool,
    pub relaxed: i32,
    pub in_intron: bool,
    o1: Overlap,
    o2: Option<Overlap>,
}

fn build(a: Option<&Overlap>, b: Option<&Overlap>) -> Option<Frag> {
    let (o, second) = match (a, b) {
        (Some(o), second) => (o, second),
        (None, Some(o)) => (o, None),
        (None, None) => return None,
    };
    let mut f = Frag {
        match_cnt: o.match_cnt,
        similarity: o.similarity,
        seq: o.seq,
        start: o.seq_start,
        end: o.seq_end,
        has_mate: false,
        relaxed: o.relaxed,
        in_intron: o.in_intron,
        o1: o.clone(),
        o2: None,
    };
    if let Some(o2) = second {
        f.match_cnt += o2.match_cnt;
        f.relaxed += o2.relaxed;
        if o.strand == 1 {
            f.end = o2.seq_end;
        } else {
            f.start = o2.seq_start;
        }
        let clips = 2 * (o.left_clip + o.right_clip + o2.left_clip + o2.right_clip);
        f.similarity = f64::from(f.match_cnt)
            / f64::from(o.read_span() + o2.read_span() + o.seq_span() + o2.seq_span() + clips);
        f.has_mate = true;
        f.in_intron = o.in_intron && o2.in_intron;
        f.o2 = Some(o2.clone());
    }
    Some(f)
}

fn cmp_frag(a: &Frag, b: &Frag) -> Ordering {
    b.match_cnt
        .cmp(&a.match_cnt)
        .then(
            b.similarity
                .partial_cmp(&a.similarity)
                .unwrap_or(Ordering::Equal),
        )
        .then(cmp_overlap(&a.o1, &b.o1))
}

fn intersect(a: &Overlap, b: &Overlap) -> bool {
    a.seq == b.seq
        && ((a.seq_start <= b.seq_start && b.seq_start <= a.seq_end)
            || (b.seq_start <= a.seq_start && a.seq_start <= b.seq_end))
}

impl SeqSet {
    /// The best fragments for a read (`ov2` is `None` for a read without a mate; `Some` of an empty list for a mate that found nothing).
    pub fn fragments(&self, ov1: &[Overlap], ov2: Option<&[Overlap]>) -> Vec<Frag> {
        let mut pairs: Vec<(Option<&Overlap>, Option<&Overlap>)> = Vec::new();
        match ov2 {
            None => pairs.extend(ov1.iter().map(|a| (Some(a), None))),
            Some(b) if ov1.is_empty() || b.is_empty() => {
                pairs.extend(ov1.iter().map(|a| (Some(a), None)));
                pairs.extend(b.iter().map(|x| (None, Some(x))));
            }
            Some(b) => {
                for a in ov1 {
                    for x in b {
                        let facing = if a.strand == 1 {
                            a.seq_start < x.seq_start
                        } else {
                            a.seq_start > x.seq_start
                        };
                        if a.seq == x.seq && a.strand != x.strand && facing {
                            pairs.push((Some(a), Some(x)));
                        }
                    }
                }
            }
        }
        let mut frags: Vec<Frag> = Vec::new();
        let mut at: HashMap<i32, usize> = HashMap::new();
        for f in pairs.into_iter().filter_map(|(a, b)| build(a, b)) {
            match at.get(&f.seq) {
                Some(&x) if cmp_frag(&f, &frags[x]) == Ordering::Less => frags[x] = f,
                Some(_) => {}
                None => {
                    at.insert(f.seq, frags.len());
                    frags.push(f);
                }
            }
        }
        let Some(best) = frags.iter().fold(None::<&Frag>, |b, f| match b {
            Some(x) if (f.match_cnt, f.similarity) <= (x.match_cnt, x.similarity) => b,
            _ => Some(f),
        }) else {
            return Vec::new();
        };
        let (bm, bs, br) = (best.match_cnt, best.similarity, best.relaxed);
        let kept = |f: &Frag| {
            let margin = match &f.o2 {
                Some(o2)
                    if self.relax
                        && intersect(&f.o1, o2)
                        && f.o1.match_cnt < f.o1.relaxed
                        && o2.match_cnt < o2.relaxed =>
                {
                    4
                }
                _ => 2,
            };
            (f.match_cnt == bm && f.similarity == bs)
                || (self.relax && f.match_cnt >= bm - margin && f.relaxed == br)
        };
        let seen: HashSet<i32> = at.keys().copied().collect();
        let mut out: Vec<Frag> = frags.iter().filter(|f| kept(f)).cloned().collect();
        if let Some(b) = ov2 {
            let drop = match out.first() {
                None => false,
                Some(f) if !f.has_mate => out.iter().any(|f| self.dangling_fails(f)),
                Some(rep) => self.truncated_mate(rep, ov1, b, &seen),
            };
            if drop {
                out.clear();
            }
        }
        out
    }

    /// A lone mate is believed only when it is exact, is far from both ends of the allele's span of reads, and reaches the end that its
    /// strand points to.
    fn dangling_fails(&self, f: &Frag) -> bool {
        let clen = self.seqs[f.seq as usize].cons.len() as i32;
        f.similarity < 1.0
            || self.has_separator(f.seq, f.start, f.end)
            || (f.end - f.start + 1) + f.o1.read_span() < 3 * self.hit_len_required as i32
            || (f.o1.strand == 1 && f.end + 100 < clen)
            || (f.o1.strand == -1 && f.start - 100 >= 0)
    }

    /// Would a better place for a mate than the one chosen put its pair past the end of that allele?
    fn truncated_mate(
        &self,
        rep: &Frag,
        ov1: &[Overlap],
        ov2: &[Overlap],
        seen: &HashSet<i32>,
    ) -> bool {
        let Some(r2) = rep.o2.as_ref() else {
            return false;
        };
        let one_side = |list: &[Overlap], mine: &Overlap, other: &Overlap| {
            list.iter().any(|o| {
                let better = o.match_cnt > mine.match_cnt
                    || (o.match_cnt == mine.match_cnt && o.similarity > mine.similarity);
                better
                    && !seen.contains(&o.seq)
                    && (self.truncated_pair(o, mine, other)
                        || o.similarity > other.similarity + 0.1)
            })
        };
        one_side(ov1, &rep.o1, r2) || one_side(ov2, r2, &rep.o1)
    }

    fn truncated_pair(&self, o: &Overlap, c1: &Overlap, c2: &Overlap) -> bool {
        let clen = self.seqs[o.seq as usize].cons.len() as i32;
        if o.strand == 1 {
            let d = c2.seq_end - c1.seq_end;
            clen - 1 < o.seq_end + d || self.has_separator(o.seq, o.seq_end, o.seq_end + d + 1)
        } else {
            let x = o.seq_start - (c1.seq_start - c2.seq_start);
            x < 0 || self.has_separator(o.seq, x - 1, o.seq_start)
        }
    }
}
