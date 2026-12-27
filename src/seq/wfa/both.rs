//! BiWFA. A search from the start and one from the end (the same step on the sequences turned round) take turns, each keeping the last
//! few wavefronts only. Where the two meet, an alignment of least cost passes; the two halves on either side of that place are aligned the
//! same way, until a piece is small enough for `plain`.

use super::wave::{Part, Piece, Wave};
use super::{plain, push, Limits, Penalties, Run};

pub(super) fn too_dear(limits: &Limits) -> String {
    format!(
        "the alignment costs more than {} (--max-cost): the sequences differ too much, or are too long for as many differences",
        limits.max_cost
    )
}

pub(super) fn too_big(limits: &Limits) -> String {
    format!(
        "the alignment would take more than {} MB of memory: lower the penalties or --max-cost",
        limits.max_bytes >> 20
    )
}

/// One of the two searches.
struct Side<'a> {
    piece: Piece<'a>,
    /// The wavefront of cost `s` is at `s` modulo the length, which holds all that a step looks back to.
    ring: Vec<Option<Wave>>,
    cost: usize,
    /// The farthest antidiagonal reached at any cost.
    reach: i64,
    scratch: Vec<i32>,
}

impl<'a> Side<'a> {
    fn new(piece: Piece<'a>, begin: Part) -> Self {
        let (mismatch, open, _) = piece.steps();
        let mut ring: Vec<Option<Wave>> = (0..=mismatch.max(open)).map(|_| None).collect();
        let first = piece.first(begin);
        let reach = first.reach;
        ring[0] = Some(first);
        Side {
            piece,
            ring,
            cost: 0,
            reach,
            scratch: Vec::new(),
        }
    }

    fn at(&self, s: usize) -> Option<&Wave> {
        self.ring[s % self.ring.len()].as_ref()
    }

    /// Computes the next cost, and counts the memory of what comes and what goes into `bytes`.
    fn step(&mut self, bytes: &mut usize) {
        self.cost += 1;
        let ring = &self.ring;
        let before = |s: usize| ring[s % ring.len()].as_ref();
        let wave = self.piece.next(self.cost, before, &mut self.scratch);
        self.reach = self.reach.max(wave.as_ref().map_or(0, |w| w.reach));
        *bytes += wave.as_ref().map_or(0, Wave::bytes);
        let slot = self.cost % self.ring.len();
        let old = std::mem::replace(&mut self.ring[slot], wave);
        *bytes = bytes.saturating_sub(old.map_or(0, |w| w.bytes()));
    }
}

/// Where the two searches met.
#[derive(Clone, Copy)]
struct Meeting {
    /// What the alignment through here costs, less the opening of a gap in which the whole piece ends (the same for every place).
    cost: i64,
    /// The diagonal and offset of the forward search, and how the first half ends and the second begins.
    k: i32,
    h: i32,
    part: Part,
    forward_cost: usize,
    reverse_cost: usize,
}

/// Looks for a diagonal where a forward wavefront and a reverse one cover the whole of the text between them, and keeps the place in
/// `best` when the pair costs less than `bound`.
fn meet(
    forward: (&Side, usize),
    reverse: (&Side, usize),
    bound: &mut i64,
    best: &mut Option<Meeting>,
) {
    let piece = &forward.0.piece;
    let (Some(f), Some(r)) = (forward.0.at(forward.1), reverse.0.at(reverse.1)) else {
        return;
    };
    let (_, tlen) = piece.lengths();
    let last = piece.last_diagonal();
    let open = i64::from(piece.penalties.gap_open);
    // two halves of one gap have both paid for opening it
    for (part, twice) in [(Part::D, open), (Part::I, open), (Part::M, 0)] {
        let cost = (forward.1 + reverse.1) as i64 - twice;
        if cost >= *bound {
            continue;
        }
        let (lo, hi) = (f.lo.max(last - r.hi()), f.hi().min(last - r.lo));
        let found = (lo..=hi).find(|&k| {
            let (a, b) = (f.get(part, k), r.get(part, last - k));
            a >= 0 && b >= 0 && a + b >= tlen
        });
        if let Some(k) = found {
            *bound = cost;
            *best = Some(Meeting {
                cost,
                k,
                h: f.get(part, k),
                part,
                forward_cost: forward.1,
                reverse_cost: reverse.1,
            });
        }
    }
}

/// The place where an alignment of least cost passes, for a piece that starts in `begin` and ends in `end`.
fn find_meeting(
    piece: Piece,
    turned: Piece,
    (begin, end): (Part, Part),
    limits: &Limits,
) -> Result<Meeting, String> {
    let mut forward = Side::new(piece, begin);
    let mut reverse = Side::new(turned, end);
    let window = forward.ring.len() - 1;
    let open = i64::from(piece.penalties.gap_open);
    // the antidiagonals of two places that meet add up to this at the least
    let (plen, tlen) = piece.lengths();
    let across = i64::from(plen) + i64::from(tlen) - 1;
    let mut bytes = 0;
    let mut bound = limits.max_cost as i64 + 1;
    let mut best = None;
    meet((&forward, 0), (&reverse, 0), &mut bound, &mut best);
    let mut forwards = true;
    loop {
        let (mine, other) = match forwards {
            true => (&mut forward, &reverse),
            false => (&mut reverse, &forward),
        };
        // no pair from here on can cost less than this
        let oldest = other.cost.saturating_sub(window);
        if (mine.cost + 1 + oldest) as i64 - open >= bound {
            break;
        }
        mine.step(&mut bytes);
        if bytes > limits.max_bytes {
            return Err(too_big(limits));
        }
        // nothing to look for while the two are far apart, or at a cost that no alignment has
        if mine.at(mine.cost).is_some() && mine.reach + other.reach >= across {
            let s = mine.cost;
            for before in (oldest..=other.cost).rev() {
                match forwards {
                    true => meet((mine, s), (other, before), &mut bound, &mut best),
                    false => meet((other, before), (mine, s), &mut bound, &mut best),
                }
            }
        }
        forwards = !forwards;
    }
    best.ok_or_else(|| too_dear(limits))
}

/// The two sequences, as they are and turned round.
struct Search<'a> {
    pattern: &'a [u8],
    text: &'a [u8],
    turned_pattern: Vec<u8>,
    turned_text: Vec<u8>,
    penalties: Penalties,
    limits: Limits,
}

impl Search<'_> {
    /// Aligns `pattern[p]` with `text[t]`, adds the columns to `cigar` and returns the cost. `known` is what the piece is expected to
    /// cost.
    fn solve(
        &self,
        p: std::ops::Range<usize>,
        t: std::ops::Range<usize>,
        parts: (Part, Part),
        known: usize,
        cigar: &mut Vec<Run>,
    ) -> Result<usize, String> {
        let piece = Piece {
            pattern: &self.pattern[p.clone()],
            text: &self.text[t.clone()],
            penalties: self.penalties,
        };
        let (plen, tlen) = (p.len(), t.len());
        if plen == 0 || tlen == 0 {
            // one gap, whose cost matters only when it is the whole alignment
            push(cigar, b'I', tlen);
            push(cigar, b'D', plen);
            let (_, open, extend) = piece.steps();
            return Ok(match plen + tlen {
                0 => 0,
                n => open + (n - 1) * extend,
            });
        }
        let small = known <= self.limits.base_cost || plen.max(tlen) <= self.limits.base_length;
        if small {
            return plain::align(&piece, parts.0, parts.1, &self.limits, cigar);
        }
        let turned = Piece {
            pattern: &self.turned_pattern[self.pattern.len() - p.end..][..plen],
            text: &self.turned_text[self.text.len() - t.end..][..tlen],
            penalties: self.penalties,
        };
        let at = find_meeting(piece, turned, parts, &self.limits)?;
        let (v, h) = ((at.h - at.k) as usize, at.h as usize);
        // a place at either corner would leave a half as large as the whole
        if (v, h) == (0, 0) || (v, h) == (plen, tlen) {
            return plain::align(&piece, parts.0, parts.1, &self.limits, cigar);
        }
        let (mid_p, mid_t) = (p.start + v, t.start + h);
        self.solve(
            p.start..mid_p,
            t.start..mid_t,
            (parts.0, at.part),
            at.forward_cost,
            cigar,
        )?;
        self.solve(
            mid_p..p.end,
            mid_t..t.end,
            (at.part, parts.1),
            at.reverse_cost,
            cigar,
        )?;
        // below nothing only for a piece that ends in a gap, whose cost nobody reads
        Ok(usize::try_from(at.cost).unwrap_or(0))
    }
}

/// The whole alignment: see `super::align`, which has checked the penalties and the lengths.
pub(super) fn align(
    pattern: &[u8],
    text: &[u8],
    penalties: &Penalties,
    limits: &Limits,
    cigar: &mut Vec<Run>,
) -> Result<usize, String> {
    let search = Search {
        pattern,
        text,
        turned_pattern: pattern.iter().rev().copied().collect(),
        turned_text: text.iter().rev().copied().collect(),
        penalties: *penalties,
        limits: *limits,
    };
    let whole = (0..pattern.len(), 0..text.len());
    let cost = search.solve(whole.0, whole.1, (Part::M, Part::M), usize::MAX, cigar)?;
    if cost > limits.max_cost {
        return Err(too_dear(limits));
    }
    Ok(cost)
}
