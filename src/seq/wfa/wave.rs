//! The places that the alignments of one cost reach. A place is `v` bases of the pattern and `h` of the text; its diagonal is `k = h - v`
//! and its offset is `h`. For each diagonal a wavefront holds the farthest offset of an alignment that ends in each of three ways.

use super::Penalties;

/// The offset of no place. It is so far below zero that the ones added to it from cost to cost never bring it to zero.
pub(super) const NONE: i32 = i32::MIN / 2;

/// How an alignment ends: in any column (`M`, the best of all three), in a letter of the text alone (`I`) or of the pattern alone (`D`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Part {
    M,
    I,
    D,
}

/// The offsets of one cost, for the diagonals `lo` to `hi()`.
pub(super) struct Wave {
    pub lo: i32,
    /// In the order of `Part`.
    parts: [Vec<i32>; 3],
    /// The farthest antidiagonal `v + h` of its places.
    pub reach: i64,
}

impl Wave {
    pub fn hi(&self) -> i32 {
        self.lo + self.parts[0].len() as i32 - 1
    }

    pub fn get(&self, part: Part, k: i32) -> i32 {
        let at = usize::try_from(k - self.lo).ok();
        let found = at.and_then(|at| self.parts[part as usize].get(at));
        found.copied().unwrap_or(NONE)
    }

    pub fn bytes(&self) -> usize {
        3 * 4 * self.parts[0].len()
    }

    /// Lays the offsets of a part for the diagonals `from` on into `out`, with `NONE` where there is none.
    fn spread(wave: Option<&Wave>, part: Part, from: i32, out: &mut [i32]) {
        out.fill(NONE);
        if let Some(w) = wave {
            let first = from.max(w.lo);
            let after = (from + out.len() as i32).min(w.hi() + 1);
            if first < after {
                let len = (after - first) as usize;
                out[(first - from) as usize..][..len]
                    .copy_from_slice(&w.parts[part as usize][(first - w.lo) as usize..][..len]);
            }
        }
    }
}

/// How many bytes the two begin with alike, eight compared at a time.
fn alike(a: &[u8], b: &[u8]) -> usize {
    let mut n = 0;
    while let (Some(x), Some(y)) = (a[n..].first_chunk(), b[n..].first_chunk()) {
        let differing = u64::from_le_bytes(*x) ^ u64::from_le_bytes(*y);
        if differing != 0 {
            return n + differing.trailing_zeros() as usize / 8;
        }
        n += 8;
    }
    n + a[n..]
        .iter()
        .zip(&b[n..])
        .take_while(|(x, y)| x == y)
        .count()
}

/// Two sequences to be aligned and what that costs. Neither is longer than `MAX_LENGTH`.
#[derive(Clone, Copy)]
pub(super) struct Piece<'a> {
    pub pattern: &'a [u8],
    pub text: &'a [u8],
    pub penalties: Penalties,
}

impl Piece<'_> {
    /// Bases of the pattern and of the text.
    pub fn lengths(&self) -> (i32, i32) {
        (self.pattern.len() as i32, self.text.len() as i32)
    }

    /// The diagonal of the end.
    pub fn last_diagonal(&self) -> i32 {
        let (plen, tlen) = self.lengths();
        tlen - plen
    }

    /// The costs that a step looks back: a mismatch, the first base of a gap, a further base.
    pub fn steps(&self) -> (usize, usize, usize) {
        let p = &self.penalties;
        let extend = p.gap_extend as usize;
        (p.mismatch as usize, p.gap_open as usize + extend, extend)
    }

    /// The wavefront of cost 0: nothing aligned yet. A piece that starts inside a gap (`I` or `D`, its opening already paid) has
    /// only that part, so that the gap is what goes on.
    pub fn first(&self, begin: Part) -> Wave {
        let at = |part| vec![if part == begin { 0 } else { NONE }];
        let mut wave = Wave {
            lo: 0,
            parts: [at(Part::M), at(Part::I), at(Part::D)],
            reach: 0,
        };
        self.extend(&mut wave);
        wave
    }

    /// Goes on along each diagonal while the letters match, which costs nothing.
    fn extend(&self, wave: &mut Wave) {
        let lo = wave.lo;
        for (j, h) in wave.parts[Part::M as usize].iter_mut().enumerate() {
            if *h >= 0 {
                let k = lo + j as i32;
                let v = (*h - k) as usize;
                *h += alike(&self.pattern[v..], &self.text[*h as usize..]) as i32;
                wave.reach = wave.reach.max(2 * i64::from(*h) - i64::from(k));
            }
        }
    }

    /// The wavefront of cost `s` from those that `at` gives for lower costs, or `None` when no alignment costs just that. `scratch`
    /// is room that one call leaves to the next.
    pub fn next<'w>(
        &self,
        s: usize,
        at: impl Fn(usize) -> Option<&'w Wave>,
        scratch: &mut Vec<i32>,
    ) -> Option<Wave> {
        let (x, open, extend) = self.steps();
        let back = |d: usize| s.checked_sub(d).and_then(&at);
        let (mis, opened, gone_on) = (back(x), back(open), back(extend));
        let from = [mis, opened, gone_on];
        let lo = from.iter().flatten().map(|w| w.lo).min()?;
        let hi = from.iter().flatten().map(|w| w.hi()).max()?;
        let (plen, tlen) = self.lengths();
        let (lo, hi) = ((lo - 1).max(-plen), (hi + 1).min(tlen));
        let n = usize::try_from(hi - lo + 1).ok()?;
        // each source laid out from diagonal lo - 1, so that diagonal lo + j finds k - 1, k and k + 1 at j, j + 1 and j + 2
        scratch.resize(4 * (n + 2), NONE);
        let (of_m, of_gaps) = scratch.split_at_mut(2 * (n + 2));
        let (mis_row, opened_row) = of_m.split_at_mut(n + 2);
        let (ins_row, del_row) = of_gaps.split_at_mut(n + 2);
        Wave::spread(mis, Part::M, lo - 1, mis_row);
        Wave::spread(opened, Part::M, lo - 1, opened_row);
        Wave::spread(gone_on, Part::I, lo - 1, ins_row);
        Wave::spread(gone_on, Part::D, lo - 1, del_row);
        // all of one length, so that the compiler can drop its checks and do several diagonals at once
        let (mis, left, right) = (&mis_row[1..][..n], &opened_row[..n], &opened_row[2..][..n]);
        let (ins, del) = (&ins_row[..n], &del_row[2..][..n]);
        let mut parts = [vec![NONE; n], vec![NONE; n], vec![NONE; n]];
        let [m, i, d] = &mut parts;
        let (m, i, d) = (&mut m[..n], &mut i[..n], &mut d[..n]);
        for j in 0..n {
            // the farthest offset of this diagonal inside both sequences
            let top = tlen.min(plen + lo + j as i32);
            let within = |h: i32| if h <= top { h } else { NONE };
            i[j] = within(left[j] + 1).max(within(ins[j] + 1));
            d[j] = within(right[j]).max(within(del[j]));
            m[j] = within(mis[j] + 1).max(i[j]).max(d[j]);
        }
        // M is the best of the three, so where it has nothing neither have the others
        let first = m.iter().position(|&h| h >= 0)?;
        let last = m.iter().rposition(|&h| h >= 0)?;
        for part in &mut parts {
            part.truncate(last + 1);
            part.drain(..first);
        }
        let mut wave = Wave {
            lo: lo + first as i32,
            parts,
            reach: 0,
        };
        self.extend(&mut wave);
        Some(wave)
    }
}
