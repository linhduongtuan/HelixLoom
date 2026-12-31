//! The alignment T1K lines two short pieces up with: global, affine gaps, in a band round the diagonal. A base that agrees (or that is
//! an `N`) scores +2, one that does not -2, and a gap of `n` bases -4 - `n`. Written from the description of `AlignAlgo.hpp`; where
//! the description did not fix a choice between two alignments of one score, this one prefers the diagonal.

const MATCH: i32 = 2;
const MISMATCH: i32 = -2;
const GAP_OPEN: i32 = -4;
const GAP_EXTEND: i32 = -1;
const NEG: i32 = i32::MIN / 4;
/// The width of the band, as T1K has it.
pub const BAND: usize = 5;

/// One column of an alignment. `Insert` is a base of the read that the reference does not have; `Delete` a base of the reference that
/// the read does not have.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Op {
    Match,
    Mismatch,
    Insert,
    Delete,
}

fn score(t: u8, p: u8) -> i32 {
    if t == p || t == b'N' || p == b'N' {
        MATCH
    } else {
        MISMATCH
    }
}

/// The three score tables in a band: `h` the best, `e` ending in an insertion, `f` ending in a deletion.
struct Tables {
    lb: usize,
    w: usize,
    h: Vec<i32>,
    e: Vec<i32>,
    f: Vec<i32>,
}

impl Tables {
    fn at(&self, i: usize, j: usize) -> Option<usize> {
        (j + self.lb >= i && j + self.lb - i < self.w).then(|| i * self.w + j + self.lb - i)
    }

    fn get(&self, v: &[i32], i: usize, j: usize) -> i32 {
        self.at(i, j).map_or(NEG, |x| v[x])
    }
}

/// The alignment of the read `p` to the reference piece `t`, from its first column to its last; empty when either is empty.
pub fn align(t: &[u8], p: &[u8], band: usize) -> Vec<Op> {
    let (lt, lp) = (t.len(), p.len());
    if lt == 0 || lp == 0 {
        return Vec::new();
    }
    let lb = band + lp.saturating_sub(lt);
    let rb = band + lt.saturating_sub(lp);
    let w = lb + rb + 1;
    let size = (lp + 1) * w;
    let mut tb = Tables {
        lb,
        w,
        h: vec![NEG; size],
        e: vec![NEG; size],
        f: vec![NEG; size],
    };
    for i in 0..=lp {
        for j in i.saturating_sub(lb)..=lt.min(i + rb) {
            let Some(x) = tb.at(i, j) else { continue };
            if i == 0 && j == 0 {
                tb.h[x] = 0;
                continue;
            }
            let e = if i > 0 {
                (tb.get(&tb.e, i - 1, j) + GAP_EXTEND)
                    .max(tb.get(&tb.h, i - 1, j) + GAP_OPEN + GAP_EXTEND)
            } else {
                NEG
            };
            let f = if j > 0 {
                (tb.get(&tb.f, i, j - 1) + GAP_EXTEND)
                    .max(tb.get(&tb.h, i, j - 1) + GAP_OPEN + GAP_EXTEND)
            } else {
                NEG
            };
            let d = if i > 0 && j > 0 {
                tb.get(&tb.h, i - 1, j - 1) + score(t[j - 1], p[i - 1])
            } else {
                NEG
            };
            tb.e[x] = e;
            tb.f[x] = f;
            tb.h[x] = d.max(e).max(f);
        }
    }
    trace(&tb, t, p)
}

fn trace(tb: &Tables, t: &[u8], p: &[u8]) -> Vec<Op> {
    let (mut i, mut j) = (p.len(), t.len());
    // 0: in `h`, 1: in an insertion, 2: in a deletion.
    let mut state = 0;
    let mut ops = Vec::with_capacity(i + j);
    while i > 0 || j > 0 {
        match state {
            0 => {
                let hv = tb.get(&tb.h, i, j);
                if i > 0 && j > 0 && hv == tb.get(&tb.h, i - 1, j - 1) + score(t[j - 1], p[i - 1]) {
                    ops.push(if score(t[j - 1], p[i - 1]) == MATCH {
                        Op::Match
                    } else {
                        Op::Mismatch
                    });
                    i -= 1;
                    j -= 1;
                } else {
                    // An insertion only when it beats a deletion, as in T1K: on a tie the deletion.
                    let (e, f) = (tb.get(&tb.e, i, j), tb.get(&tb.f, i, j));
                    state = if hv == e && e > f { 1 } else { 2 };
                }
            }
            1 => {
                if i == 0 {
                    break;
                }
                ops.push(Op::Insert);
                let opened = tb.get(&tb.e, i, j) == tb.get(&tb.h, i - 1, j) + GAP_OPEN + GAP_EXTEND;
                state = if opened { 0 } else { 1 };
                i -= 1;
            }
            _ => {
                if j == 0 {
                    break;
                }
                ops.push(Op::Delete);
                let opened = tb.get(&tb.f, i, j) == tb.get(&tb.h, i, j - 1) + GAP_OPEN + GAP_EXTEND;
                state = if opened { 0 } else { 2 };
                j -= 1;
            }
        }
    }
    ops.reverse();
    ops
}

/// How many columns are matches, mismatches and gaps.
pub fn stats(ops: &[Op]) -> (i32, i32, i32) {
    ops.iter().fold((0, 0, 0), |(m, x, g), op| match op {
        Op::Match => (m + 1, x, g),
        Op::Mismatch => (m, x + 1, g),
        Op::Insert | Op::Delete => (m, x, g + 1),
    })
}
