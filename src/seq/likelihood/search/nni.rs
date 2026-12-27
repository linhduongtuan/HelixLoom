//! The score of a nearest-neighbour interchange from the four subtrees around its branch alone. An inner branch `u`-`v` has two
//! subtrees at each end; the three ways to pair them are the tree as it is and the two interchanges. For each way the five branches
//! that touch `u` or `v` are set to their best lengths (one sweep, in the order the whole-tree search takes them, each by the same
//! golden-section search), with what lies beyond the four subtrees held as it is in the tree: the likelihood that comes out is that
//! of the whole tree with those five branches set so (to rounding), and it costs a few products for each pattern, not a pruning.

use super::newton::best_length;
use super::parts::{through, Cache, Part};
use super::Env;
use crate::seq::likelihood::{EdgeScan, Matrix, Tree, NNI_MIN_GAIN};

/// An interchange worth making: the subtree at `x` (a neighbour of `u`) and the one at `y` (a neighbour of `v`) trade places.
pub(super) struct Move {
    pub(super) u: usize,
    pub(super) v: usize,
    pub(super) x: usize,
    pub(super) y: usize,
    /// How much higher the log-likelihood of the tree is than before, with the five branches at the lengths below.
    pub(super) gain: f64,
    /// The log-likelihood of the whole tree after the move, with those lengths.
    pub(super) ln_l: f64,
    /// The five branches after the move, by their ends, with their lengths.
    pub(super) lengths: [((usize, usize), f64); 5],
    /// Every node the move touches: `u`, `v` and their four neighbours.
    pub(super) nodes: [usize; 6],
}

/// One of the five branches of a quartet: the one between the two inner nodes, or the one from an inner node (0 for `u`, 1 for `v`)
/// to its first or second neighbour.
#[derive(Clone, Copy)]
enum Branch {
    Mid,
    Side(usize, usize),
}

/// The two inner nodes of a branch, their four neighbours and what lies beyond each, in one of the three pairings.
#[derive(Clone)]
pub(super) struct Quartet<'a> {
    ends: [usize; 2],
    nodes: [[usize; 2]; 2],
    parts: [[&'a Part; 2]; 2],
    len: [[f64; 2]; 2],
    mid: f64,
}

impl<'a> Quartet<'a> {
    /// The tree as it is around the branch `u`-`v`; `None` unless both are inner nodes with three neighbours.
    pub(super) fn of(tree: &Tree, cache: &'a Cache, u: usize, v: usize) -> Option<Quartet<'a>> {
        let side = |a: usize, other: usize| {
            let nb: Vec<(usize, f64)> = tree.adj[a]
                .iter()
                .copied()
                .filter(|e| e.0 != other)
                .collect();
            if a < tree.tips || tree.adj[a].len() != 3 || nb.len() != 2 {
                return None;
            }
            Some((
                [nb[0].0, nb[1].0],
                [cache.beyond(a, nb[0].0)?, cache.beyond(a, nb[1].0)?],
                [nb[0].1, nb[1].1],
            ))
        };
        let ((nu, pu, lu), (nv, pv, lv)) = (side(u, v)?, side(v, u)?);
        Some(Quartet {
            ends: [u, v],
            nodes: [nu, nv],
            parts: [pu, pv],
            len: [lu, lv],
            mid: tree.length(u, v),
        })
    }

    /// The pairing after the first neighbour of `u` trades places with the `which`th neighbour of `v` (as `Tree::swap_across`).
    pub(super) fn swapped(&self, which: usize) -> Quartet<'a> {
        let mut out = self.clone();
        let [nu, nv] = &mut out.nodes;
        std::mem::swap(&mut nu[0], &mut nv[which]);
        let [pu, pv] = &mut out.parts;
        std::mem::swap(&mut pu[0], &mut pv[which]);
        let [lu, lv] = &mut out.len;
        std::mem::swap(&mut lu[0], &mut lv[which]);
        out
    }

    /// The five branches by their ends, with their lengths: the order in which `Tree::around` lists them, which a sweep follows.
    pub(super) fn lengths(&self) -> [((usize, usize), f64); 5] {
        let mut all = [((0, 0), 0.0); 5];
        for (slot, (ends, _, length)) in all.iter_mut().zip(self.branches()) {
            *slot = (ends, length);
        }
        all
    }

    fn branches(&self) -> [((usize, usize), Branch, f64); 5] {
        let key = |a: usize, b: usize| (a.min(b), a.max(b));
        let mut all = [
            (key(self.ends[0], self.ends[1]), Branch::Mid, self.mid),
            (
                key(self.ends[0], self.nodes[0][0]),
                Branch::Side(0, 0),
                self.len[0][0],
            ),
            (
                key(self.ends[0], self.nodes[0][1]),
                Branch::Side(0, 1),
                self.len[0][1],
            ),
            (
                key(self.ends[1], self.nodes[1][0]),
                Branch::Side(1, 0),
                self.len[1][0],
            ),
            (
                key(self.ends[1], self.nodes[1][1]),
                Branch::Side(1, 1),
                self.len[1][1],
            ),
        ];
        all.sort_by_key(|b| b.0);
        all
    }

    fn set(&mut self, branch: Branch, length: f64) {
        match branch {
            Branch::Mid => self.mid = length,
            Branch::Side(side, slot) => self.len[side][slot] = length,
        }
    }

    /// Every node that the quartet touches.
    pub(super) fn all_nodes(&self) -> [usize; 6] {
        [
            self.ends[0],
            self.ends[1],
            self.nodes[0][0],
            self.nodes[0][1],
            self.nodes[1][0],
            self.nodes[1][1],
        ]
    }

    /// For every pattern, the 16 products of what the rest of the quartet says about the two ends of `branch`, with the frequency of
    /// the state at the first end: what the likelihood is a sum over, for each length of the branch. The model is reversible, so
    /// the likelihood is the same whichever end it is worked out from.
    fn weights(&self, branch: Branch, env: &Env) -> Vec<[f64; 16]> {
        let matrix = |side: usize, slot: usize| through(env.q, self.len[side][slot]);
        let p = [[matrix(0, 0), matrix(0, 1)], [matrix(1, 0), matrix(1, 1)]];
        let mid = through(env.q, self.mid);
        let freqs = env.freqs;
        let patterns = env.sites.patterns.len();
        (0..patterns)
            .map(|k| {
                let said = |side: usize, slot: usize| {
                    apply(&p[side][slot], &self.parts[side][slot].vec[k])
                };
                let [u0, u1, v0, v1] = [said(0, 0), said(0, 1), said(1, 0), said(1, 1)];
                let (u, v) = (times(&u0, &u1), times(&v0, &v1));
                let mut w = [0.0; 16];
                match branch {
                    Branch::Mid => {
                        for i in 0..4 {
                            for j in 0..4 {
                                w[4 * i + j] = freqs[i] * u[i] * v[j];
                            }
                        }
                    }
                    Branch::Side(side, slot) => {
                        // worked out from the end of the branch that is `ends[side]`: the other branch there, and what comes across
                        // the middle branch from the far side
                        let (far, others) = match (side, slot) {
                            (0, 0) => (v, u1),
                            (0, _) => (v, u0),
                            (_, 0) => (u, v1),
                            _ => (u, v0),
                        };
                        let across = apply(&mid, &far);
                        let beyond = &self.parts[side][slot].vec[k];
                        for first in 0..4 {
                            let out = freqs[first] * others[first] * across[first];
                            for x in 0..4 {
                                w[4 * first + x] = out * beyond[x];
                            }
                        }
                    }
                }
                w
            })
            .collect()
    }

    /// What the four parts took out of each pattern, which is the same for every pairing and every length, added over the columns.
    fn taken(&self, env: &Env) -> f64 {
        env.sites
            .counts
            .iter()
            .enumerate()
            .map(|(k, n)| {
                let logs: f64 = self.parts.iter().flatten().map(|p| p.log_at(k)).sum();
                n * logs
            })
            .sum()
    }

    /// The log-likelihood of the whole tree with the quartet as it is.
    pub(super) fn ln_l(&self, env: &Env) -> f64 {
        let scan = EdgeScan {
            weights: self.weights(Branch::Mid, env),
            taken: self.taken(env),
        };
        scan.ln_likelihood(env.sites, env.q, self.mid)
    }

    fn length_of(&self, branch: Branch) -> f64 {
        match branch {
            Branch::Mid => self.mid,
            Branch::Side(side, slot) => self.len[side][slot],
        }
    }

    /// One sweep over the five branches, each set to its best length; the log-likelihood of the whole tree after it.
    pub(super) fn fit(&mut self, env: &Env) -> f64 {
        for (_, branch, _) in self.branches() {
            let scan = EdgeScan {
                weights: self.weights(branch, env),
                taken: 0.0,
            };
            self.set(branch, best_length(&scan, env, self.length_of(branch)));
        }
        self.ln_l(env)
    }
}

/// `p` times the vector `s`.
fn apply(p: &Matrix, s: &[f64; 4]) -> [f64; 4] {
    std::array::from_fn(|i| (0..4).map(|x| p[i][x] * s[x]).sum())
}

fn times(a: &[f64; 4], b: &[f64; 4]) -> [f64; 4] {
    std::array::from_fn(|i| a[i] * b[i])
}

/// The better of the two interchanges of the branch `u`-`v` if it raises the log-likelihood of the tree by more than `NNI_MIN_GAIN`
/// over the tree as it is, with its five branches set to their best lengths as well.
pub(super) fn best_move(tree: &Tree, cache: &Cache, env: &Env, u: usize, v: usize) -> Option<Move> {
    let here = Quartet::of(tree, cache, u, v)?;
    let now = here.ln_l(env);
    let mut best: Option<(f64, Quartet, usize)> = None;
    for which in 0..2 {
        let mut other = here.swapped(which);
        let ln_l = other.fit(env);
        if best.as_ref().is_none_or(|b| ln_l > b.0) {
            best = Some((ln_l, other, which));
        }
    }
    let (ln_l, after, which) = best?;
    if ln_l <= now + NNI_MIN_GAIN {
        return None;
    }
    // the tree as it is may have branches that are not at their best: the interchange has to beat the same five set well
    let mut refit = here.clone();
    let floor = now.max(refit.fit(env));
    (ln_l > floor + NNI_MIN_GAIN).then(|| Move {
        u,
        v,
        x: here.nodes[0][0],
        y: here.nodes[1][which],
        gain: ln_l - floor,
        ln_l,
        lengths: after.lengths(),
        nodes: here.all_nodes(),
    })
}
