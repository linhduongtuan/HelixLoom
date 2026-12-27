//! The hill climb: in each round every interchange is scored from the parts of the whole tree (`Cache`, one pruning), and every one
//! that raises the likelihood and does not touch another that does better is made at once.

use super::nni::{best_move, Move};
use super::parts::Cache;
use super::smooth::smooth;
use super::Env;
use crate::seq::likelihood::{Tree, NNI_MIN_GAIN};
use crate::seq::par::par_queue;
use std::collections::HashSet;

/// Rounds of a climb at the most; each makes a move that gains at least `NNI_MIN_GAIN`, so a climb that reaches this has gone far.
const ROUNDS: usize = 100;
/// Walks over the tree that set the branch lengths at the end of a climb, at the most.
const SMOOTHINGS: usize = 4;

/// The inner branches that an interchange can be made on: both ends are inner nodes with three neighbours.
pub(super) fn movable(tree: &Tree) -> Vec<(usize, usize)> {
    let fit = |a: usize| a >= tree.tips && tree.adj[a].len() == 3;
    tree.edges()
        .into_iter()
        .filter(|&(a, b)| fit(a) && fit(b))
        .collect()
}

/// The movable branches within two branches of any of `tags`: those that touch the ends of a tag or their neighbours.
fn near(tree: &Tree, tags: &[(usize, usize)]) -> Vec<(usize, usize)> {
    let mut close: HashSet<usize> = HashSet::new();
    for &(a, b) in tags {
        for end in [a, b] {
            close.insert(end);
            close.extend(tree.adj[end].iter().map(|e| e.0));
        }
    }
    movable(tree)
        .into_iter()
        .filter(|(a, b)| close.contains(a) || close.contains(b))
        .collect()
}

/// From moves in the order of their gain, highest first, those that can all be made at once from the scores they were given: each
/// is kept unless it shares a node with its branch or its four neighbours with one that is kept. (Branches that touch are
/// the plain case; two a step apart can also take one another's neighbour away, which leaves the second no place to be made.)
pub(super) fn select(moves: &[Move]) -> Vec<&Move> {
    let mut used: HashSet<usize> = HashSet::new();
    let mut kept = Vec::new();
    for m in moves {
        if m.nodes.iter().any(|n| used.contains(n)) {
            continue;
        }
        used.extend(m.nodes);
        kept.push(m);
    }
    kept
}

/// The tree after the moves, each with the lengths it was scored with.
pub(super) fn made(tree: &Tree, moves: &[&Move]) -> Tree {
    let mut out = tree.clone();
    for m in moves {
        out.exchange(m.u, m.v, m.x, m.y);
        for &((a, b), length) in &m.lengths {
            out.set_length(a, b, length);
        }
    }
    out
}

/// Every interchange of `edges` that raises the likelihood, the best first (a tie goes to the lower branch, so that the order does
/// not depend on which thread was quicker).
pub(super) fn scored(tree: &Tree, env: &Env, edges: &[(usize, usize)]) -> Vec<Move> {
    if edges.is_empty() {
        return Vec::new();
    }
    let cache = Cache::new(tree, env.sites, env.q);
    let scored = par_queue(edges, |&(u, v)| best_move(tree, &cache, env, u, v));
    let mut found: Vec<Move> = scored.into_iter().flatten().collect();
    found.sort_by(|a, b| b.gain.total_cmp(&a.gain).then((a.u, a.v).cmp(&(b.u, b.v))));
    found
}

/// Climbs from `tree` until no interchange helps, and sets the lengths of its branches; the log-likelihood it ends on. With `tags`, only
/// the branches near them are tried in the first round (the rest of the tree was a top before the tags were made); later rounds
/// try the branches near the moves of the round before.
pub(super) fn climb(tree: &mut Tree, env: &Env, tags: Option<Vec<(usize, usize)>>) -> f64 {
    let mut best = tree.ln_likelihood(env.sites, env.q, env.freqs);
    let mut tags = tags;
    for _ in 0..ROUNDS {
        let edges = match &tags {
            None => movable(tree),
            Some(tags) => near(tree, tags),
        };
        let found = scored(tree, env, &edges);
        let chosen = select(&found);
        let Some(top) = chosen.first() else {
            // the branches near the last moves are done: one look at the whole tree before the climb ends
            if tags.take().is_some() {
                continue;
            }
            break;
        };
        // the moves were scored one at a time: made together they may not add up, and then the best one alone is made
        let all = made(tree, &chosen);
        let all_ln_l = all.ln_likelihood(env.sites, env.q, env.freqs);
        let (next, ln_l, used) = if chosen.len() > 1 && all_ln_l < top.ln_l {
            let one = made(tree, &chosen[..1]);
            let ln_l = one.ln_likelihood(env.sites, env.q, env.freqs);
            (one, ln_l, &chosen[..1])
        } else {
            (all, all_ln_l, &chosen[..])
        };
        if ln_l <= best + NNI_MIN_GAIN {
            break;
        }
        tags = Some(used.iter().map(|m| (m.u, m.v)).collect());
        *tree = next;
        best = ln_l;
    }
    smooth(tree, env, SMOOTHINGS)
}
