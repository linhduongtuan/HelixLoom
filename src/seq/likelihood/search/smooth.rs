//! Every branch of a tree set to its best length in one walk over the tree, which costs two prunings of it and not one for each
//! branch (`optimize_edges` prunes the whole tree twice for every branch it sets). The walk goes out from the neighbour of tip 0;
//! at each inner node the branch to each of its children is set with what lies beyond the node (the part above it, and the
//! children's own, which are made again as soon as the walk comes back out of a child), and the walk then goes into the child.
//! Every length is set with the parts that every other length has left, so each step raises the likelihood of the tree as it is.

use super::newton::best_length;
use super::parts::{through, Part};
use super::Env;
use crate::seq::likelihood::{EdgeScan, Tree, POLISH_GAIN};

/// Walks over the tree until a walk gains less than `POLISH_GAIN` or `passes` walks are done; the log-likelihood after it.
pub(super) fn smooth(tree: &mut Tree, env: &Env, passes: usize) -> f64 {
    let mut ln_l = tree.ln_likelihood(env.sites, env.q, env.freqs);
    for _ in 0..passes {
        if walk(tree, env).is_none() {
            break;
        }
        let now = tree.ln_likelihood(env.sites, env.q, env.freqs);
        let gained = now - ln_l;
        ln_l = now;
        if gained < POLISH_GAIN {
            break;
        }
    }
    ln_l
}

/// The best length of a branch that has `length` now, with `out` at one end (for each pattern and state, what lies beyond that end,
/// with the frequency of the state not in it) and `beyond` at the other.
fn best_between(out: &Part, beyond: &Part, length: f64, env: &Env) -> f64 {
    let weights = out
        .vec
        .iter()
        .zip(&beyond.vec)
        .map(|(o, b)| std::array::from_fn(|k| env.freqs[k / 4] * o[k / 4] * b[k % 4]))
        .collect();
    let scan = EdgeScan {
        weights,
        taken: 0.0,
    };
    best_length(&scan, env, length)
}

/// An inner node whose branches are being set: the walk has come in from `parent`, with `up` the part beyond the parent.
struct Frame {
    node: usize,
    parent: usize,
    up: Part,
    children: Vec<usize>,
    next: usize,
}

impl Frame {
    fn new(tree: &Tree, node: usize, parent: usize, up: Part) -> Frame {
        let children = tree.adj[node]
            .iter()
            .map(|e| e.0)
            .filter(|&c| c != parent)
            .collect();
        Frame {
            node,
            parent,
            up,
            children,
            next: 0,
        }
    }
}

/// One walk. `None` where the tree has no tip 0 with a neighbour (nothing to walk).
fn walk(tree: &mut Tree, env: &Env) -> Option<()> {
    let patterns = env.sites.patterns.len();
    let root = tree.adj.first()?.first()?.0;
    // the part beyond each node, looking away from the walk's way in: made from the leaves up, then made again as the walk leaves each
    let mut below: Vec<Option<Part>> = (0..tree.adj.len()).map(|_| None).collect();
    let mut order = vec![(root, 0usize)];
    let mut at = 0;
    while at < order.len() {
        let (node, parent) = order[at];
        at += 1;
        if node >= tree.tips {
            order.extend(
                tree.adj[node]
                    .iter()
                    .filter(|e| e.0 != parent)
                    .map(|e| (e.0, node)),
            );
        }
    }
    for &(node, parent) in order.iter().rev() {
        below[node] = Some(if node < tree.tips {
            Part::tip(node, env.sites)
        } else {
            join_children(tree, env, node, parent, &below)?
        });
    }
    let first = Part::tip(0, env.sites);
    let mut stack = vec![Frame::new(tree, root, 0, Part::tip(0, env.sites))];
    while let Some(top) = stack.last_mut() {
        let (node, parent) = (top.node, top.parent);
        let Some(&child) = top.children.get(top.next) else {
            // out of the node: what lies beyond it, made again with the lengths that were set
            let again = join_children(tree, env, node, parent, &below)?;
            below[node] = Some(again);
            stack.pop();
            continue;
        };
        top.next += 1;
        let out = {
            let mut branches = vec![(through(env.q, tree.length(parent, node)), &top.up)];
            for &other in top.children.iter().filter(|&&c| c != child) {
                branches.push((
                    through(env.q, tree.length(node, other)),
                    below[other].as_ref()?,
                ));
            }
            Part::join(&branches, patterns)
        };
        let best = best_between(&out, below[child].as_ref()?, tree.length(node, child), env);
        tree.set_length(node, child, best);
        if child >= tree.tips {
            stack.push(Frame::new(tree, child, node, out));
        }
    }
    let best = best_between(&first, below[root].as_ref()?, tree.length(0, root), env);
    tree.set_length(0, root, best);
    Some(())
}

/// What lies beyond `node`, looking away from `parent`, from its children's parts as they are now.
fn join_children(
    tree: &Tree,
    env: &Env,
    node: usize,
    parent: usize,
    below: &[Option<Part>],
) -> Option<Part> {
    let branches: Option<Vec<_>> = tree.adj[node]
        .iter()
        .filter(|e| e.0 != parent)
        .map(|&(c, length)| Some((through(env.q, length), below[c].as_ref()?)))
        .collect();
    Some(Part::join(&branches?, env.sites.patterns.len()))
}
