//! Pairwise comparisons on a tree (Read and Nee 1995; Maddison 2000), as Scoary's paper describes them: pairs of isolates that differ in both
//! the gene and the trait, chosen so that the paths between the two isolates of the pairs share **no branch**. First the most pairs there can
//! be; then, among the ways to take that many, the most of the pairs that go with the association and the most of those that go against it.
//!
//! The count is a walk up the tree, this program's own. Up the branch above a node at most one path can go on, so a node is summed up, for each
//! kind of isolate that could still be waiting for a partner on that path (or none), by the best count below it. A node with more than two
//! branches is taken as written: pairs may pass through it, each on branches of its own.

use crate::seq::tree::Node;
use std::collections::{BTreeMap, HashMap, HashSet};

/// What a leaf shows: whether the isolate has the gene and whether it has the trait; `None` for an isolate that is not used.
pub type State = Option<(bool, bool)>;

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Pairs {
    /// The most pairs that contrast in both gene and trait.
    pub total: u32,
    /// The most of that many that go with the association.
    pub supporting: u32,
    /// The most of that many that go against it.
    pub opposing: u32,
}

#[derive(Clone, Debug)]
enum Place {
    /// An isolate, by its number; `None` for a leaf that is not one of them.
    Leaf(Option<usize>),
    Inner(Vec<usize>),
}

/// A tree whose leaves are isolates, every node after the nodes under it.
#[derive(Clone, Debug)]
pub struct Phylogeny {
    nodes: Vec<Place>,
}

/// Pairs, and those among them of the kind that is counted: the larger the better, pairs first.
type Score = (u32, u32);

/// The best score below a branch: with no isolate waiting on the path up (the first), or with one of each kind (gene * 2 + trait) waiting.
type Open = [Option<Score>; 5];

fn better(slot: &mut Option<Score>, score: Score) {
    *slot = (*slot).max(Some(score));
}

/// The isolates of two kinds make a pair when they differ in gene and in trait: kinds 0 and 3 (neither and both) and kinds 1 and 2 (one only).
/// A node counts the ones waiting as two differences, `[both - neither, gene only - trait only]`; this is the difference a kind adds to.
fn waiting(kind: usize) -> (usize, i32) {
    match kind {
        3 => (0, 1),
        0 => (0, -1),
        2 => (1, 1),
        _ => (1, -1),
    }
}

/// A node from the best of its branches. `agreeing` says which pairs are counted besides their number: those of 3 with 0, or of 1 with 2.
fn join<'a>(branches: impl Iterator<Item = &'a Open>, agreeing: bool) -> Open {
    let mut states: BTreeMap<[i32; 2], Score> = BTreeMap::from([([0, 0], (0, 0))]);
    for branch in branches {
        // no isolate waiting is not worth trying where one waiting does as well: it can always be left without a partner
        let none = branch[0].filter(|n| !branch[1..].iter().any(|o| o.is_some_and(|s| s >= *n)));
        let options = std::iter::once((None, none))
            .chain(branch[1..].iter().enumerate().map(|(k, &s)| (Some(k), s)));
        let mut next: BTreeMap<[i32; 2], Score> = BTreeMap::new();
        for (kind, score) in options {
            let Some(score) = score else { continue };
            for (&held, &before) in &states {
                let (mut held, mut sum) = (held, (before.0 + score.0, before.1 + score.1));
                if let Some(kind) = kind {
                    let (axis, step) = waiting(kind);
                    // a partner that is waiting is taken at once, which never counts for less
                    if held[axis] * step < 0 {
                        sum.0 += 1;
                        sum.1 += u32::from((axis == 0) == agreeing);
                    }
                    held[axis] += step;
                }
                let best = next.entry(held).or_insert(sum);
                *best = (*best).max(sum);
            }
        }
        states = next;
    }
    let mut out: Open = [None; 5];
    for (held, score) in states {
        better(&mut out[0], score);
        for kind in 0..4 {
            let (axis, step) = waiting(kind);
            if held[axis] * step > 0 {
                better(&mut out[kind + 1], score);
            }
        }
    }
    out
}

impl Phylogeny {
    /// The tree over `isolates`: each must be a leaf, once; other leaves are passed over.
    pub fn new(tree: &Node, isolates: &[String]) -> Result<Phylogeny, String> {
        let place: HashMap<&str, usize> = isolates
            .iter()
            .enumerate()
            .map(|(i, n)| (n.as_str(), i))
            .collect();
        let mut seen = HashSet::new();
        let mut nodes = Vec::new();
        let mut stack = vec![(tree, false)];
        let mut done: Vec<usize> = Vec::new();
        while let Some((node, below_done)) = stack.pop() {
            if node.is_leaf() {
                let isolate = place.get(node.name.as_str()).copied();
                if isolate.is_some_and(|i| !seen.insert(i)) {
                    return Err(format!("The isolate '{}' is in the tree twice.", node.name));
                }
                done.push(nodes.len());
                nodes.push(Place::Leaf(isolate));
            } else if below_done {
                let children = done.split_off(done.len() - node.children.len());
                done.push(nodes.len());
                nodes.push(Place::Inner(children));
            } else {
                stack.push((node, true));
                stack.extend(node.children.iter().rev().map(|c| (c, false)));
            }
        }
        let missing: Vec<&str> = isolates
            .iter()
            .enumerate()
            .filter(|(i, _)| !seen.contains(i))
            .map(|(_, n)| n.as_str())
            .collect();
        if !missing.is_empty() {
            let some: Vec<String> = missing.iter().take(5).map(|n| format!("'{n}'")).collect();
            return Err(format!(
                "{} of the isolates are not in the tree, among them {}.",
                missing.len(),
                some.join(", ")
            ));
        }
        Ok(Phylogeny { nodes })
    }

    /// The best (pairs, counted) over the whole tree.
    fn most(&self, states: &[State], agreeing: bool) -> Score {
        let mut below: Vec<Open> = Vec::with_capacity(self.nodes.len());
        for node in &self.nodes {
            let open = match node {
                Place::Leaf(isolate) => {
                    let mut open: Open = [Some((0, 0)), None, None, None, None];
                    if let Some((gene, with)) = isolate.and_then(|i| states[i]) {
                        open[1 + usize::from(gene) * 2 + usize::from(with)] = Some((0, 0));
                    }
                    open
                }
                Place::Inner(children) => join(children.iter().map(|&c| &below[c]), agreeing),
            };
            below.push(open);
        }
        let root = below.last().into_iter().flatten().flatten().max();
        root.copied().unwrap_or_default()
    }

    /// The most pairs, and the most of the supporting kind among that many; `states` by isolate. `positive` says that the gene goes with
    /// the trait, which makes a pair of an isolate with both and one with neither the supporting kind; otherwise the other kind supports.
    pub fn supporting(&self, states: &[State], positive: bool) -> (u32, u32) {
        self.most(states, positive)
    }

    /// The pairs for a gene and a trait, as `supporting` is asked.
    pub fn compare(&self, states: &[State], positive: bool) -> Pairs {
        let (total, supporting) = self.supporting(states, positive);
        let (_, opposing) = self.most(states, !positive);
        Pairs {
            total,
            supporting,
            opposing,
        }
    }
}

#[cfg(test)]
mod tests;
