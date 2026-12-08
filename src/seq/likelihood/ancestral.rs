//! Ancestral sequences by maximum likelihood: for each inner node of a tree, the probability of each base at each column given the
//! alignment, the tree and the model (the *marginal* reconstruction of Yang, Kumar and Nei, *Genetics* 141, 1995), written from that
//! paper and the pruning algorithm that `likelihood` already has; no program's code was used.
//!
//! For an inner node `n` and a base `s`, the likelihood of the data given `s` at `n` is the product, over the neighbours `c` of `n`, of
//! `sum_x P(s -> x; t_c) * L_c(x)`, where `L_c(x)` is the likelihood of what lies beyond `c` given `x` at `c` and `t_c` is the length of
//! the branch. The probability of `s` is then `pi_s * that / (the sum of it over the four bases)`. The model is reversible, so the
//! answer for a node does not depend on where the tree is rooted. A gap or ambiguity code at a tip is unknown data; a column in which no
//! sequence has a base has no ancestral base either.
//!
//! The likelihood of what lies beyond each end of each branch is worked out once (not once for each node), a few hundred columns at a
//! time, so that this working memory is the number of branches times that, not times the length of the alignment. The answers are kept
//! for every inner node and distinct column.
//!
//! Not done: reconstruction of insertions and deletions (a column is given a base in every ancestor when any sequence has one),
//! joint reconstruction (the most probable *set* of ancestral states, which can differ from the most probable state of each node),
//! rate variation between columns, and the amino acids and codons of proteins (as in `likelihood`, DNA only).

use super::{expm, rate_matrix, sites, state, Fit, Matrix, Product, Tree, MIN_BRANCH};
use crate::seq::msa::Msa;
use crate::seq::tree::Node;
use std::collections::HashMap;

/// How many distinct columns are worked at once.
const CHUNK: usize = 256;
/// The name of the first inner node, then `Node2` and so on, in the order the tree is read from its root.
const NAME: &str = "Node";

/// One inner node of the tree and what is known of its sequence.
#[derive(Clone, Debug, PartialEq)]
pub struct Ancestor {
    pub name: String,
    /// The tips below it, the tree being read from its root.
    pub tips: usize,
    /// For each distinct column of the alignment, the probability of A, C, G and T.
    patterns: Vec<[f32; 4]>,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Reconstruction {
    /// The tree given, with a name on each inner node (`Node1`, `Node2`, ... in the order of `ancestors`).
    pub tree: Node,
    pub ancestors: Vec<Ancestor>,
    /// The distinct column that each column of the alignment is: none where no sequence has a base.
    columns: Vec<Option<usize>>,
}

impl Reconstruction {
    /// The columns of the alignment.
    pub fn columns(&self) -> usize {
        self.columns.len()
    }

    /// The probability of A, C, G and T at `column` (counted from 0) of ancestor `ancestor` (its place in `ancestors`); none where no
    /// sequence has a base in the column.
    pub fn probabilities(&self, ancestor: usize, column: usize) -> Option<[f64; 4]> {
        let k = (*self.columns.get(column)?)?;
        Some(self.ancestors.get(ancestor)?.patterns[k].map(f64::from))
    }

    /// The most probable base of each column: `-` where no sequence has a base, and `N` where the most probable base has a probability
    /// below `least` (0 to 1; a tie is settled in the order A, C, G, T).
    pub fn sequence(&self, ancestor: usize, least: f64) -> Vec<u8> {
        (0..self.columns())
            .map(|column| match self.probabilities(ancestor, column) {
                None => b'-',
                Some(p) => {
                    let best = (1..4).fold(0, |best, s| if p[s] > p[best] { s } else { best });
                    if p[best] < least {
                        b'N'
                    } else {
                        b"ACGT"[best]
                    }
                }
            })
            .collect()
    }
}

/// The work for one run of patterns: what lies beyond each end of each branch, each worked out once.
struct Work<'a> {
    tree: &'a Tree,
    q: &'a Matrix,
    patterns: &'a [Vec<u8>],
    beyond: HashMap<(usize, usize), Vec<[f64; 4]>>,
}

impl Work<'_> {
    /// A tip: the state it has, or any state for a gap or an ambiguity code.
    fn tip(&self, node: usize) -> Vec<[f64; 4]> {
        self.patterns
            .iter()
            .map(|p| {
                std::array::from_fn(|s| {
                    f64::from(u8::from(p[node] == 4 || usize::from(p[node]) == s))
                })
            })
            .collect()
    }

    /// For each pattern and each state at `node`, the product over its neighbours but `from` of what lies beyond them.
    fn product(&mut self, node: usize, from: usize) -> Vec<[f64; 4]> {
        let mut product = Product::new(self.patterns.len());
        let edges: Vec<(usize, f64)> = self.tree.adj[node]
            .iter()
            .filter(|e| e.0 != from)
            .copied()
            .collect();
        for (child, length) in edges {
            self.ensure(child, node);
            let p = expm(self.q, length.max(MIN_BRANCH));
            product.times(&p, &self.beyond[&(child, node)]);
        }
        // only the proportions are wanted: what is taken out of all four does not matter here
        product.settle().0
    }

    /// Work out, once, what lies at and beyond `node`, seen from `from`. Each pattern's four numbers are scaled so that the largest is
    /// 1, which changes no probability that is worked out from them and keeps a deep tree from running out of small numbers.
    fn ensure(&mut self, node: usize, from: usize) {
        if self.beyond.contains_key(&(node, from)) {
            return;
        }
        let mut found = if node < self.tree.tips {
            self.tip(node)
        } else {
            self.product(node, from)
        };
        for four in &mut found {
            let most = four.iter().copied().fold(0.0, f64::max);
            if most > 0.0 {
                four.iter_mut().for_each(|x| *x /= most);
            }
        }
        self.beyond.insert((node, from), found);
    }
}

/// Whether `name` is one that `name_inner` gives: `Node` and a number.
fn is_inner_name(name: &str) -> bool {
    name.strip_prefix(NAME)
        .is_some_and(|n| !n.is_empty() && n.bytes().all(|b| b.is_ascii_digit()))
}

/// Whether the tips of `tree` are `names`, each once (`Tree::from_node` only looks each tip's name up).
pub(super) fn each_once(tree: &Node, names: &[String]) -> bool {
    fn tips<'a>(node: &'a Node, out: &mut Vec<&'a str>) {
        if node.is_leaf() {
            out.push(&node.name);
        }
        node.children.iter().for_each(|c| tips(c, out));
    }
    let mut found = Vec::new();
    tips(tree, &mut found);
    let mut wanted: Vec<&str> = names.iter().map(String::as_str).collect();
    found.sort_unstable();
    wanted.sort_unstable();
    found == wanted && wanted.windows(2).all(|w| w[0] != w[1])
}

/// The tree with a name on each inner node, and the number of tips below each, in the order the names go.
fn name_inner(node: &Node, named: &mut Vec<usize>) -> Node {
    let mut copy = node.clone();
    fn go(node: &mut Node, named: &mut Vec<usize>) {
        if node.is_leaf() {
            return;
        }
        named.push(node.leaf_count());
        node.name = format!("{NAME}{}", named.len());
        node.children.iter_mut().for_each(|c| go(c, named));
    }
    go(&mut copy, named);
    copy
}

/// Reconstruct the sequence of every inner node of `tree` for the alignment `msa` under `model` (the base frequencies and kappa of
/// the fit are used; the branch lengths are the tree's own, so they should be those fitted with that model: see `fit_tree`).
pub fn reconstruct(msa: &Msa, tree: &Node, model: &Fit) -> Result<Reconstruction, String> {
    reconstruct_in(msa, tree, model, CHUNK)
}

fn reconstruct_in(
    msa: &Msa,
    tree: &Node,
    model: &Fit,
    chunk: usize,
) -> Result<Reconstruction, String> {
    if msa.rows.len() < 3 {
        return Err("A reconstruction needs at least three sequences.".into());
    }
    if msa.rows.iter().any(|r| r.len() != msa.columns()) {
        return Err("The sequences are not all the same length.".into());
    }
    if let Some(taken) = msa.names.iter().find(|n| is_inner_name(n)) {
        return Err(format!(
            "A sequence is named {taken}, a name this gives to an inner node of the tree."
        ));
    }
    let found = sites(msa).ok_or("No column of the alignment holds a base.")?;
    let inside = Tree::from_node(tree, &msa.names)
        .filter(|_| each_once(tree, &msa.names))
        .ok_or("The tree's tips are not the alignment's sequences, each once.")?;
    let q = rate_matrix(model.kappa, &model.freqs);
    // which distinct column each column is
    let index: HashMap<&[u8], usize> = found
        .patterns
        .iter()
        .enumerate()
        .map(|(k, p)| (p.as_slice(), k))
        .collect();
    let columns: Vec<Option<usize>> = (0..msa.columns())
        .map(|c| {
            let pattern: Vec<u8> = msa.rows.iter().map(|r| state(r[c])).collect();
            index.get(pattern.as_slice()).copied()
        })
        .collect();

    let mut tips_below = Vec::new();
    let named = name_inner(tree, &mut tips_below);
    let inner = inside.adj.len() - inside.tips;
    if inner != tips_below.len() {
        return Err("The tree could not be read.".into());
    }
    let mut ancestors: Vec<Ancestor> = tips_below
        .iter()
        .enumerate()
        .map(|(k, &tips)| Ancestor {
            name: format!("{NAME}{}", k + 1),
            tips,
            patterns: Vec::with_capacity(found.patterns.len()),
        })
        .collect();
    for run in found.patterns.chunks(chunk.max(1)) {
        let mut work = Work {
            tree: &inside,
            q: &q,
            patterns: run,
            beyond: HashMap::new(),
        };
        for (k, ancestor) in ancestors.iter_mut().enumerate() {
            let at = inside.tips + k;
            let all = work.product(at, usize::MAX);
            for four in all {
                let weighted: [f64; 4] = std::array::from_fn(|s| model.freqs[s] * four[s]);
                let sum: f64 = weighted.iter().sum();
                ancestor.patterns.push(if sum > 0.0 && sum.is_finite() {
                    weighted.map(|w| (w / sum) as f32)
                } else {
                    [0.25; 4]
                });
            }
        }
    }
    Ok(Reconstruction {
        tree: named,
        ancestors,
        columns,
    })
}

/// The tree without a root of two branches (the likelihood treats a tree as unrooted): a root with two children is taken out and its
/// inner child becomes the root, so that the root has three, the two branches that were on either side of it making one.
pub fn unrooted(tree: &Node) -> Result<Node, String> {
    if tree.leaf_count() < 3 {
        return Err("A tree of fewer than three tips has nothing to reconstruct.".into());
    }
    if tree.children.len() != 2 {
        return Ok(tree.clone());
    }
    let (first, second) = (&tree.children[0], &tree.children[1]);
    let (inner, other) = if first.is_leaf() {
        (second, first)
    } else {
        (first, second)
    };
    let mut children = inner.children.clone();
    let mut joined = other.clone();
    joined.length += inner.length;
    children.push(joined);
    Ok(Node {
        name: String::new(),
        length: 0.0,
        support: None,
        children,
    })
}

/// The tree as Newick with the names of the inner nodes written after their closing brackets, and the lengths. A name that holds
/// anything Newick uses is put in quotes.
pub fn newick_with_names(tree: &Node) -> String {
    fn go(node: &Node, with_length: bool, out: &mut String) {
        let plain = |c: char| !(c.is_whitespace() || "()[]:;,'".contains(c));
        if !node.is_leaf() {
            out.push('(');
            for (i, child) in node.children.iter().enumerate() {
                if i > 0 {
                    out.push(',');
                }
                go(child, true, out);
            }
            out.push(')');
        }
        if node.name.chars().all(plain) {
            out.push_str(&node.name);
        } else {
            out.push_str(&format!("'{}'", node.name.replace('\'', "''")));
        }
        if with_length {
            out.push_str(&format!(":{}", node.length));
        }
    }
    let mut out = String::new();
    go(tree, false, &mut out);
    out.push(';');
    out
}

pub mod cli;

#[cfg(test)]
mod tests;
