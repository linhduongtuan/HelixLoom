//! What lies beyond each end of every branch of a tree, kept for the whole tree at once (twice the number of branches, one for each
//! direction): what the local score of an interchange is made from, so that the scores of all of them cost one pruning of the tree
//! between them and not one pruning each.

use crate::seq::likelihood::{add, expm, Matrix, Product, Sites, Tree, MIN_BRANCH};
use std::collections::HashMap;

/// The likelihood of the subtree beyond one end of a branch, for every pattern, given each state at that end: divided by the
/// largest of the four (so that even four of these multiplied together stay far from nothing), with the logarithm of what was
/// divided out, and of what `Product` put aside before that, beside it.
pub(super) struct Part {
    pub(super) vec: Vec<[f64; 4]>,
    /// For each pattern; empty where nothing was taken out (a tip).
    pub(super) log: Vec<f64>,
}

impl Part {
    /// A tip: the state of its base, or any state where the alignment has a gap or an ambiguity code.
    pub(super) fn tip(node: usize, sites: &Sites) -> Part {
        let vec = sites
            .patterns
            .iter()
            .map(|p| {
                std::array::from_fn(|s| {
                    f64::from(u8::from(p[node] == 4 || usize::from(p[node]) == s))
                })
            })
            .collect();
        Part {
            vec,
            log: Vec::new(),
        }
    }

    /// What several branches say together about the state at their common end: for each, the matrix of its length and the part
    /// beyond its other end.
    pub(super) fn join(branches: &[(Matrix, &Part)], patterns: usize) -> Part {
        let mut product = Product::new(patterns);
        let mut log = Vec::new();
        for (p, part) in branches {
            product.times(p, &part.vec);
            add(&mut log, &part.log);
        }
        let (mut vec, taken) = product.settle();
        add(&mut log, &taken);
        log.resize(patterns, 0.0);
        for (four, log) in vec.iter_mut().zip(&mut log) {
            let most = four.iter().copied().fold(0.0, f64::max);
            if most > 0.0 && most.is_finite() {
                four.iter_mut().for_each(|x| *x /= most);
                *log += most.ln();
            }
        }
        Part { vec, log }
    }

    /// The logarithm taken out of pattern `k`.
    pub(super) fn log_at(&self, k: usize) -> f64 {
        self.log.get(k).copied().unwrap_or(0.0)
    }
}

/// The matrix of a branch's length, as the likelihood of the whole tree takes it.
pub(super) fn through(q: &Matrix, length: f64) -> Matrix {
    expm(q, length.max(MIN_BRANCH))
}

/// Every `Part` of a tree: for each branch, the one beyond either end of it.
pub(super) struct Cache {
    index: HashMap<(usize, usize), usize>,
    parts: Vec<Part>,
}

impl Cache {
    /// The bytes that the parts of `tree` take: a hill climb that would need more than it may have uses the older search.
    pub(super) fn bytes(tree: &Tree, sites: &Sites) -> f64 {
        let directed = tree.adj.iter().map(Vec::len).sum::<usize>();
        directed as f64 * sites.patterns.len() as f64 * (4 + 1) as f64 * 8.0
    }

    pub(super) fn new(tree: &Tree, sites: &Sites, q: &Matrix) -> Cache {
        let mut cache = Cache {
            index: HashMap::new(),
            parts: Vec::new(),
        };
        for (from, edges) in tree.adj.iter().enumerate() {
            for &(node, _) in edges {
                cache.fill(tree, from, node, sites, q);
            }
        }
        cache
    }

    /// The part beyond `node`, looked at from its neighbour `from`.
    pub(super) fn beyond(&self, from: usize, node: usize) -> Option<&Part> {
        self.index.get(&(from, node)).map(|&at| &self.parts[at])
    }

    /// Works out the part beyond `node` seen from `from`, and every one that it is made of, with a stack of its own: a chain of a
    /// thousand tips is no deeper than the memory.
    fn fill(&mut self, tree: &Tree, from: usize, node: usize, sites: &Sites, q: &Matrix) {
        let mut stack = vec![(from, node, false)];
        while let Some((from, node, ready)) = stack.pop() {
            if self.index.contains_key(&(from, node)) {
                continue;
            }
            let children: Vec<(usize, f64)> = if node < tree.tips {
                Vec::new()
            } else {
                tree.adj[node]
                    .iter()
                    .copied()
                    .filter(|e| e.0 != from)
                    .collect()
            };
            if !ready {
                let missing: Vec<usize> = children
                    .iter()
                    .map(|e| e.0)
                    .filter(|&c| !self.index.contains_key(&(node, c)))
                    .collect();
                if !missing.is_empty() {
                    stack.push((from, node, true));
                    stack.extend(missing.into_iter().map(|c| (node, c, false)));
                    continue;
                }
            }
            let part = if node < tree.tips {
                Part::tip(node, sites)
            } else {
                let below: Option<Vec<(Matrix, &Part)>> = children
                    .iter()
                    .map(|&(c, length)| Some((through(q, length), self.beyond(node, c)?)))
                    .collect();
                let Some(below) = below else { continue };
                Part::join(&below, sites.patterns.len())
            };
            self.index.insert((from, node), self.parts.len());
            self.parts.push(part);
        }
    }
}
