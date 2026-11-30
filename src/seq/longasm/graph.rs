//! The string graph (Myers 2005, as miniasm's paper writes it): each read is two nodes, as written and turned round, and an edge from one to
//! another says that the second begins inside the first and runs on past its end. Every edge has its twin: seen from the other strand, from
//! the second turned round to the first turned round.
//!
//! Reads inside others are set aside; then edges that two others say are taken out, only the longest overlap into or out of an end is kept
//! (NECAT's paper), and short dead ends, and the weaker of two ways over one stretch between two nodes, are cut (this program's rules for
//! both).

use super::overlap::{classify, Kind, Overlap, OVERHANG_SHARE};
use super::Params;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Edge {
    pub to: usize,
    /// How far into the first node the second begins.
    pub ext: usize,
    pub overlap: usize,
}

/// A way out of a node: where it goes, where it ends, how far the end begins after the node, and what it is made of.
struct Way {
    /// Each node from the one the way leaves to the one before its end, with how far the next begins into it: what spells the stretch.
    steps: Vec<(usize, usize)>,
    end: usize,
    length: usize,
    first: Edge,
}

impl Way {
    /// The reads between the two ends.
    fn reads(&self) -> usize {
        self.steps.len() - 1
    }
}

/// Whether the stretches that two ways spell (each node's bases up to where the next begins) are one stretch of the molecule.
pub type Alike<'a> = &'a dyn Fn(&[(usize, usize)], &[(usize, usize)]) -> bool;

/// The nodes of read `r` are `2 r` (as written) and `2 r + 1` (turned round); `v ^ 1` is the same read the other way.
#[derive(Clone, Debug)]
pub struct Graph {
    out: Vec<Vec<Edge>>,
    /// Reads that are in the graph no more.
    gone: Vec<bool>,
}

impl Graph {
    pub fn new(reads: usize) -> Graph {
        Graph {
            out: vec![Vec::new(); 2 * reads],
            gone: vec![false; reads],
        }
    }

    pub fn nodes(&self) -> usize {
        self.out.len()
    }

    pub fn out(&self, v: usize) -> &[Edge] {
        &self.out[v]
    }

    /// The edges into `v` are the twins of those out of it the other way.
    pub fn indegree(&self, v: usize) -> usize {
        self.out[v ^ 1].len()
    }

    pub fn removed(&self, read: usize) -> bool {
        self.gone[read]
    }

    /// Adds one edge (not its twin); of two between the same nodes the longer overlap stays.
    pub fn add(&mut self, from: usize, to: usize, ext: usize, overlap: usize) {
        let edge = Edge { to, ext, overlap };
        match self.out[from].iter_mut().find(|e| e.to == to) {
            Some(old) if old.overlap < overlap => *old = edge,
            Some(_) => {}
            None => self.out[from].push(edge),
        }
    }

    /// The graph of the overlaps, and for each read the read it lies inside, if any. A read inside another is the shorter of the two
    /// (the later one when they are as long), and takes no edges.
    pub fn from_overlaps(
        overlaps: &[Overlap],
        lengths: &[usize],
        p: &Params,
    ) -> (Graph, Vec<Option<usize>>) {
        let classed: Vec<(&Overlap, Kind)> = overlaps
            .iter()
            .map(|o| {
                let (a, b) = (lengths[o.a], lengths[o.b]);
                (o, classify(o, a, b, p.max_overhang, OVERHANG_SHARE))
            })
            .collect();
        let mut inside = vec![None; lengths.len()];
        for (o, kind) in &classed {
            if matches!(kind, Kind::FirstInside | Kind::SecondInside) {
                // a strict order, so that no two reads lie inside each other
                let rank = |r: usize| (lengths[r], std::cmp::Reverse(r));
                let (small, large) = if rank(o.a) < rank(o.b) {
                    (o.a, o.b)
                } else {
                    (o.b, o.a)
                };
                inside[small].get_or_insert(large);
            }
        }
        let mut graph = Graph::new(lengths.len());
        for (o, kind) in classed {
            if inside[o.a].is_some() || inside[o.b].is_some() {
                continue;
            }
            let (a, b) = (2 * o.a, 2 * o.b + usize::from(o.rev));
            let (a_after, b_after) = (lengths[o.a] - o.a_to, lengths[o.b] - o.b_to);
            let (from, to, ext, twin_ext) = match kind {
                Kind::FirstThenSecond => (a, b, o.a_from - o.b_from, b_after - a_after),
                Kind::SecondThenFirst => (b, a, o.b_from - o.a_from, a_after - b_after),
                _ => continue,
            };
            graph.add(from, to, ext, o.length());
            graph.add(to ^ 1, from ^ 1, twin_ext, o.length());
        }
        graph.gone = inside.iter().map(Option::is_some).collect();
        (graph, inside)
    }

    /// Takes out an edge and its twin.
    fn cut(&mut self, from: usize, to: usize) {
        self.out[from].retain(|e| e.to != to);
        self.out[to ^ 1].retain(|e| e.to != from ^ 1);
    }

    pub fn remove_read(&mut self, read: usize) {
        for v in [2 * read, 2 * read + 1] {
            for to in self.out[v].iter().map(|e| e.to).collect::<Vec<_>>() {
                self.cut(v, to);
            }
        }
        self.gone[read] = true;
    }

    /// Takes out each edge that another way through one node says as well, to within `fuzz` bases (Myers' transitive reduction).
    pub fn reduce(&mut self, fuzz: usize) {
        let mut said = Vec::new();
        for (v, edges) in self.out.iter().enumerate() {
            for far in edges {
                let through = edges.iter().any(|near| {
                    near.to != far.to
                        && near.ext < far.ext
                        && self.out[near.to].iter().any(|next| {
                            next.to == far.to && (near.ext + next.ext).abs_diff(far.ext) <= fuzz
                        })
                });
                if through {
                    said.push((v, far.to));
                }
            }
        }
        for (from, to) in said {
            self.cut(from, to);
        }
    }

    /// Keeps an edge only when it has the longest overlap of those out of its start, or of those into its end.
    pub fn keep_best(&mut self) {
        let best: Vec<Option<usize>> = self
            .out
            .iter()
            .map(|edges| {
                edges
                    .iter()
                    .max_by_key(|e| (e.overlap, std::cmp::Reverse(e.ext), std::cmp::Reverse(e.to)))
                    .map(|e| e.to)
            })
            .collect();
        let mut weak = Vec::new();
        for (v, edges) in self.out.iter().enumerate() {
            for e in edges {
                // the best edge into `e.to` is the twin of the best out of it the other way
                if best[v] != Some(e.to) && best[e.to ^ 1] != Some(v ^ 1) {
                    weak.push((v, e.to));
                }
            }
        }
        for (from, to) in weak {
            self.cut(from, to);
        }
    }

    /// The reads of the dead end that begins at `v`, when it runs into another path within `longest` reads.
    fn tip(&self, v: usize, longest: usize) -> Option<Vec<usize>> {
        if self.indegree(v) != 0 {
            return None;
        }
        let mut reads = vec![v / 2];
        let mut at = v;
        while reads.len() <= longest && self.out[at].len() == 1 {
            let next = self.out[at][0].to;
            if self.indegree(next) > 1 {
                return Some(reads);
            }
            at = next;
            reads.push(at / 2);
        }
        None
    }

    /// Cuts dead ends of at most `longest` reads that run into another path, the shortest first; was any cut?
    pub fn trim_tips(&mut self, longest: usize) -> bool {
        let mut found: Vec<(usize, usize)> = (0..self.nodes())
            .filter_map(|v| self.tip(v, longest).map(|t| (t.len(), v)))
            .collect();
        found.sort_unstable();
        let mut any = false;
        for (_, v) in found {
            // cutting one may have made another part of the way
            if let Some(reads) = self.tip(v, longest) {
                reads.into_iter().for_each(|r| self.remove_read(r));
                any = true;
            }
        }
        any
    }

    /// The way that begins with the edge `first` out of `start` and goes on through nodes with one edge in and one out, for at most
    /// `longest` reads.
    fn way(&self, start: usize, first: Edge, longest: usize) -> Way {
        let mut steps = vec![(start, first.ext)];
        let (mut at, mut length) = (first.to, first.ext);
        while steps.len() <= longest.min(self.gone.len())
            && self.indegree(at) == 1
            && self.out[at].len() == 1
        {
            let next = self.out[at][0];
            steps.push((at, next.ext));
            length += next.ext;
            at = next.to;
        }
        Way {
            steps,
            end: at,
            length,
            first,
        }
    }

    /// Where two ways from one node meet again at another within `longest` reads and are one stretch of the molecule (their lengths differ
    /// by no more than `fuzz` or a tenth, and `alike` says that their bases agree), cuts the one with fewer reads (on a tie, the one with
    /// the shorter overlap at its beginning); was any cut?
    pub fn pop_bubbles(&mut self, longest: usize, fuzz: usize, alike: Alike) -> bool {
        let mut any = false;
        for start in 0..self.nodes() {
            while self.out[start].len() > 1 {
                let ways: Vec<Way> = self.out[start]
                    .iter()
                    .map(|&first| self.way(start, first, longest))
                    .collect();
                // a way that comes back to the read it began at, either way round, is a loop through a repeat, not a second way; and two
                // parts of a molecule between copies of a repeat lie between the same nodes without being one stretch
                let pair = (0..ways.len())
                    .flat_map(|i| (i + 1..ways.len()).map(move |j| (i, j)))
                    .find(|&(i, j)| {
                        let (a, b) = (&ways[i], &ways[j]);
                        a.end == b.end
                            && a.end / 2 != start / 2
                            && a.length.abs_diff(b.length) <= fuzz.max(a.length.max(b.length) / 10)
                            && alike(&a.steps, &b.steps)
                    });
                let Some((i, j)) = pair else { break };
                let strength = |w: &Way| (w.reads(), w.first.overlap);
                let weak = if strength(&ways[i]) < strength(&ways[j]) {
                    &ways[i]
                } else {
                    &ways[j]
                };
                if weak.reads() == 0 {
                    self.cut(start, weak.first.to);
                } else {
                    for &(node, _) in &weak.steps[1..] {
                        self.remove_read(node / 2);
                    }
                }
                any = true;
            }
        }
        any
    }

    /// The whole of the tidying.
    pub fn simplify(&mut self, p: &Params, alike: Alike) {
        self.reduce(p.fuzz);
        self.keep_best();
        while self.trim_tips(p.max_tip) | self.pop_bubbles(p.max_bubble, p.fuzz, alike) {}
    }
}

#[cfg(test)]
mod tests;
