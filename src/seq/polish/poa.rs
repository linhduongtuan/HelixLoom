//! The partial-order graph of one window (Lee, Grasso and Sharlow, *Bioinformatics* 2002, 18:452; consensus after Lee, *Bioinformatics*
//! 2003, 19:999): written from the papers, with no other program's source read.
//!
//! The graph starts as the backbone, a chain of nodes. Each layer (a piece of a read) is **aligned to the graph** by dynamic programming
//! over the nodes in topological order, with a linear gap cost (`Scores`), globally: the whole layer against the whole graph, or, for a
//! layer that covers part of the window, against the nodes between the backbone places where it begins and ends (`Graph::add`). The
//! alignment is then **merged**: a base that meets its node's base adds one to the node's coverage; a base that differs takes the node
//! of that base among the alternatives of the same column (`column`), or makes one; an inserted base makes a node. Every step from one
//! base of the layer to the next adds to the edge between their nodes the weights of the two bases (a Phred quality, or 1).
//!
//! The **consensus** is a path from a node with no edge in to the node where the score ends highest. Each node takes the heaviest edge in
//! (a tie goes to the edge whose node has the higher score so far, then to the older edge), and its score is that edge's weight added to its
//! node's score: the *heaviest bundle* of the paper in its simple form, and not a heaviest path, which would favour a branch for being
//! long. This program's own choices: the end is the node of highest score (a tie goes to the later in the order), no "branch completion"
//! is made after it, and `min_coverage` cuts the ends of the path where fewer sequences pass than it says (`docs/POLISH.md`).

use std::collections::VecDeque;

const NONE: usize = usize::MAX;

/// What the alignment of a layer pays: a match, a mismatch and each base of a gap (the last two below zero).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Scores {
    pub matched: i32,
    pub mismatched: i32,
    pub gap: i32,
}

impl Default for Scores {
    /// The defaults that Racon's README gives.
    fn default() -> Self {
        Scores {
            matched: 3,
            mismatched: -5,
            gap: -4,
        }
    }
}

/// The most cells (nodes times bases of the layer, plus one) of the table of one alignment; a layer that needs more is not added.
pub const MAX_CELLS: usize = 8_000_000;

#[derive(Clone, Debug)]
struct Edge {
    from: usize,
    weight: u64,
}

/// One step of an alignment: the node (none for an inserted base) and the base of the layer (none for a node passed over).
type Step = (Option<usize>, Option<usize>);

#[derive(Clone, Debug)]
pub struct Graph {
    base: Vec<u8>,
    /// How many sequences pass through each node.
    coverage: Vec<u32>,
    incoming: Vec<Vec<Edge>>,
    outgoing: Vec<Vec<usize>>,
    /// The other nodes that stand where this one stands: a different base at the same place.
    column: Vec<Vec<usize>>,
    /// The nodes in an order that every edge follows, and the place of each in it (`NONE` for a node left out).
    order: Vec<usize>,
    rank: Vec<usize>,
    /// The backbone is the nodes 0 to this.
    backbone: usize,
}

/// The weight of a base: its quality, but never less than 1, so that a base of quality 0 still counts. A missing weight is 1.
fn weight_of(weights: &[u32], at: usize) -> u64 {
    u64::from(weights.get(at).copied().unwrap_or(1).max(1))
}

/// The table of an alignment, `(nodes + 1)` rows by `n + 1` columns: a cell is the best score of the first `j` bases ending at the node of
/// the row, `pair(i, j)` being the score of base `j` against node `i`.
fn fill(
    nodes: usize,
    n: usize,
    s: &Scores,
    before: &[Vec<usize>],
    pair: &dyn Fn(usize, usize) -> i32,
) -> Vec<i32> {
    let width = n + 1;
    let mut h = vec![0i32; (nodes + 1) * width];
    for (j, cell) in h.iter_mut().enumerate().take(width) {
        *cell = j as i32 * s.gap;
    }
    for (i, rows) in before.iter().enumerate() {
        let row = (i + 1) * width;
        for j in 0..=n {
            let mut best = i32::MIN / 2;
            for &p in rows {
                best = best.max(h[p * width + j] + s.gap);
                if j > 0 {
                    best = best.max(h[p * width + j - 1] + pair(i, j));
                }
            }
            if j > 0 {
                best = best.max(h[row + j - 1] + s.gap);
            }
            h[row + j] = best;
        }
    }
    h
}

/// The first of the greatest values: ties go to the earlier.
fn first_max(items: impl Iterator<Item = (usize, i64)>) -> Option<usize> {
    let mut best: Option<(usize, i64)> = None;
    for (item, value) in items {
        if best.is_none_or(|(_, top)| value > top) {
            best = Some((item, value));
        }
    }
    best.map(|(item, _)| item)
}

impl Graph {
    /// The backbone as a chain of nodes; `weights` are its base qualities (a base without one weighs 1).
    pub fn new(backbone: &[u8], weights: &[u32]) -> Graph {
        let n = backbone.len();
        let mut g = Graph {
            base: backbone.to_vec(),
            coverage: vec![1; n],
            incoming: vec![Vec::new(); n],
            outgoing: vec![Vec::new(); n],
            column: vec![Vec::new(); n],
            order: Vec::new(),
            rank: Vec::new(),
            backbone: n,
        };
        for at in 1..n {
            let step = weight_of(weights, at - 1) + weight_of(weights, at);
            g.link(at - 1, at, step);
        }
        g.sort();
        g
    }

    /// Whether the order covers every node, which it does while the graph has no cycle.
    #[cfg(test)]
    pub fn is_ordered(&self) -> bool {
        self.order.len() == self.base.len()
    }

    fn link(&mut self, from: usize, to: usize, weight: u64) {
        match self.incoming[to].iter_mut().find(|e| e.from == from) {
            Some(edge) => edge.weight += weight,
            None => {
                self.incoming[to].push(Edge { from, weight });
                self.outgoing[from].push(to);
            }
        }
    }

    fn new_node(&mut self, base: u8) -> usize {
        self.base.push(base);
        self.coverage.push(0);
        self.incoming.push(Vec::new());
        self.outgoing.push(Vec::new());
        self.column.push(Vec::new());
        self.base.len() - 1
    }

    /// The nodes in an order that every edge follows (Kahn's, taking the nodes that are free in the order of their numbers, so that the
    /// order is always the same). A cycle cannot be made (a base goes only to a node later than the one before it, and the alternatives
    /// of a column are never joined by an edge); were one made, its nodes would only be left out of the order.
    fn sort(&mut self) {
        let n = self.base.len();
        let mut waiting: Vec<usize> = self.incoming.iter().map(Vec::len).collect();
        let mut free: VecDeque<usize> = (0..n).filter(|&v| waiting[v] == 0).collect();
        let mut order = Vec::with_capacity(n);
        while let Some(v) = free.pop_front() {
            order.push(v);
            for &next in &self.outgoing[v] {
                waiting[next] -= 1;
                if waiting[next] == 0 {
                    free.push_back(next);
                }
            }
        }
        self.rank = vec![NONE; n];
        for (place, &v) in order.iter().enumerate() {
            self.rank[v] = place;
        }
        self.order = order;
    }

    /// The nodes that an alignment may use, in order: all of them, or those from the column of backbone base `begin` to that of base
    /// `end - 1`. A span that is not within the backbone means all.
    fn part(&self, span: Option<(usize, usize)>) -> Vec<usize> {
        let ranks = |v: usize| -> Vec<usize> {
            std::iter::once(v)
                .chain(self.column[v].iter().copied())
                .map(|u| self.rank[u])
                .filter(|&r| r != NONE)
                .collect()
        };
        let Some((begin, end)) = span.filter(|&(b, e)| b < e && e <= self.backbone) else {
            return self.order.clone();
        };
        match (
            ranks(begin).into_iter().min(),
            ranks(end - 1).into_iter().max(),
        ) {
            (Some(lo), Some(hi)) if lo <= hi => self.order[lo..=hi].to_vec(),
            _ => self.order.clone(),
        }
    }

    /// Adds a layer: its bases `seq` with their qualities `weights`, aligned to the whole graph (`span` none) or to the part of it
    /// between backbone bases `span.0` and `span.1 - 1`. `false`, and the graph as it was, when the layer is empty or its table would
    /// have more than `MAX_CELLS` cells.
    pub fn add(
        &mut self,
        seq: &[u8],
        weights: &[u32],
        span: Option<(usize, usize)>,
        scores: &Scores,
    ) -> bool {
        let nodes = self.part(span);
        if seq.is_empty()
            || nodes.is_empty()
            || nodes.len().saturating_mul(seq.len() + 1) > MAX_CELLS
        {
            return false;
        }
        let steps = self.align(&nodes, seq, scores);
        if !self.merge(&steps, seq, weights) {
            return false;
        }
        self.sort();
        true
    }

    /// The best global alignment of `seq` to the graph made of `nodes` (in order): the table is `rows` (the start, then each node) by
    /// the bases of `seq` and one. A cell is the best score of the first `j` bases ending at the node: with a base against the node,
    /// with the node passed over, or with a base inserted after it. The alignment ends at the best of the nodes that no other node of
    /// `nodes` follows.
    fn align(&self, nodes: &[usize], seq: &[u8], s: &Scores) -> Vec<Step> {
        let (m, n) = (nodes.len(), seq.len());
        let width = n + 1;
        let mut row_of = vec![NONE; self.base.len()];
        for (i, &v) in nodes.iter().enumerate() {
            row_of[v] = i + 1;
        }
        let before = self.rows_before(nodes, &row_of);
        let pair = |node: usize, j: usize| {
            if self.base[node] == seq[j - 1] {
                s.matched
            } else {
                s.mismatched
            }
        };
        let h = fill(nodes.len(), n, s, &before, &|i, j| pair(nodes[i], j));
        let ends = (0..m)
            .filter(|&i| {
                self.outgoing[nodes[i]]
                    .iter()
                    .all(|&next| row_of[next] == NONE)
            })
            .map(|i| (i + 1, i64::from(h[(i + 1) * width + n])));
        let end = first_max(ends).unwrap_or(m);
        trace(&h, &before, nodes, end, (n, s, &pair))
    }

    /// For each node of `nodes`, the rows of the table of the nodes that lead to it; the start (row 0) when none of them is in the part.
    fn rows_before(&self, nodes: &[usize], row_of: &[usize]) -> Vec<Vec<usize>> {
        nodes
            .iter()
            .map(|&v| {
                let rows: Vec<usize> = self.incoming[v]
                    .iter()
                    .map(|e| row_of[e.from])
                    .filter(|&r| r != NONE)
                    .collect();
                if rows.is_empty() {
                    vec![0]
                } else {
                    rows
                }
            })
            .collect()
    }

    /// Puts the aligned layer into the graph, from its first base that meets a node to its last: the bases before and after hang on
    /// nothing (a node with no edge in or out), and the heaviest path would start or end at one of them whatever the other layers say,
    /// since the backbone's first node would have no other edge in. `false` when no base meets a node.
    fn merge(&mut self, steps: &[Step], seq: &[u8], weights: &[u32]) -> bool {
        let meets = |s: &Step| s.0.is_some() && s.1.is_some();
        let (Some(first), Some(last)) =
            (steps.iter().position(meets), steps.iter().rposition(meets))
        else {
            return false;
        };
        let mut previous: Option<(usize, u64)> = None;
        for &(node, at) in &steps[first..=last] {
            let Some(j) = at else { continue };
            let weight = weight_of(weights, j);
            let target = match node {
                Some(v) => self.node_for(v, seq[j]),
                None => self.new_node(seq[j]),
            };
            self.coverage[target] += 1;
            if let Some((before, before_weight)) = previous {
                self.link(before, target, before_weight + weight);
            }
            previous = Some((target, weight));
        }
        true
    }

    /// The node for base `base` at the column of node `v`: `v` itself, an alternative that has the base, or a new alternative.
    fn node_for(&mut self, v: usize, base: u8) -> usize {
        if self.base[v] == base {
            return v;
        }
        if let Some(&same) = self.column[v].iter().find(|&&a| self.base[a] == base) {
            return same;
        }
        let family: Vec<usize> = std::iter::once(v)
            .chain(self.column[v].iter().copied())
            .collect();
        let new = self.new_node(base);
        for &member in &family {
            self.column[member].push(new);
        }
        self.column[new] = family;
        new
    }

    /// The path of the heaviest bundle, from a node with no edge in to the end.
    fn heaviest(&self) -> Vec<usize> {
        let n = self.base.len();
        let mut score = vec![0u64; n];
        let mut back = vec![NONE; n];
        for &v in &self.order {
            let mut best: Option<&Edge> = None;
            for e in &self.incoming[v] {
                let better = best.is_none_or(|b| {
                    e.weight > b.weight || (e.weight == b.weight && score[e.from] > score[b.from])
                });
                if better {
                    best = Some(e);
                }
            }
            if let Some(e) = best {
                back[v] = e.from;
                score[v] = score[e.from] + e.weight;
            }
        }
        // the last of the nodes of the highest score
        let end = self
            .order
            .iter()
            .copied()
            .fold(None, |top: Option<usize>, v| match top {
                Some(t) if score[t] > score[v] => Some(t),
                _ => Some(v),
            });
        let mut path = Vec::new();
        let mut at = end.unwrap_or(NONE);
        while at != NONE {
            path.push(at);
            at = back[at];
        }
        path.reverse();
        path
    }

    /// The bases of the heaviest path. Each end is cut back past the nodes through which fewer than `min_coverage` sequences pass (the
    /// backbone counts as one); when that would leave nothing, nothing is cut.
    #[cfg(test)]
    pub fn consensus(&self, min_coverage: f64) -> Vec<u8> {
        self.consensus_ends(min_coverage, min_coverage)
    }

    /// As `consensus`, with a bar of its own for each end: the start is cut back past the nodes with fewer than `min_start` sequences
    /// through them, the end past those with fewer than `min_end`. A bar of 0 cuts nothing.
    pub fn consensus_ends(&self, min_start: f64, min_end: f64) -> Vec<u8> {
        let path = self.heaviest();
        let enough = |v: usize, bar: f64| f64::from(self.coverage[v]) >= bar;
        let from = path.iter().position(|&v| enough(v, min_start));
        let to = path.iter().rposition(|&v| enough(v, min_end));
        let kept = match (from, to) {
            (Some(from), Some(to)) if from <= to => &path[from..=to],
            _ => &path[..],
        };
        kept.iter().map(|&v| self.base[v]).collect()
    }
}

/// The steps of the alignment, found by walking back from the end node's cell at the last base and taking, at each cell, the way that
/// made it: a base against the node first, then the node passed over, then a base inserted.
fn trace(
    h: &[i32],
    before: &[Vec<usize>],
    nodes: &[usize],
    end_row: usize,
    (n, s, pair): (usize, &Scores, &dyn Fn(usize, usize) -> i32),
) -> Vec<Step> {
    let width = n + 1;
    let (mut row, mut j) = (end_row, n);
    let mut steps = Vec::new();
    while row != 0 || j != 0 {
        let here = h[row * width + j];
        if row == 0 {
            steps.push((None, Some(j - 1)));
            j -= 1;
            continue;
        }
        let node = nodes[row - 1];
        let rows = &before[row - 1];
        if j > 0 {
            let score = pair(node, j);
            if let Some(&p) = rows.iter().find(|&&p| h[p * width + j - 1] + score == here) {
                steps.push((Some(node), Some(j - 1)));
                (row, j) = (p, j - 1);
                continue;
            }
        }
        if let Some(&p) = rows.iter().find(|&&p| h[p * width + j] + s.gap == here) {
            steps.push((Some(node), None));
            row = p;
            continue;
        }
        if j == 0 {
            // cannot be: the table was made by these very rules
            break;
        }
        steps.push((None, Some(j - 1)));
        j -= 1;
    }
    steps.reverse();
    steps
}
