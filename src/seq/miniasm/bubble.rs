//! Bubble popping (`asg_pop_bubble` and `asg_bub_pop1`): from a vertex with several ways on, a walk in topological order until all the
//! ways have come together in one vertex; then one path from the start to there is kept and everything else of the walk is removed.

use super::graph::Graph;

#[derive(Clone, Copy, Default)]
struct Seen {
    reached: bool,
    /// The vertex before this one on the path that is kept.
    parent: u32,
    /// The shortest way here from the start, in bases.
    distance: u64,
    /// The most reads on a way here, as miniasm counts them: nought until a vertex is reached a second time.
    reads: u32,
    /// The ways in that have not been walked.
    waiting: usize,
}

/// Pops the bubbles of at most `max_dist` bases; says how many, and how many dead ends inside them went too.
pub fn pop(g: &mut Graph, max_dist: u32) -> (usize, usize) {
    if !g.symmetric() {
        g.symmetrise();
    }
    let mut seen = vec![Seen::default(); g.vertices() as usize];
    let (mut bubbles, mut tips) = (0, 0);
    for v in 0..g.vertices() {
        if g.gone(v >> 1) || g.live(v).count() < 2 {
            continue;
        }
        if let Some(dead_ends) = pop_from(g, v, u64::from(max_dist), &mut seen) {
            bubbles += 1;
            tips += dead_ends;
        }
    }
    if bubbles > 0 {
        g.cleanup();
    }
    (bubbles, tips)
}

/// What a walk from one vertex has been over.
#[derive(Default)]
struct Walk {
    /// Vertices all of whose ways in have been walked, and that go on.
    open: Vec<u32>,
    reached: Vec<u32>,
    /// Places of arcs in the graph.
    arcs: Vec<usize>,
    dead_ends: usize,
}

/// Walks from `start`. `true` when the ways come together in one vertex, which is then the only one left open.
fn walk(g: &Graph, start: u32, max_dist: u64, seen: &mut [Seen], w: &mut Walk) -> bool {
    let mut pending = 0usize;
    w.open.push(start);
    seen[start as usize] = Seen::default();
    while let Some(v) = w.open.pop() {
        let here = seen[v as usize];
        for i in g.out(v) {
            let a = g.arcs()[i];
            // a way back to the start, removed or not: no bubble
            if a.to == start {
                return false;
            }
            if a.removed {
                continue;
            }
            w.arcs.push(i);
            let distance = here.distance + u64::from(a.len);
            if distance > max_dist {
                return false;
            }
            let to = &mut seen[a.to as usize];
            if !to.reached {
                *to = Seen {
                    reached: true,
                    parent: v,
                    distance,
                    reads: 0,
                    waiting: g.live(a.to ^ 1).count(),
                };
                w.reached.push(a.to);
                pending += 1;
            } else {
                let reads = here.reads + 1;
                if reads > to.reads || (reads == to.reads && distance > to.distance) {
                    to.parent = v;
                }
                to.reads = to.reads.max(reads);
                to.distance = to.distance.min(distance);
            }
            // in a symmetric graph there is always a way in left to count
            let Some(left) = to.waiting.checked_sub(1) else {
                return false;
            };
            to.waiting = left;
            if left == 0 {
                if g.out(a.to).is_empty() {
                    w.dead_ends += 1;
                } else {
                    w.open.push(a.to);
                }
                pending -= 1;
            }
        }
        if w.open.len() == 1 && pending == 0 {
            return true;
        }
    }
    false
}

fn pop_from(g: &mut Graph, start: u32, max_dist: u64, seen: &mut [Seen]) -> Option<usize> {
    let mut w = Walk::default();
    let found = walk(g, start, max_dist, seen, &mut w);
    if found {
        keep_one_path(g, start, seen, &w);
    }
    for &v in &w.reached {
        seen[v as usize] = Seen::default();
    }
    found.then_some(w.dead_ends)
}

/// Removes everything the walk went over, then puts back the path from the start to where it ended (`asg_bub_backtrack`).
fn keep_one_path(g: &mut Graph, start: u32, seen: &[Seen], w: &Walk) {
    for &v in &w.reached {
        g.set_gone(v >> 1, true);
    }
    for &i in &w.arcs {
        let a = g.arcs()[i];
        g.set_removed_at(i, true);
        g.set_removed(a.to ^ 1, a.from ^ 1, true);
    }
    let Some(&(mut v)) = w.open.first() else {
        return;
    };
    // the parents lead back to the start, in fewer steps than there are vertices of the walk
    for _ in 0..w.reached.len() {
        let u = seen[v as usize].parent;
        g.set_gone(v >> 1, false);
        g.set_removed(u, v, false);
        g.set_removed(v ^ 1, u ^ 1, false);
        v = u;
        if v == start {
            break;
        }
    }
}
