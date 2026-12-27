//! Cleaning the string graph: the short paths of `asg.c` (dead ends, single reads between a fork and a join, small loops) and the order
//! of the steps of `main.c`.

use super::bubble;
use super::graph::Graph;
use super::Options;

/// What is found going on from a vertex.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Next {
    DeadEnd,
    /// Several ways on.
    Fork,
    /// One way on, to a vertex that has another way in.
    Join,
    /// One way on, and the only way into that vertex.
    One(u32),
}

fn next(g: &Graph, v: u32) -> Next {
    let mut live = g.live(v);
    let Some(a) = live.next() else {
        return Next::DeadEnd;
    };
    if live.next().is_some() {
        return Next::Fork;
    }
    match g.live(a.to ^ 1).count() {
        1 => Next::One(a.to),
        _ => Next::Join,
    }
}

/// The path from `v` for as long as it is without branches, of at most `most` steps (one at least), and what it ran into: `None` when
/// the steps ran out.
fn extend(g: &Graph, v: u32, most: u32) -> (Vec<u32>, Option<Next>) {
    let mut path = vec![v];
    let mut at = v;
    for _ in 0..most.min(g.vertices()).max(1) {
        match next(g, at) {
            Next::One(to) => {
                path.push(to);
                at = to;
            }
            end => return (path, Some(end)),
        }
    }
    (path, None)
}

/// Removes the reads of every path that begins at a vertex which `begins` says yes to (by what is found going back from it) and ends in
/// a way `ends` says yes to. Says how many paths.
fn cut_paths(g: &mut Graph, most: u32, begins: fn(Next) -> bool, ends: fn(Next) -> bool) -> usize {
    let mut cut = 0;
    for v in 0..g.vertices() {
        // going on from the other strand of `v` is going back from `v`
        if g.gone(v >> 1) || !begins(next(g, v ^ 1)) {
            continue;
        }
        let (path, end) = extend(g, v, most);
        if !end.is_some_and(ends) {
            continue;
        }
        for x in path {
            g.remove_read(x >> 1);
        }
        cut += 1;
    }
    if cut > 0 {
        g.cleanup();
    }
    cut
}

/// Dead ends: paths with no way in that end, or run into something, within `most` steps (`asg_cut_tip`).
pub fn cut_tips(g: &mut Graph, most: u32) -> usize {
    cut_paths(g, most, |b| b == Next::DeadEnd, |_| true)
}

/// Paths of at most `most` steps from a fork to a join (`asg_cut_internal`).
pub fn cut_internal(g: &mut Graph, most: u32) -> usize {
    cut_paths(g, most, |b| b == Next::Join, |e| e == Next::Join)
}

/// A loop `w -> v .. t -> w^1`: when `w` also goes to `t^1` with a shorter overlap than to `v`, that arc goes (`asg_cut_biloop`).
pub fn cut_biloops(g: &mut Graph, most: u32) -> usize {
    let mut cut = 0;
    for v in 0..g.vertices() {
        if g.gone(v >> 1) || next(g, v ^ 1) != Next::Join {
            continue;
        }
        let (path, end) = extend(g, v, most);
        if end != Some(Next::Fork) {
            continue;
        }
        let (Some(&last), Some(back)) = (path.last(), g.live(v ^ 1).next()) else {
            continue;
        };
        let (w, x) = (back.to ^ 1, last ^ 1);
        let overlap = |to| g.live(w).filter(|a| a.to == to).map(|a| a.overlap).last();
        if overlap(v).unwrap_or(0) > overlap(x).unwrap_or(0) {
            g.set_removed(w, x, true);
            g.set_removed(x ^ 1, w ^ 1, true);
            cut += 1;
        }
    }
    if cut > 0 {
        g.cleanup();
    }
    cut
}

#[derive(Default)]
struct Done {
    tips: usize,
    bubbles: usize,
    short: usize,
}

impl Done {
    /// Dead ends and bubbles, which are looked for again after every step that removes arcs.
    fn tidy(&mut self, g: &mut Graph, o: &Options) {
        self.tips += cut_tips(g, o.max_tip);
        let (bubbles, tips) = bubble::pop(g, o.bubble_dist);
        self.bubbles += bubbles;
        self.tips += tips;
    }

    fn drop_short(&mut self, g: &mut Graph, o: &Options, ratio: f32) {
        let removed = g.drop_short(ratio);
        self.short += removed;
        if removed > 0 {
            self.tidy(g, o);
        }
    }
}

/// Step 4 of miniasm, as far as `-S` lets it go.
pub fn layout(g: &mut Graph, o: &Options, notes: &mut Vec<String>) {
    let arcs = g.arcs().len();
    let (mut done, mut reduced, mut internal, mut loops) = (Done::default(), 0, 0, 0);
    if o.stage >= 6 {
        reduced = g.reduce_transitive(o.gap_fuzz);
    }
    if o.stage >= 7 {
        done.tidy(g, o);
    }
    if o.stage >= 9 {
        for round in 0..o.rounds {
            // from -r's second number to its first; miniasm's formula divides by nought for one round
            let step = (o.max_drop - o.min_drop) / o.rounds.saturating_sub(1).max(1) as f32;
            done.drop_short(g, o, o.min_drop + step * round as f32);
        }
    }
    if o.stage >= 10 {
        internal = cut_internal(g, 1);
        loops = cut_biloops(g, o.max_tip);
        done.tidy(g, o);
    }
    if o.stage >= 11 {
        done.drop_short(g, o, o.final_drop);
    }
    notes.push(format!(
        "String graph: {arcs} arcs, {} left; {reduced} reduced as transitive, {} short overlaps, {} dead ends, {} bubbles, {internal} \
         internal reads and {loops} small loops removed.",
        g.arcs().len(),
        done.short,
        done.tips,
        done.bubbles
    ));
}
