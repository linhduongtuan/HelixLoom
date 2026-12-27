//! The string graph (`asg.c`, and `ma_sg_gen` of `asm.c`): a vertex for each strand of each read, the arcs of a vertex together and
//! sorted from the longest overlap to the shortest. An arc that is removed is first only marked; `cleanup` takes the marked ones out.
//! In a graph that is **symmetric** every arc `u -> v` has its other strand `v^1 -> u^1`.

use super::input::{Hit, Read};
use super::select::{classify, Arc, Kind, Region};
use super::Options;
use std::ops::Range;

pub struct Graph {
    lengths: Vec<u32>,
    gone: Vec<bool>,
    arcs: Vec<Arc>,
    /// The arcs of vertex `v` are `arcs[first[v]..first[v + 1]]`.
    first: Vec<usize>,
    symmetric: bool,
}

impl Graph {
    /// A graph of reads with these lengths, some of them left out, and these arcs between them.
    pub fn new(lengths: Vec<u32>, gone: Vec<bool>, mut arcs: Vec<Arc>) -> Graph {
        // by overlap (the longest first), and as they came where two are equal
        arcs.sort_by_key(|a| (a.from, a.len));
        let mut g = Graph {
            lengths,
            gone,
            arcs,
            first: Vec::new(),
            symmetric: false,
        };
        g.cleanup();
        g
    }

    /// The graph of the overlaps between the kept parts of reads (whole reads when `kept` is `None`).
    pub fn from_hits(reads: &[Read], kept: Option<&[Region]>, hits: &[Hit], o: &Options) -> Graph {
        let (lengths, mut gone): (Vec<u32>, Vec<bool>) = match kept {
            Some(kept) => kept.iter().map(|r| (r.len(), r.dropped)).unzip(),
            None => reads.iter().map(|r| (r.length, false)).unzip(),
        };
        let mut arcs = Vec::new();
        for h in hits {
            let q = h.q as usize;
            match classify(
                h,
                lengths[q],
                lengths[h.t as usize],
                i64::from(o.max_hang),
                o.int_frac,
                i64::from(o.min_overlap()),
            ) {
                Kind::Arc(a) if h.q != h.t => arcs.push(a),
                // a read that matches its own other strand end for end: an artefact of the instrument
                Kind::Arc(_) => gone[q] |= h.qs == h.ts && h.qe == h.te && h.rev,
                Kind::QueryContained => gone[q] = true,
                _ => {}
            }
        }
        Graph::new(lengths, gone, arcs)
    }

    #[cfg(test)]
    pub fn reads(&self) -> usize {
        self.lengths.len()
    }

    pub fn vertices(&self) -> u32 {
        // the reads are under 2^30
        2 * self.lengths.len() as u32
    }

    pub fn length(&self, read: u32) -> u32 {
        self.lengths[read as usize]
    }

    pub fn gone(&self, read: u32) -> bool {
        self.gone[read as usize]
    }

    /// Marks a read as left out, or takes the mark back; its arcs are not touched.
    pub fn set_gone(&mut self, read: u32, gone: bool) {
        self.gone[read as usize] = gone;
    }

    pub fn arcs(&self) -> &[Arc] {
        &self.arcs
    }

    /// Where the arcs of `v` are in `arcs()`, the marked ones among them.
    pub fn out(&self, v: u32) -> Range<usize> {
        self.first[v as usize]..self.first[v as usize + 1]
    }

    /// The arcs of `v` that are not marked.
    pub fn live(&self, v: u32) -> impl Iterator<Item = &Arc> {
        self.arcs[self.out(v)].iter().filter(|a| !a.removed)
    }

    pub fn set_removed_at(&mut self, i: usize, removed: bool) {
        self.arcs[i].removed = removed;
    }

    /// Marks (or unmarks) the arcs `from -> to`.
    pub fn set_removed(&mut self, from: u32, to: u32, removed: bool) {
        let range = self.out(from);
        for a in &mut self.arcs[range] {
            if a.to == to {
                a.removed = removed;
            }
        }
    }

    /// Leaves a read out and marks every arc that touches it.
    pub fn remove_read(&mut self, read: u32) {
        self.set_gone(read, true);
        for v in [read << 1, read << 1 | 1] {
            for i in self.out(v) {
                self.arcs[i].removed = true;
                let to = self.arcs[i].to;
                self.set_removed(to ^ 1, v ^ 1, true);
            }
        }
    }

    /// Takes out the marked arcs and those of reads that are left out, and finds each vertex's arcs again.
    pub fn cleanup(&mut self) {
        let gone = &self.gone;
        self.arcs
            .retain(|a| !a.removed && !gone[(a.from >> 1) as usize] && !gone[(a.to >> 1) as usize]);
        self.first = vec![0; 2 * self.lengths.len() + 1];
        for a in &self.arcs {
            self.first[a.from as usize + 1] += 1;
        }
        for v in 1..self.first.len() {
            self.first[v] += self.first[v - 1];
        }
    }

    pub fn symmetric(&self) -> bool {
        self.symmetric
    }

    /// Of several arcs between two vertices keeps the one of the longest overlap, then removes the arcs whose other strand is not
    /// there (`asg_symm`).
    pub fn symmetrise(&mut self) {
        let mut last_from = vec![u32::MAX; self.vertices() as usize];
        for a in &mut self.arcs {
            let seen = &mut last_from[a.to as usize];
            a.removed |= *seen == a.from;
            *seen = a.from;
        }
        self.cleanup();
        for i in 0..self.arcs.len() {
            let a = self.arcs[i];
            let other = &self.arcs[self.out(a.to ^ 1)];
            self.arcs[i].removed = !other.iter().any(|b| b.to == a.from ^ 1);
        }
        self.cleanup();
        self.symmetric = true;
    }

    /// Removes the arcs `v -> x` that a path `v -> w -> x` explains, the path being at most `fuzz` longer than the longest arc of `v`
    /// (Myers, 2005, as `asg_arc_del_trans`). Says how many.
    pub fn reduce_transitive(&mut self, fuzz: u32) -> usize {
        const NOT: u8 = 0;
        const NEIGHBOUR: u8 = 1;
        const EXPLAINED: u8 = 2;
        let mut mark = vec![NOT; self.vertices() as usize];
        let mut removed = 0;
        for v in 0..self.vertices() {
            let range = self.out(v);
            if range.is_empty() {
                continue;
            }
            for a in &self.arcs[range.clone()] {
                mark[a.to as usize] = NEIGHBOUR;
            }
            let longest = u64::from(self.arcs[range.end - 1].len) + u64::from(fuzz);
            for a in &self.arcs[range.clone()] {
                if mark[a.to as usize] != NEIGHBOUR {
                    continue;
                }
                for b in &self.arcs[self.out(a.to)] {
                    if u64::from(a.len) + u64::from(b.len) > longest {
                        break;
                    }
                    if mark[b.to as usize] != NOT {
                        mark[b.to as usize] = EXPLAINED;
                    }
                }
            }
            for a in &mut self.arcs[range] {
                if mark[a.to as usize] == EXPLAINED {
                    a.removed = true;
                    removed += 1;
                }
                mark[a.to as usize] = NOT;
            }
        }
        if removed > 0 {
            self.cleanup();
            self.symmetrise();
        }
        removed
    }

    /// At every vertex, removes the overlaps that are shorter than `ratio` of its longest (`asg_arc_del_short`). Says how many.
    pub fn drop_short(&mut self, ratio: f32) -> usize {
        let mut removed = 0;
        for v in 0..self.vertices() {
            let range = self.out(v);
            let Some((best, others)) = self.arcs[range].split_first_mut() else {
                continue;
            };
            let least = (f64::from(best.overlap as f32 * ratio) + 0.499) as u32;
            for a in others {
                if a.overlap < least {
                    a.removed = true;
                    removed += 1;
                }
            }
        }
        if removed > 0 {
            self.cleanup();
            self.symmetrise();
        }
        removed
    }
}
