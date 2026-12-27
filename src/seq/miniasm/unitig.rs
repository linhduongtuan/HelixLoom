//! Unitigs: the paths of the string graph that have no branch, how they join, and their bases (`ma_ug_gen` and `ma_ug_seq`). The bases
//! are pieces of reads put one after another; there is no consensus, so a unitig is as wrong as the reads are.

use super::graph::Graph;
use super::input::Read;
use super::select::{Arc, Region};
use super::Options;
use crate::seq::dna::revcom;
use crate::seq::variants::reads::Read as Bases;
use std::collections::{HashMap, VecDeque};

#[derive(Debug)]
pub struct Unitig {
    /// The vertices of the string graph, each with the number of its bases that the unitig takes.
    pub path: Vec<(u32, u32)>,
    pub length: u64,
    /// The first vertex and the other strand of the last; `None` for a circle.
    pub ends: Option<(u32, u32)>,
    pub bases: Option<Vec<u8>>,
}

#[derive(Debug)]
pub struct Unitigs {
    pub unitigs: Vec<Unitig>,
    /// Arcs between the ends of unitigs; a vertex here is `unitig << 1 | strand`.
    pub links: Vec<Arc>,
}

/// The unitig that vertex `v` is on: forwards from it, and then, unless it came round to `v`, backwards.
fn path_through(g: &Graph, v: u32, taken: &mut [bool]) -> Unitig {
    let mut path = VecDeque::new();
    let (mut first, mut last) = (v, v);
    let mut circle = false;
    taken[v as usize] = true;
    // `taken` also ends the walks of a graph that is not symmetric (-S under 7), which could go round for ever
    while let [a] = g.arcs()[g.out(last)] {
        if g.out(a.to ^ 1).len() != 1 || (a.to != v && taken[a.to as usize]) {
            break;
        }
        taken[a.to as usize] = true;
        taken[(last ^ 1) as usize] = true;
        path.push_back((last, a.len));
        last = a.to;
        if a.to == v {
            circle = true;
            break;
        }
    }
    if !circle {
        path.push_back((last, g.length(last >> 1)));
        while let [back] = g.arcs()[g.out(first ^ 1)] {
            let w = back.to ^ 1;
            let [a] = g.arcs()[g.out(w)] else { break };
            if taken[w as usize] {
                break;
            }
            taken[first as usize] = true;
            taken[(w ^ 1) as usize] = true;
            path.push_front((w, a.len));
            first = w;
        }
        taken[first as usize] = true;
        taken[(last ^ 1) as usize] = true;
    }
    Unitig {
        length: path.iter().map(|&(_, len)| u64::from(len)).sum(),
        path: path.into(),
        ends: (!circle).then_some((first, last ^ 1)),
        bases: None,
    }
}

/// The unitigs of a cleaned graph, in the order of their first read on a walk, and the links between them. A read without any arc is in
/// none, as miniasm has it.
pub fn unitigs(g: &Graph) -> Unitigs {
    let mut taken = vec![false; g.vertices() as usize];
    let mut unitigs = Vec::new();
    for v in 0..g.vertices() {
        if !g.gone(v >> 1) && !g.out(v).is_empty() && !taken[v as usize] {
            unitigs.push(path_through(g, v, &mut taken));
        }
    }
    // the end of the string graph's vertex that a unitig begins or ends with
    let mut end_of = vec![None; g.vertices() as usize];
    for (i, u) in unitigs.iter().enumerate() {
        if let Some((first, last)) = u.ends {
            end_of[first as usize] = Some((i as u32) << 1);
            end_of[last as usize] = Some((i as u32) << 1 | 1);
        }
    }
    let mut links: Vec<Arc> = g
        .arcs()
        .iter()
        .filter_map(|a| {
            let from = end_of[(a.from ^ 1) as usize]? ^ 1;
            let to = end_of[a.to as usize]?;
            let length = unitigs[(from >> 1) as usize].length;
            // miniasm: 1 where the overlap is longer than the unitig
            let len = length
                .checked_sub(u64::from(a.overlap))
                .map_or(1, |n| u32::try_from(n).unwrap_or(u32::MAX));
            Some(Arc::new(from, to, len, a.overlap))
        })
        .collect();
    links.sort_by_key(|a| (a.from, a.len));
    Unitigs { unitigs, links }
}

impl Unitigs {
    pub fn summary(&self, o: &Options) -> String {
        if self.unitigs.is_empty() {
            return format!(
                "No unitig is left. Are the reads shorter than -s ({}), covered fewer than -c ({}) times, or so few that they are cut \
                 as a dead end (-e {})?",
                o.min_span, o.min_cover, o.max_tip
            );
        }
        let total: u64 = self.unitigs.iter().map(|u| u.length).sum();
        let longest = self.unitigs.iter().map(|u| u.length).max().unwrap_or(0);
        let circles = self.unitigs.iter().filter(|u| u.ends.is_none()).count();
        format!(
            "Unitigs: {} ({circles} circular), {total} bases, the longest {longest}.",
            self.unitigs.len()
        )
    }
}

/// The kept part of each read of the layout. Every one of them must be among `bases`, at the length the PAF gives it.
fn pieces(
    unitigs: &[Unitig],
    reads: &[Read],
    kept: Option<&[Region]>,
    bases: Vec<Bases>,
) -> Result<Vec<Vec<u8>>, String> {
    let numbers: HashMap<&str, usize> = reads
        .iter()
        .enumerate()
        .map(|(i, r)| (r.name.as_str(), i))
        .collect();
    let mut wanted = vec![false; reads.len()];
    for &(v, _) in unitigs.iter().flat_map(|u| &u.path) {
        wanted[(v >> 1) as usize] = true;
    }
    let mut had = vec![false; reads.len()];
    let mut out = vec![Vec::new(); reads.len()];
    for b in bases {
        let Some(&i) = numbers.get(b.name.as_str()) else {
            continue;
        };
        let (name, length) = (&b.name, reads[i].length);
        if b.seq.len() != length as usize {
            return Err(format!(
                "-f: read {name} is {} bases there and {length} in the PAF.",
                b.seq.len()
            ));
        }
        if had[i] {
            return Err(format!("-f: read {name} is there twice."));
        }
        had[i] = true;
        if !wanted[i] {
            continue;
        }
        if !b.seq.iter().all(u8::is_ascii_alphabetic) {
            return Err(format!("-f: read {name} holds something that is no base."));
        }
        out[i] = match kept {
            Some(kept) => b.seq[kept[i].start as usize..kept[i].end as usize].to_vec(),
            None => b.seq,
        };
    }
    let mut missing = (0..reads.len()).filter(|&i| wanted[i] && !had[i]);
    if let Some(first) = missing.next() {
        return Err(format!(
            "-f: {} reads of the layout are not there, among them {}.",
            1 + missing.count(),
            reads[first].name
        ));
    }
    Ok(out)
}

/// Fills in the bases of every unitig from the reads.
pub fn add_bases(
    found: &mut Unitigs,
    reads: &[Read],
    kept: Option<&[Region]>,
    bases: Vec<Bases>,
) -> Result<(), String> {
    let pieces = pieces(&found.unitigs, reads, kept, bases)?;
    for u in &mut found.unitigs {
        let mut out = Vec::new();
        for &(v, len) in &u.path {
            let piece = &pieces[(v >> 1) as usize];
            let rest = piece
                .len()
                .checked_sub(len as usize)
                .ok_or_else(|| format!("A unitig takes more of read {} than is kept.", v >> 1))?;
            // the first `len` bases of the strand of the vertex
            if v & 1 == 0 {
                out.extend_from_slice(&piece[..len as usize]);
            } else {
                out.extend(revcom(&piece[rest..]));
            }
        }
        u.bases = Some(out);
    }
    Ok(())
}
