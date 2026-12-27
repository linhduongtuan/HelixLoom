//! Each rule on a case small enough to work out by hand, then reads simulated from a random genome all the way through.

use super::clean::{cut_biloops, cut_internal, cut_tips};
use super::graph::Graph;
use super::input::{self, Hit, Overlaps};
use super::select::{self, classify, Arc, Kind, Region};
use super::unitig::{self, Unitig};
use super::*;
use crate::seq::dna::revcom;
use crate::seq::minimap::sim::{genome, read, Rng};
use crate::seq::variants::reads::Read;

mod command;
mod layout;
mod rules;
mod whole;

// ---- helpers ----------------------------------------------------------------------------------------------------------------

fn hit(q: u32, qs: u32, qe: u32, rev: bool, t: u32, ts: u32, te: u32) -> Hit {
    Hit {
        q,
        qs,
        qe,
        t,
        ts,
        te,
        rev,
        matches: qe - qs,
        block: qe - qs,
    }
}

fn region(start: u32, end: u32) -> Region {
    Region {
        start,
        end,
        dropped: false,
    }
}

/// The vertex of read `r` read forwards, and backwards.
fn fw(r: u32) -> u32 {
    r << 1
}
fn bw(r: u32) -> u32 {
    r << 1 | 1
}

/// A symmetric graph of `reads` reads of 10,000 bases: for each `(u, v, len)`, the arc `u -> v` that leaves `len` bases of `u` before `v`
/// begins, and the arc of the other strand.
fn graph(reads: u32, links: &[(u32, u32, u32)]) -> Graph {
    const L: u32 = 10_000;
    let mut arcs = Vec::new();
    for &(from, to, len) in links {
        let overlap = L - len;
        arcs.push(Arc::new(from, to, len, overlap));
        arcs.push(Arc::new(to ^ 1, from ^ 1, L - overlap, overlap));
    }
    Graph::new(vec![L; reads as usize], vec![false; reads as usize], arcs)
}

/// The arcs as `(from, to)`, sorted.
fn arcs(g: &Graph) -> Vec<(u32, u32)> {
    let mut out: Vec<(u32, u32)> = g.arcs().iter().map(|a| (a.from, a.to)).collect();
    out.sort_unstable();
    out
}

fn alive(g: &Graph) -> Vec<u32> {
    (0..g.reads() as u32).filter(|&r| !g.gone(r)).collect()
}

fn parse(paf: &str, o: &Options) -> Result<Overlaps, String> {
    input::read(&mut || Ok(Box::new(paf.as_bytes())), o)
}

fn run(paf: &str, bases: Option<Vec<Read>>, o: &Options, want: Output) -> Result<String, String> {
    assemble(&mut || Ok(Box::new(paf.as_bytes())), bases, o, want)
        .map(|a| String::from_utf8(a.text).expect("text"))
}

// ---- options ----------------------------------------------------------------------------------------------------------------

#[test]
fn the_defaults_are_those_of_miniasm() {
    let o = Options::default();
    assert_eq!(
        (o.min_span, o.min_match, o.min_cover, o.max_hang),
        (2000, 100, 3, 1000)
    );
    assert_eq!((o.min_identity, o.int_frac), (0.05, 0.8));
    assert_eq!(
        (o.gap_fuzz, o.rounds, o.bubble_dist, o.max_tip),
        (1000, 3, 50_000, 4)
    );
    assert_eq!((o.min_drop, o.max_drop, o.final_drop), (0.5, 0.7, 0.8));
    // the least overlap is the least span until it is given
    assert_eq!(o.min_overlap(), 2000);
    let o = Options { min_span: 700, ..o };
    assert_eq!(o.min_overlap(), 700);
}

// ---- exact reads, for the tests of whole runs and of the command ---------------------------------------------------------------------------------------

/// The overlaps of at least `least` bases between reads whose places on a genome are known: `(start, length, reverse)`.
fn exact_paf(places: &[(usize, usize, bool)], least: usize) -> String {
    let mut out = String::new();
    for (i, &(a, al, ar)) in places.iter().enumerate() {
        for (j, &(b, bl, br)) in places.iter().enumerate().skip(i + 1) {
            let (from, to) = (a.max(b), (a + al).min(b + bl));
            if to < from + least {
                continue;
            }
            let on = |start: usize, len: usize, rev: bool| match rev {
                false => (from - start, to - start),
                true => (start + len - to, start + len - from),
            };
            let ((qs, qe), (ts, te)) = (on(a, al, ar), on(b, bl, br));
            let n = to - from;
            let strand = if ar == br { '+' } else { '-' };
            out.push_str(&format!(
                "r{i}\t{al}\t{qs}\t{qe}\t{strand}\tr{j}\t{bl}\t{ts}\t{te}\t{n}\t{n}\t255\n"
            ));
        }
    }
    out
}

fn exact_reads(g: &[u8], places: &[(usize, usize, bool)]) -> Vec<Read> {
    places
        .iter()
        .enumerate()
        .map(|(i, &(start, len, rev))| {
            let part = &g[start..start + len];
            Read {
                name: format!("r{i}"),
                seq: if rev { revcom(part) } else { part.to_vec() },
                qual: Vec::new(),
            }
        })
        .collect()
}
