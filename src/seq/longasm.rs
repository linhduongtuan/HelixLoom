//! Assembly of long reads that are already corrected, and bridging of the contigs with the raw reads, after NECAT (Chen et al., *Nature
//! Communications* 2021, 12:60). `helixloom longasm`.
//!
//! 1. the longest reads, to a depth of the genome when its size is given (`longest`);
//! 2. each read cut to its longest stretch that good overlaps cover (`trim`);
//! 3. the overlaps again, and the poor ones and the reads covered too little or too much left out (`overlap`);
//! 4. a string graph: reads inside others set aside, edges that two others say taken out, the best edge into and out of each end kept, short
//!    dead ends and second ways cut (`graph`);
//! 5. the paths of the graph as contigs, circles among them (`contigs`);
//! 6. contigs joined where raw reads run from one into the next (`bridge`).
//!
//! NECAT states no licence, so **nothing of its code or text was used**: this follows the method as the paper describes it. The overlaps are
//! the program's mapper's, their classes those of miniasm's paper (Li 2016), and every number that the paper leaves to its supplementary notes
//! is this program's choice. NECAT was not run. Made for plasmids and small genomes: every read and every overlap is held in memory.

pub mod bridge;
pub mod cli;
pub mod contigs;
pub mod graph;
pub mod overlap;
pub mod trim;

pub use contigs::Contig;

use crate::seq::align::{align, Scoring};
use crate::seq::minimap::{map_read, Index, Options};
use crate::seq::variants::reads::Read;

#[derive(Clone, Debug, PartialEq)]
pub struct Params {
    /// The size of the genome, with which only the longest reads to `coverage` times it are used; all of them without.
    pub genome_size: Option<usize>,
    /// (40, as the paper.)
    pub coverage: usize,
    /// The k-mer and window of the minimizers.
    pub k: usize,
    pub w: usize,
    /// The shortest overlap that counts (500).
    pub min_overlap: usize,
    /// The lowest identity of an overlap, 0 to 1 (0.9, as the paper's trimming).
    pub min_identity: f64,
    /// The most that may hang over unaligned at the ends that two reads share (200), also how near an end counts as the end.
    pub max_overhang: usize,
    /// A read is left out when some base of it is covered by fewer or more overlaps than these, or the most and fewest differ by more.
    pub min_coverage: usize,
    pub max_coverage: Option<usize>,
    pub max_diff: Option<usize>,
    /// How far the lengths of two ways may differ and say the same edge (200).
    pub fuzz: usize,
    /// The longest dead end that is cut, and the longest way of a bubble, in reads.
    pub max_tip: usize,
    pub max_bubble: usize,
    /// A contig is written when it has this many reads at least, those inside others counted.
    pub min_reads: usize,
    pub bridge: bridge::Rules,
}

impl Default for Params {
    fn default() -> Self {
        Params {
            genome_size: None,
            coverage: 40,
            k: 15,
            w: 5,
            min_overlap: 500,
            min_identity: 0.9,
            max_overhang: 200,
            min_coverage: 1,
            max_coverage: None,
            max_diff: None,
            fuzz: 200,
            max_tip: 4,
            max_bubble: 10,
            min_reads: 3,
            bridge: bridge::Rules::default(),
        }
    }
}

/// What happened to the reads.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Stats {
    pub reads: usize,
    /// The longest ones, which are assembled.
    pub used: usize,
    pub trimmed: usize,
    /// Reads of which no good overlap covers any base.
    pub uncovered: usize,
    /// Reads left out for their coverage.
    pub filtered: usize,
    /// Reads that lie inside others.
    pub contained: usize,
    /// Links between contigs that raw reads made.
    pub bridged: usize,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Assembly {
    /// Longest first.
    pub contigs: Vec<Contig>,
    pub stats: Stats,
}

/// A size such as `5000`, `60k`, `4.6m` or `1g`, over zero.
pub fn parse_size(text: &str) -> Option<usize> {
    let number = text.trim_end_matches(['k', 'K', 'm', 'M', 'g', 'G']);
    let scale = match text.get(number.len()..)? {
        "" => 1.0,
        "k" | "K" => 1e3,
        "m" | "M" => 1e6,
        "g" | "G" => 1e9,
        _ => return None,
    };
    let size = number.parse::<f64>().ok()? * scale;
    (size >= 1.0 && size.is_finite()).then_some(size as usize)
}

/// The reads that are assembled: all of them, or with the size of the genome the longest until they hold `coverage` times its bases.
pub fn longest(reads: &[Read], p: &Params) -> Vec<Read> {
    let Some(size) = p.genome_size else {
        return reads.to_vec();
    };
    let mut order: Vec<usize> = (0..reads.len()).collect();
    order.sort_by_key(|&i| std::cmp::Reverse(reads[i].seq.len()));
    let wanted = size.saturating_mul(p.coverage);
    let mut bases = 0;
    order
        .into_iter()
        .take_while(|&i| {
            let more = bases < wanted;
            bases += reads[i].seq.len();
            more
        })
        .map(|i| reads[i].clone())
        .collect()
}

/// The bases of a way through the graph: of each node, those before the next node begins.
fn spelled(reads: &[Read], steps: &[(usize, usize)]) -> Vec<u8> {
    steps
        .iter()
        .flat_map(|&(node, far)| contigs::oriented(reads, node).into_iter().take(far))
        .collect()
}

/// Whether two stretches that lie between the same two reads hold the same bases but for errors: nine columns in ten of an alignment of
/// the whole of both match. Stretches too long to align whole are mapped, and the alignment must cover nine tenths of each.
pub fn same_stretch(a: &[u8], b: &[u8], p: &Params) -> bool {
    if let Ok(whole) = align(a, b, &Scoring::default(), false) {
        return whole.matches * 10 >= whole.columns * 9;
    }
    let o = Options {
        k: p.k,
        w: p.w,
        cigar: true,
        ..Options::default()
    };
    let Ok(index) = Index::build(vec![("a".to_string(), a.to_vec())], &o) else {
        return false;
    };
    map_read(&index, b, &o, &|_| false).iter().any(|h| {
        let most = |covered: usize, all: usize| covered * 10 >= all * 9;
        h.base.as_ref().is_some_and(|base| {
            base.matches * 10 >= base.block * 9
                && most(h.qend - h.qstart, b.len())
                && most(h.tend - h.tstart, a.len())
        })
    })
}

/// The contigs of corrected `reads`, joined with the `raw` reads where they run from one into another (none: no joining).
pub fn assemble(reads: &[Read], raw: &[Read], p: &Params) -> Result<Assembly, String> {
    if reads.is_empty() {
        return Err("There are no reads to assemble.".into());
    }
    let chosen = longest(reads, p);
    let mut stats = Stats {
        reads: reads.len(),
        used: chosen.len(),
        ..Stats::default()
    };
    let first = overlap::find(&chosen, p)?;
    let (trimmed, cut, dropped) = trim::trim(&chosen, &first, p);
    (stats.trimmed, stats.uncovered) = (cut, dropped);
    // ponytail: every pair is aligned again, though only pairs with a read that was cut need it
    let again = overlap::find(&trimmed, p)?;
    let lengths: Vec<usize> = trimmed.iter().map(|r| r.seq.len()).collect();
    let (kept, removed) = overlap::filter(&again, &lengths, p);
    stats.filtered = removed.iter().filter(|&&r| r).count();
    let (mut graph, contained) = graph::Graph::from_overlaps(&kept, &lengths, p);
    stats.contained = contained.iter().flatten().count();
    for (read, _) in removed.iter().enumerate().filter(|(_, &r)| r) {
        graph.remove_read(read);
    }
    graph.simplify(p, &|a, b| {
        same_stretch(&spelled(&trimmed, a), &spelled(&trimmed, b), p)
    });
    let made: Vec<Contig> = contigs::contigs(&graph, &trimmed, &contained)
        .into_iter()
        .filter(|c| c.reads >= p.min_reads)
        .collect();
    let (mut joined, bridged) = bridge::join(made, raw, &p.bridge)?;
    stats.bridged = bridged;
    joined.sort_by_key(|c| std::cmp::Reverse(c.seq.len()));
    Ok(Assembly {
        contigs: joined,
        stats,
    })
}

#[cfg(test)]
mod tests;
