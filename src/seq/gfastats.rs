//! Statistics and editing of genome assemblies in FASTA, FASTQ, GFA 1 and GFA 2, after **gfastats** (Formenti et al., *Bioinformatics*
//! 2022, 38:4214). `helixloom gfastats`. gfastats is under the MIT licence, so its README, its instruction list and its source were read;
//! this is a new program in Rust, not a copy of the C++. gfastats was not run, so no agreement of output with it is claimed.
//!
//! As gfastats does, everything read becomes one **assembly**: **segments** (stretches with no gap), **links** between their ends, and
//! **paths** (the scaffolds), each a walk over segments and gaps. A FASTA record is a path whose runs of N (or X) split it into segments
//! named `record.1`, `record.3`, with gaps `record.2` between. The statistics walk the paths; the outputs are written from them; the
//! editing instructions (`edit`) change them.
//!
//! **Where this differs from gfastats on purpose** (`docs/GFASTATS.md` has the list): AGP is written as AGP 2.1 (gap type `scaffold`,
//! not the gap's name); `--include-bed` with `--exclude-bed` keeps what is in the first and not in the second; a bubble is counted once;
//! N50 and its kin are found with whole numbers; lowercase `n` in a gap is not counted as a soft-masked base.

pub mod cli;
pub mod edit;
pub mod read;
pub mod stats;
pub mod write;

use std::collections::HashMap;

/// A segment as a link or a jump names it: its number, and whether the orientation is `-`.
pub type End = (usize, bool);

/// One name for a join and the same join read on the other strand.
pub fn canonical(from: End, to: End) -> (End, End) {
    (from, to).min(((to.0, !to.1), (from.0, !from.1)))
}

/// The bases that an overlap covers of the first segment (M, =, X and D) and of the second (M, =, X and I).
pub fn overlap_bases(cigar: &str) -> (usize, usize) {
    let (mut first, mut second, mut n) = (0usize, 0usize, 0usize);
    for c in cigar.chars() {
        match c.to_digit(10) {
            Some(d) => n = n.saturating_mul(10).saturating_add(d as usize),
            None => {
                if matches!(c, 'M' | '=' | 'X' | 'D') {
                    first = first.saturating_add(n);
                }
                if matches!(c, 'M' | '=' | 'X' | 'I') {
                    second = second.saturating_add(n);
                }
                n = 0;
            }
        }
    }
    (first, second)
}

/// For each way along a link, from one oriented segment to another, the bases of the second that the first has given already. The first
/// link between the two is the one that counts.
pub fn overlaps_of(links: &[Link]) -> HashMap<(End, End), usize> {
    let mut all = HashMap::new();
    for l in links {
        let (first, second) = overlap_bases(&l.cigar);
        let (from, to) = ((l.from, l.from_rev), (l.to, l.to_rev));
        all.entry((from, to)).or_insert(second);
        all.entry(((to.0, !to.1), (from.0, !from.1)))
            .or_insert(first);
    }
    all
}

/// The longest gap and the longest segment that are taken: a longer one is a mistake in what is read.
pub const MOST_GAP: u64 = 1 << 30;
pub const MOST_SEGMENT: u64 = 1 << 40;

/// A length written in decimal, no longer than `most`.
pub fn length(text: &str, most: u64) -> Result<usize, String> {
    text.parse::<u64>()
        .ok()
        .filter(|&n| n <= most)
        .and_then(|n| usize::try_from(n).ok())
        .ok_or_else(|| format!("'{text}' is not a length (the longest is {most})"))
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct Segment {
    pub name: String,
    pub comment: String,
    /// Empty when the file gives no bases (`*`).
    pub seq: Vec<u8>,
    pub len: usize,
    /// The quality characters as written; empty when none.
    pub qual: Vec<u8>,
    /// The optional fields of a GFA line, as written.
    pub tags: Vec<String>,
    /// Taken out by an instruction: nothing refers to it any more.
    pub gone: bool,
}

/// A link or a jump goes from an end of one segment to an end of another: `rev` as the orientation `-` of GFA.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Link {
    pub from: usize,
    pub from_rev: bool,
    pub to: usize,
    pub to_rev: bool,
    pub cigar: String,
    pub tags: Vec<String>,
}

/// A gap of the graph that is in no path (a GFA `J` or `G` line).
#[derive(Clone, Debug, PartialEq)]
pub struct Jump {
    pub name: String,
    pub from: usize,
    pub from_rev: bool,
    pub to: usize,
    pub to_rev: bool,
    pub len: usize,
}

#[derive(Clone, Debug, PartialEq)]
pub enum Item {
    /// The bases `from..to` of a segment (as the segment is written), reverse-complemented when `rev`.
    Seg {
        id: usize,
        rev: bool,
        from: usize,
        to: usize,
    },
    Gap {
        name: String,
        len: usize,
    },
    /// The segment after has its first bases in common with the end of the one before (a link with an overlap).
    Overlap(usize),
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct Path {
    pub name: String,
    pub comment: String,
    pub items: Vec<Item>,
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct Assembly {
    pub segments: Vec<Segment>,
    pub links: Vec<Link>,
    pub jumps: Vec<Jump>,
    pub paths: Vec<Path>,
}

impl Assembly {
    /// Adds a segment and returns its number.
    pub fn add_segment(&mut self, s: Segment) -> usize {
        self.segments.push(s);
        self.segments.len() - 1
    }

    pub fn segment_named(&self, name: &str) -> Option<usize> {
        self.segments.iter().position(|s| !s.gone && s.name == name)
    }

    pub fn overlaps(&self) -> HashMap<(End, End), usize> {
        overlaps_of(&self.links)
    }

    pub fn path_named(&self, name: &str) -> Option<usize> {
        self.paths.iter().position(|p| p.name == name)
    }

    /// A path item that takes the whole of a segment.
    pub fn whole(&self, id: usize, rev: bool) -> Item {
        Item::Seg {
            id,
            rev,
            from: 0,
            to: self.segments[id].len,
        }
    }

    /// The bases of a segment item as the path has them; `None` when the file gives no bases.
    pub fn bases(&self, id: usize, rev: bool, from: usize, to: usize) -> Option<Vec<u8>> {
        let s = &self.segments[id];
        let part = s.seq.get(from..to)?;
        Some(if rev {
            crate::seq::dna::revcom(part)
        } else {
            part.to_vec()
        })
    }

    /// The length of a path: its segments, less what overlaps, and its gaps.
    pub fn path_len(&self, path: &Path) -> usize {
        stats::walk(path)
            .map(|(item, _, skip)| match *item {
                Item::Seg { from, to, .. } => to - from - skip,
                Item::Gap { len, .. } => len,
                Item::Overlap(_) => 0,
            })
            .sum()
    }
}
