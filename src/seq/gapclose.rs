//! Closing the gaps of a scaffold with long reads, after TGS-GapCloser (Xu et al., *GigaScience* 2020, 9:giaa094). `helixloom gapclose`.
//!
//! TGS-GapCloser is under the **GPL, version 3**, so **none of its source was read or copied**: this follows its paper and its README (the
//! manual), which give the steps, one formula and the options, and leave out the rest. The steps, as the paper has them:
//!
//! 1. the scaffolds are split at their runs of N into scaftigs (`gaps`); the end of the scaftig on each side of a gap is its **flank**
//!    (2 kb);
//! 2. the long reads are aligned to the flanks, and a read that is aligned to both flanks of a gap is a **candidate** for it (`candidates`);
//!    a candidate is scored `QS = a ln(A_i) + b ln(I_i) + a ln(A_{i+1}) + b ln(I_{i+1})` (1:6 for nanopore reads);
//! 3. the best candidates (10) may be **corrected** and are scored again;
//! 4. the best fills the gap, **replacing the N run by the read's bases between the flanks** (`fill`); a gap with no candidate stays N.
//!
//! What the paper does not say is this program's own, and is said where it is made: which alignments make a candidate, the thresholds
//! (the README's defaults are used), how a candidate that shortens a gap is judged, what `--max_nread` and `--g_check` do, and the
//! correction, which the paper does with Racon or Pilon (installed programs) and which is here the program's own `seq::correct` on the
//! candidates of a gap (`correct` in the options). TGS-GapCloser was not run, so nothing says the results are the same.

pub mod candidates;
pub mod cli;
pub mod fill;
pub mod gaps;
pub mod ngs;

use crate::seq::correct;
use crate::seq::minimap::{map_read, Index, Named, Options as MapOptions};
use crate::seq::par::par_map;
use crate::seq::variants::reads::Read;
use candidates::{Candidate, GapMeta};
use fill::{Fill, Why};
use gaps::{parts, sides, Part};
use std::collections::{HashMap, HashSet};
use std::fmt::Write;

/// The kind of long reads (the README's `--tgstype`): it sets the defaults of the thresholds and the k-mer of the aligner.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ReadType {
    Ont,
    Pb,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Options {
    pub read_type: ReadType,
    /// The length of the end of a scaftig that the reads are aligned to (the paper's 2 kb).
    pub flank: usize,
    /// The fewest N in a run that make a gap (this program's choice, 1).
    pub min_gap: usize,
    /// The lowest identity and the fewest matching bases of the alignment of a read to a flank (`--min_idy`, `--min_match`).
    pub min_idy: f64,
    pub min_match: usize,
    /// The candidates of a gap that are kept and scored again (`--max_candidate`, 10).
    pub max_candidate: usize,
    /// The fewest and most reads that bridge a gap (`--min_nread`, `--max_nread`; none for no limit).
    pub min_nread: usize,
    pub max_nread: Option<usize>,
    /// The weights of the length and of the identity in the score (1 and 6).
    pub qs_a: f64,
    pub qs_b: f64,
    pub g_check: bool,
    /// Correct the candidates of a gap with each other before the choice.
    pub correct: bool,
}

impl Options {
    /// The defaults for a kind of read: the README's.
    pub fn for_type(read_type: ReadType) -> Options {
        let (min_idy, min_match) = match read_type {
            ReadType::Ont => (0.3, 300),
            ReadType::Pb => (0.2, 200),
        };
        Options {
            read_type,
            flank: 2000,
            min_gap: 1,
            min_idy,
            min_match,
            max_candidate: 10,
            min_nread: 1,
            max_nread: None,
            qs_a: 1.0,
            qs_b: 6.0,
            g_check: false,
            correct: false,
        }
    }

    pub fn check(&self) -> Result<(), String> {
        if self.flank < 50 {
            return Err("The flank must be at least 50 bases.".into());
        }
        if !(0.0..=1.0).contains(&self.min_idy) {
            return Err("--min_idy must be from 0 to 1.".into());
        }
        if self.max_candidate == 0 {
            return Err("--max_candidate must be at least 1.".into());
        }
        if self.min_nread == 0 {
            return Err("--min_nread must be at least 1.".into());
        }
        if self.max_nread.is_some_and(|m| m < self.min_nread) {
            return Err("--max_nread is less than --min_nread: no gap could be closed.".into());
        }
        if !(self.qs_a.is_finite() && self.qs_b.is_finite()) || self.qs_a < 0.0 || self.qs_b < 0.0 {
            return Err("The weights of the score must be numbers that are not negative.".into());
        }
        Ok(())
    }

    fn mapper(&self) -> MapOptions {
        MapOptions {
            k: match self.read_type {
                ReadType::Ont => 15,
                ReadType::Pb => 19,
            },
            // base-level alignments give the identity; every chain is kept, so that two flanks that share bases are both found
            cigar: true,
            overlaps: true,
            ..MapOptions::default()
        }
    }
}

impl Default for Options {
    fn default() -> Self {
        Options::for_type(ReadType::Ont)
    }
}

/// What was done, to tell the user.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Summary {
    pub scaffolds: usize,
    /// The gaps with a scaftig on each side.
    pub gaps: usize,
    pub closed: usize,
    pub no_read: usize,
    pub too_few: usize,
    pub too_many: usize,
    pub rejected: usize,
    /// The bases put in, and the N taken out, over the gaps that were closed.
    pub filled: usize,
    pub removed_n: usize,
    /// What short reads did to the filled bases afterwards (`--ngs`); `None` without them.
    pub polished: Option<ngs::Polished>,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Closed {
    pub scaffolds: Vec<Named>,
    /// The stretches of each scaffold: what the details file says, as numbers.
    pub segments: Vec<Vec<Segment>>,
    /// The README's `gap_fill_details`: for each scaffold its segments, `S` (from the input), `N` (a gap left) and `F` (filled from reads).
    pub details: String,
    pub summary: Summary,
}

impl Closed {
    /// The scaffolds with their segments, and the details file written from them.
    fn new(scaffolds: Vec<Named>, segments: Vec<Vec<Segment>>, summary: Summary) -> Closed {
        let details = scaffolds
            .iter()
            .zip(&segments)
            .map(|((name, _), parts)| details_of(name, parts))
            .collect();
        Closed {
            scaffolds,
            segments,
            details,
            summary,
        }
    }
}

/// The reads are taken in groups of this many, so that only the best candidates of each gap are kept.
const BATCH: usize = 2048;

/// A gap with a scaftig on each side: the scaffold, the place among its parts, and the ranges of the two scaftigs.
type Gap = (usize, usize, (usize, usize), (usize, usize));

/// The candidates that a gap has so far and the number of reads that bridge it.
#[derive(Default)]
struct Accum {
    reads: usize,
    best: Vec<Candidate>,
}

impl Accum {
    fn add(&mut self, c: Candidate, keep: usize) {
        self.reads += 1;
        let at = self
            .best
            .partition_point(|b| b.qs > c.qs || (b.qs == c.qs && b.read < c.read));
        if at < keep {
            self.best.insert(at, c);
            self.best.truncate(keep);
        }
    }
}

/// The candidates of a gap corrected with each other (the program's `correct`), each aligned to the flanks again and scored again; one
/// that cannot be corrected or aligned again stays as it was.
fn polished(
    cands: Vec<Candidate>,
    gap: usize,
    index: &Index,
    meta: &GapMeta,
    o: &Options,
) -> Vec<Candidate> {
    let params = correct::Params {
        rounds: 1,
        ..correct::Params::default()
    };
    // a base is corrected when `min_support` reads besides the one corrected lie over it: with fewer candidates there is nothing to do
    if !o.correct || cands.len() <= params.min_support {
        return cands;
    }
    let reads: Vec<Read> = cands
        .iter()
        .enumerate()
        .map(|(i, c)| Read {
            name: format!("c{i}"),
            seq: c.segment.clone(),
            qual: Vec::new(),
        })
        .collect();
    let Ok(fixed) = correct::correct(&reads, &params) else {
        return cands;
    };
    let mapper = o.mapper();
    cands
        .into_iter()
        .enumerate()
        .map(|(i, original)| {
            let Some(r) = fixed.iter().find(|r| r.name == format!("c{i}")) else {
                return original;
            };
            let hits = map_read(index, &r.seq, &mapper, &|t| t / 2 != gap);
            candidates::from_hits(gap, original.read, &r.seq, &hits, meta, o).unwrap_or(original)
        })
        .collect()
}

/// What a stretch of a closed scaffold is, as the details file says it (`S`, `N` or `F`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Kind {
    /// Bases of the input, at the places `Segment::input` says.
    Input,
    /// A gap that was left: the input's `N`.
    Gap,
    /// Bases filled from the reads.
    Filled,
}

/// A stretch of a closed scaffold: from the base `from` to before the base `to` (from 0, of the output).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Segment {
    pub from: usize,
    pub to: usize,
    pub kind: Kind,
    /// Of an `Input` stretch, the bases it had in the input (from 0, to before).
    pub input: Option<(usize, usize)>,
}

/// The README's `gap_fill_details` of one scaffold: the positions are from 1.
fn details_of(name: &str, segments: &[Segment]) -> String {
    let mut lines = format!(">{name}\n");
    for s in segments {
        let letter = match s.kind {
            Kind::Input => 'S',
            Kind::Gap => 'N',
            Kind::Filled => 'F',
        };
        let _ = write!(lines, "{}\t{}\t{letter}", s.from + 1, s.to);
        if let Some((a, b)) = s.input {
            let _ = write!(lines, "\t{}\t{}", a + 1, b);
        }
        lines.push('\n');
    }
    lines
}

/// A scaffold put together again: the scaftigs, each with the end cut that its gap's fill asks, and the gaps filled or left.
fn assemble(
    seq: &[u8],
    layout: &[Part],
    fill_of: &dyn Fn(usize) -> Option<Fill>,
) -> (Vec<u8>, Vec<Segment>) {
    let mut out: Vec<u8> = Vec::new();
    let mut segments = Vec::new();
    for (i, part) in layout.iter().enumerate() {
        let start = out.len();
        match *part {
            Part::Seq { from, to } => {
                let cut = fill_of(i + 1).map_or(0, |f| f.overlap);
                out.extend_from_slice(&seq[from..to - cut]);
                segments.push(Segment {
                    from: start,
                    to: out.len(),
                    kind: Kind::Input,
                    input: Some((from, to - cut)),
                });
            }
            Part::Gap { from, to } => match fill_of(i) {
                Some(f) => {
                    out.extend_from_slice(&f.bases);
                    if !f.bases.is_empty() {
                        segments.push(Segment {
                            from: start,
                            to: out.len(),
                            kind: Kind::Filled,
                            input: None,
                        });
                    }
                }
                None => {
                    out.extend_from_slice(&seq[from..to]);
                    segments.push(Segment {
                        from: start,
                        to: out.len(),
                        kind: Kind::Gap,
                        input: None,
                    });
                }
            },
        }
    }
    (out, segments)
}

/// The scaffolds with the gaps that the reads bridge closed.
pub fn close_gaps(scaffolds: &[Named], reads: &[Read], o: &Options) -> Result<Closed, String> {
    o.check()?;
    let mut names = HashSet::new();
    for (name, seq) in scaffolds {
        if seq.is_empty() {
            return Err(format!("The scaffold '{name}' has no bases."));
        }
        if !names.insert(name) {
            return Err(format!(
                "Two scaffolds are named '{name}': their names must differ."
            ));
        }
    }
    let layouts: Vec<Vec<Part>> = scaffolds.iter().map(|(_, s)| parts(s, o.min_gap)).collect();
    // the gaps that can be closed
    let gaps: Vec<Gap> = layouts
        .iter()
        .enumerate()
        .flat_map(|(s, p)| (0..p.len()).filter_map(move |i| sides(p, i).map(|(l, r)| (s, i, l, r))))
        .collect();
    // two flanks for each gap: the end of the scaftig on its left and the start of the one on its right
    let mut targets: Vec<Named> = Vec::new();
    let mut metas: Vec<GapMeta> = Vec::new();
    for (g, &(s, _, (left_from, left_to), (right_from, right_to))) in gaps.iter().enumerate() {
        let seq = &scaffolds[s].1;
        let cut = |from: usize, to: usize| o.flank.min(to - from);
        let (l, r) = (cut(left_from, left_to), cut(right_from, right_to));
        targets.push((format!("g{g}L"), seq[left_to - l..left_to].to_vec()));
        targets.push((format!("g{g}R"), seq[right_from..right_from + r].to_vec()));
        metas.push(GapMeta {
            left_len: l,
            right_len: r,
        });
    }
    let mut results: Vec<Result<Fill, Why>> = vec![Err(Why::NoRead); gaps.len()];
    if !gaps.is_empty() && !reads.is_empty() {
        let index = Index::build(targets, &o.mapper())?;
        let mapper = o.mapper();
        let mut acc: Vec<Accum> = (0..gaps.len()).map(|_| Accum::default()).collect();
        for start in (0..reads.len()).step_by(BATCH) {
            let ids: Vec<usize> = (start..(start + BATCH).min(reads.len())).collect();
            let found = par_map(&ids, |&r| {
                candidates::of_read(&index, r, &reads[r].seq, &metas, o, &mapper)
            });
            for c in found.into_iter().flatten() {
                let g = c.gap;
                acc[g].add(c, o.max_candidate);
            }
        }
        let lengths: Vec<usize> = gaps
            .iter()
            .map(|&(s, i, _, _)| layouts[s][i].len())
            .collect();
        let work: Vec<usize> = (0..gaps.len()).collect();
        results = par_map(&work, |&g| {
            let a = &acc[g];
            let cands = polished(a.best.clone(), g, &index, &metas[g], o);
            fill::choose(&cands, a.reads, lengths[g], o)
        });
    }
    let gap_at: HashMap<(usize, usize), usize> = gaps
        .iter()
        .enumerate()
        .map(|(g, &(s, i, _, _))| ((s, i), g))
        .collect();
    let mut summary = Summary {
        scaffolds: scaffolds.len(),
        gaps: gaps.len(),
        ..Summary::default()
    };
    let mut out = Vec::new();
    let mut segments = Vec::new();
    for (s, (name, seq)) in scaffolds.iter().enumerate() {
        let fill_of = |i: usize| {
            gap_at
                .get(&(s, i))
                .and_then(|&g| results[g].as_ref().ok().cloned())
        };
        let (bases, parts) = assemble(seq, &layouts[s], &fill_of);
        out.push((name.clone(), bases));
        segments.push(parts);
    }
    for (g, result) in results.iter().enumerate() {
        match result {
            Ok(f) => {
                summary.closed += 1;
                summary.filled += f.bases.len();
                summary.removed_n += layouts[gaps[g].0][gaps[g].1].len();
            }
            Err(Why::NoRead) => summary.no_read += 1,
            Err(Why::TooFewReads) => summary.too_few += 1,
            Err(Why::TooManyReads) => summary.too_many += 1,
            Err(Why::Rejected) => summary.rejected += 1,
        }
    }
    Ok(Closed::new(out, segments, summary))
}

#[cfg(test)]
mod tests;
