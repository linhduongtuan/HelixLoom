//! Verifying a sequence against reads: the report that a sequencing service gives for a plasmid or an amplicon, with a verdict (stage 2 of
//! roadmap 2.9, `helixloom verify`). Reads (Sanger or nanopore) are mapped to the **expected** sequence, the consensus is called, and the
//! evidence is counted: how many reads, the depth, which positions are covered by enough reads, which differences the consensus has and how
//! like the expected sequence it is. The mapping, the pileup and the calls are those of `seq::variants`.
//!
//! **The verdict is this program's own rule**, since there is no standard one: a sequence **passes** when every position has at least
//! `min_depth` reads with a base of quality 13 or more, or a deletion (`min_coverage` of the positions, 100 % by default); at each of those
//! more than half of these reads show the expected base; there are no insertions, long indels or reads breaking off in a place where
//! enough reads show them (`evidence`); there are no more than `max_differences` differences between the consensus and the expected
//! sequence (none by default); and at least one read maps. So a PASS needs the reads to bear the sequence out, not only no difference to
//! be called. The reasons for a failure are listed. A **circular** sequence
//! (a plasmid) is mapped as three copies end to end and the pileup folded back, so that reads that cross the start of the sequence count and
//! a consensus that begins elsewhere on the circle is not a difference; this is not a rotation of the consensus: the positions are those of
//! the expected sequence. (Three copies and not two: a whole circle given as one read, as `verify_sequences` does with an assembled
//! contig, has its ends left out of the mapping like any read, so it is given twice, and needs three copies to lie in whatever its start.)
//!
//! **The ends of a sequence that is not a circle are not asked for**: the mapper aligns from the first anchor of a read to the last and does
//! not extend, so the first and last bases of a read are not in its alignment, and a sequence has too few reads over its first and last
//! tens of positions however the reads lie. `end_margin` (30) positions at each end are left out of the coverage, and the report says so.

pub mod cli;
mod evidence;
pub mod report;

use crate::seq::minimap::{Named, Options as MapOptions};
use crate::seq::variants::call::{call_target, Kind, Params};
use crate::seq::variants::mapped::map_to_sam;
use crate::seq::variants::pileup::{base_index, pile, Filter, Pileup};
use crate::seq::variants::reads::Read;
use crate::seq::variants::sam::{SECONDARY, SUPPLEMENTARY};

/// The copies of a circular sequence that reads are mapped to.
const COPIES: usize = 3;

#[derive(Clone, Debug, PartialEq)]
pub struct Options {
    /// The fewest reads over a position for it to be covered (5, the default of the caller).
    pub min_depth: usize,
    /// The share of the positions that must be covered, 0 to 1 (1: every one).
    pub min_coverage: f64,
    /// The most differences between the consensus and the expected sequence that still pass (0).
    pub max_differences: usize,
    /// The expected sequence is a circle.
    pub circular: bool,
    /// The lowest mapping quality of a read that is used (0).
    pub min_mapq: u8,
    /// The lowest quality of a call of a difference (20, the caller's).
    pub call_quality: f64,
    /// The positions at each end of a sequence that is not a circle that are not asked to be covered (30).
    pub end_margin: usize,
}

impl Default for Options {
    fn default() -> Self {
        Options {
            min_depth: 5,
            min_coverage: 1.0,
            max_differences: 0,
            circular: false,
            min_mapq: 0,
            call_quality: Params::default().min_quality,
            end_margin: 30,
        }
    }
}

impl Options {
    pub fn check(&self) -> Result<(), String> {
        if self.min_depth == 0 {
            return Err("The least depth must be at least 1.".into());
        }
        if !(self.min_coverage > 0.0 && self.min_coverage <= 1.0) {
            return Err(
                "The share of positions that must be covered is above 0 and at most 1.".into(),
            );
        }
        if self.circular && self.min_mapq > 0 {
            return Err(
                "A least mapping quality cannot be asked of a circle: it is mapped as three copies, so every read has quality 0."
                    .into(),
            );
        }
        if !self.call_quality.is_finite() || self.call_quality < 0.0 {
            return Err(
                "The least quality of a call must be a number that is not negative.".into(),
            );
        }
        Ok(())
    }
}

/// One difference between the consensus and the expected sequence.
#[derive(Clone, Debug, PartialEq)]
pub struct Diff {
    pub kind: Kind,
    /// Where it is on the expected sequence, from 1.
    pub pos: usize,
    pub reference: String,
    pub alt: String,
    pub depth: usize,
    pub alt_reads: usize,
}

impl Diff {
    /// The bases that differ: 1 for a substitution, the bases put in or taken out for an indel.
    pub fn bases(&self) -> usize {
        match self.kind {
            Kind::Snp => 1,
            Kind::Insertion => self.alt.len().saturating_sub(1),
            Kind::Deletion => self.reference.len().saturating_sub(1),
        }
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct TargetReport {
    pub name: String,
    pub length: usize,
    /// The alignments of reads that were used.
    pub reads: usize,
    pub mean_depth: f64,
    pub lowest_depth: u32,
    /// The positions that are asked to be covered (all of them, less the margin at each end of a sequence that is no circle), and the margin.
    pub asked: usize,
    pub margin: usize,
    /// Of those, the positions with at least `min_depth` reads, and their share.
    pub covered: usize,
    pub coverage: f64,
    /// The runs of positions asked for with fewer reads, from 1, both ends in.
    pub uncovered: Vec<(usize, usize)>,
    /// The runs of covered positions where the reads do not bear out the expected sequence (and no difference that was called says why),
    /// and the runs of positions where reads break off.
    pub unsupported: Vec<(usize, usize)>,
    pub breaks: Vec<(usize, usize)>,
    /// Positions of the expected sequence that are not A, C, G or T: no base can be wrong there.
    pub unchecked: usize,
    pub differences: Vec<Diff>,
    /// `1 -` the bases that differ over the length.
    pub identity: f64,
    pub consensus: Vec<u8>,
    pub pass: bool,
    pub reasons: Vec<String>,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Report {
    pub options: Options,
    pub reads: usize,
    /// The reads that map somewhere.
    pub mapped: usize,
    pub targets: Vec<TargetReport>,
    pub pass: bool,
}

/// The pileup of a target that is several copies of the sequence end to end, folded onto the length of the sequence: each position is the
/// sum of its copies.
fn fold(p: &Pileup, length: usize) -> Pileup {
    let mut out = Pileup::new(length);
    for q in 0..p.length {
        let t = q % length;
        for b in 0..4 {
            out.counts[t][b] = out.counts[t][b].saturating_add(p.counts[q][b]);
            out.scores[t][b] += p.scores[q][b];
        }
        out.cover[t] = out.cover[t].saturating_add(p.cover[q]);
        out.deleted[t] = out.deleted[t].saturating_add(p.deleted[q]);
        if let Some(found) = p.inserted.get(&q) {
            let into = out.inserted.entry(t).or_default();
            for (bases, n) in found {
                let slot = into.entry(bases.clone()).or_insert(0);
                *slot = slot.saturating_add(*n);
            }
        }
    }
    out.reads = p.reads;
    out
}

/// The runs of positions (from 1, both ends in) that are marked.
fn runs_of(marked: impl Iterator<Item = bool>) -> Vec<(usize, usize)> {
    let mut runs: Vec<(usize, usize)> = Vec::new();
    for (i, mark) in marked.enumerate() {
        if mark {
            match runs.last_mut() {
                Some(last) if last.1 == i => last.1 = i + 1,
                _ => runs.push((i + 1, i + 1)),
            }
        }
    }
    runs
}

/// The runs of positions (from 1, both ends in) where the depth is under `least`.
fn runs_under(depth: &[u32], least: usize) -> Vec<(usize, usize)> {
    runs_of(depth.iter().map(|&d| (d as usize) < least))
}

/// The positions that a called difference accounts for: its own and the few next to it, and for an indel those within `NEAR` of it, or
/// `reach` further than that.
fn excused(differences: &[Diff], length: usize, circular: bool, reach: usize) -> Vec<bool> {
    let mut out = vec![false; length];
    for d in differences {
        let w = match d.kind {
            Kind::Snp => evidence::AROUND,
            _ => evidence::NEAR + reach,
        } as isize;
        let at = d.pos as isize - 1;
        for i in at - w..at + d.reference.len() as isize + w {
            if circular {
                out[i.rem_euclid(length as isize) as usize] = true;
            } else if let Some(slot) = usize::try_from(i).ok().and_then(|i| out.get_mut(i)) {
                *slot = true;
            }
        }
    }
    out
}

/// A deletion that goes over the start of a circle is found as one at its end and one at its start: it is one.
fn join_over_the_start(differences: &mut Vec<Diff>, length: usize) {
    let deletion = |d: &Diff| d.kind == Kind::Deletion;
    let first = differences.iter().position(|d| {
        deletion(d)
            && d.pos == 1
            && d.alt.as_bytes() == &d.reference.as_bytes()[d.reference.len() - 1..]
    });
    let last = differences
        .iter()
        .position(|d| deletion(d) && d.pos - 1 + d.reference.len() == length);
    if let (Some(first), Some(last)) = (first, last) {
        if first != last {
            let head = differences[first].reference.clone();
            differences[last]
                .reference
                .push_str(&head[..head.len() - 1]);
            differences.remove(first);
        }
    }
}

fn judge(t: &mut TargetReport, o: &Options) {
    let needed = (o.min_coverage * t.asked as f64 - 1e-9).ceil() as usize;
    if t.reads == 0 {
        t.reasons.push("no read maps to it".to_string());
    }
    if t.covered < needed {
        let below = t.asked - t.covered;
        t.reasons.push(format!(
            "{below} of {} positions have fewer than {} usable reads ({:.1} % covered, {:.1} % asked)",
            t.asked,
            o.min_depth,
            100.0 * t.coverage,
            100.0 * o.min_coverage
        ));
    }
    if !t.unsupported.is_empty() {
        t.reasons.push(format!(
            "the reads do not bear out the expected sequence at {} (they show something else there, or an insertion or a deletion that was not called)",
            report::runs_text(&t.unsupported)
        ));
    }
    if !t.breaks.is_empty() {
        t.reasons.push(format!(
            "reads break off at {}: the rest of them lies elsewhere, as at a rearrangement, a duplication or a long insertion or deletion",
            report::runs_text(&t.breaks)
        ));
    }
    if t.differences.len() > o.max_differences {
        t.reasons.push(format!(
            "{} differences from the expected sequence, at most {} allowed",
            t.differences.len(),
            o.max_differences
        ));
    }
    t.pass = t.reasons.is_empty();
}

/// Verifies each of the `expected` sequences against the `reads`.
pub fn verify(expected: &[Named], reads: &[Read], o: &Options) -> Result<Report, String> {
    let params = Params {
        min_depth: o.min_depth,
        min_quality: o.call_quality,
        ..Params::default()
    };
    run(expected, reads, o, &params, false)
}

/// `assembled`: the reads are assembled sequences, which carry no errors of their own to allow for: any one of them that differs anywhere
/// is held against the sequence.
fn run(
    expected: &[Named],
    reads: &[Read],
    o: &Options,
    params: &Params,
    assembled: bool,
) -> Result<Report, String> {
    o.check()?;
    if reads.is_empty() {
        return Err("There are no reads to verify with.".into());
    }
    if expected.is_empty() {
        return Err("There is no expected sequence.".into());
    }
    for (i, (name, seq)) in expected.iter().enumerate() {
        if seq.is_empty() {
            return Err(format!("The expected sequence '{name}' has no bases."));
        }
        if expected[..i].iter().any(|(other, _)| other == name) {
            return Err(format!(
                "Two expected sequences are named '{name}': their names must differ."
            ));
        }
    }
    let targets: Vec<Named> = expected
        .iter()
        .map(|(name, seq)| {
            let seq = if o.circular {
                seq.repeat(COPIES)
            } else {
                seq.clone()
            };
            (name.clone(), seq)
        })
        .collect();
    let sam = map_to_sam(
        &targets,
        reads,
        &MapOptions {
            cigar: true,
            ..MapOptions::default()
        },
    )?;
    let lengths: Vec<(String, usize)> = targets.iter().map(|(n, s)| (n.clone(), s.len())).collect();
    // every read counts, however deep: the first 250 of a file say nothing about the rest
    let filter = Filter {
        min_mapq: o.min_mapq,
        max_depth: usize::MAX,
        ..Filter::default()
    };
    let mapped = sam
        .records
        .iter()
        .filter(|r| r.mapped() && r.flag & (SECONDARY | SUPPLEMENTARY) == 0)
        .count();
    let piles = pile(&lengths, &sam.records, &filter);
    let mut out = Vec::new();
    for ((name, seq), p) in expected.iter().zip(piles) {
        let folded = if o.circular { fold(&p, seq.len()) } else { p };
        let calls = call_target(seq, &folded, params);
        // a quarter of the sequence at each end at the most
        let margin = if o.circular {
            0
        } else {
            o.end_margin.min(seq.len().saturating_sub(1) / 4)
        };
        let asked = margin..seq.len() - margin;
        // the reads that say something at a position: a base of enough quality, or a deletion
        let usable: Vec<u32> = (0..seq.len())
            .map(|p| (folded.bases(p) + usize::from(folded.deleted[p])) as u32)
            .collect();
        let covered = asked
            .clone()
            .filter(|&p| usable[p] as usize >= o.min_depth)
            .count();
        let mut differences: Vec<Diff> = calls
            .variants
            .iter()
            .map(|v| Diff {
                kind: v.kind,
                pos: v.pos + 1,
                reference: String::from_utf8_lossy(&v.reference).into_owned(),
                alt: String::from_utf8_lossy(&v.alt).into_owned(),
                depth: v.depth,
                alt_reads: v.alt_reads,
            })
            .collect();
        if o.circular {
            join_over_the_start(&mut differences, seq.len());
        }
        let copies = if o.circular { COPIES } else { 1 };
        let e = evidence::gather(&sam.records, name, seq, copies, o.min_mapq);
        // a read that stops within `NEAR` of an indel marks that far on either side of where it stops: all of it is the indel's
        let broke_at_a_difference = excused(&differences, seq.len(), o.circular, evidence::NEAR);
        let excused = excused(&differences, seq.len(), o.circular, 0);
        // as many reads as show a long event or a break, at the least
        let few = o.min_depth.min(2) as u32;
        let unsupported = runs_of(asked.clone().map(|p| {
            if excused[p] || (usable[p] as usize) < o.min_depth {
                return false;
            }
            let against = base_index(seq[p]).is_some_and(|b| {
                let support = folded.counts[p][b];
                let other = (0..4)
                    .filter(|&i| i != b)
                    .map(|i| folded.counts[p][i])
                    .fold(folded.deleted[p], u16::max);
                if assembled {
                    u32::from(support) < usable[p]
                } else {
                    other >= support || 3 * u32::from(support) <= usable[p]
                }
            });
            let (over, inserted, long) = (calls.depth[p], e.inserted[p], e.long[p]);
            against
                || if assembled {
                    // a long deletion takes positions out, which `against` sees
                    inserted > 0
                } else {
                    3 * inserted > 2 * over || (long >= few && 3 * long > over)
                }
        }));
        let breaks = runs_of(asked.clone().map(|p| {
            let n = e.broken[p];
            !broke_at_a_difference[p] && n >= few && (assembled || 5 * n > n + e.spanning[p])
        }));
        let shifted = |runs: Vec<(usize, usize)>| -> Vec<(usize, usize)> {
            runs.into_iter()
                .map(|(a, b)| (a + margin, b + margin))
                .collect()
        };
        let differing: usize = differences.iter().map(Diff::bases).sum();
        let mut t = TargetReport {
            name: name.clone(),
            length: seq.len(),
            reads: folded.reads,
            mean_depth: calls.mean_depth,
            lowest_depth: calls.depth[asked.clone()]
                .iter()
                .copied()
                .min()
                .unwrap_or(0),
            asked: asked.len(),
            margin,
            covered,
            coverage: covered as f64 / asked.len() as f64,
            uncovered: shifted(runs_under(&usable[asked.clone()], o.min_depth)),
            unsupported: shifted(unsupported),
            breaks: shifted(breaks),
            unchecked: seq.iter().filter(|&&b| base_index(b).is_none()).count(),
            differences,
            identity: 1.0 - (differing as f64 / seq.len() as f64).min(1.0),
            consensus: calls.consensus,
            pass: false,
            reasons: Vec::new(),
        };
        judge(&mut t, o);
        out.push(t);
    }
    let pass = out.iter().all(|t| t.pass);
    Ok(Report {
        options: o.clone(),
        reads: reads.len(),
        mapped,
        targets: out,
        pass,
    })
}

/// The quality that the bases of an assembled sequence are given (the highest that the pileup counts).
const ASSEMBLED_QUALITY: u8 = 30;

/// Verifies assembled sequences against the expected ones. An assembled sequence is a consensus already, so what it shows is believed: it is
/// **taken for two reads of the highest quality** (one read is too little evidence for the caller to believe a base), the caller is told
/// that an indel is as likely as not (a prior of a half, and an error of 1 % in a read's showing it: the defaults, for the indels of
/// reads, would need five reads), and `min_depth` is taken as 1. A sequence of a circle is given to the mapper twice end to end, so that a circle that starts elsewhere than the expected one,
/// and the bases at the ends that a mapping leaves out, still count. Every assembled sequence must be a part of an expected one: one that
/// maps to none fails the check.
pub fn verify_sequences(
    expected: &[Named],
    found: &[Named],
    o: &Options,
) -> Result<Report, String> {
    let reads: Vec<Read> = found
        .iter()
        .flat_map(|(name, seq)| {
            let seq = if o.circular {
                [&seq[..], &seq[..]].concat()
            } else {
                seq.clone()
            };
            (0..2).map(move |i| Read {
                name: format!("{name}_{}", i + 1),
                qual: vec![ASSEMBLED_QUALITY; seq.len()],
                seq: seq.clone(),
            })
        })
        .collect();
    let params = Params {
        min_depth: 1,
        min_quality: o.call_quality,
        indel_prior: 0.5,
        indel_error: 0.01,
        ..Params::default()
    };
    let mut report = run(
        expected,
        &reads,
        &Options {
            min_depth: 1,
            ..o.clone()
        },
        &params,
        true,
    )?;
    let strays = (report.reads - report.mapped) / 2;
    if strays > 0 {
        for t in &mut report.targets {
            t.reasons.push(format!(
                "{strays} of the {} assembled sequences match no expected sequence",
                found.len()
            ));
            t.pass = false;
        }
        report.pass = false;
    }
    Ok(report)
}

#[cfg(test)]
mod tests;
