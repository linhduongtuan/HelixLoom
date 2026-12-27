//! Structural variants from long reads aligned to a reference, after Severus (github.com/KolmogorovLab/Severus, BSD-3-Clause). Written
//! from reading its source: none of it is copied, and it was never run beside this, so the two are not known to agree.
//!
//! The steps: each record is cut at its large deletions and insertions (`input`); the reads as a whole say which pieces can be believed
//! and how many reads lie over a place (`depth`); two pieces that follow each other on a read make a junction, and junctions whose ends
//! lie together make an event (`junctions`); insertions are clustered on their own (`insertions`); the events are filtered, their allele
//! shares counted and, with a control or a panel of normals, the somatic ones told apart (`filter`); each gets a type (`types`).
//!
//! Where this differs from Severus on purpose:
//! - SAM and BAM in any order, no index, and the `SA` tag is not used: the pieces of a read are gathered by its name.
//! - The ends of junctions are clustered in one pool for each contig and direction, and a pair of ends is ordered by contig and place.
//! - A breakend that keeps what lies to its right is written one base further than Severus writes it, as the VCF specification has it.
//! - An inserted sequence follows an `N` in ALT; contigs are ordered as in the header, never by name.
//! - `--min-support` leaves `--vaf-thr` as it is (Severus sets it to nought when `--min-support` is given).
//! - A record that is in a file twice is counted once.
//! - The comparisons of a read's mismatch rate and length with their thresholds for the depth include equality, so that reads without
//!   errors or of one length still count; the windows of a split read are counted as those of any other.
//! - The reads of a junction that an insertion explains are new to it when it did not see them itself, so that both junctions of a
//!   templated insertion are dropped.
//! - A panel of normals can make a call germline, never somatic against the control; the control's depth asked of an insertion is
//!   `--control-cov-thr`, as for a junction; "more than two contigs" counts the contigs at the other ends of the reads.
//!
//! Kept as Severus writes it, although VCF 4.2 has it otherwise: SVLEN of a deletion is positive, and mates are named with MATE_ID.
//!
//! - Not built: VNTR resolution, the breakpoint graph with its cluster ids, files and plots, complex detailed types, templated and
//!   reciprocal translocations, foldback inversions, `--single-bp`, `--whitelist`, `--low-quality`, LOH, collapsed duplications,
//!   germline genotypes, the phasing VCF, and the bases inserted between the pieces of a junction (INSLEN only).

pub mod cli;
mod depth;
mod filter;
mod input;
mod insertions;
mod junctions;
mod output;
mod panel;
mod types;

use std::collections::BTreeSet;

/// The settings, with Severus's defaults.
#[derive(Clone, Debug)]
pub struct Options {
    pub min_support: u32,
    pub vaf_thr: f64,
    /// The highest allele share in the control of a somatic call.
    pub tin_ratio: f64,
    pub control_cov_thr: u32,
    pub min_sv_size: u32,
    pub bp_cluster_size: u32,
    pub min_mapq: u8,
    pub flank: u32,
    /// `None`: 7000, or less when the reads are shorter.
    pub min_aligned_length: Option<u32>,
    pub max_unmapped_seq: u32,
}

impl Default for Options {
    fn default() -> Self {
        Options {
            min_support: 3,
            vaf_thr: 0.05,
            tin_ratio: 0.01,
            control_cov_thr: 3,
            min_sv_size: 50,
            bp_cluster_size: 50,
            min_mapq: 10,
            flank: 10_000,
            min_aligned_length: None,
            max_unmapped_seq: 1000,
        }
    }
}

impl Options {
    /// The shortest deletion or insertion of a CIGAR that is looked at, a little under the shortest variant.
    fn cut(&self) -> u32 {
        self.min_sv_size.saturating_sub(10).max(10)
    }
}

const PASS: &str = "PASS";

/// A breakend: a place of the reference (from 0, between two bases) and which side of it is kept: +1 the left (the end of a piece), -1
/// the right (its start).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, PartialOrd, Ord)]
struct Place {
    contig: u32,
    pos: u32,
    dir: i8,
}

/// The reads of one sample that support an event, with the haplotypes of its two ends.
#[derive(Clone, Debug)]
struct Entry {
    sample: u16,
    hp: [u8; 2],
    reads: BTreeSet<u64>,
    /// Folded into the entry of another haplotype.
    merged: bool,
}

#[derive(Clone, Debug, Default)]
struct Insertion {
    len: u32,
    seq: Vec<u8>,
    /// Where on the reference the inserted bases were found (contig, first and last base from 1).
    found_at: Option<(u32, u32, u32)>,
}

/// What the filters ask about all the reads at one end of an event, those of this junction or not.
#[derive(Clone, Copy, Debug, Default)]
struct Side {
    ends: usize,
    pass: usize,
    /// The contigs at the other ends of the reads.
    partners: usize,
    /// The 0.9 quantile of the lengths of this junction's pieces at this end.
    length: f64,
}

/// What one sample has at an event.
#[derive(Clone, Debug, Default)]
struct Call {
    dv: u32,
    dr: u32,
    /// The reads over each end.
    over: [u32; 2],
    vaf: f64,
    hvaf: [f64; 3],
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
enum Kind {
    #[default]
    Bnd,
    Del,
    Dup,
    Inv,
    Ins,
}

#[derive(Clone, Debug, Default)]
struct Event {
    ends: [Place; 2],
    insertion: Option<Insertion>,
    entries: Vec<Entry>,
    /// `PASS`, or why not.
    filter: &'static str,
    imprecise: bool,
    spread: [u32; 2],
    qual: f64,
    side: [Side; 2],
    /// A read shows both copies of a duplication.
    dup: bool,
    /// The junction is a deletion of a CIGAR, so its reads were counted as lying over both ends.
    in_record: bool,
    /// The bases of a read between the two pieces.
    between: Option<u32>,
    calls: Vec<Call>,
    somatic: bool,
    kind: Kind,
    /// POS and END of an inversion, from its two junctions.
    span: Option<(u32, u32)>,
    /// The second junction of an inversion is not written.
    hidden: bool,
    number: usize,
}

impl Event {
    fn length(&self) -> u32 {
        let [a, b] = self.ends;
        match &self.insertion {
            Some(i) => i.len,
            None if a.contig == b.contig => a.pos.abs_diff(b.pos),
            None => 0,
        }
    }

    fn samples(&self) -> BTreeSet<u16> {
        self.entries.iter().map(|e| e.sample).collect()
    }

    fn has(&self, sample: u16) -> bool {
        self.entries.iter().any(|e| e.sample == sample)
    }

    /// The reads that support it, over all entries.
    fn support(&self) -> usize {
        let counted = self.entries.iter().filter(|e| !e.merged);
        counted.map(|e| e.reads.len()).sum()
    }

    /// Adds the reads of `from` to the entry of the same sample and first haplotype, or as a new entry. Gives how many were added.
    fn add(&mut self, from: &Entry) -> usize {
        let same = |e: &&mut Entry| e.sample == from.sample && e.hp[0] == from.hp[0];
        match self.entries.iter_mut().find(same) {
            Some(e) => {
                let before = e.reads.len();
                e.reads.extend(&from.reads);
                e.reads.len() - before
            }
            None => {
                self.entries.push(from.clone());
                from.reads.len()
            }
        }
    }
}

/// The quantile as numpy takes it, linear between the two nearest values (so the median of an even count is the mean of the middle
/// two); 0 of nothing. The values are sorted in place.
fn quantile(values: &mut [u32], q: f64) -> f64 {
    values.sort_unstable();
    let Some(last) = values.len().checked_sub(1) else {
        return 0.0;
    };
    let at = q * last as f64;
    let (low, high) = (
        f64::from(values[at.floor() as usize]),
        f64::from(values[at.ceil() as usize]),
    );
    low + (high - low) * at.fract()
}

/// The median, cut to a whole number.
fn median(values: &mut [u32]) -> u32 {
    quantile(values, 0.5) as u32
}

/// Mean and standard deviation (of the whole, not of a sample).
fn mean_deviation(values: &[u32]) -> (f64, f64) {
    let n = values.len().max(1) as f64;
    let mean = values.iter().map(|&v| f64::from(v)).sum::<f64>() / n;
    let square = values.iter().map(|&v| (f64::from(v) - mean).powi(2));
    (mean, (square.sum::<f64>() / n).sqrt())
}

/// The calls of one run.
struct Calls {
    targets: Vec<(String, usize)>,
    events: Vec<Event>,
    /// The background mismatch rate (per 1000) and the fewest aligned bases of a read that is believed.
    background: f64,
    min_aligned: u32,
    records: usize,
    /// Records that were there twice, and large insertions of records without bases.
    twice: usize,
    no_bases: usize,
}

/// Calls the variants of the alignments in `paths`, the last of which is the control when `control` is set.
fn call(
    paths: &[String],
    control: bool,
    panel: Option<&str>,
    o: &Options,
) -> Result<Calls, String> {
    let files: Vec<input::Source> = paths.iter().map(|p| input::Source::File(p)).collect();
    call_sources(&files, control, panel, o)
}

fn call_sources(
    sources: &[input::Source],
    control: bool,
    panel: Option<&str>,
    o: &Options,
) -> Result<Calls, String> {
    let (targets, mut data) = input::read(sources, o)?;
    let panel = panel.map(|p| panel::read(p, &targets)).transpose()?;
    let depth = depth::label(&mut data, sources.len(), o);
    let mut events = junctions::find(&data.pieces, &targets, o);
    let clipped = insertions::clipped(&data.pieces, &targets, o);
    let mut inserted = insertions::find(&data.inserted, clipped, &targets, o);
    insertions::match_long(&mut events, &mut inserted, o);
    events.append(&mut inserted);
    let control = control.then(|| (sources.len() - 1) as u16);
    filter::apply(
        &mut events,
        &depth,
        sources.len(),
        control,
        panel.as_ref(),
        o,
    );
    types::assign(&mut events, &depth, &targets);
    Ok(Calls {
        background: depth.background,
        min_aligned: depth.min_aligned,
        records: data.rows.len(),
        twice: data.twice,
        no_bases: data.inserted.iter().filter(|i| i.seq.is_empty()).count(),
        targets,
        events,
    })
}

#[cfg(test)]
mod tests;
