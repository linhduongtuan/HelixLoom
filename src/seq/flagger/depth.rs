//! The coverage of alignments, base by base, one contig's array at a time. Each base that an alignment lays on the target (`M`, `=`, `X`)
//! counts once for it; a deletion, a skip, an insertion and a clip do not. An unmapped read is skipped. A secondary alignment is skipped
//! too unless `count_secondary` says otherwise (the choice is this program's, `docs/FLAGGER.md` says why); a supplementary one counts. No
//! mapping quality filter, as the documents say.
//!
//! The alignments of a target must come together (a file sorted by coordinate does): the array of a target is turned into runs and let go
//! when the next target begins, and a target that comes back is refused, since keeping every array would hold the whole genome.

use super::cov::{check_windows, contig_text, series_of_runs, Run, Series};
use crate::seq::variants::bam;
use crate::seq::variants::sam::{Record, SECONDARY, UNMAPPED};
use std::collections::HashMap;

/// The longest target that SAM and BAM allow (2^31 - 1). A header can claim any length, and an array of 4 bytes a base is made for the one
/// being laid on, so a claim past this is refused before an allocation of terabytes (which an allocator may grant, and the system then kill).
const LONGEST_TARGET: usize = i32::MAX as usize;

#[derive(Clone, Copy, Debug)]
pub struct Counting {
    pub window_len: usize,
    /// Keep the `.cov` text as well as the windows.
    pub want_cov: bool,
    pub count_secondary: bool,
}

/// What was counted and what was left out.
#[derive(Debug, Default, PartialEq, Eq)]
pub struct Tally {
    pub counted: usize,
    pub unmapped: usize,
    pub secondary: usize,
    /// Bases that alignments lay on targets (a base under two alignments is two).
    pub bases: u64,
}

pub struct Coverage {
    pub series: Vec<Series>,
    pub cov_text: Option<String>,
    pub tally: Tally,
}

struct Current {
    index: usize,
    /// The change of coverage at each base, and one more place for the end.
    diff: Vec<i32>,
}

struct Done {
    series: Series,
    text: String,
}

pub struct Pileup {
    how: Counting,
    targets: Vec<(String, usize)>,
    lookup: HashMap<String, usize>,
    started: bool,
    done: Vec<Option<Done>>,
    current: Option<Current>,
    tally: Tally,
}

impl Pileup {
    pub fn new(how: Counting) -> Pileup {
        Pileup {
            how,
            targets: Vec::new(),
            lookup: HashMap::new(),
            started: false,
            done: Vec::new(),
            current: None,
            tally: Tally::default(),
        }
    }

    /// Takes the targets of the header the first time, and refuses a header that cannot be worked with.
    fn start(&mut self, targets: &[(String, usize)]) -> Result<(), String> {
        if self.started {
            return Ok(());
        }
        if targets.is_empty() {
            return Err(
                "The alignment file has no @SQ lines, so the sizes of the contigs are not known."
                    .into(),
            );
        }
        for (i, (name, size)) in targets.iter().enumerate() {
            if *size == 0 {
                return Err(format!("The target {name} has a length of 0."));
            }
            if *size > LONGEST_TARGET {
                return Err(format!(
                    "The target {name} has a length of {size}, and SAM and BAM allow {LONGEST_TARGET} at most: the header is wrong, and an array of that many bases is not made for it."
                ));
            }
            check_windows(name, *size, self.how.window_len)?;
            if self.lookup.insert(name.clone(), i).is_some() {
                return Err(format!("Two targets of the header are called {name}."));
            }
        }
        self.targets = targets.to_vec();
        self.done = targets.iter().map(|_| None).collect();
        self.started = true;
        Ok(())
    }

    /// Lays one alignment on its target.
    pub fn add(&mut self, targets: &[(String, usize)], r: &Record) -> Result<(), String> {
        self.start(targets)?;
        let target = r
            .target
            .as_ref()
            .filter(|_| r.flag & UNMAPPED == 0 && !r.cigar.is_empty());
        let Some(target) = target else {
            self.tally.unmapped += 1;
            return Ok(());
        };
        if r.flag & SECONDARY != 0 && !self.how.count_secondary {
            self.tally.secondary += 1;
            return Ok(());
        }
        let index = *self.lookup.get(target).ok_or_else(|| {
            format!(
                "The read {} names the target {target}, which the header does not hold.",
                r.name
            )
        })?;
        self.switch_to(index, &r.name)?;
        let size = self.targets[index].1;
        let bases = match self.current.as_mut() {
            Some(current) => lay(&mut current.diff, size, r, target)?,
            None => 0,
        };
        self.tally.counted += 1;
        self.tally.bases += bases;
        Ok(())
    }

    /// Makes `index` the target that is being laid on: the one before it is closed, and one that was closed is not opened again.
    fn switch_to(&mut self, index: usize, read: &str) -> Result<(), String> {
        if self.current.as_ref().is_some_and(|c| c.index == index) {
            return Ok(());
        }
        if self.done[index].is_some() {
            return Err(format!(
                "The alignments are not together by target: {} comes again at the read {read}, after another target. Sort the file by coordinate first (samtools sort), so that each target's alignments are together and only one target's coverage is held at a time.",
                self.targets[index].0
            ));
        }
        self.close();
        let size = self.targets[index].1;
        let mut diff: Vec<i32> = Vec::new();
        diff.try_reserve_exact(size + 1).map_err(|_| {
            format!(
                "The target {} of {size} bases is too long to hold its coverage.",
                self.targets[index].0
            )
        })?;
        diff.resize(size + 1, 0);
        self.current = Some(Current { index, diff });
        Ok(())
    }

    fn close(&mut self) {
        if let Some(c) = self.current.take() {
            let (name, size) = self.targets[c.index].clone();
            let runs = runs_of(&c.diff, size);
            self.done[c.index] = Some(self.made(&name, size, &runs));
        }
    }

    fn made(&self, name: &str, size: usize, runs: &[Run]) -> Done {
        Done {
            series: series_of_runs(name, size, runs, self.how.window_len),
            text: if self.how.want_cov {
                contig_text(name, size, runs)
            } else {
                String::new()
            },
        }
    }

    /// The coverage of every target in the order of the header; one that no alignment touched is all zero.
    pub fn finish(mut self, targets: &[(String, usize)]) -> Result<Coverage, String> {
        self.start(targets)?;
        self.close();
        let mut series = Vec::new();
        let mut text = String::new();
        for i in 0..self.targets.len() {
            let (name, size) = self.targets[i].clone();
            let done = match self.done[i].take() {
                Some(done) => done,
                None => self.made(
                    &name,
                    size,
                    &[Run {
                        start: 0,
                        end: size,
                        depth: 0,
                    }],
                ),
            };
            text.push_str(&done.text);
            series.push(done.series);
        }
        Ok(Coverage {
            series,
            cov_text: self.how.want_cov.then_some(text),
            tally: self.tally,
        })
    }
}

/// Adds the bases that the alignment lays on its target to the array; the number of them.
fn lay(diff: &mut [i32], size: usize, r: &Record, target: &str) -> Result<u64, String> {
    let past = |end: usize| {
        format!(
            "The alignment of the read {} on {target} ends at base {end}, past the end of the target ({size} bases).",
            r.name
        )
    };
    let (mut at, mut laid) = (r.pos, 0u64);
    for &(op, n) in &r.cigar {
        // inserted and clipped bases are not on the target
        if !matches!(op, 'M' | '=' | 'X' | 'D' | 'N') {
            continue;
        }
        let end = at
            .checked_add(n)
            .filter(|&e| e <= size)
            .ok_or_else(|| past(at.saturating_add(n)))?;
        if op != 'D' && op != 'N' {
            diff[at] += 1;
            diff[end] -= 1;
            laid += n as u64;
        }
        at = end;
    }
    Ok(laid)
}

/// The runs of equal coverage of an array of changes.
fn runs_of(diff: &[i32], size: usize) -> Vec<Run> {
    let mut runs: Vec<Run> = Vec::new();
    let mut depth = 0i64;
    for (i, d) in diff[..size].iter().enumerate() {
        depth += i64::from(*d);
        let depth = u32::try_from(depth.max(0)).unwrap_or(u32::MAX);
        match runs.last_mut() {
            Some(r) if r.depth == depth => r.end = i + 1,
            _ => runs.push(Run {
                start: i,
                end: i + 1,
                depth,
            }),
        }
    }
    runs
}

/// The coverage of the alignments of a SAM or BAM file (packed with gzip or not).
pub fn from_file(path: &str, how: Counting) -> Result<Coverage, String> {
    let mut pile = Pileup::new(how);
    let targets = bam::each(path, |t, r| pile.add(t, &r))?;
    pile.finish(&targets)
}

/// The coverage of alignments that are in memory: put together by target first, as the mapper gives them read by read.
pub fn from_records(
    targets: &[(String, usize)],
    records: &[Record],
    how: Counting,
) -> Result<Coverage, String> {
    let index: HashMap<&str, usize> = targets
        .iter()
        .enumerate()
        .map(|(i, t)| (t.0.as_str(), i))
        .collect();
    let mut order: Vec<usize> = (0..records.len()).collect();
    // a stable sort: reads of one target stay in the order they came
    order.sort_by_key(|&i| {
        records[i]
            .target
            .as_deref()
            .and_then(|t| index.get(t).copied())
            .unwrap_or(usize::MAX)
    });
    let mut pile = Pileup::new(how);
    for i in order {
        pile.add(targets, &records[i])?;
    }
    pile.finish(targets)
}
