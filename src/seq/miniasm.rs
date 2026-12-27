//! Assembly of long reads from the overlaps between them, a port of **miniasm** 0.3-r179 (github.com/lh3/miniasm, MIT licence, Copyright
//! (c) 2015 Broad Institute; Li, *Bioinformatics* 2016, 32:2103). Its source was read for the options, the defaults and the rules; the
//! program here is written anew. miniasm itself was not run (`docs/MINIASM.md` says where the two are known to differ).
//!
//! In the order of its `main.c`:
//!
//! * **reading** (`input`): PAF; short overlaps and those with few matching bases are passed over;
//! * **choosing reads** (`select`): twice, each read is trimmed to the longest stretch that enough other reads cover; reads that lie inside
//!   another are dropped;
//! * **the string graph** (`graph`): a vertex for each strand of a read, an arc for each overlap of one end with another; arcs that two
//!   others explain are removed (transitive reduction), and so are overlaps far shorter than the best at their end;
//! * **cleaning** (`clean`, `bubble`): dead ends, bubbles, single reads between a fork and a join, small loops;
//! * **unitigs** (`unitig`): the paths without branches, their bases cut from the reads (there is no consensus step);
//! * **writing** (`output`): GFA of unitigs or of reads, the kept parts of reads as BED, the overlaps between them as PAF.

mod bubble;
mod clean;
pub mod cli;
mod graph;
mod input;
mod output;
mod select;
mod unitig;

use crate::seq::variants::reads::Read;
use std::io::BufRead;

/// The options of miniasm, with its defaults (`common.c`).
#[derive(Clone, Debug, PartialEq)]
pub struct Options {
    /// `-s`: overlaps shorter than this on either read are passed over, and so is what is left of one after trimming.
    pub min_span: u32,
    /// `-m`: the fewest matching bases of an overlap.
    pub min_match: u32,
    /// `-c`: the fewest reads that must cover a stretch of a read for it to be kept.
    pub min_cover: u32,
    /// `-i`: overlaps with a smaller share of matching bases do not count as cover.
    pub min_identity: f32,
    /// `-h` and `-I`: the longest unmatched end that an overlap may have, and the least share of the overlap that is matched.
    pub max_hang: u32,
    pub int_frac: f32,
    /// `--min-ovlp` (miniasm's `-o`): the shortest overlap that makes an arc; `min_span` when not given.
    pub min_overlap: Option<u32>,
    /// `-g`: how far two paths may differ in length for transitive reduction.
    pub gap_fuzz: u32,
    /// `-n`, `-r` and `-F`: the rounds of cutting short overlaps, the ratio of the first and the last round, and of the one at the end.
    pub rounds: u32,
    pub max_drop: f32,
    pub min_drop: f32,
    pub final_drop: f32,
    /// `-d`: the longest bubble that is popped. `-e`: a dead end of no more reads than this is cut.
    pub bubble_dist: u32,
    pub max_tip: u32,
    /// `-S`: stop after this step (the numbers of miniasm's `main.c`).
    pub stage: u32,
    /// `-1`, `-2`: leave out the first or the second pass of choosing reads.
    pub skip_first: bool,
    pub skip_second: bool,
    /// `-b`: the PAF has every overlap from both sides already.
    pub both_given: bool,
    /// `-R`: read the PAF once before, to leave out reads that lie well inside far longer ones.
    pub prefilter: bool,
}

impl Default for Options {
    fn default() -> Self {
        Options {
            min_span: 2000,
            min_match: 100,
            min_cover: 3,
            min_identity: 0.05,
            max_hang: 1000,
            int_frac: 0.8,
            min_overlap: None,
            gap_fuzz: 1000,
            rounds: 3,
            max_drop: 0.7,
            min_drop: 0.5,
            final_drop: 0.8,
            bubble_dist: 50_000,
            max_tip: 4,
            stage: 100,
            skip_first: false,
            skip_second: false,
            both_given: false,
            prefilter: false,
        }
    }
}

impl Options {
    pub fn min_overlap(&self) -> u32 {
        self.min_overlap.unwrap_or(self.min_span)
    }

    /// Whether any pass of choosing reads runs: BED and PAF output are about the reads it chooses.
    pub fn selects(&self) -> bool {
        (!self.skip_first && self.stage >= 2) || (!self.skip_second && self.stage >= 4)
    }
}

/// What `-p` asks for.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Output {
    Bed,
    Paf,
    Sg,
    Ug,
}

/// The text of a run and what it says about itself.
pub struct Assembly {
    pub text: Vec<u8>,
    pub notes: Vec<String>,
}

/// Gives the PAF from its start; asked twice with `-R`.
pub type Open<'a> = dyn FnMut() -> Result<Box<dyn BufRead + 'a>, String> + 'a;

/// miniasm on one PAF. `bases` are the reads, for the sequences of unitigs; without them the segments are `*`.
pub fn assemble(
    paf: &mut Open,
    bases: Option<Vec<Read>>,
    o: &Options,
    want: Output,
) -> Result<Assembly, String> {
    if matches!(want, Output::Bed | Output::Paf) && !o.selects() {
        return Err("-p bed and -p paf need a pass of read selection (not -12 or -S 1).".into());
    }
    let input::Overlaps {
        reads,
        mut hits,
        records,
        used,
    } = input::read(paf, o)?;
    let mut notes = vec![format!(
        "Read {records} overlaps; {used} are long enough (-s, -m) to use, between {} reads.",
        reads.len()
    )];
    let kept = select::choose(&mut hits, reads.len(), o, &mut notes);
    let kept = kept.as_deref();
    let text = match (want, kept) {
        (Output::Bed, Some(kept)) => output::bed(&reads, kept),
        (Output::Paf, Some(kept)) => output::paf(&reads, kept, &hits),
        (Output::Bed | Output::Paf, None) => return Err("No reads were selected.".into()),
        (Output::Sg | Output::Ug, _) => {
            let mut graph = graph::Graph::from_hits(&reads, kept, &hits, o);
            drop(hits);
            clean::layout(&mut graph, o, &mut notes);
            if want == Output::Sg {
                output::sg(&reads, kept, &graph)
            } else {
                let mut found = unitig::unitigs(&graph);
                if let Some(bases) = bases {
                    unitig::add_bases(&mut found, &reads, kept, bases)?;
                }
                notes.push(found.summary(o));
                output::ug(&reads, kept, &found)
            }
        }
    };
    Ok(Assembly { text, notes })
}

#[cfg(test)]
mod tests;
