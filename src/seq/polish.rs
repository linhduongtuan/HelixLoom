//! `helixloom polish` (also `helixloom racon`): the bases of a draft sequence put right by the reads that overlap it, or the bases of reads
//! put right by the reads that overlap them, after Racon (Vaser, Sović, Nagarajan and Šikić, *Genome Research* 2017, 27:737,
//! doi:10.1101/gr.214270.116).
//!
//! **What was read, and what was not.** Racon is MIT-licensed, as this program is. What was read for this module is **Racon's README**
//! (what it is for, the three files, the formats, the options and their defaults) and nothing else of the project: **none of its source
//! was read**, and Racon was **not run** beside this program. The method (windows of the draft, the overlaps cut at the edges of the
//! windows by their alignment, a partial-order graph for each window, the consensuses joined) follows what is known of the paper and of
//! the two papers of the graph (Lee, Grasso and Sharlow, *Bioinformatics* 2002, 18:452; Lee, *Bioinformatics* 2003, 19:999), but **the
//! text of those papers was not open while this was written**. Every rule below that the README does not state is therefore this
//! program's own, and **no agreement with Racon's output is claimed**. `docs/POLISH.md` lists them again with the tests.
//!
//! 1. The three files are read: the **reads** and the **targets** (FASTA or FASTQ, gzip or not; the name is the first word of the
//!    header) and the **overlaps** (PAF, SAM or MHAP, gzip or not, `seq::polish::overlap`). With `--map`, or `-` for the overlaps, the
//!    program's own mapper (`seq::minimap`) makes them (a PAF with the CIGAR).
//! 2. Overlaps are **chosen** (`select`): secondary ones, ones that name nothing in the files or whose lengths are not the files', and,
//!    of the several that one read has with one target, those that lie on the read where a longer one lies, are left out. One that has no
//!    CIGAR (PAF without `cg`, MHAP) is aligned end to end by the wavefront aligner (`seq::wfa`) with unit costs. An overlap whose **error
//!    rate**, (mismatches + inserted bases + deleted bases) over the columns of the alignment, is above `-e` is left out.
//! 3. Each target is cut into **windows** of `-w` bases, and each overlap's CIGAR is walked and cut at the edges of the windows
//!    (`pieces`): the part of the read in each window is a **layer** of that window. A layer whose bases have a mean Phred quality below
//!    `-q` (reads with qualities only), or whose span on the target is under a fiftieth of the window, is not used.
//! 4. A window with at least two layers is **polished** (`window`): a partial-order graph (`poa`) starts as the target's bases, each layer
//!    is aligned to it with the scores `-m`, `-x`, `-g` and added, and the heaviest path through the graph is the new window. Other
//!    windows keep the target's bases.
//! 5. The windows are joined in order into the output sequence. Unless `--no-trimming`, the start of the first window and the end of the
//!    last are cut back past the bases that fewer than half of the layers pass through. A target with no polished window is written only
//!    with `-u`.
//!
//! **This program's own choices** where the README is silent (all in `docs/POLISH.md`): the error rate of 2; which overlaps are kept in 2;
//! that a quality threshold judges a layer by its mean Phred score; the least size of a layer and of a window; the weights of the graph
//! (a base weighs its Phred score, and 1 when there is none); that layers go into the graph in the order of where they begin; that a
//! layer's bases before its first and after its last aligned base are not added (they would be nodes with no edge in or out, where the
//! heaviest path would begin and end); that trimming is done at the two ends of a target and **not at the ends of every window**, which
//! the README's words would suggest, because cutting an interior window would delete bases from the middle of the sequence; the bar of
//! trimming; the tags of the header; the reading of MHAP ids; `-o`, `--map` and the bounds on `-m -x -g`.

pub mod cli;
mod overlap;
mod pieces;
mod poa;
mod select;
mod seqs;
mod window;

#[cfg(test)]
mod tests;

pub use overlap::Overlap;
pub use poa::Scores;
pub use seqs::Seq;
pub use window::Joined;

/// What to do (the options of the README, with its defaults, and `threads`).
#[derive(Clone, Debug, PartialEq)]
pub struct Options {
    /// The bases of a window (`-w`).
    pub window: usize,
    /// The lowest mean Phred quality of a layer (`-q`).
    pub quality: f64,
    /// The highest error rate of an overlap (`-e`).
    pub error: f64,
    /// Cut the ends of a target back to where half the layers pass (`--no-trimming` turns this off).
    pub trim: bool,
    /// Write targets that no window of was polished (`-u`).
    pub unpolished: bool,
    /// Correct reads with the reads that overlap them: an overlap of a read with itself is not used (`-f`).
    pub fragment: bool,
    pub scores: Scores,
    /// How many threads (`-t`); 0 for one for each core. The answer is the same for any number.
    pub threads: usize,
}

impl Default for Options {
    fn default() -> Self {
        Options {
            window: 500,
            quality: 10.0,
            error: 0.3,
            trim: true,
            unpolished: false,
            fragment: false,
            scores: Scores::default(),
            threads: 0,
        }
    }
}

/// The largest size of a score: the table of an alignment holds sums of them, in 32 bits.
pub const MAX_SCORE: i32 = 100;

impl Options {
    /// `Err` with what is wrong when an option is not one that can be run.
    pub fn check(&self) -> Result<(), String> {
        if self.window == 0 {
            return Err("The window must be at least 1 base.".into());
        }
        if !self.quality.is_finite() || self.quality < 0.0 {
            return Err("The quality threshold must be a number from 0 up.".into());
        }
        if !(0.0..=1.0).contains(&self.error) {
            return Err("The error threshold must be a number from 0 to 1.".into());
        }
        let Scores {
            matched,
            mismatched,
            gap,
        } = self.scores;
        let (m, x, g) = (matched, mismatched, gap);
        if m < 1 || x >= 0 || g >= 0 || m > MAX_SCORE || x < -MAX_SCORE || g < -MAX_SCORE {
            return Err(format!(
                "The match score is 1 to {MAX_SCORE}; the mismatch and gap scores are below 0, down to -{MAX_SCORE}."
            ));
        }
        Ok(())
    }
}

/// What the run did, for the report that it writes.
#[derive(Debug, Default)]
pub struct Report {
    pub select: select::Tally,
    pub counts: window::Counts,
    pub windows: usize,
    pub polished: usize,
}

/// The sequences, put right. `Err` when an option cannot be run, or when overlaps were given and none of them names a read and a target
/// that are in the files (the files are then not those that the overlaps are of).
pub fn polish(
    reads: &[Seq],
    targets: &[Seq],
    overlaps: &[Overlap],
    o: &Options,
) -> Result<(Vec<Joined>, Report), String> {
    o.check()?;
    let (placed, tally) = select::place(reads, targets, overlaps, o);
    if tally.total > 0 && tally.unknown == tally.total {
        return Err(
            "None of the overlaps names a read that is in the reads' file and a target that is in the targets': they are not the files that the overlaps are of."
                .into(),
        );
    }
    let (joined, counts) = window::run(reads, targets, &placed, o);
    let report = Report {
        windows: joined.iter().map(|j| j.windows).sum(),
        polished: joined.iter().map(|j| j.polished).sum(),
        select: tally,
        counts,
    };
    let kept = joined
        .into_iter()
        .filter(|j| o.unpolished || j.polished > 0)
        .collect();
    Ok((kept, report))
}

/// FASTA, one line for the bases, and in the header the name and three tags: `LN` the length, `RC` the number of reads that took part in a
/// polished window, `XC` the share of the windows that were polished.
pub fn fasta(records: &[Joined]) -> String {
    let mut out = String::new();
    for r in records {
        let share = if r.windows == 0 {
            0.0
        } else {
            r.polished as f64 / r.windows as f64
        };
        out.push_str(&format!(
            ">{} LN:i:{} RC:i:{} XC:f:{share:.6}\n{}\n",
            r.name,
            r.bases.len(),
            r.reads,
            String::from_utf8_lossy(&r.bases)
        ));
    }
    out
}
