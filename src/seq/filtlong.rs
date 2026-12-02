//! Filtering long reads by length and quality, after Filtlong (Ryan Wick, `github.com/rrwick/Filtlong`). `helixloom filtlong`.
//!
//! Filtlong is under the **GPL, version 3**, and HelixLoom is MIT, so **none of its source was read or copied**: this follows its README
//! (the manual), which describes the method. The README gives the steps and some numbers but **not the formulas** of the scores (`score`):
//! those, and a few details it leaves out (what is said in each module and in `docs/FILTLONG.md`), are this program's own. Filtlong was not
//! run, so nothing says the same reads would be kept.
//!
//! 1. Each read is judged by its Phred scores, or, with a reference (an assembly, or short reads), by which of its bases lie in a 16-mer
//!    of the reference (`kmers`). Its **mean** quality and its **window** quality, 0 to 100, are measured (`quality`).
//! 2. With `trim` or `split` a read is cut into pieces where the reference does not support it (`pieces`), and the pieces are what is judged.
//! 3. A piece that is too short, too long, or of too low a mean or window quality is dropped (the hard thresholds).
//! 4. The others get a score (`score`); with `target_bases` or `keep_percent` only the best are kept, whole, up to that many bases.
//! 5. What is kept is written in the order of the input (not by score).
//!
//! The reads are read twice from the file (`records`) and only a few numbers for each piece are held, so a set of gigabases needs
//! megabytes; a reference held as k-mers needs more (`kmers`).

pub mod cli;
pub mod kmers;
pub mod pieces;
pub mod quality;
pub mod records;
pub mod score;
pub mod units;

use kmers::KmerSet;
use quality::Measure;
use records::{Input, Record};
use score::Weights;
use std::io::Write;

/// What to keep. Nothing is asked of a read by default (the README gives no defaults for the thresholds), only the window and the weights.
#[derive(Clone, Debug, PartialEq)]
pub struct Options {
    /// Keep the best reads up to this many bases (`-t`).
    pub target_bases: Option<u64>,
    /// Keep the best reads up to this percentage of the bases that pass the thresholds (`-p`).
    pub keep_percent: Option<f64>,
    /// (`-l`.)
    pub min_length: Option<u64>,
    /// (`-L`.)
    pub max_length: Option<u64>,
    /// The lowest mean quality, 0 to 100 (`-q`).
    pub min_mean_q: Option<f64>,
    /// The lowest window quality, 0 to 100 (`--min_window_q`).
    pub min_window_q: Option<f64>,
    pub weights: Weights,
    /// (`--window_size`, 250.)
    pub window_size: usize,
    /// Cut off the bases at the ends that the reference does not support (`--trim`).
    pub trim: bool,
    /// Cut out stretches of this many bases or more that the reference does not support (`--split`).
    pub split: Option<u64>,
}

impl Default for Options {
    fn default() -> Self {
        Options {
            target_bases: None,
            keep_percent: None,
            min_length: None,
            max_length: None,
            min_mean_q: None,
            min_window_q: None,
            weights: Weights::default(),
            window_size: 250,
            trim: false,
            split: None,
        }
    }
}

impl Options {
    /// An error naming the option that cannot be.
    pub fn check(&self, with_reference: bool) -> Result<(), String> {
        let unit = |q: Option<f64>, name: &str| match q {
            Some(q) if !(0.0..=100.0).contains(&q) => Err(format!("{name} must be from 0 to 100.")),
            _ => Ok(()),
        };
        unit(self.min_mean_q, "--min_mean_q")?;
        unit(self.min_window_q, "--min_window_q")?;
        if self.keep_percent.is_some_and(|p| !(p > 0.0 && p <= 100.0)) {
            return Err("--keep_percent must be above 0 and at most 100.".into());
        }
        if self.target_bases == Some(0) {
            return Err("--target_bases must be at least 1.".into());
        }
        if self.window_size == 0 {
            return Err("--window_size must be at least 1.".into());
        }
        if self.split == Some(0) {
            return Err("--split must be at least 1.".into());
        }
        if let (Some(low), Some(high)) = (self.min_length, self.max_length) {
            if high < low {
                return Err(
                    "--max_length is less than --min_length: nothing could be kept.".into(),
                );
            }
        }
        let w = &self.weights;
        if ![w.length, w.mean_q, w.window_q]
            .iter()
            .all(|x| x.is_finite() && *x >= 0.0)
        {
            return Err("The weights must be numbers that are not negative.".into());
        }
        if w.length + w.mean_q <= 0.0 {
            return Err("--length_weight and --mean_q_weight cannot both be 0: nothing would be left to score by.".into());
        }
        if (self.trim || self.split.is_some()) && !with_reference {
            return Err("--trim and --split need a reference to say which bases are good: give an assembly (-a) or short reads (-1, -2).".into());
        }
        Ok(())
    }

    /// Why a piece is dropped by the thresholds, if it is.
    fn judge(&self, length: usize, m: &Measure) -> Fate {
        let length = length as u64;
        if self.min_length.is_some_and(|l| length < l) {
            Fate::TooShort
        } else if self.max_length.is_some_and(|l| length > l) {
            Fate::TooLong
        } else if self.min_mean_q.is_some_and(|q| m.mean < q) {
            Fate::LowMean
        } else if self.min_window_q.is_some_and(|q| m.window < q) {
            Fate::LowWindow
        } else {
            Fate::Kept
        }
    }
}

/// What became of a piece of a read.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Fate {
    Kept,
    TooShort,
    TooLong,
    LowMean,
    LowWindow,
    /// Not among the best that the target allows.
    Cut,
}

impl Fate {
    fn word(self) -> &'static str {
        match self {
            Fate::Kept => "kept",
            Fate::TooShort => "too short",
            Fate::TooLong => "too long",
            Fate::LowMean => "mean quality too low",
            Fate::LowWindow => "window quality too low",
            Fate::Cut => "not among the best",
        }
    }
}

/// A stretch of a read that is judged: the read whole, or a piece of it.
#[derive(Clone, Debug, PartialEq)]
pub struct Piece {
    /// The number of the read in the input, from 0.
    pub record: usize,
    pub start: usize,
    pub end: usize,
    /// The length of the whole read, to know it again on the second pass.
    pub read_len: usize,
    pub measure: Measure,
    pub fate: Fate,
    /// Given to the pieces that passed the thresholds.
    pub score: Option<score::Score>,
}

impl Piece {
    pub fn length(&self) -> usize {
        self.end - self.start
    }
}

const CHANGED: &str = "The input changed while it was being filtered.";

/// What was done, to tell the user.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Summary {
    pub reads: usize,
    pub bases: u64,
    /// Reads with no bases, or with nothing left after the cutting.
    pub empty: usize,
    pub too_short: usize,
    pub too_long: usize,
    pub low_mean: usize,
    pub low_window: usize,
    pub cut: usize,
    pub kept: usize,
    pub kept_bases: u64,
}

/// The first pass: every piece of every read, with its measures and whether the thresholds let it by.
fn scan(
    input: &Input,
    reference: Option<&KmerSet>,
    o: &Options,
) -> Result<(Vec<Piece>, Summary), String> {
    let mut pieces = Vec::new();
    let mut summary = Summary::default();
    let mut values: Vec<u64> = Vec::new();
    for (number, record) in input.records()?.enumerate() {
        let record = record?;
        summary.reads += 1;
        summary.bases += record.seq.len() as u64;
        let ranges = match reference {
            Some(set) => {
                let covered = set.covered(&record.seq);
                quality::from_cover(&covered, &mut values);
                pieces::cut(
                    &covered,
                    o.trim,
                    o.split.map(|s| usize::try_from(s).unwrap_or(usize::MAX)),
                )
            }
            None => {
                let qual = record.qual.as_deref().ok_or_else(|| {
                    format!("The read '{}' is from FASTA and has no qualities: give a reference (-a, or -1 and -2) to judge it by.", record.id())
                })?;
                quality::from_phred(qual, &mut values);
                if qual.is_empty() {
                    Vec::new()
                } else {
                    vec![(0, qual.len())]
                }
            }
        };
        summary.empty += usize::from(ranges.is_empty());
        for (start, end) in ranges {
            let measure = quality::measure(&values[start..end], o.window_size);
            let fate = o.judge(end - start, &measure);
            pieces.push(Piece {
                record: number,
                start,
                end,
                read_len: record.seq.len(),
                measure,
                fate,
                score: None,
            });
        }
    }
    Ok((pieces, summary))
}

/// Scores the pieces that passed the thresholds, and drops the worst of them if a target or a percentage says so (`keep_count`). They are
/// ranked by score, best first; of equal scores the higher mean quality, then the longer, then the one earlier in the input comes first
/// (many pieces can score 0: the worst by mean quality, and every one whose window quality is 0).
fn select(pieces: &mut [Piece], o: &Options) {
    let live: Vec<usize> = (0..pieces.len())
        .filter(|&i| pieces[i].fate == Fate::Kept)
        .collect();
    let means = live.iter().map(|&i| pieces[i].measure.mean);
    let lowest = means.clone().fold(f64::INFINITY, f64::min);
    let highest = means.fold(f64::NEG_INFINITY, f64::max);
    for &i in &live {
        let p = &pieces[i];
        pieces[i].score = Some(score::score(
            p.length(),
            &p.measure,
            lowest,
            highest,
            &o.weights,
        ));
    }
    if o.target_bases.is_none() && o.keep_percent.is_none() {
        return;
    }
    let total = |p: &Piece| p.score.map_or(0.0, |s| s.total);
    let mut ranked = live;
    ranked.sort_by(|&a, &b| {
        let (x, y) = (&pieces[a], &pieces[b]);
        total(y)
            .total_cmp(&total(x))
            .then(y.measure.mean.total_cmp(&x.measure.mean))
            .then(y.length().cmp(&x.length()))
            .then(a.cmp(&b))
    });
    let lengths: Vec<u64> = ranked.iter().map(|&i| pieces[i].length() as u64).collect();
    for &i in &ranked[keep_count(&lengths, o)..] {
        pieces[i].fate = Fate::Cut;
    }
}

/// How many of the pieces, whose lengths in bases are given best first, to keep. With a **target**: the best, whole, so long as the bases
/// kept stay within it (the first piece that would take them past it ends the keeping; a smaller one after it is not taken instead). With
/// a **percentage**: the worst are thrown out so long as what is thrown out is no more than the rest of the percentage of the bases (so
/// that `--keep_percent 90` never throws out more than 10 %, and a single read is kept). With both, the smaller number of pieces.
fn keep_count(lengths: &[u64], o: &Options) -> usize {
    let n = lengths.len();
    let by_target = o.target_bases.map_or(n, |target| {
        let mut sum = 0u128;
        lengths
            .iter()
            .take_while(|&&l| {
                sum += u128::from(l);
                sum <= u128::from(target)
            })
            .count()
    });
    let by_percent = o.keep_percent.map_or(n, |percent| {
        let total: u128 = lengths.iter().map(|&l| u128::from(l)).sum();
        // (the 1e-12 keeps a product that falls a hair short of a whole number from losing a base)
        let allowed = (total as f64 * (100.0 - percent) / 100.0 * (1.0 + 1e-12)).floor() as u128;
        let mut sum = 0u128;
        let thrown = lengths
            .iter()
            .rev()
            .take_while(|&&l| {
                sum += u128::from(l);
                sum <= allowed
            })
            .count();
        n - thrown
    });
    by_target.min(by_percent)
}

/// The name of a piece: the read's own when the piece is the whole read, otherwise its first word (the id) followed by `_start-end`
/// (counting from 1, both ends in), then the rest of the header, as the README names the child reads.
fn name_of(header: &str, start: usize, end: usize, whole: bool) -> String {
    if whole {
        return header.to_string();
    }
    // (white space before the id, which is odd, stays where it is)
    let from = header.len() - header.trim_start().len();
    let to = header[from..]
        .find(char::is_whitespace)
        .map_or(header.len(), |i| from + i);
    format!("{}_{}-{end}{}", &header[..to], start + 1, &header[to..])
}

fn write_piece(out: &mut dyn Write, record: &Record, p: &Piece) -> std::io::Result<()> {
    let name = name_of(
        &record.header,
        p.start,
        p.end,
        p.start == 0 && p.end == record.seq.len(),
    );
    let seq = &record.seq[p.start..p.end];
    match &record.qual {
        Some(qual) => {
            writeln!(out, "@{name}")?;
            out.write_all(seq)?;
            out.write_all(b"\n+\n")?;
            out.write_all(&qual[p.start..p.end])?;
        }
        None => {
            writeln!(out, ">{name}")?;
            out.write_all(seq)?;
        }
    }
    out.write_all(b"\n")
}

fn say(verbose: &mut Option<&mut dyn Write>, record: &Record, p: &Piece) -> std::io::Result<()> {
    let Some(out) = verbose else {
        return Ok(());
    };
    let score = p
        .score
        .map_or("-".to_string(), |s| format!("{:.2}", s.total));
    writeln!(
        out,
        "{}\t{}-{}\t{}\t{:.2}\t{:.2}\t{score}\t{}",
        record.id(),
        p.start + 1,
        p.end,
        p.length(),
        p.measure.mean,
        p.measure.window,
        p.fate.word()
    )
}

/// Filters the reads of `input`, writing what is kept to `out` in the order of the input, and a line for each piece to `verbose` if given
/// (the id, the range, the length, the mean and window quality, the score, what became of it).
pub fn filter(
    input: &Input,
    reference: Option<&KmerSet>,
    o: &Options,
    out: &mut dyn Write,
    verbose: Option<&mut dyn Write>,
) -> Result<Summary, String> {
    o.check(reference.is_some())?;
    let (mut pieces, summary) = scan(input, reference, o)?;
    select(&mut pieces, o);
    write_out(input, &pieces, summary, out, verbose)
}

/// The second pass: the reads again, and what is kept of them written. The summary is completed with what became of the pieces.
fn write_out(
    input: &Input,
    pieces: &[Piece],
    mut summary: Summary,
    out: &mut dyn Write,
    mut verbose: Option<&mut dyn Write>,
) -> Result<Summary, String> {
    let io = |e: std::io::Error| format!("Could not write: {e}");
    let mut at = 0;
    let mut seen = 0;
    for (number, record) in input.records()?.enumerate() {
        let record = record?;
        seen += 1;
        while at < pieces.len() && pieces[at].record == number {
            let p = &pieces[at];
            if record.seq.len() != p.read_len {
                return Err(CHANGED.into());
            }
            // a reader of the lines that stops is no reason to stop filtering
            if say(&mut verbose, &record, p).is_err() {
                verbose = None;
            }
            if p.fate == Fate::Kept {
                write_piece(out, &record, p).map_err(io)?;
                summary.kept += 1;
                summary.kept_bases += p.length() as u64;
            }
            at += 1;
        }
    }
    if seen != summary.reads || at != pieces.len() {
        return Err(CHANGED.into());
    }
    for p in pieces {
        match p.fate {
            Fate::TooShort => summary.too_short += 1,
            Fate::TooLong => summary.too_long += 1,
            Fate::LowMean => summary.low_mean += 1,
            Fate::LowWindow => summary.low_window += 1,
            Fate::Cut => summary.cut += 1,
            Fate::Kept => {}
        }
    }
    out.flush().map_err(io)?;
    Ok(summary)
}

#[cfg(test)]
mod tests;
