//! A short-read aligner after seed-and-vote: the method of Subread (Liao, Smyth and Shi, "The Subread aligner: fast, accurate and scalable
//! read mapping by seed-and-vote", *Nucleic Acids Research* 2013, 41:e108). `helixloom subalign`.
//!
//! 1. **the index** (`index`): every stretch of 16 bases that starts at every third base of the reference, the frequent ones left out;
//! 2. **the vote** (`vote`): ten places of a read, each taken three times a base apart, are looked up without a wrong base; each finding
//!    says where the read would begin, places within the longest indel of each other are one, and the most voted win;
//! 3. **the filling in** (`fill`): indels between and beyond the subreads, the CIGAR and the paper's mapping quality score.
//!
//! Of places with the same votes, the one whose subreads cover more bases is taken, then the one with the better score; a read that lies as
//! well in several places is written once, at the first, with its score divided by their number.
//!
//! Subread is under the GPL (version 3 or later) and HelixLoom is MIT: **none of its source was read or copied**; this follows the paper.
//! Subread was not run, so nothing says the results are the same, and the paper's speed and accuracy are not claimed. Not built: pairs of
//! reads, junctions (`subjunc`), the index on disk, BAM.

pub mod cli;
pub mod fill;
pub mod index;
pub mod vote;

use crate::seq::dna::revcom;
use crate::seq::minimap::Named;
use crate::seq::par::par_map;
use crate::seq::variants::reads::Read;
use crate::seq::variants::sam::{Record, Sam, REVERSE};
use fill::{banded, fill, Alignment};
use index::Index;
use vote::{candidates, Candidate, Rules};

/// The longest indel that may be asked for.
pub const MOST_INDEL: usize = 200;
/// The most places with the top votes that are aligned; of any more, only their number is known.
const MOST_TIED: usize = 100;

#[derive(Clone, Debug, PartialEq)]
pub struct Options {
    /// (`-n`, 10.)
    pub subreads: usize,
    /// (`-m`, 3.)
    pub min_votes: usize,
    /// (`-I`, 5.)
    pub max_indel: usize,
    /// A stretch of 16 bases that occurs more often than this is not looked up (`-f`, 24).
    pub most_repeats: usize,
}

impl Default for Options {
    fn default() -> Self {
        let rules = Rules::default();
        Options {
            subreads: rules.subreads,
            min_votes: rules.min_votes,
            max_indel: rules.max_indel,
            most_repeats: 24,
        }
    }
}

impl Options {
    fn rules(&self) -> Result<Rules, String> {
        if self.subreads == 0 {
            return Err("-n must be at least 1.".into());
        }
        if self.min_votes == 0 || self.min_votes > self.subreads {
            return Err(format!(
                "-m must be from 1 to the number of subreads ({}).",
                self.subreads
            ));
        }
        if self.max_indel > MOST_INDEL {
            return Err(format!("-I must be at most {MOST_INDEL}."));
        }
        Ok(Rules {
            subreads: self.subreads,
            min_votes: self.min_votes,
            max_indel: self.max_indel,
        })
    }
}

/// A read in one place: which strand, the alignment, and how many places are as good.
struct Placed {
    reverse: bool,
    alignment: Alignment,
    places: usize,
}

/// The best place of a read, if any gets the votes.
fn best(index: &Index, read: &Read, rules: &Rules) -> Option<Placed> {
    let turned = Read {
        name: String::new(),
        seq: revcom(&read.seq),
        qual: read.qual.iter().rev().copied().collect(),
    };
    let mut found: Vec<(bool, Candidate)> = Vec::new();
    for (reverse, strand) in [(false, read), (true, &turned)] {
        found.extend(
            candidates(index, &strand.seq, rules)
                .into_iter()
                .map(|c| (reverse, c)),
        );
    }
    let top = found.iter().map(|(_, c)| c.votes).max()?;
    found.retain(|(_, c)| c.votes == top);
    let beyond = found.len().saturating_sub(MOST_TIED);
    // each candidate as a whole, and at each of its diagonals alone: places a few bases apart in a tandem repeat are places of their own
    let mut aligned: Vec<(bool, usize, Alignment)> = Vec::new();
    for (reverse, c) in found.iter().take(MOST_TIED) {
        let strand = if *reverse { &turned } else { read };
        let mut places: Vec<i64> = c.anchors.iter().map(|a| a.location).collect();
        places.sort_unstable();
        places.dedup();
        let whole = fill(index, &strand.seq, &strand.qual, c, rules.max_indel);
        let alone = places
            .into_iter()
            .filter_map(|d| banded(index, &strand.seq, &strand.qual, c.target, d, d));
        aligned.extend(
            whole
                .into_iter()
                .chain(alone)
                .map(|a| (*reverse, c.covered, a)),
        );
    }
    // the better score, then the fewer differences (the paper's third way to tell places apart)
    let rank = |a: &Alignment| (a.score, usize::MAX - a.mismatches - a.inserted - a.deleted);
    let highest = aligned
        .iter()
        .map(|(_, _, a)| rank(a))
        .max_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)))?;
    let mut tied: Vec<(bool, usize, Alignment)> = aligned
        .into_iter()
        .filter(|(_, _, a)| (rank(a).0 - highest.0).abs() < 1e-9 && rank(a).1 == highest.1)
        .collect();
    // of equals the one whose subreads cover more (the paper's second way), then the first place
    tied.sort_by_key(|(reverse, covered, a)| {
        (std::cmp::Reverse(*covered), a.target, a.pos, *reverse)
    });
    let mut distinct: Vec<(usize, usize, bool)> = tied
        .iter()
        .map(|(reverse, _, a)| (a.target, a.pos, *reverse))
        .collect();
    distinct.sort_unstable();
    distinct.dedup();
    let (reverse, _, alignment) = tied.into_iter().next()?;
    Some(Placed {
        reverse,
        alignment,
        places: distinct.len() + beyond,
    })
}

fn record(index: &Index, read: &Read, found: Option<Placed>) -> Record {
    let Some(p) = found else {
        return Record::unmapped(read);
    };
    let a = p.alignment;
    let (seq, qual) = if p.reverse {
        (revcom(&read.seq), read.qual.iter().rev().copied().collect())
    } else {
        (read.seq.clone(), read.qual.clone())
    };
    Record {
        name: read.name.clone(),
        flag: if p.reverse { REVERSE } else { 0 },
        target: Some(index.name(a.target).to_string()),
        pos: a.pos,
        mapq: (a.score / p.places as f64).round().clamp(0.0, 255.0) as u8,
        cigar: a.cigar,
        seq,
        qual,
        tags: vec![
            format!("NM:i:{}", a.mismatches + a.inserted + a.deleted),
            // the number of places that are as good, of which this is one: `helixloom count` takes more than one for a multi-mapping read
            format!("NH:i:{}", p.places),
        ],
    }
}

/// A base is a letter: anything else (a space, a digit) would be written as it is into a SAM line and counted as a base.
pub(crate) fn check_letters(targets: &[Named], reads: &[Read]) -> Result<(), String> {
    let odd = |seq: &[u8]| seq.iter().any(|b| !b.is_ascii_alphabetic());
    if let Some((name, _)) = targets.iter().find(|t| odd(&t.1)) {
        return Err(format!(
            "The reference sequence '{name}' has a character that is not a letter (a space or a digit, perhaps)."
        ));
    }
    match reads.iter().find(|r| odd(&r.seq)) {
        Some(read) => Err(format!(
            "The read '{}' has a character that is not a letter (a space or a digit, perhaps).",
            read.name
        )),
        None => Ok(()),
    }
}

/// Each read aligned to the reference, in the order of the reads: one record each, unmapped where no place gets the votes.
pub fn align_reads(targets: &[Named], reads: &[Read], o: &Options) -> Result<Sam, String> {
    let rules = o.rules()?;
    check_letters(targets, reads)?;
    let index = Index::build(targets.to_vec(), o.most_repeats)?;
    let records = par_map(reads, |read| {
        record(&index, read, best(&index, read, &rules))
    });
    Ok(Sam {
        targets: index.targets(),
        records,
    })
}

#[cfg(test)]
mod tests;
