//! Short reads aligned to a draft at every place they fit: what `bwa mem -a` gives Polypolish, from `subalign`'s seed-and-vote.
//!
//! `subalign` writes a read once, at its best place. Here every place that the seeds point to is filled in (`subalign::fill`, a banded
//! alignment of the whole read with affine gaps, alone on each diagonal as well, so that places a few bases apart in a tandem repeat are
//! places of their own), and each that has at most `max_errors` differences is kept: a mismatch, an inserted or a deleted base, or a base
//! that an alignment clips off (the polisher uses end-to-end alignments only, and a clipped one tells the filter where a read could lie).
//! The best is the line of the read (fewest differences, then the first place); the others are secondary lines with no bases.

use crate::seq::dna::revcom;
use crate::seq::minimap::Named;
use crate::seq::par::par_map;
use crate::seq::subalign::check_letters;
use crate::seq::subalign::fill::{banded, fill, Alignment};
use crate::seq::subalign::index::Index;
use crate::seq::subalign::vote::{candidates, Candidate, Rules};
use crate::seq::variants::reads::Read;
use crate::seq::variants::sam::{uses_target, Record, Sam, REVERSE, SECONDARY};
use std::collections::HashSet;

/// A 16-base stretch that occurs more often than this in the draft is not looked up (`subalign`'s own limit is 24: a repeat is what
/// this is for).
const MOST_REPEATS: usize = 1000;
/// The most places of a read that are filled in; of a read in a repeat of more copies than this, the first that have the most votes.
// ponytail: a cap on the work for one read; raise it, or take the places from the seeds' diagonals, if a draft has repeats this large.
const MOST_PLACES: usize = 1000;

fn clipped(a: &Alignment) -> usize {
    a.cigar.iter().filter(|c| c.0 == 'S').map(|c| c.1).sum()
}

fn differences(a: &Alignment) -> usize {
    a.mismatches + a.inserted + a.deleted + clipped(a)
}

/// The places of one read, best first: each with its strand.
fn places(index: &Index, read: &Read, rules: &Rules, max_errors: usize) -> Vec<(bool, Alignment)> {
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
    found.sort_by_key(|(_, c)| std::cmp::Reverse(c.votes));
    found.truncate(MOST_PLACES);
    let mut aligned: Vec<(bool, Alignment)> = Vec::new();
    for (reverse, c) in &found {
        let strand = if *reverse { &turned } else { read };
        let mut diagonals: Vec<i64> = c.anchors.iter().map(|a| a.location).collect();
        diagonals.sort_unstable();
        diagonals.dedup();
        let whole = fill(index, &strand.seq, &strand.qual, c, rules.max_indel);
        let alone = diagonals
            .into_iter()
            .filter_map(|d| banded(index, &strand.seq, &strand.qual, c.target, d, d));
        aligned.extend(whole.into_iter().chain(alone).map(|a| (*reverse, a)));
    }
    aligned.retain(|(_, a)| differences(a) <= max_errors);
    aligned.sort_by_key(|(reverse, a)| (differences(a), a.target, a.pos, *reverse));
    // one alignment of a place: the first of those that start at one base of one strand is the best; and no clipped alignment where a
    // better one of the strand lies over it (the other diagonal of a read with an indel near its end is no place of the read)
    let mut seen = HashSet::new();
    let mut kept: Vec<(bool, Alignment)> = Vec::with_capacity(aligned.len());
    for (reverse, a) in aligned {
        let over = |(r, k): &(bool, Alignment)| {
            *r == reverse
                && k.target == a.target
                && k.pos < a.pos + on_draft(&a)
                && a.pos < k.pos + on_draft(k)
        };
        if seen.insert((a.target, a.pos, reverse)) && !(clipped(&a) > 0 && kept.iter().any(over)) {
            kept.push((reverse, a));
        }
    }
    kept
}

/// The bases of the draft that an alignment lies along.
fn on_draft(a: &Alignment) -> usize {
    a.cigar
        .iter()
        .filter(|c| uses_target(c.0))
        .map(|c| c.1)
        .sum()
}

/// The lines of one read: its place, then the other places as secondary lines; one unmapped line where there is none.
fn lines(index: &Index, read: &Read, rules: &Rules, max_errors: usize) -> Vec<Record> {
    let found = places(index, read, rules, max_errors);
    if found.is_empty() {
        return vec![Record::unmapped(read)];
    }
    let mapq = if found.len() == 1 { 60 } else { 0 };
    found
        .into_iter()
        .enumerate()
        .map(|(n, (reverse, a))| {
            let (seq, qual) = match (n, reverse) {
                (1.., _) => (Vec::new(), Vec::new()),
                (_, true) => (revcom(&read.seq), read.qual.iter().rev().copied().collect()),
                (_, false) => (read.seq.clone(), read.qual.clone()),
            };
            Record {
                name: read.name.clone(),
                flag: if reverse { REVERSE } else { 0 } | if n > 0 { SECONDARY } else { 0 },
                target: Some(index.name(a.target).to_string()),
                pos: a.pos,
                mapq,
                tags: vec![format!("NM:i:{}", a.mismatches + a.inserted + a.deleted)],
                cigar: a.cigar,
                seq,
                qual,
            }
        })
        .collect()
}

/// Every place of the draft where each read lies, as SAM: the best is the line of the read, the others are secondary lines with no bases.
/// The lines of a read are together and the reads are in their order.
pub fn all_places(targets: &[Named], reads: &[Read], max_errors: usize) -> Result<Sam, String> {
    check_letters(targets, reads)?;
    let index = Index::build(targets.to_vec(), MOST_REPEATS)?;
    let rules = Rules::default();
    let records = par_map(reads, |read| lines(&index, read, &rules, max_errors))
        .into_iter()
        .flatten()
        .collect();
    Ok(Sam {
        targets: index.targets(),
        records,
    })
}
