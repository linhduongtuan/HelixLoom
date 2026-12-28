//! `--ngs`: the bases that long reads filled into the scaffolds, polished with short reads.
//!
//! TGS-GapCloser's README says that with short reads it "polishes raw TGS reads by calling Pilon"; it does not say more, and Pilon is an
//! installed program. **Here** the short reads polish the **filled bases** after the gaps are closed, with this program's own
//! `seq::polypolish` (the reads aligned to every place of the scaffolds, the pairs filtered by insert size, a base changed only where
//! the reads leave no doubt): that way a read that spans the join of a fill with its scaftig votes on both sides of it.
//!
//! * **Only a change inside a filled stretch is made.** The scaftigs are the input's and stay what it had; a gap that was left stays `N`.
//! * **The details file is kept true.** A change that is an insertion or a deletion moves the bases after it, so every segment of the
//!   details is moved by the changes before it (`remap`); a filled stretch that is deleted whole is no longer listed.
//! * One round is one pass of the polisher; a round that changes nothing ends the rounds (`--p_round`, the README's name for the number of
//!   Pilon iterations; its default there, 3, is the default here).

use super::{Closed, Kind, Segment};
use crate::seq::minimap::Named;
use crate::seq::polypolish::filter::Options as FilterOptions;
use crate::seq::polypolish::map::all_places;
use crate::seq::polypolish::pair::add_pair;
use crate::seq::polypolish::{apply, Change, Pileup, Rules};
use crate::seq::variants::reads::Read;

/// Short reads: the first and the second reads of pairs (the same number of files, in the same order of reads), and reads in no pair.
#[derive(Clone, Debug, Default)]
pub struct ShortReads {
    pub first: Vec<Read>,
    pub second: Vec<Read>,
    pub unpaired: Vec<Read>,
}

/// What the short reads did to the filled bases.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Polished {
    /// The rounds that were run: the last may have changed nothing.
    pub rounds: usize,
    pub substitutions: usize,
    pub insertions: usize,
    pub deletions: usize,
}

impl Polished {
    pub fn changed(&self) -> usize {
        self.substitutions + self.insertions + self.deletions
    }
}

/// The changes to the scaffolds that the reads vote for (one list for each, in the order of the bases), and what the filter said of the pairs.
fn votes(
    scaffolds: &[Named],
    reads: &ShortReads,
) -> Result<(Vec<Vec<Change>>, Vec<String>), String> {
    // the scaffolds are named by their place, so that no name of the input (a space, a repeated first word) gets in the way
    let draft: Vec<Named> = scaffolds
        .iter()
        .enumerate()
        .map(|(i, (_, bases))| (format!("s{i}"), bases.clone()))
        .collect();
    let (rules, filter) = (Rules::default(), FilterOptions::default());
    let mut pile = Pileup::new(&draft, rules.clone())?;
    let mut said = Vec::new();
    if !reads.first.is_empty() {
        let x = all_places(&draft, &reads.first, rules.max_errors)?;
        let y = all_places(&draft, &reads.second, rules.max_errors)?;
        said = add_pair(&mut pile, x, y, &filter)?;
    }
    if !reads.unpaired.is_empty() {
        // reads in no pair have no use for their names, and files of mates given as `--ngs` twice share them: the pileup wants each name once
        let alone: Vec<Read> = reads
            .unpaired
            .iter()
            .enumerate()
            .map(|(i, r)| Read {
                name: format!("u{i}"),
                ..r.clone()
            })
            .collect();
        let sam = all_places(&draft, &alone, rules.max_errors)?;
        pile.add(sam.records.into_iter().map(Ok))?;
    }
    let (changes, _) = pile.decide(None)?;
    Ok((changes, said))
}

/// The changes that fall on a filled stretch, and only those.
fn restricted(changes: Vec<Change>, segments: &[Segment]) -> Vec<Change> {
    // the stretches come in the order of the scaffold and do not overlap
    let filled: Vec<(usize, usize)> = segments
        .iter()
        .filter(|s| s.kind == Kind::Filled)
        .map(|s| (s.from, s.to))
        .collect();
    changes
        .into_iter()
        .filter(|c| {
            let at = filled.partition_point(|&(_, to)| to <= c.pos);
            filled.get(at).is_some_and(|&(from, _)| from <= c.pos)
        })
        .collect()
}

/// The segments of a scaffold after `changes` (in the order of their places, each replacing the base at `pos` by `new`): every edge moves by
/// what the changes before it added or took away. A filled stretch that is left with no base is dropped.
fn remap(segments: &[Segment], changes: &[Change]) -> Vec<Segment> {
    let mut shift = vec![0isize];
    for c in changes {
        let last = shift.last().copied().unwrap_or(0);
        shift.push(last + c.new.len() as isize - 1);
    }
    let moved =
        |edge: usize| edge.saturating_add_signed(shift[changes.partition_point(|c| c.pos < edge)]);
    segments
        .iter()
        .map(|s| Segment {
            from: moved(s.from),
            to: moved(s.to),
            ..s.clone()
        })
        .filter(|s| s.kind != Kind::Filled || s.from < s.to)
        .collect()
}

/// The closed scaffolds with the changes made, and the segments moved to match.
fn applied(closed: Closed, changes: &[Vec<Change>]) -> Closed {
    let scaffolds: Vec<Named> = closed
        .scaffolds
        .iter()
        .zip(changes)
        .map(|((name, bases), changes)| (name.clone(), apply(bases, changes)))
        .collect();
    let segments = closed
        .segments
        .iter()
        .zip(changes)
        .map(|(segments, changes)| remap(segments, changes))
        .collect();
    Closed::new(scaffolds, segments, closed.summary)
}

fn count(changes: &[Vec<Change>]) -> Polished {
    let mut p = Polished::default();
    for c in changes.iter().flatten() {
        match c.new.len() {
            1 => p.substitutions += 1,
            0 => p.deletions += 1,
            _ => p.insertions += 1,
        }
    }
    p
}

/// The closed scaffolds with their filled bases polished with the short reads, for at most `rounds` rounds; with what the filter said
/// of the pairs that is worth telling (a warning).
pub fn polish(
    closed: Closed,
    reads: &ShortReads,
    rounds: usize,
) -> Result<(Closed, Vec<String>), String> {
    if rounds == 0 {
        return Err("The rounds of polishing must be at least 1.".into());
    }
    if reads.first.is_empty() != reads.second.is_empty() {
        return Err("Short reads in pairs need both files of mates.".into());
    }
    if reads.first.is_empty() && reads.unpaired.is_empty() {
        return Err("There are no short reads.".into());
    }
    let mut closed = closed;
    let mut done = Polished::default();
    let mut notes = Vec::new();
    let filled = |c: &Closed| c.segments.iter().flatten().any(|s| s.kind == Kind::Filled);
    for round in 0..rounds {
        if !filled(&closed) {
            break;
        }
        let (all, said) = votes(&closed.scaffolds, reads)?;
        if round == 0 {
            // a warning, and the line that says the insert size could not be checked (the filter then takes nothing away)
            notes.extend(
                said.into_iter().filter(|l| {
                    l.starts_with("warning") || l.contains("no insert size was measured")
                }),
            );
        }
        let changes: Vec<Vec<Change>> = all
            .into_iter()
            .zip(&closed.segments)
            .map(|(c, s)| restricted(c, s))
            .collect();
        let made = count(&changes);
        done.rounds += 1;
        done.substitutions += made.substitutions;
        done.insertions += made.insertions;
        done.deletions += made.deletions;
        if made.changed() == 0 {
            break;
        }
        // the filled bases that there are now: a change puts `new.len()` bases where there was one
        let grown: isize = changes
            .iter()
            .flatten()
            .map(|c| c.new.len() as isize - 1)
            .sum();
        closed = applied(closed, &changes);
        closed.summary.filled = closed.summary.filled.saturating_add_signed(grown);
    }
    closed.summary.polished = Some(done);
    Ok((closed, notes))
}

#[cfg(test)]
mod tests;
