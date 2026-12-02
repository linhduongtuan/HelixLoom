//! Seed and vote (the paper's): subreads of 16 bases taken at equal spaces along a read, each of them found in the index without a wrong
//! base, vote for where the read begins; places that agree to within the longest indel are one, and the most voted are the candidates.
//!
//! The index holds every third stretch of the reference, so the read is taken three times, one base apart: of the three subreads of one
//! place of the read just one can fall on an indexed stretch of any place of the reference, and a place of the read is one vote.

use super::index::{encode, Index, K, STEP};

/// How the votes are taken.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Rules {
    /// The places of a read that subreads are taken at (10, the paper).
    pub subreads: usize,
    /// The fewest votes of a candidate (3, the paper).
    pub min_votes: usize,
    /// The longest insertion or deletion: how far apart places that are one may be (5, this program's).
    pub max_indel: usize,
}

impl Default for Rules {
    fn default() -> Self {
        Rules {
            subreads: 10,
            min_votes: 3,
            max_indel: 5,
        }
    }
}

/// A subread found in the reference: where it is in the read, and where on the target the read would then begin.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Anchor {
    pub offset: usize,
    pub location: i64,
}

/// A place a read may lie, with the subreads that say so.
#[derive(Clone, Debug, PartialEq)]
pub struct Candidate {
    pub target: usize,
    /// The places of the read with a subread in the candidate.
    pub votes: usize,
    /// The bases of the target that its subreads cover.
    pub covered: usize,
    /// In the order of the read.
    pub anchors: Vec<Anchor>,
}

/// The offsets in a read of `length` bases that subreads are taken at, each with the number of its place: `places` places equally spaced,
/// fewer in a short read so that none is less than three bases from the next, and each place three times, one base apart.
pub fn offsets(length: usize, places: usize) -> Vec<(usize, usize)> {
    if length < K {
        return Vec::new();
    }
    // the last place leaves room for the two subreads that start after it
    let span = length.saturating_sub(K + STEP - 1);
    let places = places.clamp(1, span / STEP + 1);
    (0..places)
        .flat_map(|place| {
            let base = if places > 1 {
                place * span / (places - 1)
            } else {
                0
            };
            (0..STEP).map(move |shift| (place, base + shift))
        })
        .filter(|&(_, offset)| offset + K <= length)
        .collect()
}

/// One subread's finding.
#[derive(Clone, Copy)]
struct Found {
    target: usize,
    anchor: Anchor,
    place: usize,
    /// Where the first of the three subreads of its place starts in the read.
    base: usize,
}

/// The bases that the places of some findings cover on the target, each counted as if its subread began where its place does: which of
/// the three subreads fell on the index depends on where the target's stretches start, and two copies of a stretch must tie.
fn covered(found: &[Found]) -> usize {
    let mut starts: Vec<i64> = found
        .iter()
        .map(|f| f.anchor.location + f.base as i64)
        .collect();
    starts.sort_unstable();
    let (mut total, mut end) = (0, i64::MIN);
    for start in starts {
        total += (start + K as i64 - start.max(end)).max(0);
        // the starts are in order, so the end only grows
        end = start + K as i64;
    }
    total as usize
}

/// The candidates of a read as it is written (for the other strand, give its reverse complement), the most votes first, among equals the
/// first place. The bases that each covers are told, for those who tell candidates of one weight apart.
pub fn candidates(index: &Index, read: &[u8], rules: &Rules) -> Vec<Candidate> {
    let taken = offsets(read.len(), rules.subreads);
    // the first offset of each place
    let mut bases: Vec<Option<usize>> =
        vec![None; taken.iter().map(|t| t.0 + 1).max().unwrap_or(0)];
    for &(place, offset) in &taken {
        bases[place].get_or_insert(offset);
    }
    let mut found: Vec<Found> = taken
        .iter()
        .filter_map(|&(place, offset)| Some((place, offset, encode(&read[offset..])?)))
        .flat_map(|(place, offset, number)| {
            let base = bases[place].unwrap_or(0);
            index.hits(number).map(move |hit| {
                let (target, at) = index.locate(hit);
                Found {
                    target,
                    anchor: Anchor {
                        offset,
                        location: at as i64 - offset as i64,
                    },
                    place,
                    base,
                }
            })
        })
        .collect();
    found.sort_by_key(|f| (f.target, f.anchor.location, f.anchor.offset));
    // for each finding, the stretch of those from it on that agree with it to within the longest indel, and their votes
    let mut stretches = Vec::with_capacity(found.len());
    let mut end = 0;
    // how many findings of each place are in the stretch
    let mut held = vec![0usize; taken.iter().map(|t| t.0 + 1).max().unwrap_or(0)];
    let mut votes = 0;
    for from in 0..found.len() {
        let near = |to: &Found| {
            to.target == found[from].target
                && to.anchor.location - found[from].anchor.location <= rules.max_indel as i64
        };
        while end < found.len() && near(&found[end]) {
            votes += usize::from(held[found[end].place] == 0);
            held[found[end].place] += 1;
            end += 1;
        }
        if votes >= rules.min_votes {
            stretches.push((votes, from, end));
        }
        held[found[from].place] -= 1;
        votes -= usize::from(held[found[from].place] == 0);
    }
    // the best stretches that share no finding
    stretches.sort_by_key(|s| (std::cmp::Reverse(s.0), s.1));
    let mut taken = vec![false; found.len()];
    let mut out = Vec::new();
    for (votes, from, to) in stretches {
        if taken[from..to].iter().any(|&t| t) {
            continue;
        }
        taken[from..to].iter_mut().for_each(|t| *t = true);
        let mut anchors: Vec<Anchor> = found[from..to].iter().map(|f| f.anchor).collect();
        anchors.sort_by_key(|a| (a.offset, a.location));
        out.push(Candidate {
            target: found[from].target,
            votes,
            covered: covered(&found[from..to]),
            anchors,
        });
    }
    out
}

#[cfg(test)]
mod tests;
