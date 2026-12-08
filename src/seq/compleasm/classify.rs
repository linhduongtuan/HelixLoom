//! How a BUSCO gene is called from the alignments of its reference protein: the rules of compleasm (`compleasm.py`, read for this),
//! written anew. All the hits given for a gene must be of one reference protein; `hmm` leaves only one, the one that `hmmsearch` scores
//! best, as compleasm does, so compleasm's rules for hits of two different proteins (the `min_diff` and `min_rise` ones) are not built:
//! with one protein they are never reached.
//!
//! A hit is *complete* when the part of the protein that the HMM covers is long enough (`is_complete`). With several hits: none complete is
//! *fragmented*; one is *single*; several complete ones are *single* when they all lie on one contig and their spans on it make one run,
//! and otherwise *duplicated* (or *retrocopy*, when asked for, if exactly one of them has introns and another has none). A fragmented
//! gene is *interspaced* when the pieces of its protein that its hits cover, taken once each, add up (length times identity) to more than
//! its best hit alone: the protein is in two places on the genome.

use super::lineage::{Cutoff, Odb};
use std::collections::HashMap;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Label {
    Single,
    Duplicated,
    Fragmented,
    Interspaced,
    Retrocopy,
    Missing,
}

impl Label {
    pub fn name(self) -> &'static str {
        match self {
            Label::Single => "Single",
            Label::Duplicated => "Duplicated",
            Label::Fragmented => "Fragmented",
            Label::Interspaced => "Interspaced",
            Label::Retrocopy => "Retrocopy",
            Label::Missing => "Missing",
        }
    }
}

/// One alignment of a reference protein to the genome that the HMM confirmed.
#[derive(Clone, Debug, PartialEq)]
pub struct Hit {
    pub protein: String,
    /// The part of the protein that is aligned, counted from 0, the end not included.
    pub p_start: usize,
    pub p_end: usize,
    pub contig: String,
    /// The span on the contig, counted from 0, the end not included.
    pub start: usize,
    pub end: usize,
    pub strand: char,
    pub score: i32,
    pub identity: f64,
    pub introns: usize,
    pub frameshifts: usize,
    /// What the HMM step found: the length of the HMM covered, the length of the HMM, and the length of the translated alignment.
    pub mapped: usize,
    pub model_len: usize,
    pub translated_len: usize,
    /// The coding stretches on the contig, counted from 0, ends not included, in order along the contig.
    pub exons: Vec<(usize, usize)>,
}

impl Hit {
    /// How much of the protein the hit is worth: its length times its identity.
    pub fn weight(&self) -> f64 {
        (self.p_end - self.p_start) as f64 * self.identity
    }
}

/// Whether a hit is long enough to be a whole gene. The length judged is the HMM covered (odb10, odb12) or the translated alignment
/// (odb12.2). With a `lengths_cutoff` entry: odb10, at least the mean less two spreads; later releases, at least the least of 90 % of the
/// median, the median less two spreads (but no more than 25 less) and 80 % of the HMM; without one, 80 % of the HMM.
pub fn is_complete(hit: &Hit, cutoff: Option<&Cutoff>, odb: Odb) -> bool {
    let size = if odb == Odb::Odb122 {
        hit.translated_len
    } else {
        hit.mapped
    } as f64;
    let model = hit.model_len as f64;
    match cutoff {
        Some(c) if odb == Odb::Odb10 => size >= c.length - 2.0 * c.sigma,
        Some(c) => {
            let margin = (2.0 * c.sigma).min(25.0);
            size >= (0.9 * c.length).min(c.length - margin).min(0.8 * model)
        }
        None => size >= 0.8 * model,
    }
}

/// A gene's call and the hits it stands on: the best whole hit for a single gene, the best hit for a fragmented or interspaced one, every
/// whole copy for a duplicated gene or a retrocopy.
#[derive(Clone, Debug, PartialEq)]
pub struct Call {
    pub label: Label,
    pub hits: Vec<Hit>,
}

/// The number of runs the spans make, spans that share a coordinate being one run.
fn runs(spans: &[(usize, usize)]) -> usize {
    let mut spans = spans.to_vec();
    spans.sort_unstable();
    let mut count = 0;
    let mut end = 0;
    for (i, &(s, e)) in spans.iter().enumerate() {
        if i == 0 || s > end {
            count += 1;
            end = e;
        } else {
            end = end.max(e);
        }
    }
    count
}

fn label_of(rows: &[&Hit], cutoff: Option<&Cutoff>, odb: Odb, retrocopy: bool) -> Label {
    let done: Vec<&&Hit> = rows
        .iter()
        .filter(|h| is_complete(h, cutoff, odb))
        .collect();
    match (rows.len(), done.len()) {
        (0, _) => Label::Missing,
        (_, 0) => Label::Fragmented,
        (_, 1) => Label::Single,
        _ => {
            let contigs: std::collections::HashSet<&str> =
                done.iter().map(|h| h.contig.as_str()).collect();
            let spans: Vec<(usize, usize)> = done.iter().map(|h| (h.start, h.end)).collect();
            if contigs.len() == 1 && runs(&spans) == 1 {
                return Label::Single;
            }
            let with = done.iter().filter(|h| h.introns > 0).count();
            if retrocopy && with == 1 && done.len() - with >= 1 {
                Label::Retrocopy
            } else {
                Label::Duplicated
            }
        }
    }
}

/// Of overlapping things in a list sorted by position, keep the longest of each overlap (the first on a tie); things that touch overlap.
fn keep_longest<'a>(
    sorted: impl Iterator<Item = &'a Hit>,
    span: impl Fn(&Hit) -> (usize, usize),
) -> Vec<&'a Hit> {
    let mut kept: Vec<&Hit> = Vec::new();
    for hit in sorted {
        let (s, e) = span(hit);
        match kept.last().map(|l| span(l)) {
            Some((ls, le)) if s <= le => {
                if e - s > le - ls {
                    *kept.last_mut().expect("one is kept") = hit;
                }
            }
            _ => kept.push(hit),
        }
    }
    kept
}

/// What the hits of a protein are worth added together, each part of the protein counted once and each place on the genome once.
fn summed_weight(rows: &[&Hit]) -> f64 {
    let mut by_protein = rows.to_vec();
    by_protein.sort_by_key(|h| h.p_start);
    let pieces = keep_longest(by_protein.into_iter(), |h| (h.p_start, h.p_end));
    if pieces.len() == 1 {
        return pieces[0].weight();
    }
    let mut by_contig: HashMap<&str, Vec<&Hit>> = HashMap::new();
    for piece in pieces {
        by_contig.entry(&piece.contig).or_default().push(piece);
    }
    by_contig
        .into_values()
        .flat_map(|mut list| {
            // along the contig, whichever way the pieces of the protein lie (a gene on the reverse strand has them the other way)
            list.sort_by_key(|h| (h.start, h.end));
            keep_longest(list.into_iter(), |h| (h.start, h.end))
        })
        .map(Hit::weight)
        .sum()
}

/// Call a gene from the hits of its reference protein, in any order.
pub fn classify(hits: &[Hit], cutoff: Option<&Cutoff>, odb: Odb, retrocopy: bool) -> Call {
    let mut rows: Vec<&Hit> = hits.iter().collect();
    // the best hit first; a tie keeps the order given
    rows.sort_by(|a, b| b.weight().total_cmp(&a.weight()));
    if let Some(first) = rows.first().map(|h| h.protein.as_str()) {
        rows.retain(|h| h.protein == first);
    }
    let mut label = label_of(&rows, cutoff, odb, retrocopy);
    if label == Label::Fragmented && rows.len() > 1 && summed_weight(&rows) > rows[0].weight() {
        label = Label::Interspaced;
    }
    // the hits a call stands on: the copies that are whole for a duplicated gene or a retrocopy, the best whole one for a single
    // gene (not a heavier one that is only a part), the best of the parts otherwise
    let complete: Vec<&Hit> = rows
        .iter()
        .copied()
        .filter(|h| is_complete(h, cutoff, odb))
        .collect();
    let hits = match label {
        Label::Missing => Vec::new(),
        Label::Duplicated | Label::Retrocopy => complete.into_iter().cloned().collect(),
        Label::Single => vec![complete[0].clone()],
        _ => vec![rows[0].clone()],
    };
    Call { label, hits }
}

/// The counts of a run, one call for each gene of the lineage.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub struct Summary {
    pub single: usize,
    pub duplicated: usize,
    pub fragmented: usize,
    pub interspaced: usize,
    pub retrocopy: usize,
    pub missing: usize,
}

impl Summary {
    pub fn of(calls: &[Call]) -> Summary {
        let mut s = Summary::default();
        for call in calls {
            match call.label {
                Label::Single => s.single += 1,
                Label::Duplicated => s.duplicated += 1,
                Label::Fragmented => s.fragmented += 1,
                Label::Interspaced => s.interspaced += 1,
                Label::Retrocopy => s.retrocopy += 1,
                Label::Missing => s.missing += 1,
            }
        }
        s
    }

    pub fn total(&self) -> usize {
        self.single
            + self.duplicated
            + self.fragmented
            + self.interspaced
            + self.retrocopy
            + self.missing
    }

    /// The text of `summary.txt`: a line a class with its share and count, then the number of genes. Without `retrocopy` the retrocopies
    /// are counted as duplicated, as compleasm does.
    pub fn text(&self, lineage: &str, retrocopy: bool) -> String {
        let n = self.total();
        let line = |letter: char, count: usize| {
            format!(
                "{letter}:{:.2}%, {count}\n",
                100.0 * count as f64 / n.max(1) as f64
            )
        };
        let mut out = format!("## lineage: {lineage}\n");
        out += &line('S', self.single);
        if retrocopy {
            out += &line('D', self.duplicated);
            out += &line('R', self.retrocopy);
        } else {
            out += &line('D', self.duplicated + self.retrocopy);
        }
        out += &line('F', self.fragmented);
        out += &line('I', self.interspaced);
        out += &line('M', self.missing);
        out += &format!("N:{n}\n");
        out
    }
}

#[cfg(test)]
mod tests;
