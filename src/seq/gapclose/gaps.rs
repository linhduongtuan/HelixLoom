//! The gaps of a scaffold: a run of N (or n) that is `min_gap` bases or more splits the scaffold into **scaftigs** (the paper's word for the
//! stretches between gaps) and gaps, in order. A gap with a scaftig on each side can be closed; a run of N at an end of a scaffold has only
//! one side and stays as it is, and a run shorter than `min_gap` is part of the scaftig (a lone N is an unknown base, not a gap).

/// A stretch of a scaffold, as a range of its bases (the end not included).
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Part {
    Seq { from: usize, to: usize },
    Gap { from: usize, to: usize },
}

impl Part {
    pub fn len(&self) -> usize {
        match self {
            Part::Seq { from, to } | Part::Gap { from, to } => to - from,
        }
    }
}

fn is_n(b: u8) -> bool {
    b == b'N' || b == b'n'
}

/// The scaftigs and gaps of `seq`, in order, with no empty part.
pub fn parts(seq: &[u8], min_gap: usize) -> Vec<Part> {
    let min_gap = min_gap.max(1);
    let mut out = Vec::new();
    let mut seq_from = 0;
    let mut at = 0;
    while at < seq.len() {
        if !is_n(seq[at]) {
            at += 1;
            continue;
        }
        let start = at;
        while at < seq.len() && is_n(seq[at]) {
            at += 1;
        }
        if at - start >= min_gap {
            if start > seq_from {
                out.push(Part::Seq {
                    from: seq_from,
                    to: start,
                });
            }
            out.push(Part::Gap {
                from: start,
                to: at,
            });
            seq_from = at;
        }
    }
    if seq_from < seq.len() {
        out.push(Part::Seq {
            from: seq_from,
            to: seq.len(),
        });
    }
    out
}

/// For the part at `i`, when it is a gap with a scaftig on each side: the ranges of the two scaftigs. Scaftigs and gaps take turns in
/// `parts`, so only a gap has a scaftig on each side.
pub fn sides(parts: &[Part], i: usize) -> Option<((usize, usize), (usize, usize))> {
    match (parts.get(i.checked_sub(1)?)?, parts.get(i + 1)?) {
        (&Part::Seq { from: a, to: b }, &Part::Seq { from: c, to: d }) => Some(((a, b), (c, d))),
        _ => None,
    }
}

/// Whether the part at `i` is a gap with a scaftig on each side.
#[cfg(test)]
pub fn bridgeable(parts: &[Part], i: usize) -> bool {
    sides(parts, i).is_some()
}

#[cfg(test)]
mod tests;
