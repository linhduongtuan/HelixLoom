//! Cutting each read to the longest stretch that good overlaps cover without a break (NECAT's paper): what no other read supports, such as
//! the join of a chimera or a poor end, is left out.

use super::overlap::Overlap;
use super::Params;
use crate::seq::variants::reads::Read;

/// The longest stretch of a read of `length` bases that the stretches cover without a break (stretches that only touch do not join); one
/// that comes within `slack` of an end of the read reaches it. `None` when nothing is covered.
pub fn covered(
    length: usize,
    mut stretches: Vec<(usize, usize)>,
    slack: usize,
) -> Option<(usize, usize)> {
    stretches.sort_unstable();
    let mut joined: Vec<(usize, usize)> = Vec::new();
    for (from, to) in stretches {
        match joined.last_mut() {
            Some(last) if from < last.1 => last.1 = last.1.max(to),
            _ => joined.push((from, to)),
        }
    }
    joined
        .into_iter()
        .map(|(from, to)| {
            let from = if from <= slack { 0 } else { from };
            let to = if to + slack >= length { length } else { to };
            (from, to)
        })
        .max_by_key(|(from, to)| to - from)
}

/// The reads cut, with how many were cut and how many were left out because nothing covers them.
pub fn trim(reads: &[Read], overlaps: &[Overlap], p: &Params) -> (Vec<Read>, usize, usize) {
    let mut stretches = vec![Vec::new(); reads.len()];
    for o in overlaps.iter().filter(|o| o.identity >= p.min_identity) {
        stretches[o.a].push((o.a_from, o.a_to));
        // on the second read as it is written
        let b = reads[o.b].seq.len();
        stretches[o.b].push(if o.rev {
            (b - o.b_to, b - o.b_from)
        } else {
            (o.b_from, o.b_to)
        });
    }
    let (mut cut, mut dropped) = (0, 0);
    let kept = reads
        .iter()
        .zip(stretches)
        .filter_map(|(read, s)| {
            let Some((from, to)) = covered(read.seq.len(), s, p.max_overhang) else {
                dropped += 1;
                return None;
            };
            cut += usize::from(to - from < read.seq.len());
            Some(Read {
                name: read.name.clone(),
                seq: read.seq[from..to].to_vec(),
                qual: read.qual.get(from..to).unwrap_or_default().to_vec(),
            })
        })
        .collect();
    (kept, cut, dropped)
}

#[cfg(test)]
mod tests;
