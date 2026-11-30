//! Joining contigs with the raw reads (NECAT's paper): a read that leaves one contig at an end and enters another at an end links the two,
//! with a gap or an overlap between them. The reads of a pair of ends are grouped by the size of the gap (within 1,000 bases of the next);
//! each read scores its identity times its length on both contigs, and the group with the largest sum is the link. Links that two others say
//! are taken out, contigs are joined where there is one way on, and one read of the group fills the gap with its own bases.

use super::contigs::Contig;
use crate::seq::dna::revcom;
use crate::seq::minimap::{map_read, Index, Options};
use crate::seq::par::par_queue;
use crate::seq::variants::reads::Read;
use std::collections::{BTreeMap, HashSet};

#[derive(Clone, Debug, PartialEq)]
pub struct Rules {
    /// How near the end of a contig an alignment must come to leave or enter it.
    pub slack: usize,
    /// The least of a contig that a read must align to.
    pub min_anchor: usize,
    /// The lowest identity of an alignment of a raw read.
    pub min_identity: f64,
    /// Gaps that differ by less than this are one group (1,000, as the paper).
    pub cluster: usize,
    /// The fewest reads in the group of a link (2; the paper names none).
    pub min_links: usize,
}

impl Default for Rules {
    fn default() -> Self {
        Rules {
            slack: 500,
            min_anchor: 500,
            min_identity: 0.6,
            cluster: 1000,
            min_links: 2,
        }
    }
}

/// A contig and whether it is read turned round.
pub type End = (usize, bool);

/// How one read links two contigs. Places on a contig are on it as the link reads it; places on the read are on it turned round when
/// `flipped`.
#[derive(Clone, Debug, PartialEq)]
pub struct Support {
    pub read: usize,
    pub flipped: bool,
    /// Where the first contig is left, and where the second is entered.
    pub cut: usize,
    pub enter: usize,
    /// The places on the read that lie against those two.
    pub read_cut: usize,
    pub read_enter: usize,
    pub score: f64,
}

/// A link from the far end of one contig into the near end of another.
#[derive(Clone, Debug, PartialEq)]
pub struct Link {
    pub from: End,
    pub to: End,
    /// The bases between the end of the first and the beginning of the second; less than none when they overlap.
    pub gap: i64,
    pub score: f64,
    pub reads: usize,
    /// The best read of the group, which fills the gap.
    pub support: Support,
}

fn turned(end: End) -> End {
    (end.0, !end.1)
}

/// An alignment of a raw read on a contig, the contig read the way the read runs.
struct Place {
    end: End,
    from: usize,
    to: usize,
    read_from: usize,
    read_to: usize,
    identity: f64,
}

/// What one read says of the pairs of contig ends it runs through: for each, the gap and how.
fn said(
    index: &Index,
    names: &[usize],
    read: usize,
    seq: &[u8],
    rules: &Rules,
) -> Vec<(End, End, i64, Support)> {
    let options = Options {
        cigar: true,
        ..Options::default()
    };
    let enters = |p: &Place| p.from <= rules.slack;
    let leaves = |p: &Place, length: usize| p.to + rules.slack >= length;
    // only the best place of each part of the read: a second best is the same bases on another contig, which says nothing of what follows
    let mut places: Vec<Place> = map_read(index, seq, &options, &|_| false)
        .into_iter()
        .filter(|h| h.primary)
        .filter_map(|h| {
            let base = h.base.as_ref()?;
            let identity = base.matches as f64 / base.block.max(1) as f64;
            let length = index.length(h.target);
            let (from, to) = if h.rev {
                (length - h.tend, length - h.tstart)
            } else {
                (h.tstart, h.tend)
            };
            let place = Place {
                end: (names[h.target], h.rev),
                from,
                to,
                read_from: h.qstart,
                read_to: h.qend,
                identity,
            };
            (identity >= rules.min_identity
                && to - from >= rules.min_anchor
                && (enters(&place) || leaves(&place, length)))
            .then_some(place)
        })
        .collect();
    places.sort_by_key(|p| (p.read_from, p.read_to));
    let length = |end: End| {
        let at = names.iter().position(|&n| n == end.0);
        at.map_or(0, |i| index.length(i))
    };
    places
        .windows(2)
        .filter_map(|pair| {
            let (a, b) = (&pair[0], &pair[1]);
            let a_length = length(a.end);
            let hairpin = a.end.0 == b.end.0 && a.end.1 != b.end.1;
            if hairpin || !leaves(a, a_length) || !enters(b) || b.read_to <= a.read_to {
                return None;
            }
            // where the second would begin on the read, less where the first would end
            let gap = (b.read_from as i64 - b.from as i64)
                - (a.read_to as i64 + (a_length - a.to) as i64);
            let score = a.identity * (a.to - a.from) as f64 + b.identity * (b.to - b.from) as f64;
            let mut from = a.end;
            let mut to = b.end;
            let mut support = Support {
                read,
                flipped: false,
                cut: a.to,
                enter: b.from,
                read_cut: a.read_to,
                read_enter: b.read_from,
                score,
            };
            // a link and the same link seen from the other strand are written one way
            if (turned(to), turned(from)) < (from, to) {
                let b_length = length(b.end);
                (from, to) = (turned(to), turned(from));
                support = Support {
                    flipped: true,
                    cut: b_length - b.from,
                    enter: a_length - a.to,
                    read_cut: seq.len() - b.read_from,
                    read_enter: seq.len() - a.read_to,
                    ..support
                };
            }
            Some((from, to, gap, support))
        })
        .collect()
}

/// The group with the largest sum of scores among what the reads say of one pair of ends.
fn best_group(mut found: Vec<(i64, Support)>, rules: &Rules) -> Option<(Vec<(i64, Support)>, f64)> {
    found.sort_by_key(|f| (f.0, f.1.read));
    let mut groups: Vec<Vec<(i64, Support)>> = Vec::new();
    for f in found {
        match groups.last_mut() {
            Some(group)
                if group
                    .last()
                    .is_some_and(|last| f.0.abs_diff(last.0) < rules.cluster as u64) =>
            {
                group.push(f)
            }
            _ => groups.push(vec![f]),
        }
    }
    groups
        .into_iter()
        .map(|g| {
            let sum = g.iter().map(|f| f.1.score).sum::<f64>();
            (g, sum)
        })
        .max_by(|a, b| a.1.total_cmp(&b.1))
        // one read can say a link more than once (round a small circle): it is one read
        .filter(|(g, _)| {
            g.iter().map(|f| f.1.read).collect::<HashSet<_>>().len() >= rules.min_links
        })
}

/// The links between the contigs that are not circles.
pub fn links(contigs: &[Contig], raw: &[Read], rules: &Rules) -> Result<Vec<Link>, String> {
    let names: Vec<usize> = (0..contigs.len())
        .filter(|&i| !contigs[i].circular)
        .collect();
    if names.is_empty() || raw.is_empty() {
        return Ok(Vec::new());
    }
    let index = Index::build(
        names
            .iter()
            .map(|&i| (format!("c{i}"), contigs[i].seq.clone()))
            .collect(),
        &Options::default(),
    )?;
    let ids: Vec<usize> = (0..raw.len()).collect();
    let found = par_queue(&ids, |&r| said(&index, &names, r, &raw[r].seq, rules));
    let mut pairs: BTreeMap<(End, End), Vec<(i64, Support)>> = BTreeMap::new();
    for (from, to, gap, support) in found.into_iter().flatten() {
        pairs.entry((from, to)).or_default().push((gap, support));
    }
    Ok(pairs
        .into_iter()
        .filter_map(|((from, to), found)| {
            let (group, score) = best_group(found, rules)?;
            let (gap, support) = group
                .iter()
                .max_by(|a, b| a.1.score.total_cmp(&b.1.score))?
                .clone();
            Some(Link {
                from,
                to,
                gap,
                score,
                reads: group.iter().map(|f| f.1.read).collect::<HashSet<_>>().len(),
                support,
            })
        })
        .collect())
}

/// The ways out of each end: each link both ways, with its number and whether it is seen from the other strand.
fn ways(links: &[Link]) -> BTreeMap<End, Vec<(End, usize, bool)>> {
    let mut out: BTreeMap<End, Vec<(End, usize, bool)>> = BTreeMap::new();
    for (i, l) in links.iter().enumerate() {
        out.entry(l.from).or_default().push((l.to, i, false));
        let back = (turned(l.to), turned(l.from));
        // a contig closed on itself may be its own mirror
        if back != (l.from, l.to) {
            out.entry(back.0).or_default().push((back.1, i, true));
        }
    }
    out
}

/// The links less those that two others say: from one contig through a second into a third, with gaps that add up to within `tolerance`.
pub fn without_transitive(links: Vec<Link>, lengths: &[usize], tolerance: usize) -> Vec<Link> {
    let out = ways(&links);
    let mut said = vec![false; links.len()];
    for (&from, edges) in &out {
        for &(far, i, _) in edges {
            said[i] |= edges.iter().any(|&(near, n, _)| {
                near.0 != far.0
                    && near.0 != from.0
                    && out.get(&near).is_some_and(|next| {
                        next.iter().any(|&(to, m, _)| {
                            to == far && {
                                let around = links[n].gap + lengths[near.0] as i64 + links[m].gap;
                                around.abs_diff(links[i].gap) <= tolerance as u64
                            }
                        })
                    })
            });
        }
    }
    links
        .into_iter()
        .zip(said)
        .filter_map(|(l, said)| (!said).then_some(l))
        .collect()
}

/// A contig as an end reads it.
fn oriented(contigs: &[Contig], end: End) -> Vec<u8> {
    let seq = &contigs[end.0].seq;
    if end.1 {
        revcom(seq)
    } else {
        seq.clone()
    }
}

/// A support as it is read going one way through its link or the other.
fn seen(contigs: &[Contig], raw: &[Read], link: &Link, back: bool) -> Support {
    let s = link.support.clone();
    if !back {
        return s;
    }
    let read = raw[s.read].seq.len();
    Support {
        flipped: !s.flipped,
        cut: contigs[link.to.0].seq.len() - s.enter,
        enter: contigs[link.from.0].seq.len() - s.cut,
        read_cut: read - s.read_enter,
        read_enter: read - s.read_cut,
        ..s
    }
}

/// The bases of a path of contigs: each from where it is entered to where it is left, with the bases of the read between, or less of the
/// next contig where the two overlap. A circle ends with the way back into its first.
fn spell(
    contigs: &[Contig],
    raw: &[Read],
    path: &[(End, Option<Support>)],
    circular: bool,
) -> Vec<u8> {
    // where a contig begins after the way into it
    let begin = |s: &Support| s.enter + s.read_cut.saturating_sub(s.read_enter);
    let mut start = match path.last() {
        Some((_, Some(back))) if circular => begin(back),
        _ => 0,
    };
    let mut out = Vec::new();
    for (end, way) in path {
        let seq = oriented(contigs, *end);
        let stop = way.as_ref().map_or(seq.len(), |s| s.cut.min(seq.len()));
        out.extend_from_slice(&seq[start.min(stop)..stop]);
        if let Some(s) = way {
            let read = &raw[s.read].seq;
            let read = if s.flipped {
                revcom(read)
            } else {
                read.clone()
            };
            out.extend_from_slice(
                read.get(s.read_cut..s.read_enter.max(s.read_cut))
                    .unwrap_or_default(),
            );
            start = begin(s);
        }
    }
    out
}

/// The contigs joined where the raw reads link them, and the number of links used. Contigs that are not linked stay as they were.
pub fn join(
    contigs: Vec<Contig>,
    raw: &[Read],
    rules: &Rules,
) -> Result<(Vec<Contig>, usize), String> {
    let found = links(&contigs, raw, rules)?;
    let lengths: Vec<usize> = contigs.iter().map(|c| c.seq.len()).collect();
    let links = without_transitive(found, &lengths, rules.cluster);
    let out = ways(&links);
    // the one way on from an end, when the end it leads to has no other way in
    let on = |end: End| -> Option<(End, usize, bool)> {
        match out.get(&end).map(Vec::as_slice) {
            Some(&[way]) => (out.get(&turned(way.0)).map_or(0, Vec::len) == 1).then_some(way),
            _ => None,
        }
    };
    let mut used = vec![false; contigs.len()];
    let mut joined = Vec::new();
    let mut count = 0;
    for begins in [true, false] {
        for (c, reverse) in (0..contigs.len()).flat_map(|c| [(c, false), (c, true)]) {
            if used[c] {
                continue;
            }
            // something leads here: the way into an end is the way on from it the other way round
            if begins && on((c, !reverse)).is_some() {
                continue;
            }
            used[c] = true;
            let first = (c, reverse);
            let mut path = vec![(first, None)];
            let mut circular = contigs[c].circular;
            let mut at = first;
            while let Some((next, link, back)) = on(at) {
                let support = seen(&contigs, raw, &links[link], back);
                if next == first {
                    circular = true;
                } else if used[next.0] {
                    break;
                }
                if let Some(last) = path.last_mut() {
                    last.1 = Some(support);
                }
                count += 1;
                if circular {
                    break;
                }
                used[next.0] = true;
                path.push((next, None));
                at = next;
            }
            joined.push(if path.len() == 1 && path[0].1.is_none() {
                contigs[c].clone()
            } else {
                Contig {
                    seq: spell(&contigs, raw, &path, circular),
                    circular,
                    reads: path.iter().map(|(end, _)| contigs[end.0].reads).sum(),
                }
            });
        }
    }
    Ok((joined, count))
}

#[cfg(test)]
mod tests;
