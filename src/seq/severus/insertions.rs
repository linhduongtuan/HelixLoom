//! Insertions: those of the CIGARs, clustered by place and length and checked against each other's bases; the long clips near them;
//! and the junctions that an insertion explains.

use super::input::{Inserted, Piece, SHORT};
use super::{mean_deviation, median, Entry, Event, Insertion, Options, Place, Side, PASS};
use std::collections::{BTreeMap, BTreeSet, HashSet};

/// Long clips that lie together.
#[derive(Debug)]
pub(super) struct Clipped {
    contig: u32,
    pos: u32,
    reads: Vec<(u16, u64)>,
    used: bool,
}

/// The six-mers of a sequence.
pub(super) fn kmers(seq: &[u8]) -> HashSet<&[u8]> {
    seq.windows(6).collect()
}

fn inside(contig: u32, pos: u32, targets: &[(String, usize)], o: &Options) -> bool {
    let length = targets[contig as usize].1 as u64;
    pos > o.flank && u64::from(pos) + u64::from(o.flank) < length
}

/// The places where a believed read goes on for more than 500 bases without being aligned, clustered whatever the side.
pub(super) fn clipped(pieces: &[Piece], targets: &[(String, usize)], o: &Options) -> Vec<Clipped> {
    let mut ends: Vec<(u32, u32, u16, u64)> = Vec::new();
    for read in pieces.chunk_by(|a, b| (a.sample, a.read) == (b.sample, b.read)) {
        let believed = || read.iter().filter(|p| p.pass);
        if let Some(p) = believed().min_by_key(|p| p.from).filter(|p| p.from > SHORT) {
            let pos = if p.reverse { p.end } else { p.start };
            ends.push((p.contig, pos, p.sample, p.read));
        }
        let last = believed().max_by_key(|p| p.to);
        if let Some(p) = last.filter(|p| p.read_len - p.to > SHORT) {
            let pos = if p.reverse { p.start } else { p.end };
            ends.push((p.contig, pos, p.sample, p.read));
        }
    }
    ends.sort_unstable();
    ends.chunk_by(|a, b| a.0 == b.0 && b.1 - a.1 <= o.bp_cluster_size)
        .filter_map(|cluster| {
            let mut places: Vec<u32> = cluster.iter().map(|e| e.1).collect();
            let (contig, pos) = (cluster[0].0, median(&mut places));
            inside(contig, pos, targets, o).then(|| Clipped {
                contig,
                pos,
                reads: cluster.iter().map(|e| (e.2, e.3)).collect(),
                used: false,
            })
        })
        .collect()
}

/// Takes the nearest unused cluster of clips within reach of an insertion.
fn take(clipped: &mut [Clipped], contig: u32, pos: u32, reach: u32) -> Option<&Clipped> {
    let from =
        clipped.partition_point(|c| (c.contig, c.pos) <= (contig, pos.saturating_sub(reach)));
    let nearest = clipped[from..]
        .iter_mut()
        .take_while(|c| c.contig == contig && c.pos < pos.saturating_add(reach))
        .filter(|c| !c.used && c.pos.abs_diff(pos) < reach)
        .min_by_key(|c| c.pos.abs_diff(pos))?;
    nearest.used = true;
    Some(nearest)
}

/// The members whose bases are like those of the most typical one, and those bases (a measure that Severus takes from Sniffles2).
fn alike<'a>(members: &[&'a Inserted]) -> Option<(Vec<&'a Inserted>, &'a [u8])> {
    let believed = || members.iter().filter(|i| i.pass);
    let mut places: Vec<u32> = believed().map(|i| i.pos).collect();
    let mut lengths: Vec<u32> = believed().map(|i| i.len).collect();
    if places.is_empty() {
        return None;
    }
    let (pos, len) = (median(&mut places), median(&mut lengths));
    let with_bases = || members.iter().filter(|i| !i.seq.is_empty());
    let typical = with_bases()
        .min_by_key(|i| u64::from(i.pos.abs_diff(pos)) + u64::from(i.len.abs_diff(len)))?;
    let known = kmers(&typical.seq);
    let kept = with_bases().filter(|i| {
        let found = i.seq.windows(6).filter(|k| known.contains(k)).count();
        let slack = i.seq.len().abs_diff(typical.seq.len()).max(50);
        found as f64 > 0.7 * known.len() as f64 - slack as f64
    });
    Some((kept.copied().collect(), &typical.seq))
}

/// One entry for each sample and haplotype of the members.
fn entries(members: &[&Inserted]) -> Vec<Entry> {
    let mut reads: BTreeMap<(u16, u8), BTreeSet<u64>> = BTreeMap::new();
    for i in members {
        reads.entry((i.sample, i.hp)).or_default().insert(i.read);
    }
    let entry = |((sample, hp), reads)| Entry {
        sample,
        hp: [hp, hp],
        reads,
        merged: false,
    };
    reads.into_iter().map(entry).collect()
}

/// The event of one cluster of insertions: two reads of a sample must be believed, and with the clips `--min-support`.
fn event(
    members: &[&Inserted],
    clipped: &mut [Clipped],
    targets: &[(String, usize)],
    o: &Options,
) -> Option<Event> {
    let (members, seq) = alike(members)?;
    let believed: Vec<&&Inserted> = members.iter().filter(|i| i.pass).collect();
    let mut reads: BTreeMap<u16, BTreeSet<u64>> = BTreeMap::new();
    for i in &believed {
        reads.entry(i.sample).or_default().insert(i.read);
    }
    if reads.values().map(BTreeSet::len).max()? < 2 {
        return None;
    }
    let mut places: Vec<u32> = believed.iter().map(|i| i.pos).collect();
    let mut lengths: Vec<u32> = believed.iter().map(|i| i.len).collect();
    let (pos, len) = (median(&mut places), median(&mut lengths));
    let spread = places[places.len() - 1] - places[0];
    let scattered = u64::from(len) * (lengths.len() as u64 + 1) < u64::from(spread);
    let contig = members[0].contig;
    if len < o.min_sv_size || scattered || !inside(contig, pos, targets, o) {
        return None;
    }
    let clips = take(clipped, contig, pos, len.min(250)).map_or(&[][..], |c| &c.reads);
    for &(sample, read) in clips {
        reads.entry(sample).or_default().insert(read);
    }
    if reads.values().map(BTreeSet::len).max()? < o.min_support as usize {
        return None;
    }
    let (mean, deviation) = mean_deviation(&lengths);
    let mut quals: Vec<u32> = believed.iter().map(|i| u32::from(i.mapq)).collect();
    let side = Side {
        ends: members.len() + clips.len(),
        pass: believed.len() + clips.len(),
        ..Side::default()
    };
    Some(Event {
        ends: [-1, 1].map(|dir| Place { contig, pos, dir }),
        insertion: Some(Insertion {
            len,
            seq: seq.to_vec(),
            found_at: None,
        }),
        entries: entries(&members),
        filter: PASS,
        imprecise: spread > o.min_sv_size || deviation / mean > 0.2,
        spread: [spread, spread],
        qual: f64::from(median(&mut quals)),
        side: [side, side],
        ..Event::default()
    })
}

/// The insertion events, by contig and place. Insertions within 1000 bases of each other are told apart by length.
pub(super) fn find(
    inserted: &[Inserted],
    mut clipped: Vec<Clipped>,
    targets: &[(String, usize)],
    o: &Options,
) -> Vec<Event> {
    let mut sorted: Vec<&Inserted> = inserted.iter().collect();
    sorted.sort_by_key(|i| (i.contig, i.pos, i.len, i.sample, i.read));
    let mut events = Vec::new();
    for near in sorted.chunk_by(|a, b| a.contig == b.contig && b.pos - a.pos <= 1000) {
        let mut by_length = near.to_vec();
        by_length.sort_by_key(|i| (i.len, i.pos, i.sample, i.read));
        let like = |a: &&Inserted, b: &&Inserted| {
            f64::from(b.len - a.len) <= f64::from(o.bp_cluster_size).max(0.25 * f64::from(a.len))
        };
        for members in by_length.chunk_by(like) {
            events.extend(event(members, &mut clipped, targets, o));
        }
    }
    events.sort_by_key(|e| (e.ends[0], e.length()));
    events
}

/// The insertions of `contig` from `from` up to `to`.
fn between(insertions: &mut [Event], contig: u32, from: u32, to: u32) -> &mut [Event] {
    let at = |e: &Event| (e.ends[0].contig, e.ends[0].pos);
    let first = insertions.partition_point(|e| at(e) < (contig, from));
    let end = insertions.partition_point(|e| at(e) < (contig, to));
    &mut insertions[first..end.max(first)]
}

/// A tandem duplication seen whole by a read looks like an insertion between its ends: such reads support the duplication.
fn into_duplication(junction: &mut Event, insertions: &mut [Event]) {
    let [a, b] = junction.ends;
    for ins in between(insertions, a.contig, a.pos, b.pos) {
        if f64::from(junction.length()) > 1.2 * f64::from(ins.length()) {
            continue;
        }
        ins.filter = "FAIL_LONG";
        for entry in &ins.entries {
            junction.add(entry);
        }
    }
}

/// A read that goes from one end of the junction into a short stretch from elsewhere is a read with an insertion: when there is one
/// near `junction.ends[anchor]` that is long enough for the pieces at the other end, the reads are given to it. `own` holds the reads
/// that each insertion had by itself.
fn into_insertion(
    junction: &mut Event,
    anchor: usize,
    insertions: &mut [Event],
    own: &BTreeMap<(Place, u32), BTreeSet<u64>>,
    o: &Options,
) -> bool {
    let (here, source) = (junction.ends[anchor], junction.ends[1 - anchor]);
    let length = junction.side[1 - anchor].length;
    let mut found = false;
    let (from, to) = (here.pos.saturating_sub(2000), here.pos.saturating_add(2000));
    for ins in between(insertions, here.contig, from, to) {
        let reach = ins.length().saturating_add(o.min_sv_size);
        if reach < ins.ends[0].pos.abs_diff(here.pos) || f64::from(reach) < length {
            continue;
        }
        found = true;
        let had = &own[&(ins.ends[0], ins.length())];
        let new: usize = junction
            .entries
            .iter()
            .map(|e| e.reads.difference(had).count())
            .sum();
        for entry in &junction.entries {
            let hp = [entry.hp[0], entry.hp[0]];
            ins.add(&Entry {
                hp,
                ..entry.clone()
            });
        }
        let first = match source.dir {
            -1 => source.pos.saturating_add(1),
            _ => source.pos.saturating_sub(ins.length()).saturating_add(1),
        };
        if let Some(i) = &mut ins.insertion {
            let last = first.saturating_add(i.len).saturating_sub(1);
            i.found_at = Some((source.contig, first, last));
        }
        if new > 2 {
            junction.filter = "FAIL_LONG";
        }
    }
    found
}

/// Moves the reads of junctions into the insertions that explain them. Deletions under 100 kb and inversions are left alone.
pub(super) fn match_long(junctions: &mut [Event], insertions: &mut [Event], o: &Options) {
    let own: BTreeMap<(Place, u32), BTreeSet<u64>> = insertions
        .iter()
        .map(|i| {
            let reads = i.entries.iter().flat_map(|e| e.reads.iter().copied());
            ((i.ends[0], i.length()), reads.collect())
        })
        .collect();
    for junction in junctions.iter_mut().filter(|j| j.filter == PASS) {
        let [a, b] = junction.ends;
        let short_deletion = (a.dir, b.dir) == (1, -1) && junction.length() < 100_000;
        if a.contig == b.contig && (a.dir == b.dir || short_deletion) {
            continue;
        }
        if junction.dup {
            into_duplication(junction, insertions);
        } else if !into_insertion(junction, 0, insertions, &own, o) {
            into_insertion(junction, 1, insertions, &own, o);
        }
    }
}
