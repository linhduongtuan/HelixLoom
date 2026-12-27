//! What kind of variant each event is: a deletion or a duplication from the ends and, for a long one, the depth between them; an
//! inversion from its two junctions; an insertion; and else a breakend. Then the numbers of the ids.

use super::depth::{Depth, WINDOW};
use super::{median, Entry, Event, Kind, PASS};
use std::collections::{BTreeMap, BTreeSet};

/// The samples of an event and a contig: only events of one set of samples are looked at together.
type Group = (Vec<u16>, u32);

fn group(e: &Event, contig: u32) -> Group {
    (e.samples().into_iter().collect(), contig)
}

/// The first entry that was not folded into another: its sample and haplotypes are those the reads are counted on.
fn counted(e: &Event) -> &Entry {
    let kept = e.entries.iter().find(|x| !x.merged);
    kept.unwrap_or(&e.entries[0])
}

/// The median depth between the ends, and that of five windows on each side, in the first sample and its haplotypes.
fn coverage(e: &Event, depth: &Depth, length: usize) -> (f64, f64) {
    let [a, b] = e.ends;
    let (sample, hp) = (counted(e).sample, counted(e).hp);
    let windows = length as u32 / WINDOW + 1;
    let (first, last) = (a.pos / WINDOW, b.pos / WINDOW);
    let at = |hp: u8| move |w: u32| depth.window(sample, a.contig, hp, w);
    let mut inside: Vec<u32> = (first..windows.min(last + 1)).map(at(hp[0])).collect();
    let before = (first.saturating_sub(5)..first).map(at(hp[0]));
    let after = (last..windows.min(last + 5)).map(at(hp[1]));
    let mut beside: Vec<u32> = before.chain(after).collect();
    (
        f64::from(median(&mut inside)),
        f64::from(median(&mut beside)),
    )
}

/// Deletions and duplications. A long one with other breakends inside needs the depth to say that something is gone, or is there twice.
fn lengths(events: &mut [Event], depth: &Depth, targets: &[(String, usize)]) {
    let mut others: BTreeMap<Group, BTreeSet<u32>> = BTreeMap::new();
    let junctions = |e: &&Event| e.filter == PASS && e.insertion.is_none();
    for e in events.iter().filter(junctions) {
        if e.length() <= 5000 {
            for end in e.ends {
                let set = others.entry(group(e, end.contig)).or_default();
                set.insert(end.pos);
            }
        }
    }
    for e in events.iter_mut() {
        let [a, b] = e.ends;
        if e.filter != PASS || e.insertion.is_some() || a.contig != b.contig || a.dir == b.dir {
            continue;
        }
        // no other breakend strictly between the two
        let alone = others.get(&group(e, a.contig)).is_none_or(|set| {
            let next = set.range(a.pos.saturating_add(1)..).next();
            next.is_none_or(|&p| p >= b.pos)
        });
        let length = targets[a.contig as usize].1;
        let by = counted(e).reads.len() as f64;
        if a.dir == 1 {
            let gone = || {
                let (inside, beside) = coverage(e, depth, length);
                inside < beside - 1.5 * by
            };
            if e.length() <= 10_000 || alone || gone() {
                e.kind = Kind::Del;
            }
        } else {
            let twice = || {
                let (inside, beside) = coverage(e, depth, length);
                inside > beside + 0.5 * by
            };
            if e.dup || alone || twice() {
                e.kind = Kind::Dup;
            }
        }
    }
}

/// Whether the junction of the two left ends (`++`) and that of the two right ends (`--`) are the two of one inversion.
fn reciprocal(plus: &Event, minus: &Event) -> bool {
    let [a1, a2] = plus.ends.map(|e| i64::from(e.pos));
    let [b1, b2] = minus.ends.map(|e| i64::from(e.pos));
    let (one, two) = (a2 - b1, b2 - a1);
    if one <= 0 || two <= 0 || one.min(two) as f64 <= 0.95 * one.max(two) as f64 {
        return false;
    }
    let near = (b1 - a1).abs() <= 200 && b2 + 200 >= a2 && (one - two).abs() < 50;
    let support = plus.support() as f64;
    let alike = (support - minus.support() as f64).abs() <= (support / 2.0).clamp(4.0, 10.0);
    let overlap = a1 - 50 < b1 && b1 < a2 && a2 < b2 + 50;
    near || (overlap && (one - two).abs() < 200 && alike)
}

/// Pairs the two junctions of each inversion; the first is written for both.
fn inversions(events: &mut [Event]) {
    let mut sides: BTreeMap<Group, [Vec<usize>; 2]> = BTreeMap::new();
    for (i, e) in events.iter().enumerate() {
        let [a, b] = e.ends;
        if e.filter == PASS && e.insertion.is_none() && a.contig == b.contig && a.dir == b.dir {
            let side = usize::from(a.dir == -1);
            sides.entry(group(e, a.contig)).or_default()[side].push(i);
        }
    }
    for [plus, mut minus] in sides.into_values() {
        for p in plus {
            let [a1, a2] = events[p].ends.map(|e| e.pos);
            let nearest = minus
                .iter()
                .enumerate()
                .filter(|(_, &m)| reciprocal(&events[p], &events[m]))
                .min_by_key(|(_, &m)| {
                    let [b1, b2] = events[m].ends.map(|e| e.pos);
                    u64::from(a1.abs_diff(b1)) + u64::from(a2.abs_diff(b2))
                });
            let Some((at, _)) = nearest else {
                continue;
            };
            let m = minus.remove(at);
            let [b1, b2] = events[m].ends.map(|e| e.pos);
            events[p].span = Some((a1.min(b1), a2.max(b2)));
            events[p].kind = Kind::Inv;
            events[m].kind = Kind::Inv;
            events[m].hidden = true;
        }
    }
}

/// Gives each event its kind, puts them in order (junctions, then insertions, by contig and place) and numbers those that are written.
pub(super) fn assign(events: &mut [Event], depth: &Depth, targets: &[(String, usize)]) {
    events.sort_by_key(|e| (e.insertion.is_some(), e.ends, e.length()));
    for e in events.iter_mut().filter(|e| e.insertion.is_some()) {
        e.kind = Kind::Ins;
    }
    lengths(events, depth, targets);
    inversions(events);
    let written = events.iter_mut().filter(|e| e.filter == PASS && !e.hidden);
    for (number, e) in written.enumerate() {
        e.number = number;
    }
}
