//! The filters of the events, the merging of haplotypes, the allele shares and the somatic label.

use super::depth::{Counts, Depth};
use super::insertions::kmers;
use super::panel::Panel;
use super::{Call, Event, Options, PASS};
use std::cmp::Reverse;
use std::collections::BTreeSet;

/// The counts at both ends, for each sample.
type Over = [[Counts; 2]];

fn total(c: Counts) -> u32 {
    c.hp.iter().sum()
}

/// Why the reads at one end of a junction do not make it believable.
fn end_fault(e: &Event, i: usize, over: &Over) -> Option<&'static str> {
    let [a, b] = e.ends;
    if a.contig == b.contig && a.pos > b.pos {
        return Some("FAIL_MAP_CONS");
    }
    let support = e.support() as f64;
    // secondary alignments that stop where the junction does say that the place is a repeat
    let secondary: u32 = e
        .samples()
        .iter()
        .map(|&s| {
            let c = over[usize::from(s)][i];
            if e.ends[i].dir == -1 {
                c.sec_start
            } else {
                c.sec_end
            }
        })
        .sum();
    let side = e.side[i];
    if f64::from(secondary) >= (0.3 * support).max(2.0) {
        Some("FAIL_SEC_CONS")
    } else if (side.pass as f64) < 0.5 * side.ends as f64 || e.qual < 30.0 {
        Some("FAIL_MAP_CONS")
    } else if support < 0.3 * side.pass as f64 || side.partners > 2 {
        Some("FAIL_CONN_CONS")
    } else {
        None
    }
}

fn insertion_fault(e: &Event, over: &Over) -> Option<&'static str> {
    let at = |s: &u16| over[usize::from(*s)][0];
    let secondary: u32 = e.samples().iter().map(|s| at(s).sec_all).sum();
    let primary: u32 = e.samples().iter().map(|s| total(at(s))).sum();
    let side = e.side[0];
    if f64::from(secondary) >= 1.5 * (f64::from(primary) + e.support() as f64) {
        Some("FAIL_SEC_CONS")
    } else if side.pass == 0 || (side.pass as f64) < 0.5 * side.ends as f64 || e.qual < 30.0 {
        Some("FAIL_MAP_CONS")
    } else {
        None
    }
}

/// The control has no read of the variant and too few reads there to say that it lacks it.
fn control_blind(e: &Event, over: &Over, control: u16, o: &Options) -> bool {
    let ends = if e.insertion.is_some() { 1 } else { 2 };
    !e.has(control)
        && (0..ends).all(|i| {
            let mut haplotypes: BTreeSet<u8> = e.entries.iter().map(|x| x.hp[i]).collect();
            if haplotypes.iter().eq([0].iter()) {
                haplotypes = BTreeSet::from([0, 1, 2]);
            }
            let c = over[usize::from(control)][i];
            let covering: u32 = haplotypes.iter().map(|&h| c.hp[usize::from(h)]).sum();
            covering <= o.control_cov_thr
        })
}

/// The entries `of` grouped by the haplotype at one end: reads without a haplotype join the better supported one when it has more than
/// two reads (or it joins them), and the lesser of two haplotypes joins the greater when it is under two thirds of it.
fn by_haplotype(e: &Event, of: &[usize], end: usize) -> Vec<(u8, Vec<usize>)> {
    let mut groups: [Vec<usize>; 3] = Default::default();
    let mut support = [0usize; 3];
    for &i in of {
        let h = usize::from(e.entries[i].hp[end]);
        groups[h].push(i);
        support[h] += e.entries[i].reads.len();
    }
    let mut phased: Vec<usize> = [1, 2]
        .into_iter()
        .filter(|&h| !groups[h].is_empty())
        .collect();
    phased.sort_by_key(|&h| Reverse(support[h]));
    let mut join = |from: usize, to: usize| {
        let moved = std::mem::take(&mut groups[from]);
        groups[to].extend(moved);
    };
    if support[0] > 0 {
        if let Some(&top) = phased.first() {
            match support[top] > 2 {
                true => join(0, top),
                false => join(top, 0),
            }
        }
    }
    if let [top, second] = phased[..] {
        if support[top] as f64 * 0.66 > support[second] as f64 {
            join(second, top);
        }
    }
    let each = (0..3u8).zip(groups);
    each.filter(|g| !g.1.is_empty()).collect()
}

/// One entry for a haplotype of a sample; the others are marked as merged into it.
fn merge_haplotypes(e: &mut Event) {
    for sample in e.samples() {
        let of: Vec<usize> = (0..e.entries.len())
            .filter(|&i| e.entries[i].sample == sample)
            .collect();
        if of.len() < 2 {
            continue;
        }
        for (first, group) in by_haplotype(e, &of, 0) {
            for (second, group) in by_haplotype(e, &group, 1) {
                let reads = group
                    .iter()
                    .flat_map(|&i| e.entries[i].reads.iter().copied());
                let reads: BTreeSet<u64> = reads.collect();
                e.entries[group[0]].reads = reads;
                e.entries[group[0]].hp = [first, second];
                for &i in &group[1..] {
                    e.entries[i].merged = true;
                }
            }
        }
    }
}

/// Reads of the variant (DV) and of the reference (DR) for each sample, and the share of the variant, also for each haplotype.
fn count(e: &mut Event, over: &Over) {
    let inserted = e.insertion.is_some();
    // an insertion is within the reads that lie over its place; a junction breaks them
    let others = |first: u32, second: u32, dv: u32| match inserted {
        true => first.saturating_sub(dv),
        false => ((u64::from(first) + u64::from(second)) / 2) as u32,
    };
    let share = |dv: u32, dr: u32| match dv {
        0 => 0.0,
        _ => f64::from(dv) / (f64::from(dv) + f64::from(dr)),
    };
    let calls = (0u16..).zip(over).map(|(sample, ends)| {
        let mut call = Call {
            over: ends.map(total),
            ..Call::default()
        };
        let of = e.entries.iter().filter(|x| x.sample == sample && !x.merged);
        for entry in of {
            let support = entry.reads.len() as u32;
            let [first, second] = entry.hp.map(usize::from);
            let dr = others(ends[0].hp[first], ends[1].hp[second], support);
            call.dv += support;
            call.hvaf[first] = share(support, dr);
        }
        call.dr = others(call.over[0], call.over[1], call.dv);
        call.vaf = share(call.dv, call.dr);
        call
    });
    e.calls = calls.collect();
}

/// Of two insertions of like bases within 2000 bases of each other, the shorter is dropped.
fn merge_small(events: &mut [Event]) {
    let order: Vec<usize> = (0..events.len())
        .filter(|&i| events[i].insertion.is_some())
        .collect();
    for pair in order.windows(2) {
        let [a, b] = [pair[0], pair[1]];
        let (x, y) = (events[a].ends[0], events[b].ends[0]);
        if x.contig != y.contig || y.pos.abs_diff(x.pos) >= 2000 {
            continue;
        }
        let seq = |i: usize| events[i].insertion.as_ref().map_or(&[][..], |n| &n.seq);
        let (first, second) = (kmers(seq(a)), kmers(seq(b)));
        let fewer = first.len().min(second.len());
        let common = first.intersection(&second).count();
        if fewer > 0 && common as f64 >= 0.7 * fewer as f64 {
            let shorter = if seq(a).len() <= seq(b).len() { a } else { b };
            events[shorter].filter = "FAIL_MERGED";
        }
    }
}

/// The last gate, and whether the call is somatic: not in the control (at `--tin-ratio` or less) and not in the panel of normals.
fn judge(e: &mut Event, control: Option<u16>, panel: Option<&Panel>, o: &Options) {
    let samples = e.samples();
    let of = || samples.iter().map(|&s| &e.calls[usize::from(s)]);
    if e.filter == PASS {
        if of().map(|c| c.dv).max().unwrap_or(0) < o.min_support {
            e.filter = "FAIL_LOWSUPP";
        } else if of().map(|c| c.vaf).fold(0.0, f64::max) < o.vaf_thr {
            e.filter = "FAIL_LOWVAF";
        }
    }
    let not_in_control = control.map(|c| {
        samples.iter().any(|&s| s != c)
            && (!samples.contains(&c) || e.calls[usize::from(c)].vaf <= o.tin_ratio)
    });
    let new = panel.map(|p| !p.knows(e));
    e.somatic = match (not_in_control, new) {
        (None, None) => false,
        (a, b) => a != Some(false) && b != Some(false),
    };
}

/// Sets the filter, the counts and the somatic label of every event.
pub(super) fn apply(
    events: &mut [Event],
    depth: &Depth,
    samples: usize,
    control: Option<u16>,
    panel: Option<&Panel>,
    o: &Options,
) {
    for e in events.iter_mut() {
        let mut over: Vec<[Counts; 2]> = (0..samples as u16)
            .map(|s| e.ends.map(|p| depth.counts(s, p.contig, p.pos)))
            .collect();
        if e.in_record {
            // the reads that have the deletion in their CIGAR lie over both ends, and are not reads of the reference
            for entry in &e.entries {
                for (i, c) in over[usize::from(entry.sample)].iter_mut().enumerate() {
                    let hp = &mut c.hp[usize::from(entry.hp[i])];
                    *hp = hp.saturating_sub(entry.reads.len() as u32);
                }
            }
        }
        if e.filter == PASS {
            let fault = match e.insertion {
                Some(_) => insertion_fault(e, &over),
                None => end_fault(e, 0, &over).or_else(|| end_fault(e, 1, &over)),
            };
            e.filter = fault.unwrap_or(PASS);
        }
        if e.filter == PASS && control.is_some_and(|c| control_blind(e, &over, c, o)) {
            e.filter = "FAIL_LOWCOV_NORMAL";
        }
        if e.filter == PASS {
            merge_haplotypes(e);
        }
        count(e, &over);
    }
    merge_small(events);
    for e in events {
        judge(e, control, panel, o);
    }
}
