//! The two files of mates: their alignments judged by the filter (`filter::judge`) and then added to a pileup, as `run` does it and as
//! `gapclose --ngs` does.

use super::filter::{judge, Hit, Line, Naming, Options as FilterOptions, Report as Judging};
use super::pileup::FAIL_TAG;
use super::Pileup;
use crate::seq::variants::sam::{uses_target, Record, Sam, REVERSE, UNMAPPED};
use std::collections::HashMap;

/// Where an alignment lies, with the numbers of the targets taken from `ids` in the order they come.
fn hit_of(r: &Record, ids: &mut HashMap<String, u32>) -> Option<Hit> {
    if r.flag & UNMAPPED != 0 {
        return None;
    }
    let name = r.target.as_ref()?;
    let next = ids.len() as u32;
    let target = *ids.entry(name.clone()).or_insert(next);
    let span: usize = r
        .cigar
        .iter()
        .filter(|c| uses_target(c.0))
        .map(|c| c.1)
        .sum();
    Some(Hit {
        target,
        reverse: r.flag & REVERSE != 0,
        start: r.pos,
        end: r.pos + span,
    })
}

fn lines_of<'a>(records: &'a [Record], ids: &mut HashMap<String, u32>) -> Vec<Line<'a>> {
    records
        .iter()
        .map(|r| Line {
            read: &r.name,
            hit: hit_of(r, ids),
        })
        .collect()
}

/// For each alignment of the two files whether it stays, and what the filter found.
pub(super) fn judge_records(
    first: &[Record],
    second: &[Record],
    o: &FilterOptions,
) -> Result<(Vec<bool>, Vec<bool>, Judging), String> {
    let mut ids = HashMap::new();
    let (a, b) = (lines_of(first, &mut ids), lines_of(second, &mut ids));
    let judged = judge(&a, &b, o)?;
    Ok((judged.first, judged.second, judged.report))
}

pub(super) fn said_filter(j: &Judging, alignments: usize) -> Vec<String> {
    let mut out = vec![format!(
        "{} reads in the first file and {} in the second; {} pairs found by {}.",
        j.reads_first,
        j.reads_second,
        j.pairs,
        match j.naming {
            Naming::Equal => "the same name",
            Naming::Slash => "names ending in /1 and /2",
            Naming::Dot => "names ending in .1 and .2",
        }
    )];
    if j.pairs * 2 < j.reads_first {
        out.push(format!(
            "warning: only {} of the {} reads of the first file have a mate in the second: the files may not be of one run of reads.",
            j.pairs, j.reads_first
        ));
    }
    out.push(match (j.range, j.orientation) {
        (Some((low, high)), Some(o)) => format!(
            "Usual insert size {low} to {high} bases, {o:?} direction, from {} pairs with one alignment each.",
            j.measured
        ),
        (None, Some(o)) => format!(
            "No pair with one alignment for each read lies as {o:?}: no insert size was measured, and no alignment is taken away."
        ),
        _ => "No pair has one alignment for each read: no insert size was measured, and no alignment is taken away.".into(),
    });
    out.push(format!(
        "{} of {alignments} alignments marked {FAIL_TAG}.",
        j.failed
    ));
    out
}

/// The alignments of the first and of the second reads of the pairs, the filter's tag put on those that do not stay, added to the
/// pileup. What the filter found, in lines.
pub fn add_pair(
    pile: &mut Pileup,
    mut x: Sam,
    mut y: Sam,
    o: &FilterOptions,
) -> Result<Vec<String>, String> {
    let (stays_x, stays_y, report) = judge_records(&x.records, &y.records, o)?;
    let said = said_filter(&report, x.records.len() + y.records.len());
    for (sam, stays) in [(&mut x, stays_x), (&mut y, stays_y)] {
        for (record, stays) in sam.records.iter_mut().zip(stays) {
            if !stays {
                record.tags.push(FAIL_TAG.to_string());
            }
        }
        pile.add(std::mem::take(&mut sam.records).into_iter().map(Ok))?;
    }
    Ok(said)
}
