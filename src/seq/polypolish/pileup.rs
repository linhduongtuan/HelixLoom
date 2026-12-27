//! The pileup: the votes of every alignment at every base of the draft, and the decisions made from them.
//!
//! A read's alignments are the adjacent lines of one name (and one of the two mates) of a SAM file; a line with `*` for its bases (a
//! secondary one, as `bwa mem -a` writes it) takes them from a line of the read that has them, turned round if its strand differs. Of those
//! alignments the ones that are not end to end, that have too many errors, or that the filter has marked (`ZP:Z:fail`) are left out; each of
//! the rest, `k` of them, votes once at every base it covers and adds `1/k` to the depth there. The votes are whole numbers and the depth is
//! not: the wiki's debug table has more votes than depth where a read has several places.

use super::alignment::{self, Item, Outcome};
use super::decide::{decide, Status};
use super::Rules;
use crate::seq::dna::revcom;
use crate::seq::minimap::Named;
use crate::seq::variants::sam::{Record, REVERSE, SECONDARY, SUPPLEMENTARY, UNMAPPED};
use std::borrow::Cow;
use std::collections::{HashMap, HashSet};
use std::io::Write;

/// The tag that `polypolish filter` puts on an alignment it takes away.
pub const FAIL_TAG: &str = "ZP:Z:fail";
/// The first and the second read of a pair.
const MATE_BITS: u16 = 0x40 | 0x80;

/// A base of the draft to put right: `new` empty deletes it.
#[derive(Clone, Debug, PartialEq)]
pub struct Change {
    pub pos: usize,
    pub new: Vec<u8>,
}

/// What a run saw: the lines of the SAM files and what became of them, then the bases of the draft.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Report {
    pub lines: usize,
    pub unmapped: usize,
    pub filtered: usize,
    pub not_end_to_end: usize,
    pub too_many_errors: usize,
    pub careful_left_out: usize,
    /// Reads, and their alignments, that voted.
    pub reads: usize,
    pub alignments: usize,
    pub low_depth: usize,
    pub nothing: usize,
    pub multiple: usize,
    pub too_close: usize,
    pub kept: usize,
    pub substitutions: usize,
    pub insertions: usize,
    pub deletions: usize,
}

/// A sequence of the draft with what has been voted on it.
struct Contig {
    name: String,
    bases: Vec<u8>,
    /// The votes for A, C, G, T and a deleted base, at each base.
    counts: Vec<[u32; 5]>,
    depth: Vec<f64>,
    /// The votes for a text with inserted bases (`CT`), at the bases that have any.
    inserts: HashMap<usize, Vec<(Vec<u8>, u32)>>,
}

pub struct Pileup {
    rules: Rules,
    contigs: Vec<Contig>,
    by_name: HashMap<String, usize>,
    report: Report,
}

fn is_primary(r: &Record) -> bool {
    r.flag & (SECONDARY | SUPPLEMENTARY) == 0
}

fn same_read(a: &Record, b: &Record) -> bool {
    a.name == b.name && a.flag & MATE_BITS == b.flag & MATE_BITS
}

impl Pileup {
    /// A pileup over the sequences of a draft (the name of each is the first word of its header).
    pub fn new(assembly: &[Named], rules: Rules) -> Result<Pileup, String> {
        rules.check()?;
        let mut by_name = HashMap::new();
        let mut contigs = Vec::with_capacity(assembly.len());
        for (header, bases) in assembly {
            let name = header.split_whitespace().next().unwrap_or("").to_string();
            if name.is_empty() {
                return Err("A sequence of the draft has no name.".into());
            }
            if by_name.insert(name.clone(), contigs.len()).is_some() {
                return Err(format!("Two sequences of the draft are named {name}."));
            }
            contigs.push(Contig {
                name,
                bases: bases.clone(),
                counts: vec![[0; 5]; bases.len()],
                depth: vec![0.0; bases.len()],
                inserts: HashMap::new(),
            });
        }
        Ok(Pileup {
            rules,
            contigs,
            by_name,
            report: Report::default(),
        })
    }

    /// Adds the alignments of one SAM file: its lines in order, the lines of a read together.
    pub fn add(
        &mut self,
        records: impl Iterator<Item = Result<Record, String>>,
    ) -> Result<(), String> {
        let mut group: Vec<Record> = Vec::new();
        // a read whose lines were apart would be taken for several reads, each with one alignment, and the depth of a repeat would be wrong
        let mut seen: HashSet<(String, u16)> = HashSet::new();
        for record in records {
            let record = record?;
            let same = group.first().is_some_and(|g| same_read(g, &record));
            // a read has one primary line: a second one, of the same name, is the next read (the mates of an interleaved file may share a name)
            let next = !same || (is_primary(&record) && group.iter().any(is_primary));
            if next {
                if !group.is_empty() {
                    self.take(&group)?;
                    group.clear();
                }
                if !same && !seen.insert((record.name.clone(), record.flag & MATE_BITS)) {
                    return Err(format!(
                        "The lines of the read {} are not together. Sort the file by read name (`samtools sort -n -O sam`).",
                        record.name
                    ));
                }
            }
            group.push(record);
        }
        if group.is_empty() {
            return Ok(());
        }
        self.take(&group)
    }

    /// The lines of one read.
    fn take(&mut self, group: &[Record]) -> Result<(), String> {
        // the read as it was sequenced, from a line that holds all of it
        let source = group
            .iter()
            .find(|r| !r.seq.is_empty() && !r.cigar.iter().any(|c| c.0 == 'H'))
            .map(|r| {
                if r.flag & REVERSE != 0 {
                    revcom(&r.seq)
                } else {
                    r.seq.clone()
                }
            });
        let mut found: Vec<(usize, Vec<Item>)> = Vec::new();
        for r in group {
            self.report.lines += 1;
            let Some(target) = r.target.as_ref().filter(|_| r.flag & UNMAPPED == 0) else {
                self.report.unmapped += 1;
                continue;
            };
            if r.tags.iter().any(|t| t == FAIL_TAG) {
                self.report.filtered += 1;
                continue;
            }
            let &c = self.by_name.get(target).ok_or_else(|| {
                format!(
                    "The read {} lies on {target}, which the draft does not hold.",
                    r.name
                )
            })?;
            let seq: Cow<[u8]> = match (&source, r.seq.is_empty()) {
                (_, false) => Cow::Borrowed(&r.seq),
                (Some(s), true) if r.flag & REVERSE != 0 => Cow::Owned(revcom(s)),
                (Some(s), true) => Cow::Borrowed(s),
                (None, true) => {
                    return Err(format!(
                        "The read {} has alignments but no line of it holds its bases. A file sorted by position separates the lines of a read: sort it by name (`samtools sort -n -O sam`).",
                        r.name
                    ))
                }
            };
            let outcome = alignment::items(
                &r.cigar,
                r.pos,
                &seq,
                &self.contigs[c].bases,
                self.rules.max_errors,
            )
            .map_err(|e| format!("The read {}: {e}.", r.name))?;
            match outcome {
                Outcome::Items(items) => found.push((c, items)),
                Outcome::NotEndToEnd => self.report.not_end_to_end += 1,
                Outcome::TooManyErrors => self.report.too_many_errors += 1,
            }
        }
        if found.is_empty() {
            return Ok(());
        }
        if self.rules.careful && found.len() > 1 {
            self.report.careful_left_out += found.len();
            return Ok(());
        }
        self.report.reads += 1;
        self.report.alignments += found.len();
        let share = 1.0 / found.len() as f64;
        for (c, mut items) in found {
            alignment::trim(&mut items);
            let contig = &mut self.contigs[c];
            for item in items {
                contig.depth[item.pos] += share;
                contig.vote(&item);
            }
        }
        Ok(())
    }

    /// The changes to each sequence, and the report; with `debug`, a line for each base (a table, `docs/POLYPOLISH.md`).
    pub fn decide(
        &self,
        mut debug: Option<&mut dyn Write>,
    ) -> Result<(Vec<Vec<Change>>, Report), String> {
        let (mut report, mut all) = (self.report.clone(), Vec::with_capacity(self.contigs.len()));
        let failed = |e: std::io::Error| format!("Could not write the table of bases: {e}");
        if let Some(out) = debug.as_mut() {
            writeln!(
                out,
                "name\tpos\tbase\tdepth\tinvalid\tvalid\tpileup\tstatus\tnew_base"
            )
            .map_err(failed)?;
        }
        for contig in &self.contigs {
            let mut changes = Vec::new();
            for (pos, &base) in contig.bases.iter().enumerate() {
                let entries = contig.entries(pos);
                let depth = contig.depth[pos];
                let v = decide(depth, &entries, base, &self.rules);
                match v.status {
                    Status::LowDepth => report.low_depth += 1,
                    Status::Nothing => report.nothing += 1,
                    Status::Multiple => report.multiple += 1,
                    Status::TooClose => report.too_close += 1,
                    Status::Kept => report.kept += 1,
                    Status::Changed => {}
                }
                if let Some(new) = &v.new {
                    match new.as_slice() {
                        b"-" => report.deletions += 1,
                        [_] => report.substitutions += 1,
                        _ => report.insertions += 1,
                    }
                    changes.push(Change {
                        pos,
                        new: new.strip_prefix(b"-").unwrap_or(new).to_vec(),
                    });
                }
                if let Some(out) = debug.as_mut() {
                    let pileup: Vec<String> = entries
                        .iter()
                        .map(|(t, n)| format!("{}x{n}", String::from_utf8_lossy(t)))
                        .collect();
                    let becomes = v
                        .new
                        .clone()
                        .unwrap_or_else(|| vec![base.to_ascii_uppercase()]);
                    writeln!(
                        out,
                        "{}\t{pos}\t{}\t{depth:.1}\t{}\t{}\t{}\t{}\t{}",
                        contig.name,
                        char::from(base.to_ascii_uppercase()),
                        v.invalid,
                        v.valid,
                        pileup.join(","),
                        v.status.word(),
                        String::from_utf8_lossy(&becomes)
                    )
                    .map_err(failed)?;
                }
            }
            all.push(changes);
        }
        Ok((all, report))
    }
}

impl Contig {
    fn vote(&mut self, item: &Item) {
        if item.ins.is_none() {
            self.counts[item.pos][usize::from(item.sym)] += 1;
            return;
        }
        let text = alignment::text(item);
        let list = self.inserts.entry(item.pos).or_default();
        match list.iter_mut().find(|(t, _)| *t == text) {
            Some((_, n)) => *n += 1,
            None => list.push((text, 1)),
        }
    }

    /// Each text the reads give at a base, with its votes, in the order of the characters.
    fn entries(&self, pos: usize) -> Vec<(Vec<u8>, u32)> {
        let mut out: Vec<(Vec<u8>, u32)> = self.counts[pos]
            .iter()
            .zip(b"ACGT-")
            .filter(|(n, _)| **n > 0)
            .map(|(n, letter)| (vec![*letter], *n))
            .collect();
        out.extend(self.inserts.get(&pos).into_iter().flatten().cloned());
        out.sort();
        out
    }
}

/// `bases` with the changes made (in the order of their places), each in the case of the base it replaces.
pub fn apply(bases: &[u8], changes: &[Change]) -> Vec<u8> {
    let mut out = Vec::with_capacity(bases.len());
    let mut next = changes.iter().peekable();
    for (pos, &base) in bases.iter().enumerate() {
        match next.next_if(|c| c.pos == pos) {
            Some(change) => out.extend(change.new.iter().map(|&b| {
                if base.is_ascii_lowercase() {
                    b.to_ascii_lowercase()
                } else {
                    b.to_ascii_uppercase()
                }
            })),
            None => out.push(base),
        }
    }
    out
}
