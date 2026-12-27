//! Reading the alignments into compact rows: one for each record, for the statistics and the depth, and, for the reads that say
//! something (in pieces, with an insertion or with a long clip), the pieces of the reference and the insertions.

use super::Options;
use crate::seq::variants::{bam, sam};
use std::cmp::Reverse;
use std::collections::HashMap;
use std::hash::{DefaultHasher, Hash, Hasher};

/// A piece of a record that is no longer than this is folded into the one before it; a clip must be longer to count.
pub(super) const SHORT: u32 = 500;

/// The longest target, read or alignment, as the SAM specification has it for a target.
const LONGEST: u64 = i32::MAX as u64;

/// One primary or supplementary record.
#[derive(Clone, Copy, Debug)]
pub(super) struct Row {
    pub sample: u16,
    /// A hash of the read's name.
    pub read: u64,
    pub contig: u32,
    pub start: u32,
    pub end: u32,
    pub read_len: u32,
    /// The bases of the read that are aligned (`M = X I`).
    pub aligned: u32,
    /// Mismatches per 1000 aligned bases.
    pub mm: u16,
    pub mapq: u8,
    pub hp: u8,
    /// The read has more than one piece.
    pub split: bool,
}

#[derive(Clone, Copy, Debug)]
pub(super) struct Secondary {
    pub sample: u16,
    pub read: u64,
    pub contig: u32,
    pub start: u32,
    pub end: u32,
}

/// A stretch of the reference that a stretch of a read is aligned to.
#[derive(Clone, Copy, Debug)]
pub(super) struct Piece {
    pub sample: u16,
    pub read: u64,
    pub contig: u32,
    pub start: u32,
    pub end: u32,
    /// `end` and the lengths of the short pieces folded into this one: where its right end is clustered.
    pub reach: u32,
    /// The bases of the read, as it was sequenced.
    pub from: u32,
    pub to: u32,
    /// The clip at the 5' end of its record, which orders the records of a read.
    pub clip5: u32,
    pub read_len: u32,
    pub reverse: bool,
    pub record: u32,
    pub mapq: u8,
    pub hp: u8,
    pub mm: u16,
    /// Set by `depth::label`.
    pub pass: bool,
}

/// Bases of a read that are not in the reference, at the place between two of its bases.
#[derive(Clone, Debug)]
pub(super) struct Inserted {
    pub sample: u16,
    pub read: u64,
    pub contig: u32,
    pub pos: u32,
    pub len: u32,
    /// Empty when the record has no bases.
    pub seq: Vec<u8>,
    pub mapq: u8,
    pub hp: u8,
    pub mm: u16,
    pub pass: bool,
}

#[derive(Debug, Default)]
pub(super) struct Data {
    pub rows: Vec<Row>,
    pub secondary: Vec<Secondary>,
    /// By sample, then read, then the order along the read.
    pub pieces: Vec<Piece>,
    pub inserted: Vec<Inserted>,
    /// Records that were there twice.
    pub twice: usize,
}

type Targets = Vec<(String, usize)>;

/// The targets of the first file, which every file must have: a name that can be written in a VCF, once, and a length.
fn check_targets(targets: &[(String, usize)], first: &mut Targets) -> Result<(), String> {
    if targets.is_empty() {
        return Err("the header names no target (@SQ lines are needed).".into());
    }
    if !first.is_empty() {
        return match first[..] == *targets {
            true => Ok(()),
            false => Err(
                "its targets are not those of the first file (every @SQ line must stand before the first alignment)."
                    .into(),
            ),
        };
    }
    let mut seen = std::collections::HashSet::new();
    for (name, length) in targets {
        let plain = |c: char| !c.is_whitespace() && !c.is_control();
        if name.is_empty() || !name.chars().all(plain) || !seen.insert(name) {
            return Err(format!(
                "the target name {name:?} is empty, has a space or is there twice."
            ));
        }
        if !(1..=LONGEST).contains(&(*length as u64)) {
            return Err(format!(
                "the target {name} has the length {length}, which is not from 1 to {LONGEST}."
            ));
        }
    }
    first.extend_from_slice(targets);
    Ok(())
}

fn hash(name: &str) -> u64 {
    let mut h = DefaultHasher::new();
    name.hash(&mut h);
    h.finish()
}

fn tag<'a>(r: &'a sam::Record, key: &str) -> Option<&'a str> {
    r.tags.iter().find_map(|t| t.strip_prefix(key))
}

/// A stretch of a CIGAR that is aligned: reference and read, the read counted in the CIGAR's order with all clips.
struct Span {
    start: u32,
    end: u32,
    from: u32,
    to: u32,
}

/// An insertion of a CIGAR: place, length, bases.
type Bases = (u32, u32, Vec<u8>);

/// The CIGAR cut into stretches at its deletions of `cut` bases or more, and its insertions of `cut` bases or more. The reader of SAM
/// and BAM has refused a CIGAR or a position that would not fit these numbers.
fn cut_up(r: &sam::Record, cut: u32) -> (Vec<Span>, Vec<Bases>) {
    let (mut spans, mut inserted) = (Vec::new(), Vec::new());
    let (mut at, mut q) = (r.pos as u32, 0u32);
    // bases cut off hard are not in SEQ
    let hard = match r.cigar.first() {
        Some(&('H', n)) => n as u32,
        _ => 0,
    };
    let mut open: Option<(u32, u32)> = None;
    let mut close = |open: &mut Option<(u32, u32)>, at: u32, q: u32| {
        if let Some((start, from)) = open.take().filter(|&(start, _)| at > start) {
            spans.push(Span {
                start,
                end: at,
                from,
                to: q,
            });
        }
    };
    for &(op, n) in &r.cigar {
        let n = n as u32;
        match op {
            'M' | '=' | 'X' => {
                open.get_or_insert((at, q));
                (at, q) = (at + n, q + n);
            }
            'I' => {
                open.get_or_insert((at, q));
                if n >= cut {
                    let first = q.saturating_sub(hard) as usize;
                    let bases = r.seq.get(first..first + n as usize);
                    inserted.push((at, n, bases.unwrap_or_default().to_vec()));
                }
                q += n;
            }
            'D' => {
                if n >= cut {
                    close(&mut open, at, q);
                }
                at += n;
            }
            'N' => at += n,
            'S' | 'H' => {
                close(&mut open, at, q);
                q += n;
            }
            _ => {}
        }
    }
    close(&mut open, at, q);
    (spans, inserted)
}

/// Insertions of one record that lie close for their lengths are one, its bases in the order of the reference.
fn join(inserted: Vec<Bases>) -> Vec<Bases> {
    let mut out: Vec<Bases> = Vec::new();
    for (pos, len, seq) in inserted {
        match out.last_mut() {
            Some(a) if f64::from(pos - a.0) <= (1.5 * f64::from(a.1 + len)).min(2000.0) => {
                a.0 = (a.0 + pos) / 2;
                a.1 += len;
                a.2.extend(seq);
            }
            _ => out.push((pos, len, seq)),
        }
    }
    out
}

/// The lengths that a CIGAR gives: the read with all its clips, and the reference. Neither is past `LONGEST` (see `sam::parse_cigar`).
fn lengths(r: &sam::Record, target: usize) -> Result<(u32, u32), String> {
    let (mut read, mut reference) = (0u64, 0u64);
    for &(op, n) in &r.cigar {
        if sam::uses_read(op) || op == 'H' {
            read = read.saturating_add(n as u64);
        }
        if sam::uses_target(op) {
            reference = reference.saturating_add(n as u64);
        }
    }
    if (r.pos as u64).saturating_add(reference) > target as u64 {
        return Err("it ends past the end of its target.".into());
    }
    Ok((read as u32, reference as u32))
}

/// The row of a record; `None` when no base of it is aligned.
fn row(r: &sam::Record, sample: u16, contig: u32, target: usize) -> Result<Option<Row>, String> {
    let (read_len, reference) = lengths(r, target)?;
    let nm: u64 = tag(r, "NM:i:").and_then(|v| v.parse().ok()).ok_or(
        "it has no NM tag (the edit distance, which `helixloom map -a` and minimap2 write).",
    )?;
    let total = |ops: &str| -> u64 {
        let of = r.cigar.iter().filter(|c| ops.contains(c.0));
        of.map(|c| c.1 as u64).sum()
    };
    let aligned = total("M=XI");
    if aligned == 0 {
        return Ok(None);
    }
    let mismatches = nm.saturating_sub(total("ID"));
    Ok(Some(Row {
        sample,
        read: hash(&r.name),
        contig,
        start: r.pos as u32,
        end: r.pos as u32 + reference,
        read_len,
        aligned: aligned as u32,
        mm: (mismatches.saturating_mul(1000) / aligned).min(1000) as u16,
        mapq: r.mapq,
        hp: match tag(r, "HP:i:") {
            Some("1") => 1,
            Some("2") => 2,
            _ => 0,
        },
        split: false,
    }))
}

/// The clipped bases before the first aligned one, counted from the start of the read as it was sequenced.
fn clip5(r: &sam::Record, reverse: bool) -> u32 {
    let clip = |ops: &mut dyn Iterator<Item = &(char, usize)>| -> u32 {
        let clips = ops.take_while(|c| matches!(c.0, 'S' | 'H'));
        clips.map(|c| c.1 as u32).sum()
    };
    match reverse {
        true => clip(&mut r.cigar.iter().rev()),
        false => clip(&mut r.cigar.iter()),
    }
}

/// Adds the row, the pieces and the insertions of a primary or supplementary record.
fn segments(r: &sam::Record, row: Row, record: u32, o: &Options, data: &mut Data) {
    let reverse = r.flag & sam::REVERSE != 0;
    // the haplotype of a supplementary record is not trusted for the pieces
    let hp = if r.flag & sam::SUPPLEMENTARY != 0 {
        0
    } else {
        row.hp
    };
    let clip5 = clip5(r, reverse);
    let (spans, inserted) = cut_up(r, o.cut());
    let first = data.pieces.len();
    for s in spans {
        let len = s.to - s.from;
        if data.pieces.len() > first && len <= SHORT {
            let last = data.pieces.len() - 1;
            data.pieces[last].reach += len;
            continue;
        }
        let (from, to) = match reverse {
            true => (row.read_len - s.to, row.read_len - s.from),
            false => (s.from, s.to),
        };
        data.pieces.push(Piece {
            sample: row.sample,
            read: row.read,
            contig: row.contig,
            start: s.start,
            end: s.end,
            reach: s.end,
            from,
            to,
            clip5,
            read_len: row.read_len,
            reverse,
            record,
            mapq: row.mapq,
            hp,
            mm: row.mm,
            pass: false,
        });
    }
    for (pos, len, seq) in join(inserted) {
        data.inserted.push(Inserted {
            sample: row.sample,
            read: row.read,
            contig: row.contig,
            pos,
            len,
            seq,
            mapq: row.mapq,
            hp,
            mm: row.mm,
            pass: false,
        });
    }
    data.rows.push(row);
}

/// A record that is there twice (a file joined to itself, a read in two FASTQ files) counts once: taken twice, each of its pieces would
/// be followed by its own copy, which looks like a duplication. As Severus has it, one piece starts at a place of a read; the longest.
fn once(file: &mut Data) {
    file.pieces.sort_by_key(|p| {
        let rest = (Reverse(p.mapq), p.contig, p.start, p.end, p.reverse);
        (p.read, p.from, Reverse(p.to), rest)
    });
    file.pieces.dedup_by_key(|p| (p.read, p.from));
    file.rows.sort_by_key(|r| {
        (
            r.read,
            r.contig,
            r.start,
            r.end,
            Reverse(r.mapq),
            r.mm,
            r.hp,
        )
    });
    let rows = file.rows.len();
    file.rows
        .dedup_by_key(|r| (r.read, r.contig, r.start, r.end));
    file.twice = rows - file.rows.len();
    file.secondary
        .sort_by_key(|s| (s.read, s.contig, s.start, s.end));
    file.secondary
        .dedup_by_key(|s| (s.read, s.contig, s.start, s.end));
}

/// Moves the records of one file into `all`, keeping the pieces only of the reads that can say something: in pieces, with an insertion
/// or with a long clip. The order that results does not depend on the order of the records.
fn gather(mut file: Data, all: &mut Data) {
    once(&mut file);
    all.twice += file.twice;
    file.pieces
        .sort_by_key(|p| (p.read, p.clip5, p.from, p.contig, p.start, p.end, p.reverse));
    file.inserted
        .sort_by(|a, b| (a.read, a.contig, a.pos, &a.seq).cmp(&(b.read, b.contig, b.pos, &b.seq)));
    file.inserted
        .dedup_by(|a, b| (a.read, a.contig, a.pos, a.len) == (b.read, b.contig, b.pos, b.len));
    let mut split = Vec::new();
    for read in file.pieces.chunk_by(|a, b| a.read == b.read) {
        if read.len() > 1 {
            split.push(read[0].read);
        }
        let clipped = |p: &Piece| p.from > SHORT || p.read_len - p.to > SHORT;
        let inserted = file
            .inserted
            .binary_search_by_key(&read[0].read, |i| i.read)
            .is_ok();
        if read.len() > 1 || inserted || read.iter().any(clipped) {
            all.pieces.extend_from_slice(read);
        }
    }
    for row in &mut file.rows {
        row.split = split.binary_search(&row.read).is_ok();
    }
    all.rows.append(&mut file.rows);
    all.secondary.append(&mut file.secondary);
    all.inserted.append(&mut file.inserted);
}

/// The alignments of one sample: a SAM or BAM file, or SAM text that is in memory (a pipeline's).
#[derive(Clone, Copy)]
pub(super) enum Source<'a> {
    File(&'a str),
    Text(&'a str),
}

/// Reads the alignments, one sample to each source. Unmapped records are passed over; secondary ones only count for the depth.
pub(super) fn read(sources: &[Source], o: &Options) -> Result<(Targets, Data), String> {
    let (mut first, mut all) = (Targets::new(), Data::default());
    for (sample, &source) in sources.iter().enumerate() {
        let mut file = Data::default();
        let mut names: HashMap<String, u32> = HashMap::new();
        let mut number = 0u32;
        let each = |targets: &[(String, usize)], r: sam::Record| {
            if number == 0 {
                check_targets(targets, &mut first)?;
                names = first.iter().map(|t| t.0.clone()).zip(0..).collect();
            }
            number = number.saturating_add(1);
            let bad = |e: &str| format!("record {number} (read {}): {e}", r.name);
            let mapped = r.flag & sam::UNMAPPED == 0 && !r.cigar.is_empty();
            let Some(target) = r.target.as_ref().filter(|_| mapped) else {
                return Ok(());
            };
            let contig = *names
                .get(target)
                .ok_or_else(|| bad("its target is not in the header's @SQ lines."))?;
            let length = first[contig as usize].1;
            if r.flag & sam::SECONDARY != 0 {
                let (_, reference) = lengths(&r, length).map_err(|e| bad(&e))?;
                file.secondary.push(Secondary {
                    sample: sample as u16,
                    read: hash(&r.name),
                    contig,
                    start: r.pos as u32,
                    end: r.pos as u32 + reference,
                });
                return Ok(());
            }
            if let Some(row) = row(&r, sample as u16, contig, length).map_err(|e| bad(&e))? {
                segments(&r, row, number, o, &mut file);
            }
            Ok(())
        };
        let (name, targets) = match source {
            Source::File(path) => (path, bam::each(path, each)?),
            Source::Text(text) => {
                let name = "the alignments";
                let targets = bam::each_text(text, each).map_err(|e| format!("{name}: {e}"))?;
                (name, targets)
            }
        };
        check_targets(&targets, &mut first).map_err(|e| format!("{name}: {e}"))?;
        gather(file, &mut all);
    }
    Ok((first, all))
}

#[cfg(test)]
mod tests;
