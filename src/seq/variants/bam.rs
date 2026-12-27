//! Alignment files, SAM or BAM, read one record at a time. BAM is the binary form of SAM (SAM specification, section 4): a header and
//! records packed with BGZF, which is gzip members one after another, ended by an empty one.

use super::sam::{self, Cigar, Record, Sam};
use crate::seq::gzip;
use std::collections::{BTreeMap, HashSet};
use std::fs::File;
use std::io::{BufRead, BufReader, Cursor, Read};

/// The empty block that ends a BGZF file. A BAM file cut at the end of a block unpacks without a fault, and only this tells.
pub(crate) const END_BLOCK: [u8; 28] = [
    0x1f, 0x8b, 0x08, 0x04, 0, 0, 0, 0, 0, 0xff, 6, 0, 0x42, 0x43, 2, 0, 0x1b, 0, 3, 0, 0, 0, 0, 0,
    0, 0, 0, 0,
];

const MAGIC: [u8; 4] = *b"BAM\x01";

type Targets = Vec<(String, usize)>;

/// What has been seen of the end of a file: its last bytes, and whether it was read to there. A BAM file cut at the end of a block
/// unpacks without a fault, and only its last bytes tell. They are noted as they go by, because a file is opened **once**: a second
/// opening of a pipe waits for a writer that never comes, and of `/dev/stdin` goes on where the first reading stopped.
#[derive(Default)]
struct End {
    last: Vec<u8>,
    reached: bool,
}

struct Noted<'a> {
    file: File,
    end: &'a mut End,
}

impl Read for Noted<'_> {
    fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
        let n = self.file.read(buf)?;
        self.end.reached |= n == 0 && !buf.is_empty();
        let last = &mut self.end.last;
        last.extend_from_slice(&buf[n.saturating_sub(END_BLOCK.len())..n]);
        last.drain(..last.len().saturating_sub(END_BLOCK.len()));
        Ok(n)
    }
}

/// The first bytes of a file, four unless it is shorter, and the rest of it.
type Opened<'a> = (Vec<u8>, Box<dyn BufRead + 'a>);

fn unreadable(path: &str, e: std::io::Error) -> String {
    format!("Could not read {path}: {e}")
}

/// The file unpacked, with its first four bytes taken off, which say whether it is BAM.
fn open<'a>(path: &str, end: &'a mut End) -> Result<Opened<'a>, String> {
    let bad = |e| unreadable(path, e);
    let file = File::open(path).map_err(bad)?;
    let mut file = Noted { file, end };
    // two bytes tell gzip, and a pipe may give them one at a time
    let mut two = Vec::new();
    (&mut file).take(2).read_to_end(&mut two).map_err(bad)?;
    let mut inner = gzip::reader(BufReader::new(Cursor::new(two).chain(file))).map_err(bad)?;
    let mut start = Vec::new();
    (&mut inner).take(4).read_to_end(&mut start).map_err(bad)?;
    Ok((start, inner))
}

/// The answer for a BAM file that has been read: one that was read to its end must end as BGZF files do.
fn ended(path: &str, read: Result<Targets, String>, end: &End) -> Result<Targets, String> {
    if (read.is_ok() || end.reached) && end.last != END_BLOCK {
        return Err(format!(
            "{path} is cut short: a BAM file ends with an empty block, and this one does not."
        ));
    }
    read.map_err(|e| format!("{path}: {e}"))
}

/// Hands every record of a SAM or BAM file (packed with gzip or not) to `with`, with the targets of the header, as it is read: a
/// large file is not held whole. The answer is the targets. A file that turns out to be cut short is an error at its end.
pub fn each(
    path: &str,
    mut with: impl FnMut(&[(String, usize)], Record) -> Result<(), String>,
) -> Result<Targets, String> {
    let mut end = End::default();
    let (start, inner) = open(path, &mut end)?;
    // what a run of another program that failed leaves behind: not a file of no reads
    if start.is_empty() && path.to_ascii_lowercase().ends_with(".bam") {
        return Err(format!("{path} holds nothing, so it is not a BAM file."));
    }
    if start == MAGIC {
        let read = binary(inner, &mut with);
        return ended(path, read, &end);
    }
    let text = Cursor::new(start).chain(inner);
    textual(BufReader::new(text), &mut with).map_err(|e| format!("{path}: {e}"))
}

/// What a file holds, found out in one reading of it.
pub enum Content {
    /// It is BAM.
    Alignments(Sam),
    /// Anything else, unpacked when it is gzip.
    Other(Vec<u8>),
}

/// The whole of a file that may be BAM or something else.
pub fn content(path: &str) -> Result<Content, String> {
    let mut end = End::default();
    let (mut start, mut inner) = open(path, &mut end)?;
    if start != MAGIC {
        inner
            .read_to_end(&mut start)
            .map_err(|e| unreadable(path, e))?;
        return Ok(Content::Other(start));
    }
    let mut records = Vec::new();
    let read = binary(inner, &mut |_, r| {
        records.push(r);
        Ok(())
    });
    let targets = ended(path, read, &end)?;
    Ok(Content::Alignments(Sam { targets, records }))
}

/// The same for SAM text that is in memory already.
pub fn each_text(
    text: &str,
    mut with: impl FnMut(&[(String, usize)], Record) -> Result<(), String>,
) -> Result<Targets, String> {
    textual(text.as_bytes(), &mut with)
}

/// The whole of a SAM or BAM file.
pub fn load(path: &str) -> Result<Sam, String> {
    let mut records = Vec::new();
    let targets = each(path, |_, r| {
        records.push(r);
        Ok(())
    })?;
    Ok(Sam { targets, records })
}

type With<'a> = dyn FnMut(&[(String, usize)], Record) -> Result<(), String> + 'a;

fn textual(inner: impl BufRead, with: &mut With<'_>) -> Result<Targets, String> {
    let mut targets: Targets = Vec::new();
    let mut known = HashSet::new();
    // targets that a read named before an @SQ line did, each with the first such read
    let mut early = BTreeMap::new();
    for (i, line) in inner.lines().enumerate() {
        let line = line.map_err(|e| e.to_string())?;
        let line = line.trim_end_matches('\r');
        // a byte order mark, which some editors put at the start
        let line = match i {
            0 => line.trim_start_matches('\u{feff}'),
            _ => line,
        };
        if line.is_empty() {
            continue;
        }
        if line.starts_with('@') {
            if let Some(target) = sam::target_of(line, i + 1)? {
                known.insert(target.0.clone());
                targets.push(target);
            }
            continue;
        }
        let record = sam::parse_line(line, i + 1)?;
        if let Some(target) = record.target.as_ref().filter(|t| !known.contains(*t)) {
            if !early.contains_key(target) {
                early.insert(target.clone(), record.name.clone());
            }
        }
        with(&targets, record)?;
    }
    // a file without @SQ lines may name what it likes; a header line may also stand further down (two files joined)
    match early.iter().find(|(t, _)| !known.contains(*t)) {
        Some((target, read)) if !targets.is_empty() => Err(format!(
            "The read {read} names the target {target}, which no @SQ line holds."
        )),
        _ => Ok(targets),
    }
}

/// `n` bytes, or an error when the file ends first. Nothing is set aside for a length before the bytes are there.
fn take(inner: &mut impl Read, n: usize) -> Result<Vec<u8>, String> {
    let mut out = Vec::new();
    inner
        .take(n as u64)
        .read_to_end(&mut out)
        .map_err(|e| e.to_string())?;
    if out.len() < n {
        return Err("the file ends in the middle of a record".into());
    }
    Ok(out)
}

/// The front of a record that is already in memory.
struct Bytes<'a>(&'a [u8]);

impl<'a> Bytes<'a> {
    fn next(&mut self, n: usize) -> Result<&'a [u8], String> {
        if n > self.0.len() {
            return Err("a record is shorter than what it says it holds".into());
        }
        let (front, rest) = self.0.split_at(n);
        self.0 = rest;
        Ok(front)
    }

    fn array<const N: usize>(&mut self) -> Result<[u8; N], String> {
        let mut out = [0; N];
        out.copy_from_slice(self.next(N)?);
        Ok(out)
    }

    fn u8(&mut self) -> Result<u8, String> {
        Ok(self.array::<1>()?[0])
    }

    fn u16(&mut self) -> Result<u16, String> {
        Ok(u16::from_le_bytes(self.array()?))
    }

    fn u32(&mut self) -> Result<u32, String> {
        Ok(u32::from_le_bytes(self.array()?))
    }

    fn i32(&mut self) -> Result<i32, String> {
        Ok(i32::from_le_bytes(self.array()?))
    }

    /// Bytes up to and without a zero.
    fn string(&mut self) -> Result<String, String> {
        let end = self
            .0
            .iter()
            .position(|&b| b == 0)
            .ok_or("a string has no end")?;
        let text = self.next(end + 1)?;
        Ok(String::from_utf8_lossy(&text[..end]).into_owned())
    }
}

fn length(inner: &mut impl Read) -> Result<usize, String> {
    let n = Bytes(&take(inner, 4)?).i32()?;
    usize::try_from(n).map_err(|_| "a length is below nought".into())
}

fn header(inner: &mut impl Read) -> Result<Targets, String> {
    // the text of the header is passed over: a few bytes of a file can claim a great deal of it
    let text = length(inner)? as u64;
    let passed = std::io::copy(&mut (&mut *inner).take(text), &mut std::io::sink())
        .map_err(|e| e.to_string())?;
    if passed < text {
        return Err("the file ends in the middle of its header".into());
    }
    let mut targets = Vec::new();
    for _ in 0..length(inner)? {
        let n = length(inner)?;
        let name = Bytes(&take(inner, n)?).string()?;
        targets.push((name, length(inner)?));
    }
    Ok(targets)
}

fn binary(mut inner: impl BufRead, with: &mut With<'_>) -> Result<Targets, String> {
    let targets = header(&mut inner)?;
    let mut number = 0;
    while !inner.fill_buf().map_err(|e| e.to_string())?.is_empty() {
        number += 1;
        let n = length(&mut inner)?;
        let record =
            record(&take(&mut inner, n)?, &targets).map_err(|e| format!("record {number}: {e}"))?;
        with(&targets, record)?;
    }
    Ok(targets)
}

const OPERATIONS: &[u8] = b"MIDNSHP=X";

fn operation(packed: u32) -> Result<(char, usize), String> {
    let op = OPERATIONS
        .get((packed & 15) as usize)
        .ok_or("a CIGAR holds an operation that there is not")?;
    Ok((char::from(*op), (packed >> 4) as usize))
}

fn record(block: &[u8], targets: &[(String, usize)]) -> Result<Record, String> {
    let mut b = Bytes(block);
    let target = b.i32()?;
    let pos = b.i32()?;
    let name_length = usize::from(b.u8()?);
    let mapq = b.u8()?;
    b.u16()?; // the bin of an index, which is not used
    let operations = usize::from(b.u16()?);
    let flag = b.u16()?;
    let bases = b.u32()? as usize;
    b.next(12)?; // the mate
    let name = Bytes(b.next(name_length)?).string()?;
    let mut cigar: Cigar = (0..operations)
        .map(|_| operation(b.u32()?))
        .collect::<Result<_, _>>()?;
    let packed = b.next(bases.div_ceil(2))?;
    let seq: Vec<u8> = (0..bases)
        .map(|i| b"=ACMGRSVTWYHKDBN"[usize::from(packed[i / 2] >> (4 - 4 * (i % 2)) & 15)])
        .collect();
    let qual = b.next(bases)?;
    // all ones says that there are no qualities
    let qual = if qual.first() == Some(&255) {
        Vec::new()
    } else {
        qual.to_vec()
    };
    let mut tags = Vec::new();
    // a CIGAR of more than 65535 runs is in the tag CG, and a stand-in of two runs says so
    let stand_in = matches!(cigar[..], [('S', n), ('N', _)] if n == bases);
    while !b.0.is_empty() {
        let key = String::from_utf8_lossy(b.next(2)?).into_owned();
        let kind = b.u8()?;
        if stand_in && key == "CG" && kind == b'B' && b.0.first() == Some(&b'I') {
            b.u8()?;
            let n = b.u32()?;
            cigar = (0..n)
                .map(|_| operation(b.u32()?))
                .collect::<Result<_, _>>()?;
            continue;
        }
        tags.push(tag(&key, kind, &mut b)?);
    }
    cigar.retain(|&(_, n)| n > 0);
    sam::within_limits(&cigar)?;
    let in_read: usize = cigar
        .iter()
        .filter(|(op, _)| sam::uses_read(*op))
        .map(|c| c.1)
        .sum();
    if bases > 0 && !cigar.is_empty() && in_read != bases {
        return Err(format!(
            "the CIGAR of {name} is of {in_read} bases and the read of {bases}"
        ));
    }
    let target = match usize::try_from(target) {
        Ok(i) if pos >= 0 => Some(
            targets
                .get(i)
                .ok_or("a record names a target that the header does not hold")?
                .0
                .clone(),
        ),
        _ => None,
    };
    Ok(Record {
        name,
        flag,
        target,
        pos: usize::try_from(pos).unwrap_or(0),
        mapq,
        cigar,
        seq,
        qual,
        tags,
    })
}

/// A number of an array or of a tag, as SAM writes it.
fn number(kind: u8, b: &mut Bytes<'_>) -> Result<String, String> {
    Ok(match kind {
        b'c' => (b.u8()? as i8).to_string(),
        b'C' => b.u8()?.to_string(),
        b's' => (b.u16()? as i16).to_string(),
        b'S' => b.u16()?.to_string(),
        b'i' => b.i32()?.to_string(),
        b'I' => b.u32()?.to_string(),
        b'f' => f32::from_le_bytes(b.array()?).to_string(),
        _ => return Err("a tag has a type that there is not".into()),
    })
}

/// One tag, written as SAM writes it (`NM:i:3`).
fn tag(key: &str, kind: u8, b: &mut Bytes<'_>) -> Result<String, String> {
    Ok(match kind {
        b'A' => format!("{key}:A:{}", char::from(b.u8()?)),
        b'Z' | b'H' => format!("{key}:{}:{}", char::from(kind), b.string()?),
        b'B' => {
            let of = b.u8()?;
            let n = b.u32()?;
            let mut out = format!("{key}:B:{}", char::from(of));
            for _ in 0..n {
                out.push(',');
                out.push_str(&number(of, b)?);
            }
            out
        }
        b'f' => format!("{key}:f:{}", number(kind, b)?),
        _ => format!("{key}:i:{}", number(kind, b)?),
    })
}

#[cfg(test)]
pub(crate) mod testing;
#[cfg(test)]
mod tests;
