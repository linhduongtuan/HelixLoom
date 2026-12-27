//! Reads from a file, one at a time as they are read from it: PacBio BAM (SAM specification, section 4: through
//! `crate::seq::variants::bam`, always BGZF), FASTQ and FASTA, the last two packed with gzip or not. The kind is told by the first bytes, not by the name.

use crate::seq::gzip;
use crate::seq::variants::bam;
use crate::seq::variants::sam::Record;
use std::fs::File;
use std::io::{BufRead, BufReader, ErrorKind, Read as _};

/// The quality written for a read that has none (FASTA, or a BAM with all ones): Phred 40.
pub const NO_QUALITY: u8 = b'I';

/// The highest Phred score that FASTQ can write (`~`).
const MOST_PHRED: u8 = 93;

const BAM_MAGIC: &[u8] = b"BAM\x01";

pub struct Read {
    /// The line of the name as the file has it (its bytes, whatever they are), without `@` or `>`: the name, and what follows it after
    /// a blank.
    pub header: Vec<u8>,
    pub seq: Vec<u8>,
    /// The quality characters (Phred + 33) as the file has them; `None` when the file has none.
    pub qual: Option<Vec<u8>>,
}

impl Read {
    /// The name: the header up to the first blank (a space, a tab or another ASCII blank), empty when there is none.
    pub fn name(&self) -> &[u8] {
        let mut words = self.header.split(u8::is_ascii_whitespace);
        words.find(|word| !word.is_empty()).unwrap_or(&[])
    }
}

type With<'a> = &'a mut dyn FnMut(Read) -> Result<(), String>;

fn unreadable(path: &str, e: &std::io::Error) -> String {
    match e.kind() {
        ErrorKind::UnexpectedEof => {
            format!("{path} is cut short: the packed data ends before its end.")
        }
        _ => format!("Could not read {path}: {e}"),
    }
}

/// The first four bytes of a file, unpacked when it is gzip (fewer when the file is shorter).
fn head(path: &str) -> Result<Vec<u8>, String> {
    let bad = |e: std::io::Error| unreadable(path, &e);
    let file = File::open(path).map_err(bad)?;
    let mut inner = gzip::reader(BufReader::new(file)).map_err(bad)?;
    let mut start = Vec::new();
    (&mut inner).take(4).read_to_end(&mut start).map_err(bad)?;
    Ok(start)
}

/// A read of a BAM record, in the orientation the file has it. Qualities of 0 to 93 are Phred scores; none in the file is `None`.
fn from_bam(r: Record) -> Read {
    let qual =
        (!r.qual.is_empty()).then(|| r.qual.iter().map(|&q| q.min(MOST_PHRED) + 33).collect());
    Read {
        header: r.name.into_bytes(),
        seq: r.seq,
        qual,
    }
}

/// Hands every read of the file to `with`, in order. A file that is cut short or damaged is an error at the point where it is found,
/// after some reads may have gone to `with`.
pub fn each(path: &str, with: With<'_>) -> Result<(), String> {
    let start = head(path)?;
    // what a run of another program that failed leaves behind: not a file of no reads
    if start.is_empty() && path.to_ascii_lowercase().ends_with(".bam") {
        return Err(format!("{path} holds nothing, so it is not a BAM file."));
    }
    if start == BAM_MAGIC {
        return bam::each(path, |_, record| with(from_bam(record))).map(|_| ());
    }
    let file = File::open(path).map_err(|e| unreadable(path, &e))?;
    let inner = gzip::reader(BufReader::new(file)).map_err(|e| unreadable(path, &e))?;
    text(path, inner, with)
}

/// The lines of a text file, with the end of the line taken off, one at a time and with one that can be put back.
struct Lines<R> {
    inner: R,
    path: String,
    back: Option<Vec<u8>>,
}

impl<R: BufRead> Lines<R> {
    fn next(&mut self) -> Result<Option<Vec<u8>>, String> {
        if let Some(line) = self.back.take() {
            return Ok(Some(line));
        }
        let mut line = Vec::new();
        let n = self
            .inner
            .read_until(b'\n', &mut line)
            .map_err(|e| unreadable(&self.path, &e))?;
        if n == 0 {
            return Ok(None);
        }
        while matches!(line.last(), Some(b'\n' | b'\r')) {
            line.pop();
        }
        Ok(Some(line))
    }

    /// The next line that is not blank.
    fn next_filled(&mut self) -> Result<Option<Vec<u8>>, String> {
        while let Some(line) = self.next()? {
            if !is_blank(&line) {
                return Ok(Some(line));
            }
        }
        Ok(None)
    }
}

/// A line with nothing in it, or only blanks.
fn is_blank(line: &[u8]) -> bool {
    line.iter().all(u8::is_ascii_whitespace)
}

fn check_bases(at: &str, bases: &[u8]) -> Result<(), String> {
    if bases.iter().all(u8::is_ascii_graphic) {
        Ok(())
    } else {
        Err(format!(
            "{at} has a character that is no part of a sequence."
        ))
    }
}

fn text(path: &str, inner: impl BufRead, with: With<'_>) -> Result<(), String> {
    let mut lines = Lines {
        inner,
        path: path.to_string(),
        back: None,
    };
    let Some(first) = lines.next_filled()? else {
        return Ok(());
    };
    let kind = first[0];
    lines.back = Some(first);
    match kind {
        b'@' => fastq(path, &mut lines, with),
        b'>' => fasta(path, &mut lines, with),
        _ => Err(format!(
            "{path} is not FASTQ, FASTA or BAM: it begins with {:?}.",
            char::from(kind)
        )),
    }
}

/// Records of four lines each (a read of no bases is an empty line, so lines are counted, not looked for).
fn fastq(path: &str, lines: &mut Lines<impl BufRead>, with: With<'_>) -> Result<(), String> {
    let mut number = 0;
    while let Some(head) = lines.next_filled()? {
        number += 1;
        let at = format!("{path}: record {number}");
        let cut = || format!("{at} is cut short.");
        let name = head
            .strip_prefix(b"@")
            .ok_or_else(|| format!("{at} does not begin with @."))?;
        let seq = lines.next()?.ok_or_else(cut)?;
        let plus = lines.next()?.ok_or_else(cut)?;
        let qual = lines.next()?.ok_or_else(cut)?;
        if !plus.starts_with(b"+") {
            return Err(format!("{at} has no + line."));
        }
        if seq.len() != qual.len() {
            return Err(format!("{at}: bases and qualities differ in length."));
        }
        check_bases(&at, &seq)?;
        if qual.iter().any(|&q| !(b'!'..=b'~').contains(&q)) {
            return Err(format!(
                "{at} has a quality character that is not Phred+33."
            ));
        }
        with(Read {
            header: name.to_vec(),
            seq,
            qual: Some(qual),
        })?;
    }
    Ok(())
}

fn fasta(path: &str, lines: &mut Lines<impl BufRead>, with: With<'_>) -> Result<(), String> {
    let mut number = 0;
    let mut open: Option<(Vec<u8>, Vec<u8>)> = None;
    while let Some(line) = lines.next()? {
        if let Some(name) = line.strip_prefix(b">") {
            number += 1;
            let done = open.replace((name.to_vec(), Vec::new()));
            if let Some((header, seq)) = done {
                with(Read {
                    header,
                    seq,
                    qual: None,
                })?;
            }
        } else if let Some((_, seq)) = open.as_mut().filter(|_| !is_blank(&line)) {
            check_bases(&format!("{path}: record {number}"), &line)?;
            seq.extend(line);
        }
    }
    match open {
        Some((header, seq)) => with(Read {
            header,
            seq,
            qual: None,
        }),
        None => Ok(()),
    }
}
