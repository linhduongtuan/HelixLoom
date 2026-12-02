//! Reads from FASTA or FASTQ, one at a time (long-read sets are gigabases, so they are read again for each pass and not held), as they are
//! written: the header, the bases and the quality characters are kept as they are in the file, so that what is kept is written back with
//! the same header, bases and qualities (the `+` line is written bare, line ends are `\n`, and a FASTA sequence is one line). A FASTQ record
//! is four lines.

use std::fs::File;
use std::io::{BufRead, BufReader};

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Record {
    /// The header line without its `@` or `>`.
    pub header: String,
    pub seq: Vec<u8>,
    /// The quality characters as written (Phred+33); none for a read of FASTA.
    pub qual: Option<Vec<u8>>,
}

impl Record {
    /// The first word of the header.
    pub fn id(&self) -> &str {
        self.header.split_whitespace().next().unwrap_or("")
    }
}

/// Where reads come from; read again for each pass.
pub enum Input {
    Path(String),
    /// Reads held in memory (the tests'; the standard input is copied to a file instead, so that a gigabase set is not held).
    #[cfg(test)]
    Bytes(Vec<u8>),
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Format {
    Fasta,
    Fastq,
    /// Nothing (more) to read.
    Done,
}

pub struct Records<R: BufRead> {
    reader: R,
    label: String,
    format: Format,
    number: usize,
    /// The header of the next record of a FASTA file, read while ending the one before.
    pending: Option<String>,
}

impl Input {
    fn label(&self) -> String {
        match self {
            Input::Path(p) => p.clone(),
            #[cfg(test)]
            Input::Bytes(_) => "the standard input".to_string(),
        }
    }

    /// The reads from the beginning. An error when the file cannot be opened, is compressed, or is neither FASTA nor FASTQ.
    pub fn records(&self) -> Result<Records<Box<dyn BufRead + '_>>, String> {
        let reader: Box<dyn BufRead + '_> = match self {
            Input::Path(p) => Box::new(BufReader::with_capacity(
                1 << 20,
                File::open(p).map_err(|e| format!("Could not read {p}: {e}"))?,
            )),
            #[cfg(test)]
            Input::Bytes(b) => Box::new(std::io::Cursor::new(b.as_slice())),
        };
        Records::new(reader, self.label())
    }
}

impl<R: BufRead> Records<R> {
    fn new(mut reader: R, label: String) -> Result<Records<R>, String> {
        let format = loop {
            let buf = reader
                .fill_buf()
                .map_err(|e| format!("Could not read {label}: {e}"))?;
            let Some(&first) = buf.first() else {
                break Format::Done;
            };
            if buf.starts_with(&[0xEF, 0xBB, 0xBF]) {
                // a byte order mark, which some editors put at the head of a text file
                reader.consume(3);
                continue;
            }
            if buf.starts_with(&[0x1f, 0x8b]) {
                return Err(format!(
                    "{label} is compressed (gzip): decompress it first. Reads can come through the standard input (`zcat reads.fastq.gz | helixloom filtlong ... -`); a reference can be given as `-a <(zcat assembly.fa.gz)`, or decompress it to a file."
                ));
            }
            if first.is_ascii_whitespace() {
                reader.consume(1);
                continue;
            }
            break match first {
                b'@' => Format::Fastq,
                b'>' => Format::Fasta,
                _ => {
                    return Err(format!(
                        "{label} is neither FASTA nor FASTQ: it should begin with > or @."
                    ))
                }
            };
        };
        Ok(Records {
            reader,
            label,
            format,
            number: 0,
            pending: None,
        })
    }

    /// The next line without its end, or none at the end of the file.
    fn line(&mut self) -> Result<Option<String>, String> {
        let mut line = String::new();
        let got = self
            .reader
            .read_line(&mut line)
            .map_err(|e| match e.kind() {
                std::io::ErrorKind::InvalidData => format!(
                    "{}: near record {}: a line holds bytes that are not text (is the file compressed or binary?).",
                    self.label,
                    self.number
                ),
                _ => format!("Could not read {}: {e}", self.label),
            })?;
        if got == 0 {
            return Ok(None);
        }
        line.truncate(line.trim_end_matches(['\n', '\r']).len());
        Ok(Some(line))
    }

    fn fail(&self, why: &str) -> String {
        format!("{}: record {}: {why}", self.label, self.number)
    }

    /// The next line of a record that has begun: the end of the file here is a fault.
    fn need_line(&mut self) -> Result<String, String> {
        self.line()?.ok_or_else(|| self.fail("it is cut short."))
    }

    fn fastq(&mut self) -> Result<Option<Record>, String> {
        let head = loop {
            match self.line()? {
                None => return Ok(None),
                Some(l) if l.trim().is_empty() => continue,
                Some(l) => break l,
            }
        };
        self.number += 1;
        let Some(header) = head.strip_prefix('@') else {
            return Err(self.fail("it does not begin with @."));
        };
        let seq = self.need_line()?;
        let plus = self.need_line()?;
        let qual = self.need_line()?;
        if !plus.starts_with('+') {
            return Err(self.fail("the third line does not begin with +."));
        }
        if seq.len() != qual.len() {
            return Err(self.fail("the bases and the qualities differ in length."));
        }
        if qual.bytes().any(|q| !(b'!'..=b'~').contains(&q)) {
            return Err(self.fail("a quality character is outside ! to ~ (it is not Phred+33)."));
        }
        Ok(Some(Record {
            header: header.to_string(),
            seq: seq.into_bytes(),
            qual: Some(qual.into_bytes()),
        }))
    }

    fn fasta(&mut self) -> Result<Option<Record>, String> {
        // (blank lines before a header were passed over in `new`, and those after a record are read with it)
        let head = match self.pending.take() {
            Some(h) => h,
            None => match self.line()? {
                Some(h) => h,
                None => return Ok(None),
            },
        };
        self.number += 1;
        let Some(header) = head.strip_prefix('>') else {
            return Err(self.fail("it does not begin with >."));
        };
        let mut seq = Vec::new();
        while let Some(l) = self.line()? {
            if l.starts_with('>') {
                self.pending = Some(l);
                break;
            }
            seq.extend(l.bytes().filter(|b| !b.is_ascii_whitespace()));
        }
        Ok(Some(Record {
            header: header.to_string(),
            seq,
            qual: None,
        }))
    }
}

impl<R: BufRead> Iterator for Records<R> {
    type Item = Result<Record, String>;

    fn next(&mut self) -> Option<Self::Item> {
        let found = match self.format {
            Format::Done => return None,
            Format::Fastq => self.fastq(),
            Format::Fasta => self.fasta(),
        };
        match found {
            Ok(Some(record)) => Some(Ok(record)),
            Ok(None) => {
                self.format = Format::Done;
                None
            }
            Err(e) => {
                // no more after a fault
                self.format = Format::Done;
                Some(Err(e))
            }
        }
    }
}

#[cfg(test)]
mod tests;
