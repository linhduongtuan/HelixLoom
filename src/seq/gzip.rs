//! Files as sequencers and pipelines write them: text, or text packed with gzip. A file is known to be packed by its first two bytes,
//! not by its name, and every member of a file of several (bgzip, `cat a.gz b.gz`) is read.

use std::io::{BufRead, BufReader, Error, ErrorKind, Read, Result};
use std::path::Path;

/// Whether the bytes begin as gzip does.
fn is_gzip(bytes: &[u8]) -> bool {
    bytes.starts_with(&[0x1f, 0x8b])
}

/// The bytes, unpacked when they are gzip. A file cut short or damaged is an error: nothing is given in part.
pub fn unpacked(bytes: Vec<u8>) -> Result<Vec<u8>> {
    if !is_gzip(&bytes) {
        return Ok(bytes);
    }
    let mut out = Vec::new();
    flate2::read::MultiGzDecoder::new(&bytes[..])
        .read_to_end(&mut out)
        .map_err(|e| Error::new(e.kind(), format!("the gzip data cannot be unpacked: {e}")))?;
    Ok(out)
}

/// The text of the file, as `std::fs::read_to_string` gives it, but unpacked first when it is gzip.
pub fn read_to_string(path: impl AsRef<Path>) -> Result<String> {
    String::from_utf8(unpacked(std::fs::read(path)?)?)
        .map_err(|_| Error::new(ErrorKind::InvalidData, "stream did not contain valid UTF-8"))
}

/// As `read_to_string`, but no more than `most` bytes of text are taken: `None` when the file holds more, found out without unpacking
/// the rest.
pub fn read_to_string_within(path: impl AsRef<Path>, most: u64) -> Result<Option<String>> {
    let mut bytes = std::fs::read(path)?;
    if is_gzip(&bytes) {
        let mut out = Vec::new();
        flate2::read::MultiGzDecoder::new(&bytes[..])
            .take(most.saturating_add(1))
            .read_to_end(&mut out)
            .map_err(|e| Error::new(e.kind(), format!("the gzip data cannot be unpacked: {e}")))?;
        bytes = out;
    }
    if bytes.len() as u64 > most {
        return Ok(None);
    }
    String::from_utf8(bytes)
        .map(Some)
        .map_err(|_| Error::new(ErrorKind::InvalidData, "stream did not contain valid UTF-8"))
}

/// The reader, or what unpacks it when it begins as gzip does. For files that are read line by line and not held whole.
pub fn reader<'a>(mut inner: impl BufRead + 'a) -> Result<Box<dyn BufRead + 'a>> {
    Ok(if is_gzip(inner.fill_buf()?) {
        Box::new(BufReader::with_capacity(
            1 << 20,
            flate2::bufread::MultiGzDecoder::new(inner),
        ))
    } else {
        Box::new(inner)
    })
}

/// The name of a file without a last `.gz`: what the file holds is said by the ending before it.
pub fn without_gz(path: &Path) -> std::path::PathBuf {
    match path.extension() {
        Some(x) if x.eq_ignore_ascii_case("gz") => path.with_extension(""),
        _ => path.to_path_buf(),
    }
}

#[cfg(test)]
mod tests;
