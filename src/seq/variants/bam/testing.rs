//! BAM made from records, for tests, after the same section of the SAM specification as the reader.

use super::super::sam::Record;
use super::END_BLOCK;
use std::io::Write as _;

/// The bytes as BGZF: gzip members of at most `block` bytes each, and the empty block at the end.
pub(crate) fn packed(bytes: &[u8], block: usize) -> Vec<u8> {
    let mut out = Vec::new();
    for chunk in bytes.chunks(block) {
        let mut gz = flate2::write::GzEncoder::new(&mut out, flate2::Compression::fast());
        gz.write_all(chunk).unwrap();
        gz.finish().unwrap();
    }
    out.extend(END_BLOCK);
    out
}

fn number(out: &mut Vec<u8>, n: usize) {
    out.extend((n as u32).to_le_bytes());
}

fn tag(out: &mut Vec<u8>, text: &str) {
    let mut parts = text.splitn(3, ':');
    let (key, kind, value) = (
        parts.next().unwrap(),
        parts.next().unwrap(),
        parts.next().unwrap(),
    );
    out.extend(key.as_bytes());
    out.extend(kind.as_bytes());
    match kind {
        "A" => out.extend(value.as_bytes()),
        "i" => out.extend(value.parse::<i32>().unwrap().to_le_bytes()),
        "f" => out.extend(value.parse::<f32>().unwrap().to_le_bytes()),
        "B" => {
            let mut values = value.split(',');
            let of = values.next().unwrap();
            let values: Vec<&str> = values.collect();
            out.extend(of.as_bytes());
            number(out, values.len());
            for v in values {
                match of {
                    "c" => out.extend(v.parse::<i8>().unwrap().to_le_bytes()),
                    "S" => out.extend(v.parse::<u16>().unwrap().to_le_bytes()),
                    "I" => out.extend(v.parse::<u32>().unwrap().to_le_bytes()),
                    _ => panic!("no such array here: {of}"),
                }
            }
        }
        _ => {
            out.extend(value.as_bytes());
            out.push(0);
        }
    }
}

fn record(r: &Record, targets: &[(String, usize)]) -> Vec<u8> {
    let target = r.target.as_ref().map_or(-1, |t| {
        targets.iter().position(|x| &x.0 == t).unwrap() as i32
    });
    let pos = if r.target.is_some() { r.pos as i32 } else { -1 };
    let mut out = Vec::new();
    out.extend(target.to_le_bytes());
    out.extend(pos.to_le_bytes());
    out.push(r.name.len() as u8 + 1);
    out.push(r.mapq);
    out.extend(0u16.to_le_bytes());
    let long = r.cigar.len() > usize::from(u16::MAX);
    let cigar: Vec<(char, usize)> = if long {
        vec![('S', r.seq.len()), ('N', 1)]
    } else {
        r.cigar.clone()
    };
    out.extend((cigar.len() as u16).to_le_bytes());
    out.extend(r.flag.to_le_bytes());
    number(&mut out, r.seq.len());
    out.extend([0xff; 8]); // no mate
    out.extend(0i32.to_le_bytes());
    out.extend(r.name.as_bytes());
    out.push(0);
    let op = |(c, n): &(char, usize)| (*n as u32) << 4 | "MIDNSHP=X".find(*c).unwrap() as u32;
    for run in &cigar {
        out.extend(op(run).to_le_bytes());
    }
    let nibble = |b: u8| "=ACMGRSVTWYHKDBN".find(char::from(b)).unwrap() as u8;
    for pair in r.seq.chunks(2) {
        out.push(nibble(pair[0]) << 4 | pair.get(1).map_or(0, |&b| nibble(b)));
    }
    if r.qual.is_empty() {
        out.extend(std::iter::repeat_n(0xff, r.seq.len()));
    } else {
        out.extend(&r.qual);
    }
    for t in &r.tags {
        tag(&mut out, t);
    }
    if long {
        out.extend(b"CGBI");
        number(&mut out, r.cigar.len());
        for run in &r.cigar {
            out.extend(op(run).to_le_bytes());
        }
    }
    out
}

/// The unpacked bytes of a BAM file.
pub(crate) fn plain(targets: &[(String, usize)], records: &[Record]) -> Vec<u8> {
    let mut out = b"BAM\x01".to_vec();
    let text = super::super::sam::header(targets);
    number(&mut out, text.len());
    out.extend(text.as_bytes());
    number(&mut out, targets.len());
    for (name, length) in targets {
        number(&mut out, name.len() + 1);
        out.extend(name.as_bytes());
        out.push(0);
        number(&mut out, *length);
    }
    for r in records {
        let block = record(r, targets);
        number(&mut out, block.len());
        out.extend(block);
    }
    out
}

/// A BAM file.
pub(crate) fn bam(targets: &[(String, usize)], records: &[Record]) -> Vec<u8> {
    packed(&plain(targets, records), 60_000)
}
