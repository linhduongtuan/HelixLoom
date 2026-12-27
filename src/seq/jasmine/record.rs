//! What the merging needs of a record: its point, how near another must be to it, and what else must agree.

use super::entry::{decimal, number, Entry};
use super::Settings;

/// The records that may be merged with each other: those of one chromosome (or of the same two, for a translocation), of one type and
/// of the same strands. The last two are empty when they are ignored.
pub type Group = (String, Option<String>, String, String);

pub struct Record<'a> {
    /// which input, from 0: this is the sample
    pub file: usize,
    /// the line in that file, from 1
    pub number: usize,
    pub line: &'a str,
    /// `<file>_<ID>`, a repeated ID renamed first
    pub id: String,
    /// the point: start and length (start and end with `--use-end`, the two ends for a translocation)
    pub x: f64,
    pub y: f64,
    /// how far another record may be
    pub reach: f64,
    /// the least similarity of inserted sequences
    pub min_id: f64,
    /// the inserted sequence, kept only when it will be compared
    pub seq: Option<String>,
    /// the interval that must overlap another's, with `--min-overlap`
    pub span: Option<(i64, i64)>,
    /// of the INFO column: what orders edges of one length
    pub hash: u32,
}

impl<'a> Record<'a> {
    pub fn new(
        entry: &Entry,
        (file, number, line): (usize, usize, &'a str),
        id: &str,
        s: &Settings,
    ) -> Result<(Group, Record<'a>), String> {
        let (kind, length, end) = (entry.kind(), entry.length()?, entry.end()?);
        let given = |key: &str, or: i64| match entry.info(key) {
            Some(v) => decimal(key, v),
            None => Ok(or as f64),
        };
        let chrom = entry.chrom();
        let start = given("AVG_START", entry.pos)?;
        let (x, y, group) = if kind == "TRA" {
            let chr2 = entry.chr2(s)?;
            let other = given("AVG_END", end)?;
            // the end on the chromosome whose name comes first is the first coordinate, so that both notations give one point
            let swapped = chrom > chr2 || (entry.breakend && chrom == chr2 && entry.pos > end);
            let (x, y) = if swapped {
                (other, start)
            } else {
                (start, other)
            };
            (x, y, (chrom.min(chr2), Some(chrom.max(chr2).to_string())))
        } else if s.use_end {
            (start, given("AVG_END", end)?, (chrom, None))
        } else {
            // an earlier merge writes the average length of a deletion with its sign
            (start, given("AVG_LEN", length)?.abs(), (chrom, None))
        };
        let min_id = match entry.filled("JASMINE_ID") {
            Some(v) => decimal("JASMINE_ID", v)?,
            None => s.min_seq_id,
        };
        let seq = entry.seq();
        let overlaps = s.min_overlap > 0.0 && matches!(kind, "DEL" | "INV" | "DUP");
        let ignored = |ignore: bool, value: &str| if ignore { "" } else { value }.to_string();
        let group = (
            group.0.to_string(),
            group.1,
            ignored(s.ignore_type, kind),
            ignored(s.ignore_strand, entry.strands()),
        );
        let record = Record {
            file,
            number,
            line,
            id: format!("{file}_{id}"),
            x,
            y,
            reach: reach(entry, length, file, s)?,
            min_id,
            seq: (kind == "INS" && min_id > 0.0 && !seq.is_empty()).then(|| seq.to_string()),
            span: overlaps.then_some((entry.pos, end)),
            hash: hash(&entry.cols[7]),
        };
        Ok((group, record))
    }

    /// The ID without the number of the input.
    pub fn bare_id(&self) -> &str {
        self.id.split_once('_').map_or("", |(_, id)| id)
    }
}

/// Jasmine's hash of the INFO column, which orders pairs of one distance.
fn hash(info: &str) -> u32 {
    let step = |h: u64, c: u16| (h * 17 + u64::from(c)) % 1_000_000_007;
    info.encode_utf16().fold(0, step) as u32
}

/// How far another record may be from this one: what the record itself says, else what its input says, else a share of its length
/// between the least and the most, else the one distance.
fn reach(entry: &Entry, length: i64, file: usize, s: &Settings) -> Result<f64, String> {
    if let Some(v) = entry.filled("JASMINE_DIST") {
        return Ok(number("JASMINE_DIST", v)? as f64);
    }
    if let Some(&d) = s.sample_dists.get(file) {
        return Ok(d as f64);
    }
    if s.nonlinear_dist || s.max_dist_linear <= 0.0 {
        return Ok(s.max_dist.unwrap_or(1000) as f64);
    }
    let mut d = (s.max_dist_linear * length.unsigned_abs() as f64 + 0.5).floor();
    if let Some(most) = s.max_dist {
        d = d.min(most as f64);
    }
    if s.min_dist != -1 {
        // the least distance wins over a smaller --max-dist, as in Jasmine
        d = d.max(s.min_dist as f64);
    }
    Ok(d)
}
