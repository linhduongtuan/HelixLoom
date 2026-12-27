//! `--output-genotypes`: one column for every sample column of every input, from the first record that the input has in the set.

use super::entry::Entry;
use super::Settings;

/// The FORMAT of every record written with genotypes.
pub const FORMAT: &str = "GT:IS:OT:DV:DR";

pub const HEADER: [(&str, &str); 5] = [
    ("GT", "The genotype of the variant"),
    (
        "IS",
        "Whether or not the variant call was marked as specific due to high read support and length",
    ),
    ("OT", "The original type of the variant"),
    ("DV", "The number of reads supporting the variant sequence"),
    ("DR", "The number of reads supporting the reference sequence"),
];

/// The names of the sample columns of a file, from its `#CHROM` line.
pub fn samples(text: &str) -> Vec<&str> {
    text.lines()
        .take_while(|l| l.is_empty() || l.starts_with('#'))
        .find(|l| l.starts_with("#CHROM"))
        .map(|l| l.trim_end_matches('\t').split('\t').skip(9).collect())
        .unwrap_or_default()
}

/// The columns of the `n` samples of an input that has the record. What a sample does not say is filled from the record.
pub fn present(entry: &Entry, n: usize) -> Result<Vec<String>, String> {
    let format: Vec<&str> = entry.cols.get(8).map_or("", |f| f).split(':').collect();
    let or_dot = |v: &str| if v.is_empty() { "." } else { v }.to_string();
    let specific = or_dot(entry.info("IS_SPECIFIC").unwrap_or(""));
    let had = entry.was.as_deref().unwrap_or_else(|| entry.raw_kind());
    // a colon would split the column (`<INS:ME:ALU>`)
    let kind = or_dot(entry.info("OLDTYPE").unwrap_or(had)).replace(':', "_");
    (0..n)
        .map(|sample| {
            let column = entry.cols.get(9 + sample).map_or("", |c| c);
            let fields: Vec<&str> = column.split(':').collect();
            let said = |key: &str| {
                let at = format.iter().position(|f| *f == key)?;
                fields.get(at).copied().filter(|v| !v.is_empty())
            };
            let reads = match said("DV") {
                Some(v) => v.to_string(),
                None => entry.read_support()?.to_string(),
            };
            let genotype = said("GT").unwrap_or("./.");
            let reference = said("DR").unwrap_or(".");
            Ok(format!("{genotype}:{specific}:{kind}:{reads}:{reference}"))
        })
        .collect()
}

/// The columns of `n` samples of inputs that do not have the record.
pub fn absent(n: usize, s: &Settings) -> impl Iterator<Item = String> {
    let genotype = if s.default_zero_genotype {
        "0|0"
    } else {
        "./."
    };
    std::iter::repeat_n(format!("{genotype}:NA:NA:NA:NA"), n)
}

/// The header with the five FORMAT lines in the place of the first input's, and its `#CHROM` line naming every sample of every
/// input as `<input>_<name>`.
pub fn header(lines: &mut Vec<String>, names: &[Vec<&str>]) {
    let is_format = |l: &String| l.starts_with("##FORMAT=");
    let at = lines.iter().position(is_format).unwrap_or_else(|| {
        let info = lines.iter().rposition(|l| l.starts_with("##INFO="));
        info.map_or(lines.len().min(1), |i| i + 1)
    });
    lines.retain(|l| !is_format(l));
    let format = HEADER.iter().map(|(id, what)| {
        format!("##FORMAT=<ID={id},Number=1,Type=String,Description=\"{what}\">")
    });
    let at = at.min(lines.len());
    lines.splice(at..at, format);
    let samples: Vec<String> = names
        .iter()
        .enumerate()
        .flat_map(|(i, input)| input.iter().map(move |name| format!("{i}_{name}")))
        .collect();
    if let Some(columns) = lines.iter_mut().rfind(|l| l.starts_with("#CHROM")) {
        let mut cols: Vec<&str> = columns.split('\t').take(8).collect();
        if !samples.is_empty() {
            cols.push("FORMAT");
            cols.extend(samples.iter().map(String::as_str));
        }
        *columns = cols.join("\t");
    }
}
