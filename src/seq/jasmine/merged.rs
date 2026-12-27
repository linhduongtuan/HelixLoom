//! What is written of a set of merged records: the line of its first record, with where the records are on average, how far they
//! spread, and which inputs have them. INFO keys are put in the order Jasmine puts them in.

use super::entry::{decimal, number, Entry};
use super::genotype;
use super::record::Record;
use super::Settings;

/// An INFO line of the header: ID, Number, Type, Description.
type Info = (&'static str, &'static str, &'static str, &'static str);

pub const SPECIFIC: [Info; 1] = [(
    "IS_SPECIFIC",
    "1",
    "String",
    "Whether or not a variant has enough read support and length to be specific",
)];

pub const INFO: [Info; 16] = [
    ("SUPP_VEC", "1", "String", "Vector of supporting samples"),
    (
        "SUPP_VEC_EXT",
        "1",
        "String",
        "Vector of supporting samples, potentially extended across multiple merges",
    ),
    (
        "SUPP",
        "1",
        "Integer",
        "Number of samples supporting the variant",
    ),
    (
        "SUPP_EXT",
        "1",
        "Integer",
        "Number of samples supporting the variant, potentially extended across multiple merges",
    ),
    (
        "IDLIST",
        ".",
        "String",
        "Variant IDs of variants merged to make this call (at most 1 per sample)",
    ),
    (
        "IDLIST_EXT",
        ".",
        "String",
        "Variant IDs of variants merged, potentially extended across multiple merges",
    ),
    ("SVMETHOD", "1", "String", ""),
    (
        "STARTVARIANCE",
        "1",
        "String",
        "Variance of start position for variants merged into this one",
    ),
    (
        "ENDVARIANCE",
        "1",
        "String",
        "Variance of end position for variants merged into this one",
    ),
    (
        "AVG_START",
        "1",
        "String",
        "Average start position for variants merged into this one",
    ),
    (
        "AVG_END",
        "1",
        "String",
        "Average end position for variants merged into this one",
    ),
    (
        "AVG_LEN",
        "1",
        "String",
        "Average length for variants merged into this one",
    ),
    ("END", "1", "String", "The end position of the variant"),
    ("SVLEN", "1", "String", "The length (in bp) of the variant"),
    ("PRECISE", "0", "Flag", "Precise structural variation"),
    ("IMPRECISE", "0", "Flag", "Imprecise structural variation"),
];

/// Declared only with `--allow-intrasample`.
pub const INTRASAMPLE: [Info; 3] = [
    (
        "ALLVARS_EXT",
        ".",
        "String",
        "A comma-separated of all variants supporting this call",
    ),
    (
        "VARCALLS",
        "1",
        "String",
        "The number of variant calls supporting this variant",
    ),
    (
        "INTRASAMPLE_IDLIST",
        ".",
        "String",
        "The IDs which were merged in the most recent round of merging",
    ),
];

/// Puts the INFO lines that are not declared yet after the last INFO line of the header (after its first line when it has none).
pub fn add_info(lines: &mut Vec<String>, add: &[Info]) {
    let last = lines.iter().rposition(|l| l.starts_with("##INFO=<ID="));
    let mut at = last.map_or(lines.len().min(1), |i| i + 1);
    for (id, number, kind, description) in add {
        let declared = format!("##INFO=<ID={id},");
        if !lines.iter().any(|l| l.starts_with(&declared)) {
            let line =
                format!("{declared}Number={number},Type={kind},Description=\"{description}\">");
            lines.insert(at, line);
            at += 1;
        }
    }
}

/// What of the inputs the writing needs, for each in turn.
pub struct Inputs {
    /// the places an input takes in SUPP_VEC_EXT: those of its own vector when it is the result of a merge
    pub widths: Vec<usize>,
    /// its sample columns
    pub samples: Vec<usize>,
}

/// The sums, and the sums of squares, of the starts or the ends of the records.
#[derive(Default)]
struct Sums {
    sum: i128,
    squares: i128,
}

impl Sums {
    fn add(&mut self, v: i64) {
        self.sum += i128::from(v);
        self.squares += i128::from(v) * i128::from(v);
    }

    /// In whole numbers up to the last step, so that nothing is lost between two large and nearly equal ones.
    fn variance(&self, n: i128) -> f64 {
        (n * self.squares - self.sum * self.sum) as f64 / (n * n) as f64
    }

    fn mean(&self, n: i128) -> f64 {
        self.sum as f64 / n as f64
    }
}

/// The values carried on from one merge to the next (left out with `--ignore-merged-inputs`).
struct Extended {
    vector: String,
    ids: String,
    support: i64,
}

/// The first of these keys that says something.
fn first<'a>(entry: &'a Entry, keys: &[&str], or: &'a str) -> &'a str {
    keys.iter().find_map(|k| entry.filled(k)).unwrap_or(or)
}

/// The first of these keys that is there, as a count; else 1.
fn count(entry: &Entry, keys: [&str; 2]) -> Result<i64, String> {
    match keys.iter().find_map(|k| entry.info(k).map(|v| (k, v))) {
        Some((key, value)) => number(key, value),
        None => Ok(1),
    }
}

pub struct Merged<'a> {
    inputs: &'a Inputs,
    settings: &'a Settings,
    /// the first record, whose line is written
    entry: Entry,
    original_id: String,
    records: i128,
    length: Sums,
    start: Sums,
    end: Sums,
    /// which inputs have a record
    support: Vec<bool>,
    /// the input of the record added last: records come input by input
    last: usize,
    ids: String,
    intra_ids: String,
    calls: Option<i64>,
    all_calls: Option<String>,
    extended: Option<Extended>,
    genotypes: Vec<String>,
}

impl<'a> Merged<'a> {
    pub fn new(
        mut entry: Entry,
        record: &Record,
        inputs: &'a Inputs,
        settings: &'a Settings,
    ) -> Result<Merged<'a>, String> {
        let (length, end, file) = (entry.length()?, entry.end()?, record.file);
        let mut genotypes = Vec::new();
        if settings.genotypes {
            let before = inputs.samples[..file].iter().sum();
            genotypes.extend(genotype::absent(before, settings));
            genotypes.extend(genotype::present(&entry, inputs.samples[file])?);
        }
        let original_id = std::mem::replace(&mut entry.cols[2], record.id.clone());
        entry.set_info("END", &end.to_string());
        entry.set_info("SVLEN", &length.to_string());
        // placed now and filled at the end
        for key in [
            "STARTVARIANCE",
            "ENDVARIANCE",
            "AVG_LEN",
            "AVG_START",
            "AVG_END",
        ] {
            entry.set_info(key, "");
        }
        let mut merged = Merged {
            inputs,
            settings,
            original_id,
            records: 1,
            length: Sums::default(),
            start: Sums::default(),
            end: Sums::default(),
            support: vec![false; inputs.widths.len()],
            last: file,
            ids: record.bare_id().to_string(),
            intra_ids: String::new(),
            calls: None,
            all_calls: None,
            extended: None,
            genotypes,
            entry,
        };
        merged.length.add(length.abs());
        merged.start.add(merged.entry.pos);
        merged.end.add(end);
        merged.support[file] = true;
        merged.begin_calls(record)?;
        if !settings.ignore_merged_inputs {
            merged.begin_extended(record)?;
        }
        Ok(merged)
    }

    /// VARCALLS and ALLVARS_EXT, when records of one input may be merged or an earlier merge wrote them.
    fn begin_calls(&mut self, record: &Record) -> Result<(), String> {
        let said = self.entry.info("VARCALLS");
        self.calls = said.map(|v| number("VARCALLS", v)).transpose()?;
        if self.settings.allow_intrasample || self.entry.info("ALLVARS_EXT").is_some() {
            let keys = ["ALLVARS_EXT", "IDLIST_EXT", "IDLIST"];
            let all = format!("({}", first(&self.entry, &keys, &self.original_id));
            let calls = *self.calls.get_or_insert(1);
            self.entry.set_info("VARCALLS", &calls.to_string());
            self.entry.set_info("ALLVARS_EXT", "");
            self.all_calls = Some(all);
            self.intra_ids = record.bare_id().to_string();
        }
        Ok(())
    }

    fn begin_extended(&mut self, record: &Record) -> Result<(), String> {
        let before = self.inputs.widths[..record.file].iter().sum();
        let own = first(&self.entry, &["SUPP_VEC_EXT", "SUPP_VEC"], "1");
        let extended = Extended {
            vector: "0".repeat(before) + own,
            ids: first(&self.entry, &["IDLIST_EXT", "IDLIST"], record.bare_id()).to_string(),
            support: count(&self.entry, ["SUPP_EXT", "SUPP"])?,
        };
        self.entry.set_info("SUPP_VEC_EXT", &extended.vector);
        self.entry.set_info("IDLIST_EXT", &extended.ids);
        self.entry
            .set_info("SUPP_EXT", &extended.support.to_string());
        self.extended = Some(extended);
        Ok(())
    }

    pub fn add(&mut self, entry: &Entry, record: &Record) -> Result<(), String> {
        let (file, id) = (record.file, record.bare_id());
        let new_input = file != self.last;
        if entry.info("OLDTYPE") == Some("DUP") {
            self.entry.set_info("OLDTYPE", "DUP");
        }
        if !entry.imprecise() {
            self.entry.make_precise();
        }
        // where an earlier merge says it is on average, else where it is
        let average = |key: &str, or: i64| match entry.info(key) {
            Some(v) => decimal(key, v).map(|v| (v + 0.5).floor() as i64),
            None => Ok(or),
        };
        let mut start = average("AVG_START", entry.pos)?;
        let mut end = average("AVG_END", entry.end()?)?;
        if self.is_turned(entry)? {
            std::mem::swap(&mut start, &mut end);
        }
        self.records += 1;
        self.length.add(entry.length()?.abs());
        self.start.add(start);
        self.end.add(end);
        self.support[file] = true;
        if new_input {
            self.ids.push(',');
            self.ids.push_str(id);
        }
        self.add_calls(entry, id, new_input)?;
        if new_input {
            self.add_input(entry, record)?;
        }
        self.last = file;
        Ok(())
    }

    /// Whether a record is a translocation written from its other end than the first record: then it is turned round before it is
    /// averaged. Both ends may be on one chromosome.
    fn is_turned(&self, entry: &Entry) -> Result<bool, String> {
        if entry.chrom() != self.entry.chrom() {
            return Ok(true);
        }
        Ok(self.entry.breakend
            && (entry.pos > entry.end()?) != (self.entry.pos > self.entry.end()?))
    }

    fn add_calls(&mut self, entry: &Entry, id: &str, new_input: bool) -> Result<(), String> {
        if let Some(calls) = &mut self.calls {
            *calls = calls.saturating_add(count(entry, ["VARCALLS", "SUPP"])?);
        }
        if self.settings.allow_intrasample {
            self.intra_ids.push(if new_input { '.' } else { ',' });
            self.intra_ids.push_str(id);
        }
        if let Some(all) = &mut self.all_calls {
            all.push_str(if new_input { "),(" } else { "," });
            all.push_str(first(entry, &["ALLVARS_EXT", "IDLIST_EXT", "IDLIST"], id));
        }
        Ok(())
    }

    /// What only the first record of each further input adds.
    fn add_input(&mut self, entry: &Entry, record: &Record) -> Result<(), String> {
        let between = self.last + 1..record.file;
        if let Some(extended) = &mut self.extended {
            let absent = self.inputs.widths[between.clone()].iter().sum();
            extended.vector.push_str(&"0".repeat(absent));
            let own = first(entry, &["SUPP_VEC_EXT", "SUPP_VEC"], "1");
            extended.vector.push_str(own);
            extended.ids.push(',');
            let own = first(entry, &["IDLIST_EXT", "IDLIST"], record.bare_id());
            extended.ids.push_str(own);
            extended.support = extended
                .support
                .saturating_add(count(entry, ["SUPP_EXT", "SUPP"])?);
            if self.entry.info("IS_SPECIFIC") == Some("0") && entry.info("IS_SPECIFIC") == Some("1")
            {
                self.entry.set_info("IS_SPECIFIC", "1");
            }
        }
        if self.settings.genotypes {
            let absent = self.inputs.samples[between].iter().sum();
            self.genotypes
                .extend(genotype::absent(absent, self.settings));
            let samples = self.inputs.samples[record.file];
            self.genotypes.extend(genotype::present(entry, samples)?);
        }
        Ok(())
    }

    fn set_averages(&mut self, deletion: bool) {
        let n = self.records;
        // callers differ in the sign of the length of a deletion: the mean takes that of the line that is written
        // (a deletion whose REF and ALT say nothing is written with a length of nought)
        let sign = match self.entry.length() {
            Ok(length) if length < 0 || (length == 0 && deletion) => -1.0,
            _ => 1.0,
        };
        for (key, value) in [
            ("STARTVARIANCE", self.start.variance(n)),
            ("ENDVARIANCE", self.end.variance(n)),
            ("AVG_LEN", sign * self.length.mean(n)),
            ("AVG_START", self.start.mean(n)),
            ("AVG_END", self.end.mean(n)),
        ] {
            self.entry.set_info(key, &format!("{value:.6}"));
        }
    }

    /// The line to write.
    pub fn line(mut self) -> Result<String, String> {
        let s = self.settings;
        // read before --ignore-strand and --ignore-type write over what it is read from
        let kind = (!s.leave_breakpoints)
            .then(|| self.entry.normalized_type(s))
            .transpose()?;
        if s.ignore_strand {
            self.entry.set_info("STRANDS", "??");
        }
        if s.ignore_type {
            self.entry.set_info("SVTYPE", "???");
        }
        let vector: String = self
            .support
            .iter()
            .map(|&h| if h { '1' } else { '0' })
            .collect();
        let supporting = self.support.iter().filter(|&&h| h).count();
        self.entry.set_info("SUPP_VEC", &vector);
        self.entry.set_info("SUPP", &supporting.to_string());
        self.entry.set_info("SVMETHOD", "JASMINE");
        self.entry.set_info("IDLIST", &self.ids);
        if s.allow_intrasample {
            self.entry.set_info("INTRASAMPLE_IDLIST", &self.intra_ids);
        }
        if let Some(kind) = kind {
            self.entry.fix_imprecision(kind)?;
        }
        // after the length has been put right from REF and ALT: AVG_LEN takes its sign
        self.set_averages(kind == Some("DEL"));
        if let Some(extended) = &self.extended {
            let after = self.inputs.widths[self.last + 1..].iter().sum();
            let vector = format!("{}{}", extended.vector, "0".repeat(after));
            self.entry.set_info("SUPP_VEC_EXT", &vector);
            self.entry.set_info("IDLIST_EXT", &extended.ids);
            self.entry
                .set_info("SUPP_EXT", &extended.support.to_string());
        }
        if let Some(calls) = self.calls {
            self.entry.set_info("VARCALLS", &calls.to_string());
        }
        if let Some(all) = &self.all_calls {
            self.entry.set_info("ALLVARS_EXT", &format!("{all})"));
        }
        if s.keep_var_ids {
            self.entry.cols[2] = self.original_id;
        }
        let mut cols = self.entry.cols;
        if s.genotypes {
            cols.truncate(8);
            if self.inputs.samples.iter().any(|&n| n > 0) {
                let after = self.inputs.samples[self.last + 1..].iter().sum();
                cols.push(genotype::FORMAT.into());
                cols.extend(self.genotypes);
                cols.extend(genotype::absent(after, s));
            }
        }
        Ok(cols.join("\t"))
    }
}
