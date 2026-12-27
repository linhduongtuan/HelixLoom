//! Structural variants of several VCF files (of several samples, or of several callers) merged into one, after Jasmine (Kirsche et al.,
//! Nature Methods 2023; MIT, whose source was read for the rules). Each record is a point (its start and its length, or the two ends of
//! a translocation) among the records of its chromosome, type and strands. The pairs near enough are taken from the nearest one on, and
//! the sets of the two are joined unless an input would then be in a set twice. A set is written as the line of its first record, with
//! where its records are on average and which inputs have it; the sets come in the order of their last records. Nothing here has been
//! compared with a run of Jasmine itself.
//!
//! As Jasmine does it, although it may surprise: the least distance wins over a smaller `--max-dist`; the strands of a breakend that
//! has no STRANDS are read from its brackets in a way that is not that of the VCF standard; a record of a caller that writes no STRANDS
//! is not merged with one that does unless `--ignore-strand`; and with `--ignore-merged-inputs` neither `IS_SPECIFIC` nor the `_EXT`
//! values of a set are brought up to date (the line keeps those of its first record).
//!
//! Where this is not as Jasmine 1.1.5 does it:
//! - `--use-edit-dist` takes 1 less the distance over the longer length (Jasmine takes the distance itself, so that equal sequences
//!   score 0), letters of either case being the same; a pair too long to compare is refused.
//! - `--clique-merging` judges each pair by its own two distances (Jasmine reads those of two other records).
//! - An input that was merged before takes as many places in SUPP_VEC_EXT as its own vectors are long (Jasmine always takes one).
//! - The variances are worked out without overflow, and the AVG_LEN of an earlier merge is used without its sign.
//! - AVG_LEN is the mean of the lengths without their signs, with the sign of the line that is written: some callers write the length
//!   of a deletion without one (`helixloom severus` among them), and the signed mean of such a set is near nought.
//! - With `--ignore-type` or `--ignore-strand`, END and SVLEN of a line follow the type its record had. With `--normalize-type`, OT of a
//!   genotype is still that type; a colon in it is written as `_`, since it would split the column.
//! - `--k-jaccard` from 17 to 31 compares words of that length (Jasmine's whole numbers of 32 bits leave 1 to 15 bases of them).
//! - A breakend written from its other end is turned round before it is averaged also when both ends are on one chromosome.
//! - VARCALLS counts the SUPP of a record that has SUPP and no VARCALLS (Jasmine stops).
//! - A DEL, DUP or INV with no sequence, SVLEN or END is an error (Jasmine does not come to an end).
//! - With `--min-overlap` 0, inversions and duplications need not overlap; records at one point are tested like any others.
//! - CONSENSUS is the sequence when it is made of bases (Jasmine never takes it).
//! - Brackets are read for the other chromosome and end before ALT is replaced by a symbol, and an ALT with brackets and no SVTYPE is
//!   a breakend (Jasmine makes it an insertion and the other end is lost).
//! - IMPRECISE is found wherever it stands in INFO, and an INFO of `.` is not kept before what is added.
//! - With `--normalize-type` a record that is none of the five types keeps its own; SUPP is declared a number even when the first
//!   input has no record; `--output-genotypes` writes no FORMAT column when no input has samples.
//! - All pairs near enough in a group are held at once, and more than 50 million are refused (Jasmine finds them as it goes). Their number
//!   grows with the square of the samples that share a variant, so that a cohort of some hundreds of samples can come to it.
//! - Not built: Iris, the IGV screenshots, `dup_to_ins`, splitting, the preprocessing and postprocessing steps run on their own, and
//!   numbers with suffixes (`10k`). Positions and lengths past 10^11 are refused.

pub mod cli;
mod cluster;
mod entry;
mod genotype;
mod merged;
mod record;
mod similar;

use crate::seq::par::par_queue;
use entry::Entry;
use merged::{Inputs, Merged};
use record::{Group, Record};
use std::collections::{BTreeMap, HashMap};

/// The most places one input may take in SUPP_VEC_EXT: it is written out for every record.
const MOST_PLACES: usize = 100_000;

/// What may be set. The defaults are Jasmine's.
pub struct Settings {
    /// the distance when it does not go by length; when given, also the most that a length may give
    pub max_dist: Option<i64>,
    /// the share of the length that is the distance
    pub max_dist_linear: f64,
    /// the least distance that a length may give; -1 for none
    pub min_dist: i64,
    pub nonlinear_dist: bool,
    /// the power of the distance: 1 for Manhattan, 2 for Euclidean
    pub norm: u32,
    pub min_seq_id: f64,
    pub k: usize,
    pub use_edit_dist: bool,
    pub min_overlap: f64,
    pub ignore_strand: bool,
    pub ignore_type: bool,
    pub normalize_type: bool,
    pub use_end: bool,
    pub leave_breakpoints: bool,
    pub min_support: usize,
    pub require_first_sample: bool,
    pub keep_var_ids: bool,
    pub allow_intrasample: bool,
    pub centroid: bool,
    pub clique: bool,
    pub non_mutual: bool,
    pub ignore_merged_inputs: bool,
    /// a distance for each input, in their order
    pub sample_dists: Vec<i64>,
    /// other names of chromosomes, each with the name it is given
    pub names: BTreeMap<String, String>,
    pub genotypes: bool,
    pub default_zero_genotype: bool,
    pub mark_specific: bool,
    pub spec_reads: i64,
    pub spec_len: i64,
}

impl Default for Settings {
    fn default() -> Settings {
        Settings {
            max_dist: None,
            max_dist_linear: 0.5,
            min_dist: 100,
            nonlinear_dist: false,
            norm: 2,
            min_seq_id: 0.0,
            k: 9,
            use_edit_dist: false,
            min_overlap: 0.0,
            ignore_strand: false,
            ignore_type: false,
            normalize_type: false,
            use_end: false,
            leave_breakpoints: false,
            min_support: 1,
            require_first_sample: false,
            keep_var_ids: false,
            allow_intrasample: false,
            centroid: false,
            clique: false,
            non_mutual: false,
            ignore_merged_inputs: false,
            sample_dists: Vec::new(),
            names: BTreeMap::new(),
            genotypes: false,
            default_zero_genotype: false,
            mark_specific: false,
            spec_reads: 10,
            spec_len: 30,
        }
    }
}

/// A VCF file: its name, for messages, and its text.
pub struct Input {
    pub name: String,
    pub text: String,
}

/// The records of all inputs in their order, the places of those of each group, and the places each input takes in SUPP_VEC_EXT.
#[derive(Default)]
struct Loaded<'a> {
    records: Vec<Record<'a>>,
    groups: BTreeMap<Group, Vec<usize>>,
    widths: Vec<usize>,
}

/// An ID that an earlier record of the same file has is renamed `ID_duplicate1`, `ID_duplicate2`, ...: `taken` holds every ID given
/// out, with the number to try next for another of it.
fn unique(taken: &mut HashMap<String, usize>, id: &str) -> Option<String> {
    let Some(&first) = taken.get(id) else {
        taken.insert(id.to_string(), 1);
        return None;
    };
    let mut n = first;
    let new = loop {
        let new = format!("{id}_duplicate{n}");
        n += 1;
        if !taken.contains_key(&new) {
            break new;
        }
    };
    taken.insert(id.to_string(), n);
    taken.insert(new.clone(), 1);
    Some(new)
}

/// The places an input takes in SUPP_VEC_EXT, as its first record says.
fn width(entry: &Entry) -> Result<usize, String> {
    let vector = ["SUPP_VEC_EXT", "SUPP_VEC"]
        .iter()
        .find_map(|k| entry.filled(k));
    let width = vector.map_or(1, str::len);
    if width > MOST_PLACES {
        return Err(format!(
            "its vector of samples is longer than {MOST_PLACES}"
        ));
    }
    Ok(width)
}

fn at(input: &Input, line: usize, what: String) -> String {
    format!("{}, line {line}: {what}", input.name)
}

/// Reads one input. The number of records renamed for a repeated ID is given back.
fn read<'a>(
    input: &'a Input,
    file: usize,
    s: &Settings,
    all: &mut Loaded<'a>,
) -> Result<usize, String> {
    let mut taken = HashMap::new();
    let mut renamed = 0;
    let mut places = None;
    for (number, line) in input.text.lines().enumerate() {
        let number = number + 1;
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let entry = Entry::parse(line, s).map_err(|e| at(input, number, e))?;
        if places.is_none() {
            places = Some(width(&entry).map_err(|e| at(input, number, e))?);
        }
        let new = unique(&mut taken, &entry.cols[2]);
        renamed += usize::from(new.is_some());
        let id = new.as_deref().unwrap_or(&entry.cols[2]);
        let (group, record) =
            Record::new(&entry, (file, number, line), id, s).map_err(|e| at(input, number, e))?;
        all.groups.entry(group).or_default().push(all.records.len());
        all.records.push(record);
    }
    all.widths.push(places.unwrap_or(1));
    Ok(renamed)
}

/// The header of the first input, with the INFO lines of what is added.
fn header(inputs: &[Input], names: &[Vec<&str>], s: &Settings) -> Vec<String> {
    let mut lines: Vec<String> = inputs[0]
        .text
        .lines()
        .filter(|l| l.starts_with('#'))
        .map(str::to_string)
        .collect();
    if s.mark_specific {
        merged::add_info(&mut lines, &merged::SPECIFIC);
    }
    merged::add_info(&mut lines, &merged::INFO);
    if s.allow_intrasample {
        merged::add_info(&mut lines, &merged::INTRASAMPLE);
    }
    if s.genotypes {
        genotype::header(&mut lines, names);
    }
    lines
}

/// The line of one set of records.
fn line_of(
    set: &[usize],
    all: &[Record],
    inputs: &[Input],
    of: &Inputs,
    s: &Settings,
) -> Result<String, String> {
    let entry = |record: &Record| {
        // read again as it was the first time
        let entry = Entry::parse(record.line, s);
        entry.map_err(|e| at(&inputs[record.file], record.number, e))
    };
    let first = &all[set[0]];
    let wrong = |record: &Record, e| at(&inputs[record.file], record.number, e);
    let mut merged = Merged::new(entry(first)?, first, of, s).map_err(|e| wrong(first, e))?;
    for &i in &set[1..] {
        let record = &all[i];
        merged
            .add(&entry(record)?, record)
            .map_err(|e| wrong(record, e))?;
    }
    merged.line().map_err(|e| wrong(first, e))
}

/// The sets of all groups, the groups done side by side.
fn sets_of(all: &Loaded, s: &Settings) -> Result<Vec<Vec<usize>>, String> {
    let groups: Vec<(&Group, &Vec<usize>)> = all.groups.iter().collect();
    let found = par_queue(&groups, |(group, places)| {
        cluster::cluster(&all.records, places, s)
            .map_err(|e| format!("Among the records of {}: {e}", group.0))
    });
    let mut sets = Vec::new();
    for group in found {
        sets.extend(group?);
    }
    Ok(sets)
}

/// The merged VCF, and what to say of the run.
pub fn merge(inputs: &[Input], s: &Settings) -> Result<(String, Vec<String>), String> {
    if inputs.is_empty() {
        return Err("Name the VCF files to merge.".into());
    }
    let mut said = Vec::new();
    let mut all = Loaded::default();
    for (file, input) in inputs.iter().enumerate() {
        let before = all.records.len();
        let renamed = read(input, file, s, &mut all)?;
        let n = all.records.len() - before;
        said.push(format!("{} has {n} variants.", input.name));
        if renamed > 0 {
            said.push(format!(
                "Warning: {renamed} records of {} have an ID that an earlier one has; they are called ID_duplicate1, ID_duplicate2, ...",
                input.name
            ));
        }
    }
    let mut sets = sets_of(&all, s)?;
    let several = sets.iter().filter(|set| set.len() > 1).count();
    // each set is in the order of the inputs: so its inputs are counted, its first record is the one of the lowest input, and the
    // sets are written in the order of their last records
    sets.retain(|set| {
        let mut inputs: Vec<usize> = set.iter().map(|&i| all.records[i].file).collect();
        inputs.dedup();
        inputs.len() >= s.min_support && (!s.require_first_sample || inputs[0] == 0)
    });
    sets.sort_unstable_by_key(|set| set.last().copied());

    let names: Vec<Vec<&str>> = inputs.iter().map(|i| genotype::samples(&i.text)).collect();
    let of = Inputs {
        widths: all.widths.clone(),
        samples: names.iter().map(Vec::len).collect(),
    };
    if s.genotypes && of.samples.iter().all(|&n| n == 0) {
        said.push("No input has a sample column: there are no genotypes to write.".into());
    }
    let mut out = String::new();
    for line in header(inputs, &names, s) {
        out.push_str(&line);
        out.push('\n');
    }
    for set in &sets {
        out.push_str(&line_of(set, &all.records, inputs, &of, s)?);
        out.push('\n');
    }
    said.push(format!("Number of sets with multiple variants: {several}"));
    said.push(format!("Merged variants written: {}", sets.len()));
    Ok((out, said))
}

#[cfg(test)]
mod tests;
