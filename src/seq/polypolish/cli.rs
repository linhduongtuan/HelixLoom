//! `helixloom polypolish`: the command line. See `seq::polypolish` for the method and `docs/POLYPOLISH.md` for what is this program's own.
//!
//! The SAM files are read whole into memory, as are the reads of `run` and their alignments.
// ponytail: memory is about the size of the alignments; stream the files, or write them out and read them back, if a run outgrows it.

use super::filter::{judge, Hit, Line, Options as FilterOptions, Orientation, Report as Judging};
use super::map::all_places;
use super::pileup::FAIL_TAG;
use super::{apply, Pileup, Rules};
use crate::pipeline::steps::read_fasta;
use crate::seq::gfastats::cli::{can_be_put, put, same_file};
use crate::seq::gzip;
use crate::seq::minimap::Named;
use crate::seq::variants::reads::load_files;
use crate::seq::variants::sam::{self, parse_line, uses_target, Record, Sam, REVERSE, UNMAPPED};
use std::collections::HashMap;
use std::io::Write as _;

pub const USAGE: &str = "\
Usage: helixloom polypolish run ASSEMBLY -1 READS_1 -2 READS_2 [-s UNPAIRED]... [options] > polished.fasta
       helixloom polypolish map ASSEMBLY READS [-m N] [-o alignments.sam]
       helixloom polypolish filter --in1 A1.sam --in2 A2.sam --out1 F1.sam --out2 F2.sam [options]
       helixloom polypolish polish ASSEMBLY ALIGNMENTS.sam... [options] > polished.fasta

  Polish a draft assembly with short reads, after Polypolish (Wick and Holt, PLoS Comput Biol 2022; docs/POLYPOLISH.md). The reads are
  aligned to EVERY place of the draft where they fit, not only the best one, so that every copy of a repeat gets coverage; a base is
  changed only when the reads leave no doubt. Written from Polypolish's wiki and paper only: none of its source was read, it was not run,
  and what they leave open is this program's own (docs/POLYPOLISH.md). The answer is FASTA on standard output, `polypolish` added to
  each header.

  run       maps both read files, filters the pairs, and polishes, in one go (this program's own aligner: no other program is needed)
  map       every place of each read in the draft, as SAM (the best is the line of the read, the others are secondary, with no bases)
  filter    tags with ZP:Z:fail each alignment of a read with several that its mate does not fit (the insert size and the direction)
  polish    the votes of SAM files (from `map`, or from `bwa mem -a`: sort them by read name, `samtools sort -n -O sam`)

  -i, --fraction_invalid F   a text with fewer votes than F of the depth is invalid [0.2]
  -v, --fraction_valid F     a text with at least F of the depth is valid [0.5]
  -m, --max_errors N         an alignment with more mismatches and inserted and deleted bases than N is not used [10]
  -d, --min_depth N          the least depth and the least votes of a valid text [5]
      --careful              leave out every read that has more than one alignment
      --debug FILE           a table of every base of the draft: depth, votes, texts and what was done (run, polish)
      --orientation O        auto, fr, rf or ff: how the mates lie (filter, run) [auto]
      --low F, --high F      percentiles of the insert sizes that are usual (filter, run) [0.1, 99.9]
      --in1 --in2 --out1 --out2   the alignments of the first and of the second reads, and where the filtered ones go (filter)
  -1, -2, -s                 the first and the second reads of the pairs, and reads that are not in pairs (-s as often as needed) (run)
  -o, --output FILE          write the answer to FILE instead (never over a file that is read; put whole or not at all)
  -h, --help                 this text
";

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Command {
    Run,
    Polish,
    Filter,
    Map,
}

impl Command {
    fn name(self) -> &'static str {
        match self {
            Command::Run => "run",
            Command::Polish => "polish",
            Command::Filter => "filter",
            Command::Map => "map",
        }
    }
}

#[derive(Debug)]
pub(super) struct Args {
    command: Command,
    files: Vec<String>,
    first: Option<String>,
    second: Option<String>,
    unpaired: Vec<String>,
    /// `--in1`, `--in2`, `--out1`, `--out2`.
    sams: [Option<String>; 4],
    rules: Rules,
    filter: FilterOptions,
    debug: Option<String>,
    output: Option<String>,
}

fn number<T: std::str::FromStr>(flag: &str, value: &str) -> Result<T, String> {
    value
        .parse()
        .map_err(|_| format!("{flag} needs a whole number, not {value}."))
}

fn decimal(flag: &str, value: &str) -> Result<f64, String> {
    value
        .parse()
        .map_err(|_| format!("{flag} needs a number, not {value}."))
}

fn orientation(value: &str) -> Result<Option<Orientation>, String> {
    match value.to_ascii_lowercase().as_str() {
        "auto" => Ok(None),
        "fr" => Ok(Some(Orientation::Fr)),
        "rf" => Ok(Some(Orientation::Rf)),
        "ff" => Ok(Some(Orientation::Ff)),
        _ => Err(format!("--orientation is auto, fr, rf or ff, not {value}.")),
    }
}

fn command_of(word: &str) -> Result<Command, String> {
    match word {
        "run" => Ok(Command::Run),
        "polish" => Ok(Command::Polish),
        "filter" => Ok(Command::Filter),
        "map" => Ok(Command::Map),
        _ => Err(format!(
            "{word} is not a command of polypolish: run, map, filter or polish (`helixloom polypolish --help`)."
        )),
    }
}

pub(super) fn parse(args: &[String]) -> Result<Args, String> {
    let Some((word, rest)) = args.split_first() else {
        return Err("A command is needed for polypolish: run, map, filter or polish (`helixloom polypolish --help`).".into());
    };
    let command = command_of(word)?;
    let mut a = Args {
        command,
        files: Vec::new(),
        first: None,
        second: None,
        unpaired: Vec::new(),
        sams: [None, None, None, None],
        rules: Rules::default(),
        filter: FilterOptions::default(),
        debug: None,
        output: None,
    };
    use Command::{Filter, Map, Polish, Run};
    let mut rest = rest.iter();
    while let Some(arg) = rest.next() {
        let (flag, inline) = match arg.split_once('=') {
            Some((flag, value)) if flag.starts_with("--") => (flag, Some(value.to_string())),
            _ => (arg.as_str(), None),
        };
        let mut value = || {
            let found = inline.clone().or_else(|| rest.next().cloned());
            found.ok_or(format!("{flag} needs a value."))
        };
        let only = |commands: &[Command]| {
            if commands.contains(&command) {
                Ok(())
            } else {
                Err(format!(
                    "{flag} is not an option of `polypolish {}` (`helixloom polypolish --help`).",
                    command.name()
                ))
            }
        };
        match flag {
            "-i" | "--fraction_invalid" => {
                only(&[Run, Polish])?;
                a.rules.fraction_invalid = decimal(flag, &value()?)?;
            }
            "-v" | "--fraction_valid" => {
                only(&[Run, Polish])?;
                a.rules.fraction_valid = decimal(flag, &value()?)?;
            }
            "-m" | "--max_errors" => {
                only(&[Run, Polish, Map])?;
                a.rules.max_errors = number(flag, &value()?)?;
            }
            "-d" | "--min_depth" => {
                only(&[Run, Polish])?;
                a.rules.min_depth = number(flag, &value()?)?;
            }
            "--careful" => {
                only(&[Run, Polish])?;
                a.rules.careful = true;
            }
            "--debug" => {
                only(&[Run, Polish])?;
                a.debug = Some(value()?);
            }
            "--orientation" => {
                only(&[Run, Filter])?;
                a.filter.orientation = orientation(&value()?)?;
            }
            "--low" => {
                only(&[Run, Filter])?;
                a.filter.low = decimal(flag, &value()?)?;
            }
            "--high" => {
                only(&[Run, Filter])?;
                a.filter.high = decimal(flag, &value()?)?;
            }
            "--in1" | "--in2" | "--out1" | "--out2" => {
                only(&[Filter])?;
                let which = ["--in1", "--in2", "--out1", "--out2"]
                    .iter()
                    .position(|f| *f == flag);
                a.sams[which.unwrap_or(0)] = Some(value()?);
            }
            "-1" => {
                only(&[Run])?;
                a.first = Some(value()?);
            }
            "-2" => {
                only(&[Run])?;
                a.second = Some(value()?);
            }
            "-s" | "--unpaired" => {
                only(&[Run])?;
                a.unpaired.push(value()?);
            }
            "-o" | "--output" => {
                only(&[Run, Polish, Map])?;
                a.output = Some(value()?);
            }
            _ if !arg.starts_with('-') => a.files.push(arg.clone()),
            _ => {
                return Err(format!(
                    "{arg} is not an option here (`helixloom polypolish --help`)."
                ))
            }
        }
    }
    check(&a)?;
    Ok(a)
}

/// What each command needs, found out before any file is read.
fn check(a: &Args) -> Result<(), String> {
    if matches!(a.command, Command::Run | Command::Polish) {
        a.rules.check()?;
    }
    if matches!(a.command, Command::Run | Command::Filter) {
        a.filter.check()?;
    }
    match a.command {
        Command::Run => {
            if a.files.len() != 1 {
                return Err("run needs one ASSEMBLY (a FASTA file).".into());
            }
            match (&a.first, &a.second) {
                (Some(_), None) => return Err("-1 needs -2: the second reads of the pairs.".into()),
                (None, Some(_)) => return Err("-2 needs -1: the first reads of the pairs.".into()),
                (None, None) if a.unpaired.is_empty() => {
                    return Err("run needs reads: -1 READS_1 -2 READS_2 for pairs, and -s READS for reads that are not in pairs.".into())
                }
                _ => {}
            }
        }
        Command::Polish if a.files.len() < 2 => {
            return Err(
                "polish needs an ASSEMBLY (a FASTA file) and one or more SAM files of alignments."
                    .into(),
            )
        }
        Command::Map if a.files.len() != 2 => {
            return Err("map needs an ASSEMBLY (a FASTA file) and a file of READS.".into())
        }
        Command::Filter => {
            if !a.files.is_empty() {
                return Err(format!(
                    "{} is not wanted here: filter takes --in1, --in2, --out1 and --out2.",
                    a.files[0]
                ));
            }
            for (path, flag) in a.sams.iter().zip(["--in1", "--in2", "--out1", "--out2"]) {
                if path.is_none() {
                    return Err(format!("filter needs {flag}."));
                }
            }
        }
        _ => {}
    }
    Ok(())
}

/// Before any work: no output is a file that the run reads or another output, and each could be put.
fn guard(outputs: &[&str], inputs: &[&str]) -> Result<(), String> {
    for (i, out) in outputs.iter().enumerate() {
        if inputs.iter().any(|read| same_file(out, read)) {
            return Err(format!(
                "{out} is read by this run: it is not written over."
            ));
        }
        if outputs[..i].iter().any(|other| same_file(out, other)) {
            return Err(format!(
                "{out} is asked for twice: it is not written twice."
            ));
        }
        can_be_put(out)?;
    }
    Ok(())
}

fn text_of(path: &str) -> Result<String, String> {
    gzip::read_to_string(path).map_err(|e| format!("Could not read {path}: {e}"))
}

/// The alignments of a SAM text, in order; the header and empty lines are left out.
fn records_of(text: &str) -> impl Iterator<Item = Result<Record, String>> + '_ {
    text.lines()
        .enumerate()
        .map(|(i, line)| (i + 1, line.trim_end_matches('\r')))
        .filter(|(_, line)| !line.is_empty() && !line.starts_with('@'))
        .map(|(number, line)| parse_line(line, number))
}

/// The draft, a header and the bases of each; the first word of a header names a sequence.
fn draft_of(path: &str) -> Result<Vec<Named>, String> {
    let draft = read_fasta(&text_of(path)?);
    if draft.is_empty() || draft.iter().all(|d| d.1.is_empty()) {
        return Err(format!(
            "{path} holds no sequence (a FASTA file is needed)."
        ));
    }
    Ok(draft)
}

/// The sequences of the draft, named by the first word of the header, as the aligner and the SAM files name them.
fn contigs_of(draft: &[Named]) -> Vec<Named> {
    draft
        .iter()
        .map(|(header, bases)| {
            let name = header.split_whitespace().next().unwrap_or("");
            (name.to_string(), bases.clone())
        })
        .collect()
}

/// Where an alignment lies, with the numbers of the targets taken from `ids` in the order they come.
fn hit_of(r: &Record, ids: &mut HashMap<String, u32>) -> Option<Hit> {
    if r.flag & UNMAPPED != 0 {
        return None;
    }
    let name = r.target.as_ref()?;
    let next = ids.len() as u32;
    let target = *ids.entry(name.clone()).or_insert(next);
    let span: usize = r
        .cigar
        .iter()
        .filter(|c| uses_target(c.0))
        .map(|c| c.1)
        .sum();
    Some(Hit {
        target,
        reverse: r.flag & REVERSE != 0,
        start: r.pos,
        end: r.pos + span,
    })
}

fn lines_of<'a>(records: &'a [Record], ids: &mut HashMap<String, u32>) -> Vec<Line<'a>> {
    records
        .iter()
        .map(|r| Line {
            read: &r.name,
            hit: hit_of(r, ids),
        })
        .collect()
}

/// For each alignment of the two files whether it stays, and what the filter found.
fn judge_records(
    first: &[Record],
    second: &[Record],
    o: &FilterOptions,
) -> Result<(Vec<bool>, Vec<bool>, Judging), String> {
    let mut ids = HashMap::new();
    let (a, b) = (lines_of(first, &mut ids), lines_of(second, &mut ids));
    let judged = judge(&a, &b, o)?;
    Ok((judged.first, judged.second, judged.report))
}

fn said_filter(j: &Judging, alignments: usize) -> Vec<String> {
    let mut out = vec![format!(
        "{} reads in the first file and {} in the second; {} pairs found by {}.",
        j.reads_first,
        j.reads_second,
        j.pairs,
        match j.naming {
            super::filter::Naming::Equal => "the same name",
            super::filter::Naming::Slash => "names ending in /1 and /2",
            super::filter::Naming::Dot => "names ending in .1 and .2",
        }
    )];
    if j.pairs * 2 < j.reads_first {
        out.push(format!(
            "warning: only {} of the {} reads of the first file have a mate in the second: the files may not be of one run of reads.",
            j.pairs, j.reads_first
        ));
    }
    out.push(match (j.range, j.orientation) {
        (Some((low, high)), Some(o)) => format!(
            "Usual insert size {low} to {high} bases, {o:?} direction, from {} pairs with one alignment each.",
            j.measured
        ),
        (None, Some(o)) => format!(
            "No pair with one alignment for each read lies as {o:?}: no insert size was measured, and no alignment is taken away."
        ),
        _ => "No pair has one alignment for each read: no insert size was measured, and no alignment is taken away.".into(),
    });
    out.push(format!(
        "{} of {alignments} alignments marked {FAIL_TAG}.",
        j.failed
    ));
    out
}

/// The text of a SAM file with the tag on the lines that do not stay.
fn tagged(text: &str, stays: &[bool]) -> String {
    let mut out = String::with_capacity(text.len() + 16 * stays.iter().filter(|s| !**s).count());
    let mut next = 0;
    for line in text.lines() {
        let line = line.trim_end_matches('\r');
        out.push_str(line);
        if !line.is_empty() && !line.starts_with('@') {
            if !stays[next] {
                out.push('\t');
                out.push_str(FAIL_TAG);
            }
            next += 1;
        }
        out.push('\n');
    }
    out
}

fn filter_files(a: &Args) -> Result<Vec<String>, String> {
    let [Some(in1), Some(in2), Some(out1), Some(out2)] = &a.sams else {
        return Err("filter needs --in1, --in2, --out1 and --out2.".into());
    };
    guard(&[out1, out2], &[in1, in2])?;
    let (text1, text2) = (text_of(in1)?, text_of(in2)?);
    let parse = |text: &str, path: &str| -> Result<Vec<Record>, String> {
        records_of(text)
            .collect::<Result<_, _>>()
            .map_err(|e| format!("{path}: {e}"))
    };
    let (first, second) = (parse(&text1, in1)?, parse(&text2, in2)?);
    let (stays1, stays2, report) = judge_records(&first, &second, &a.filter)?;
    put(&[
        (out1.as_str(), tagged(&text1, &stays1).into_bytes()),
        (out2.as_str(), tagged(&text2, &stays2).into_bytes()),
    ])?;
    Ok(said_filter(&report, first.len() + second.len()))
}

fn fasta(contigs: &[Named]) -> String {
    let mut out = String::new();
    for (header, bases) in contigs {
        out.push('>');
        out.push_str(header);
        out.push('\n');
        for line in bases.chunks(80) {
            out.push_str(&String::from_utf8_lossy(line));
            out.push('\n');
        }
    }
    out
}

/// The answer to standard output or, with the debug table, to files put whole or not at all.
fn deliver(
    output: &Option<String>,
    debug: &Option<String>,
    text: String,
    table: Vec<u8>,
) -> Result<(), String> {
    let mut files: Vec<(&str, Vec<u8>)> = Vec::new();
    if let Some(path) = debug {
        files.push((path.as_str(), table));
    }
    let to_stdout = match output {
        Some(path) => {
            files.push((path.as_str(), text.into_bytes()));
            None
        }
        None => Some(text),
    };
    if !files.is_empty() {
        put(&files)?;
    }
    match to_stdout {
        Some(text) => std::io::stdout()
            .lock()
            .write_all(text.as_bytes())
            .map_err(|e| format!("Could not write the answer: {e}")),
        None => Ok(()),
    }
}

fn said_polish(pile: &super::Report, rules: &Rules, changed: usize) -> Vec<String> {
    vec![
        format!(
            "{} lines read: {} reads with {} alignments used. Left out: {} unmapped, {} marked {FAIL_TAG}, {} not end to end, {} with more than {} errors, {} of reads with several alignments (--careful).",
            pile.lines, pile.reads, pile.alignments, pile.unmapped, pile.filtered, pile.not_end_to_end, pile.too_many_errors, rules.max_errors, pile.careful_left_out
        ),
        format!(
            "Bases left as they are: {} (the reads agree), {} with a depth under {}, {} where no text is valid, {} where two or more are, {} where one is neither valid nor invalid.",
            pile.kept, pile.low_depth, rules.min_depth, pile.nothing, pile.multiple, pile.too_close
        ),
        format!(
            "{changed} bases changed ({} substitutions, {} insertions, {} deletions).",
            pile.substitutions, pile.insertions, pile.deletions
        ),
    ]
}

/// The polished draft: the votes in `pile`, put on the draft with the headers of `draft`.
fn finish(a: &Args, draft: &[Named], pile: &Pileup) -> Result<Vec<String>, String> {
    let mut table = Vec::new();
    let (changes, report) = pile.decide(
        a.debug
            .as_ref()
            .map(|_| &mut table as &mut dyn std::io::Write),
    )?;
    let polished: Vec<Named> = draft
        .iter()
        .zip(&changes)
        .map(|((header, bases), changes)| (format!("{header} polypolish"), apply(bases, changes)))
        .collect();
    let changed = changes.iter().map(Vec::len).sum();
    deliver(&a.output, &a.debug, fasta(&polished), table)?;
    Ok(said_polish(&report, &a.rules, changed))
}

fn polish_files(a: &Args) -> Result<Vec<String>, String> {
    let (assembly, sams) = a.files.split_first().ok_or("polish needs an ASSEMBLY.")?;
    let outputs: Vec<&str> = [&a.output, &a.debug]
        .into_iter()
        .flatten()
        .map(String::as_str)
        .collect();
    let inputs: Vec<&str> = a.files.iter().map(String::as_str).collect();
    guard(&outputs, &inputs)?;
    let draft = draft_of(assembly)?;
    let mut pile = Pileup::new(&draft, a.rules.clone())?;
    for path in sams {
        let text = text_of(path)?;
        pile.add(records_of(&text))
            .map_err(|e| format!("{path}: {e}"))?;
    }
    finish(a, &draft, &pile)
}

fn map_reads(a: &Args) -> Result<Vec<String>, String> {
    let [assembly, reads] = &a.files[..] else {
        return Err("map needs an ASSEMBLY and a file of READS.".into());
    };
    let outputs: Vec<&str> = a.output.iter().map(String::as_str).collect();
    guard(&outputs, &[assembly, reads])?;
    let contigs = contigs_of(&draft_of(assembly)?);
    let reads = load_files(&[reads])?;
    let sam = all_places(&contigs, &reads, a.rules.max_errors)?;
    let mapped = sam
        .records
        .iter()
        .filter(|r| r.flag & UNMAPPED == 0)
        .count();
    let said = format!(
        "{} reads: {} lines of alignments, {} lines of reads that lie nowhere.",
        reads.len(),
        mapped,
        sam.records.len() - mapped
    );
    deliver(&a.output, &None, sam::write(&sam), Vec::new())?;
    Ok(vec![said])
}

/// The alignments of a file of reads to the draft, with the filter's tag put on those that do not stay.
fn mapped(contigs: &[Named], path: &str, max_errors: usize) -> Result<Sam, String> {
    let reads = load_files(&[path])?;
    all_places(contigs, &reads, max_errors).map_err(|e| format!("{path}: {e}"))
}

fn run_all(a: &Args) -> Result<Vec<String>, String> {
    let assembly = &a.files[0];
    let outputs: Vec<&str> = [&a.output, &a.debug]
        .into_iter()
        .flatten()
        .map(String::as_str)
        .collect();
    let inputs: Vec<&str> = std::iter::once(assembly)
        .chain(&a.first)
        .chain(&a.second)
        .chain(&a.unpaired)
        .map(String::as_str)
        .collect();
    guard(&outputs, &inputs)?;
    let draft = draft_of(assembly)?;
    let mut pile = Pileup::new(&draft, a.rules.clone())?;
    let contigs = contigs_of(&draft);
    let mut said = Vec::new();
    if let (Some(one), Some(two)) = (&a.first, &a.second) {
        let (mut x, mut y) = (
            mapped(&contigs, one, a.rules.max_errors)?,
            mapped(&contigs, two, a.rules.max_errors)?,
        );
        let (stays_x, stays_y, report) = judge_records(&x.records, &y.records, &a.filter)?;
        said.extend(said_filter(&report, x.records.len() + y.records.len()));
        for (sam, stays) in [(&mut x, stays_x), (&mut y, stays_y)] {
            for (record, stays) in sam.records.iter_mut().zip(stays) {
                if !stays {
                    record.tags.push(FAIL_TAG.to_string());
                }
            }
            pile.add(std::mem::take(&mut sam.records).into_iter().map(Ok))?;
        }
    }
    for path in &a.unpaired {
        let sam = mapped(&contigs, path, a.rules.max_errors)?;
        pile.add(sam.records.into_iter().map(Ok))?;
    }
    said.extend(finish(a, &draft, &pile)?);
    Ok(said)
}

fn execute(a: &Args) -> Result<Vec<String>, String> {
    match a.command {
        Command::Run => run_all(a),
        Command::Polish => polish_files(a),
        Command::Filter => filter_files(a),
        Command::Map => map_reads(a),
    }
}

/// What the run says; the answer is on standard output or in the file of `-o`. (`run` does the two steps apart, for its exit codes.)
#[cfg(test)]
pub fn run_inner(args: &[String]) -> Result<Vec<String>, String> {
    execute(&parse(args)?)
}

pub fn run(args: &[String]) -> i32 {
    if args.is_empty() || args.iter().any(|a| a == "-h" || a == "--help") {
        print!("{USAGE}");
        return 0;
    }
    let parsed = match parse(args) {
        Ok(parsed) => parsed,
        Err(e) => {
            eprintln!("error: {e}\nTry `helixloom polypolish --help`.");
            return 2;
        }
    };
    match execute(&parsed) {
        Ok(lines) => {
            for line in lines {
                eprintln!("{line}");
            }
            0
        }
        Err(e) => {
            eprintln!("error: {e}");
            1
        }
    }
}
