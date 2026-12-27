//! `helixloom squint`: squint's own command line, after a check that no output is a file it reads. After an alignment written
//! as FASTA it says which sequences no longer hold the letters they came with (squint's codon mode changes them).

use std::collections::HashMap;
use std::path::{Path, PathBuf};

use ::squint::alphabet::parse_sequences_str;

use crate::seq::gfastats::cli::{can_be_put, same_file};

/// The flags of squint's command line whose value is a file it writes.
const OUTPUTS: [&str; 17] = [
    "-o",
    "--output",
    "--out",
    "--hnex",
    "--hdb",
    "-j",
    "--json",
    "--jsonl",
    "--anc-fasta",
    "--anc-profiles",
    "--anc-json",
    "--profiles",
    "--tsv",
    "--extract-orf",
    "--out-patched",
    "--out-bubbles",
    "--out-frameshifts",
];

/// The words of the command line that name an output, and all the others (the flags of the outputs left out).
fn outputs_and_others(args: &[String]) -> (Vec<&str>, Vec<&str>) {
    let (mut outputs, mut others) = (Vec::new(), Vec::new());
    let mut words = args.iter();
    while let Some(word) = words.next() {
        if OUTPUTS.contains(&word.as_str()) {
            outputs.extend(words.next().map(String::as_str));
        } else {
            others.push(word.as_str());
        }
    }
    (outputs, others)
}

/// The files that a manifest lists, which `index`, `search` and `fingerprint` read: a path to a line, or
/// `gene<TAB>path[<TAB>taxon]`, from the manifest's folder. A file that starts as sequences do is none.
fn listed_in(path: &str) -> Vec<PathBuf> {
    let Ok(text) = std::fs::read_to_string(path) else {
        return Vec::new();
    };
    let start = text.trim_start();
    if start.starts_with('>') || start.starts_with("#NEXUS") || start.starts_with("#nexus") {
        return Vec::new();
    }
    let folder = Path::new(path).parent().unwrap_or(Path::new("."));
    text.lines()
        .map(str::trim)
        .filter(|l| !l.is_empty() && !l.starts_with('#'))
        .filter_map(|l| {
            let mut cells = l.split('\t');
            let first = cells.next()?;
            Some(folder.join(cells.next().unwrap_or(first)))
        })
        .collect()
}

/// One file under two names by a hard link. Squint writes into a file, it does not replace it, so that the other name would be
/// written over too.
#[cfg(unix)]
fn hard_linked(a: &str, b: &str) -> bool {
    use std::os::unix::fs::MetadataExt;
    matches!(
        (std::fs::metadata(a), std::fs::metadata(b)),
        (Ok(x), Ok(y)) if x.dev() == y.dev() && x.ino() == y.ino()
    )
}

#[cfg(not(unix))]
fn hard_linked(_: &str, _: &str) -> bool {
    false
}

fn one_file(a: &str, b: &str) -> bool {
    same_file(a, b) || hard_linked(a, b)
}

/// No output is another word of the command line that names a file (so: nothing squint reads), no two outputs are one file,
/// and every output is a place a file can go.
fn outputs_are_safe(args: &[String]) -> Result<(), String> {
    let (outputs, others) = outputs_and_others(args);
    let mut read: Vec<String> = Vec::new();
    for word in others {
        read.extend(
            listed_in(word)
                .iter()
                .map(|p| p.to_string_lossy().into_owned()),
        );
        read.push(word.to_string());
    }
    for (i, out) in outputs.iter().enumerate() {
        can_be_put(out)?;
        if let Some(input) = read
            .iter()
            .find(|w| Path::new(w).is_file() && one_file(w, out))
        {
            return Err(format!(
                "{input} is read by this run: it is not written over."
            ));
        }
        if outputs[..i].iter().any(|o| one_file(o, out)) {
            return Err(format!("{out} is named for two answers."));
        }
    }
    Ok(())
}

/// The words squint takes as a command of their own; without one of them it aligns.
const COMMANDS: [&str; 7] = [
    "index",
    "search",
    "fingerprint",
    "ancestors",
    "convert",
    "subset",
    "inspect",
];

/// The endings by which squint writes something other than FASTA to `-o`.
const NOT_FASTA: [&str; 8] = [
    ".hnex", ".snex", ".nex", ".nexus", ".hdb", ".sdb", ".sqlite", ".db",
];

/// The names and the letters (upper case; no gaps, stops or other marks) of the sequences of a text, as squint reads it.
fn letters_of(text: &str) -> Vec<(String, Vec<u8>)> {
    parse_sequences_str(text)
        .0
        .into_iter()
        .map(|r| {
            let letters = r.raw_bytes.into_iter().filter(u8::is_ascii_alphabetic);
            // a NEXUS name may hold blanks, and a FASTA answer is read up to the first one
            let name = r.id.split_whitespace().next().unwrap_or_default();
            (
                name.to_string(),
                letters.map(|b| b.to_ascii_uppercase()).collect(),
            )
        })
        .collect()
}

/// After a run that aligned and wrote FASTA: the names whose letters in the answer are not the ones they came with.
pub(super) fn changed_in_answer(args: &[String]) -> Vec<String> {
    let aligned = args
        .first()
        .is_some_and(|w| !COMMANDS.contains(&w.as_str()));
    let answer = args
        .windows(2)
        .find(|w| w[0] == "-o" || w[0] == "--output")
        .map(|w| &w[1])
        .filter(|out| {
            let low = out.to_ascii_lowercase();
            aligned && !NOT_FASTA.iter().any(|end| low.ends_with(end))
        })
        .and_then(|out| std::fs::read_to_string(out).ok());
    let Some(answer) = answer else {
        return Vec::new();
    };
    let mut held: HashMap<(String, Vec<u8>), usize> = HashMap::new();
    for record in letters_of(&answer) {
        *held.entry(record).or_default() += 1;
    }
    // every file that is read: the sequences (a tree file holds none)
    outputs_and_others(args)
        .1
        .into_iter()
        .filter_map(|w| std::fs::read_to_string(w).ok())
        .flat_map(|text| letters_of(&text))
        .filter_map(|record| match held.get_mut(&record) {
            Some(n) if *n > 0 => {
                *n -= 1;
                None
            }
            _ => Some(record.0),
        })
        .collect()
}

/// `helixloom squint ...`: squint's own command line. It ends the program with status 1 on an argument or a file it cannot
/// use, as the original does.
pub fn run(args: &[String]) -> i32 {
    if let Err(why) = outputs_are_safe(args) {
        eprintln!("error: {why}");
        return 1;
    }
    let mut all = vec!["squint".to_string()];
    all.extend_from_slice(args);
    if let Err(why) = super::on_a_deep_stack(|| ::squint::cli::run(all)) {
        eprintln!("error: {why}");
        return 1;
    }
    let changed = changed_in_answer(args);
    if !changed.is_empty() {
        let first = changed.iter().take(3).cloned().collect::<Vec<_>>();
        eprintln!(
            "warning: {} of the sequences do not hold, in the alignment written, the letters they came with ({}). Squint's \
             codon mode, which it picks itself for coding DNA, repairs frameshifts and leaves out stops and bases after the \
             last whole codon; --mode dna keeps every letter.",
            changed.len(),
            first.join(", ")
        );
    }
    0
}
