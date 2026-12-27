//! `helixloom wfa`: the exact alignment of each query with each reference sequence, as PAF.

use super::{align, Alignment, Limits, Penalties, MAX_PENALTY};
use crate::seq::dna::revcom;
use crate::seq::gfastats::cli::{can_be_put, put, same_file};
use crate::seq::variants::reads::{load_files, Read};
use std::collections::HashSet;
use std::io::Write as _;

pub const USAGE: &str = "\
Usage: helixloom wfa [options] REFERENCE QUERIES > alignments.paf

  Align every sequence of QUERIES from end to end with every sequence of REFERENCE, and write the alignment that costs least, by the
  wavefront algorithm of WFA and BiWFA (Marco-Sola et al., Bioinformatics 2021 and 2023; docs/WFA.md), after the MIT library WFA2-lib
  and written anew, never compared with a run of it. REFERENCE and QUERIES are FASTA or FASTQ files, packed with gzip or not. A match
  costs nothing, a mismatch -B, a gap of L bases -O + L x -E. This is exact alignment of whole sequences with whole sequences: to find
  where a read belongs on a longer reference use `helixloom map`. Time grows with the square of the cost.

  The answer is PAF, a line for each pair, with NM:i: (differing and unpaired bases), AS:i: (minus the cost) and cg:Z: (the CIGAR, with
  = for a match, X a mismatch, I a base of the query alone, D one of the reference alone).

  -B N             the cost of a mismatch, 1 to 1000 [4]
  -O N             the cost of opening a gap, 0 to 1000 [6]
  -E N             the cost of each base of a gap, the first too, 1 to 1000 [2]
  --both-strands   align the reverse complement of each query too and write the cheaper of the two (strand -)
  --max-cost N     give up a pair whose alignment would cost more [200000]
  -o FILE          write here and not to the standard output
  -h, --help       this text

  Exit status 0: every pair is written. 2: some pair was given up (said on the standard error; the others are written). 1: an error.
";

struct Args {
    reference: String,
    queries: String,
    penalties: Penalties,
    limits: Limits,
    both_strands: bool,
    out: Option<String>,
}

fn parse(args: &[String]) -> Result<Args, String> {
    let mut penalties = Penalties::default();
    let mut limits = Limits::default();
    let (mut both_strands, mut out) = (false, None);
    let mut files = Vec::new();
    let mut rest = args.iter();
    while let Some(arg) = rest.next() {
        let mut value = || {
            let next = rest.next().cloned();
            next.ok_or(format!("{arg} needs a value."))
        };
        let number = |text: String, least: u32, most: u32| {
            let n = text.parse().ok().filter(|n| (least..=most).contains(n));
            n.ok_or(format!(
                "{arg} is a whole number from {least} to {most}, not {text}."
            ))
        };
        match arg.as_str() {
            "-B" => penalties.mismatch = number(value()?, 1, MAX_PENALTY)?,
            "-O" => penalties.gap_open = number(value()?, 0, MAX_PENALTY)?,
            "-E" => penalties.gap_extend = number(value()?, 1, MAX_PENALTY)?,
            "--max-cost" => limits.max_cost = number(value()?, 0, 100_000_000)? as usize,
            "--both-strands" => both_strands = true,
            "-o" => out = Some(value()?),
            flag if flag.starts_with('-') && flag.len() > 1 => {
                return Err(format!("{flag} is not an option (`helixloom wfa --help`)."))
            }
            file => files.push(file.to_string()),
        }
    }
    let [reference, queries]: [String; 2] = files.try_into().map_err(|_| {
        "Name two files, the reference and the queries (`helixloom wfa --help`).".to_string()
    })?;
    Ok(Args {
        reference,
        queries,
        penalties,
        limits,
        both_strands,
        out,
    })
}

/// The sequences of a file, each with bases and letters only.
fn load(path: &str) -> Result<Vec<Read>, String> {
    let reads = load_files(&[path])?;
    for read in &reads {
        let name = &read.name;
        if read.seq.is_empty() {
            return Err(format!("{name} in {path} has no bases."));
        }
        if let Some(&odd) = read.seq.iter().find(|b| !b.is_ascii_alphabetic()) {
            return Err(format!(
                "{name} in {path} holds {:?}, which is no letter (an aligned file? take its gaps out).",
                char::from(odd)
            ));
        }
    }
    Ok(reads)
}

/// Whether the reverse complement of the query looks more like the reference than the query does, by the 15-mers they share (those that
/// begin with AC: one in sixteen, wherever they lie). It decides only which strand is aligned first.
fn turned_first(reference: &[u8], query: &[u8], turned: &[u8]) -> bool {
    let sampled = |seq| <[u8]>::windows(seq, 15).filter(|w| w.starts_with(b"AC"));
    let there: HashSet<&[u8]> = sampled(reference).collect();
    let shared = |seq| sampled(seq).filter(|w| there.contains(w)).count();
    shared(turned) > shared(query)
}

/// The cheaper alignment of the two strands and whether it is that of the reverse complement. The likelier strand goes first, so that
/// the other need only be followed until it costs as much.
fn either_strand(
    reference: &[u8],
    query: &[u8],
    penalties: &Penalties,
    limits: &Limits,
) -> Result<(Alignment, bool), String> {
    let turned = revcom(query);
    let reverse = turned_first(reference, query, &turned);
    let strands = match reverse {
        true => [(turned.as_slice(), true), (query, false)],
        false => [(query, false), (turned.as_slice(), true)],
    };
    let first = align(reference, strands[0].0, penalties, limits);
    let mut bound = *limits;
    if let Ok(found) = &first {
        match found.cost.checked_sub(1) {
            Some(less) => bound.max_cost = less,
            None => return first.map(|found| (found, strands[0].1)),
        }
    }
    match (align(reference, strands[1].0, penalties, &bound), first) {
        (Ok(better), _) => Ok((better, strands[1].1)),
        (Err(_), Ok(found)) => Ok((found, strands[0].1)),
        (Err(why), Err(_)) => Err(why),
    }
}

fn paf_line(target: &Read, query: &Read, found: &Alignment, reverse: bool) -> String {
    let (matches, columns) = (
        found.count(b'='),
        found.cigar.iter().map(|r| r.1).sum::<usize>(),
    );
    let cigar: String = found
        .cigar
        .iter()
        .map(|&(kind, n)| format!("{n}{}", char::from(kind)))
        .collect();
    let (q, t) = (query.seq.len(), target.seq.len());
    format!(
        "{}\t{q}\t0\t{q}\t{}\t{}\t{t}\t0\t{t}\t{matches}\t{columns}\t255\tNM:i:{}\tAS:i:{}\tcg:Z:{cigar}\n",
        query.name,
        if reverse { '-' } else { '+' },
        target.name,
        columns - matches,
        -(found.cost as i64),
    )
}

/// What a run gives: the PAF that goes to the standard output, and the pairs that were given up.
pub struct Done {
    pub shown: Vec<u8>,
    pub given_up: Vec<String>,
}

pub fn run_inner(args: &[String]) -> Result<Done, String> {
    let a = parse(args)?;
    if let Some(out) = &a.out {
        if same_file(out, &a.reference) || same_file(out, &a.queries) {
            return Err(format!(
                "{out} is read by this run: it is not written over."
            ));
        }
        can_be_put(out)?;
    }
    let targets = load(&a.reference)?;
    let queries = load(&a.queries)?;
    let pairs: Vec<(&Read, &Read)> = queries
        .iter()
        .flat_map(|q| targets.iter().map(move |t| (q, t)))
        .collect();
    let done = crate::seq::par::par_queue(&pairs, |&(query, target)| {
        let found = match a.both_strands {
            true => either_strand(&target.seq, &query.seq, &a.penalties, &a.limits),
            false => align(&target.seq, &query.seq, &a.penalties, &a.limits).map(|f| (f, false)),
        };
        found
            .map(|(found, reverse)| paf_line(target, query, &found, reverse))
            .map_err(|why| format!("{} against {}: {why}.", query.name, target.name))
    });
    let mut text = String::new();
    let mut given_up = Vec::new();
    for line in done {
        match line {
            Ok(line) => text.push_str(&line),
            Err(why) => given_up.push(why),
        }
    }
    let mut shown = text.into_bytes();
    if let Some(out) = &a.out {
        put(&[(out.as_str(), std::mem::take(&mut shown))])?;
    }
    Ok(Done { shown, given_up })
}

pub fn run(args: &[String]) -> i32 {
    if args.is_empty() || args.iter().any(|a| a == "-h" || a == "--help") {
        print!("{USAGE}");
        return 0;
    }
    match run_inner(args) {
        Ok(done) => {
            for why in &done.given_up {
                eprintln!("Not aligned: {why}");
            }
            match std::io::stdout().write_all(&done.shown) {
                // a reader that stopped reading is not a failure
                Err(e) if e.kind() != std::io::ErrorKind::BrokenPipe => {
                    eprintln!("error: could not write: {e}");
                    1
                }
                _ if done.given_up.is_empty() => 0,
                _ => 2,
            }
        }
        Err(e) => {
            eprintln!("error: {e}");
            1
        }
    }
}

#[cfg(test)]
mod tests;
