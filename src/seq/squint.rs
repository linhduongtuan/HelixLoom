//! SQUINT (github.com/veg/squint, MIT, Sergei L. Kosakovsky Pond; its source is vendored in `vendor/squint`, see `VENDORED.md`
//! there) as HelixLoom uses it: the `helixloom squint` command, which is the original's command line after a check that no
//! output is a file it reads, and the aligner of the Alignment page and of the workstation (`docs/SQUINT.md`).

use ::squint::alphabet::{RawSeq, SeqMode};
use ::squint::multiseq::analyze_unaligned_cohort;
use web_time::Instant;

use crate::pipeline::steps::{Aligned, Named};

// squint's command line is for a program; a page has none
#[cfg(not(target_arch = "wasm32"))]
pub mod cli;

/// The start of the engine name of every alignment made here.
pub const NAME: &str = "SQUINT";
/// The version of the vendored source (a test reads its `Cargo.toml`).
pub const VERSION: &str = "0.2.2";

/// The most that SQUINT is given by the Alignment page and the workstation. Its memory grows with all three (measured on a Mac:
/// 5,000 proteins of 300 took 8 GB, two unrelated ones of 40,000 took 3 GB), and a browser has far less.
const MOST_SEQUENCES: usize = if cfg!(target_arch = "wasm32") {
    2_000
} else {
    5_000
};
const MOST_LETTERS: usize = if cfg!(target_arch = "wasm32") {
    200_000
} else {
    1_000_000
};
const MOST_IN_ONE: usize = if cfg!(target_arch = "wasm32") {
    5_000
} else {
    50_000
};
/// The most cells (rows times columns) of an answer: sequences with nothing in common each have columns of their own, so the
/// answer can be far larger than what was asked about.
const MOST_CELLS: usize = if cfg!(target_arch = "wasm32") {
    50_000_000
} else {
    200_000_000
};
/// SQUINT walks its guide tree by recursion, a level for each of many alike sequences; an ordinary thread's stack ends the
/// program there.
#[cfg(not(target_arch = "wasm32"))]
const DEEP_STACK: usize = 256 << 20;

#[cfg(not(target_arch = "wasm32"))]
fn on_a_deep_stack<T: Send>(work: impl FnOnce() -> T + Send) -> Result<T, String> {
    std::thread::scope(|scope| {
        std::thread::Builder::new()
            .stack_size(DEEP_STACK)
            .spawn_scoped(scope, work)
            .map_err(|e| format!("Could not start SQUINT: {e}"))?
            .join()
            .map_err(|_| "SQUINT stopped on an error of its own.".to_string())
    })
}

/// A browser has no threads: the smaller limit on the number of sequences stands in there.
#[cfg(target_arch = "wasm32")]
fn on_a_deep_stack<T>(work: impl FnOnce() -> T) -> Result<T, String> {
    Ok(work())
}

fn small_enough(letters: &[Vec<u8>]) -> Result<(), String> {
    let all: usize = letters.iter().map(Vec::len).sum();
    let longest = letters.iter().map(Vec::len).max().unwrap_or(0);
    if letters.len() <= MOST_SEQUENCES && all <= MOST_LETTERS && longest <= MOST_IN_ONE {
        return Ok(());
    }
    Err(format!(
        "Too much for SQUINT here, whose memory grows with what it is given: at most {MOST_SEQUENCES} sequences, {MOST_LETTERS} \
         letters in all and {MOST_IN_ONE} in one. These are {} sequences, {all} letters, the longest {longest}. \
         `helixloom squint` on the command line has no such limit.",
        letters.len()
    ))
}

fn small_enough_to_show(rows: usize, columns: usize, groups: usize) -> Result<(), String> {
    if rows.saturating_mul(columns) <= MOST_CELLS {
        return Ok(());
    }
    Err(format!(
        "SQUINT found {groups} groups with nothing in common. With columns of its own for each, the alignment would be {rows} \
         rows of {columns} columns, too large to show. Align fewer sequences, or use `helixloom squint` on the command line."
    ))
}

/// The letters that SQUINT is given: the ones it knows stay, and any other becomes its own "unknown", so that no letter is
/// left out and each keeps its place (the original letters are put back afterwards).
fn for_squint(c: u8, protein: bool) -> u8 {
    let (known, unknown): (&[u8], u8) = if protein {
        (b"ACDEFGHIKLMNPQRSTVWYXBZJUO", b'X')
    } else {
        (b"ACGTUNRYSWKMBDHV", b'N')
    };
    let upper = c.to_ascii_uppercase();
    if known.contains(&upper) {
        upper
    } else {
        unknown
    }
}

/// Align `seqs` with SQUINT, as protein or as DNA by the letters they hold. The rows hold exactly the letters that came in
/// (gaps and blanks left out). Sequences in which SQUINT finds nothing in common with the rest are not forced against them:
/// each such group of sequences has columns of its own, where all other rows are gaps.
pub fn align(seqs: &[Named]) -> Result<Aligned, String> {
    let start = Instant::now();
    let letters: Vec<Vec<u8>> = seqs
        .iter()
        .map(|s| {
            s.1.iter()
                .copied()
                .filter(|&c| !matches!(c, b'-' | b'.') && !c.is_ascii_whitespace())
                .collect()
        })
        .collect();
    small_enough(&letters)?;
    // its bytes would be taken for letters, and gaps put between them
    if let Some(i) = letters.iter().position(|l| !l.is_ascii()) {
        return Err(format!(
            "{} holds a character that is not a sequence letter, such as a non-breaking space or an accented letter. Take it \
             out and align again.",
            seqs[i].0
        ));
    }
    let protein = crate::seq::alnstats::is_protein(&letters);
    // SQUINT cuts a name at its first blank, so it is given numbers
    let given: Vec<RawSeq> = letters
        .iter()
        .enumerate()
        .filter(|(_, l)| !l.is_empty())
        .map(|(i, l)| RawSeq {
            id: i.to_string(),
            raw_bytes: l.iter().map(|&c| for_squint(c, protein)).collect(),
        })
        .collect();
    if given.len() < 2 {
        return Err("Aligning needs at least two sequences with letters in them.".into());
    }
    // the mode is never left to SQUINT: its codon mode drops the bases after the last whole codon
    let (mode, kind) = if protein {
        (SeqMode::Protein, "protein")
    } else {
        (SeqMode::Dna, "DNA")
    };
    let ledger = on_a_deep_stack(|| analyze_unaligned_cohort(&given, Some(mode)))?;

    let widths: Vec<usize> = ledger
        .components
        .iter()
        .map(|c| c.aligned_fasta.first().map_or(0, |r| r.1.len()))
        .collect();
    let columns: usize = widths.iter().sum();
    small_enough_to_show(seqs.len(), columns, widths.len())?;
    let mut rows = vec![vec![b'-'; columns]; seqs.len()];
    let mut placed = vec![0usize; seqs.len()];
    let mut offset = 0;
    for (component, width) in ledger.components.iter().zip(widths) {
        for (id, row) in &component.aligned_fasta {
            let (i, mine) = id
                .parse::<usize>()
                .ok()
                .and_then(|i| Some((i, letters.get(i)?)))
                .ok_or("SQUINT answered with a sequence it was not given.")?;
            let mut next = mine.iter();
            for (column, &c) in row.as_bytes().iter().enumerate().take(width) {
                if c != b'-' {
                    let letter = next.next().ok_or_else(|| changed(&seqs[i].0))?;
                    rows[i][offset + column] = *letter;
                    placed[i] += 1;
                }
            }
        }
        offset += width;
    }
    if let Some(i) = (0..seqs.len()).find(|&i| placed[i] != letters[i].len()) {
        return Err(changed(&seqs[i].0));
    }

    let groups = ledger.components.len();
    let apart = if groups > 1 {
        format!(", {groups} groups with nothing found in common, each in columns of its own")
    } else {
        String::new()
    };
    Ok(Aligned {
        rows: seqs.iter().map(|s| s.0.clone()).zip(rows).collect(),
        engine: format!("{NAME} {VERSION} ({kind}{apart})"),
        seconds: start.elapsed().as_secs_f64(),
    })
}

fn changed(name: &str) -> String {
    format!("SQUINT's answer does not hold the letters of {name} as they are, so it is not used.")
}

#[cfg(test)]
mod tests;
