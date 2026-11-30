//! `longasm`: long reads into contigs (`seq::longasm`), the built-in step that can stand where `flye` stands.

use super::tag;
use crate::pipeline::flow::Value;
use crate::seq::correct;
use crate::seq::fastq::FastqRead;
use crate::seq::longasm::{assemble as run_assembly, parse_size, Params};
use crate::seq::variants::reads::{from_fastq, Read};

/// The reads corrected (unless they are said to be), assembled, and the contigs joined where the uncorrected reads run from one into
/// another; a circle says `circular=true`.
pub fn assemble(
    reads: &[FastqRead],
    genome_size: &str,
    corrected: bool,
) -> Result<(Value, String), String> {
    let given: Vec<Read> = reads.iter().cloned().map(from_fastq).collect();
    let (to_assemble, raw) = if corrected {
        (given, Vec::new())
    } else {
        let fixed = correct::correct(&given, &correct::Params::default())?;
        if fixed.is_empty() {
            return Err("the correction left no read: is there depth enough?".into());
        }
        (fixed, given)
    };
    let p = Params {
        genome_size: parse_size(genome_size),
        ..Params::default()
    };
    let found = run_assembly(&to_assemble, &raw, &p)?;
    if found.contigs.is_empty() {
        return Err("no contig was made: the reads do not overlap enough".into());
    }
    let circles = found.contigs.iter().filter(|c| c.circular).count();
    let note = format!(
        "{} contigs, {circles} circular, {} joined by uncorrected reads",
        found.contigs.len(),
        found.stats.bridged
    );
    let rows = found
        .contigs
        .into_iter()
        .enumerate()
        .map(|(i, c)| {
            let name = format!("contig_{} length={} reads={}", i + 1, c.seq.len(), c.reads);
            let name = if c.circular {
                tag(&name, "circular=true")
            } else {
                name
            };
            (name, c.seq)
        })
        .collect();
    Ok((Value::Sequences(rows), note))
}

#[cfg(test)]
mod tests;
