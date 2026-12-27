//! One input, start to end: its reads are taken in batches, each batch is searched on all the threads, and then (in the order of the
//! input) the hits go to the table, the names of the reads with a hit to the blocklist, and the reads without one to the FASTQ.

use super::index::Index;
use super::input::{self, Read, NO_QUALITY};
use super::output::Outputs;
use super::search::{search, Hit};
use super::Options;
use crate::seq::par::par_queue_on;
use std::io::Write;

/// How many reads (or bases) are held at a time, the least of which ends a batch. The answer does not depend on them.
#[derive(Clone, Copy, Debug)]
pub struct Batching {
    pub reads: usize,
    pub bases: usize,
}

impl Default for Batching {
    fn default() -> Self {
        Batching {
            reads: 20_000,
            bases: 32_000_000,
        }
    }
}

#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Tally {
    pub reads: u64,
    pub removed: u64,
    pub bases: u64,
    pub removed_bases: u64,
    pub hits: u64,
}

struct Sink<'a> {
    index: &'a Index,
    options: &'a Options,
    out: &'a mut Outputs,
    path: &'a str,
    tally: Tally,
}

fn bad(what: &str) -> impl Fn(std::io::Error) -> String + '_ {
    move |e| format!("Could not write the {what}: {e}")
}

/// One line of the table, as BLAST's `-outfmt 6` has it: the query, the subject, the identity, the length, the mismatches, the gap
/// openings, the places in the query and in the subject, the e-value (`-`: not computed) and the score where the bit score stands.
fn table_line(query: &[u8], index: &Index, h: &Hit) -> Vec<u8> {
    let columns = format!(
        "\t{}\t{:.3}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t-\t{}\n",
        index.targets[h.target].name,
        h.identity(),
        h.columns,
        h.mismatches,
        h.gap_opens,
        h.query.0 + 1,
        h.query.1,
        h.subject.0,
        h.subject.1,
        h.score
    );
    [query, columns.as_bytes()].concat()
}

impl Sink<'_> {
    /// Searches the reads, writes what comes of them, and empties the batch.
    fn take(&mut self, batch: &mut Vec<Read>, threads: usize) -> Result<(), String> {
        let (index, options) = (self.index, self.options);
        let found = par_queue_on(batch, threads, |r| search(index, &r.seq, options));
        for (read, hits) in batch.drain(..).zip(found) {
            self.one(&read, &hits)?;
        }
        Ok(())
    }

    fn one(&mut self, read: &Read, hits: &[Hit]) -> Result<(), String> {
        self.tally.reads += 1;
        self.tally.bases += read.seq.len() as u64;
        let name = read.name();
        if name.is_empty() {
            return Err(format!(
                "{}: record {} has no name.",
                self.path, self.tally.reads
            ));
        }
        if hits.is_empty() {
            return self.keep(read);
        }
        self.tally.removed += 1;
        self.tally.removed_bases += read.seq.len() as u64;
        self.tally.hits += hits.len() as u64;
        for h in hits {
            let line = table_line(name, self.index, h);
            let written = self.out.blast.write_all(&line);
            written.map_err(bad("table of hits"))?;
        }
        let listed = self
            .out
            .block
            .write_all(name)
            .and_then(|()| self.out.block.write_all(b"\n"));
        listed.map_err(bad("blocklist"))
    }

    /// The read as a FASTQ record: its header as it was, and the qualities it had (or `NO_QUALITY` for each base).
    fn keep(&mut self, read: &Read) -> Result<(), String> {
        let fastq = &mut self.out.fastq;
        let none;
        let qual = match &read.qual {
            Some(q) => q,
            None => {
                none = vec![NO_QUALITY; read.seq.len()];
                &none
            }
        };
        let write = |fastq: &mut dyn Write| -> std::io::Result<()> {
            fastq.write_all(b"@")?;
            fastq.write_all(&read.header)?;
            fastq.write_all(b"\n")?;
            fastq.write_all(&read.seq)?;
            fastq.write_all(b"\n+\n")?;
            fastq.write_all(qual)?;
            fastq.write_all(b"\n")
        };
        write(fastq).map_err(bad("filtered reads"))
    }
}

/// Searches every read of `path`, writes the three streams of `out`, and says how many there were of what.
pub fn filter(
    index: &Index,
    options: &Options,
    batching: Batching,
    path: &str,
    out: &mut Outputs,
) -> Result<Tally, String> {
    let mut sink = Sink {
        index,
        options,
        out,
        path,
        tally: Tally::default(),
    };
    let mut batch = Vec::new();
    let mut bases = 0;
    input::each(path, &mut |read| {
        bases += read.seq.len();
        batch.push(read);
        if batch.len() >= batching.reads.max(1) || bases >= batching.bases {
            bases = 0;
            sink.take(&mut batch, options.threads)?;
        }
        Ok(())
    })?;
    sink.take(&mut batch, options.threads)?;
    Ok(sink.tally)
}

fn percent_of(part: u64, whole: u64) -> String {
    if whole == 0 {
        "NA".to_string()
    } else {
        format!("{:.4}", 100.0 * part as f64 / whole as f64)
    }
}

/// The file of statistics: a name, a tab and a value a line. A percent of nothing is `NA`.
pub fn stats_text(input: &str, adapters: &str, o: &Options, t: &Tally) -> String {
    let rows = [
        ("input", input.to_string()),
        ("adapters", adapters.to_string()),
        ("min_length", o.min_length.to_string()),
        ("min_identity_percent", o.min_identity.to_string()),
        ("reads_in", t.reads.to_string()),
        ("reads_removed", t.removed.to_string()),
        ("reads_kept", (t.reads - t.removed).to_string()),
        ("percent_reads_removed", percent_of(t.removed, t.reads)),
        ("bases_in", t.bases.to_string()),
        ("bases_removed", t.removed_bases.to_string()),
        ("bases_kept", (t.bases - t.removed_bases).to_string()),
        (
            "percent_bases_removed",
            percent_of(t.removed_bases, t.bases),
        ),
        ("hits_reported", t.hits.to_string()),
    ];
    rows.iter().map(|(k, v)| format!("{k}\t{v}\n")).collect()
}
