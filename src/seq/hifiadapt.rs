//! Removing the PacBio HiFi (CCS) reads that still hold adapter sequence, after **HiFiAdapterFilt** (Sim, Corpuz, Simmonds and Geib,
//! *BMC Genomics* 2022, 23:157, doi:10.1186/s12864-022-08375-1; github.com/sheinasim-USDA/HiFiAdapterFilt). Its repository is under the
//! GPL-3.0 (its README says public domain in the United States; it is treated here as GPL), so **only its README was read**: none of its
//! scripts, none of its adapter database, nothing of BLAST+, and not the paper itself (the README gives its title, which is all that was
//! used of it). None of its source was seen, and neither it nor BLAST was run beside this code.
//!
//! What the README gives, and this follows: the inputs (a PacBio BAM, and FASTQ packed with gzip or not; FASTA, the files being named on
//! the command line and `-t` meaning every core are this program's own), the defaults of 44 bases for the length of an adapter match
//! and 97 percent for its identity, a thread count and an output folder, and the four outputs (`PREFIX.contaminant.blastout`,
//! `.blocklist`, `.filt.fastq.gz`, `.stats`). Everything else is this program's own choice, and
//! `docs/HIFIADAPT.md` lists it: above all the search, since there is no BLAST here (exact seeds of 11 bases, then a local alignment
//! of the adapter, scored +2, -3 and a gap of g columns -(5 + 2 g), around each place the seeds point to); the e-value is not computed, a
//! hit being in or out by its length and identity alone; the table holds the hits that pass; and the contents of the stats file.
//!
//! The built-in adapter is the PacBio SMRTbell blunt adapter (45 bases) as the author of this code knew it. It was **not** checked against
//! the database of HiFiAdapterFilt nor against UniVec NGB00972.1 (neither was fetched or read). `--adapters FASTA` replaces it.
//!
//! Reads are read, searched and written in batches, so a large file is not held; the answer does not depend on the size of a batch nor on
//! the number of threads. Not built: the mode that takes the report of NCBI FCS-adaptor.

pub mod cli;
mod index;
mod input;
mod local;
mod output;
mod run;
mod search;

#[cfg(test)]
mod tests;

#[derive(Clone, Debug, PartialEq)]
pub struct Options {
    /// A hit is reported when its alignment has at least this many columns,
    pub min_length: usize,
    /// and at least this many matches in a hundred columns.
    pub min_identity: f64,
    /// The most threads that search; 0 is one for each core.
    pub threads: usize,
}

impl Default for Options {
    fn default() -> Self {
        Options {
            min_length: 44,
            min_identity: 97.0,
            threads: 0,
        }
    }
}

impl Options {
    /// The fewest matches that an alignment of `columns` columns needs: `min_identity` percent of them, rounded up. A percent that is
    /// typed as a decimal (64.4) has no exact form in binary, so its product with the columns can be a hair above or below the whole
    /// number that it is (161.00000000000003 for 250 columns); a billionth is taken off before rounding up, which no percent of a
    /// few decimals comes near.
    pub fn matches_needed(&self, columns: usize) -> usize {
        (self.min_identity * columns as f64 / 100.0 - 1e-9).ceil() as usize
    }

    /// Whether an alignment of `columns` columns with `matches` matches is a hit.
    pub fn passes(&self, columns: usize, matches: usize) -> bool {
        columns >= self.min_length && matches >= self.matches_needed(columns)
    }
}
