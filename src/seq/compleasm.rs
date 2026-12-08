//! Genome completeness against a BUSCO lineage, after compleasm (Huang and Li, *Bioinformatics* 39(10):btad595, 2023), which is
//! Apache-2.0: its README, its paper and its source were read for the rules and the file formats, and the code here is written anew
//! (`CREDITS.md`). compleasm aligns the lineage's proteins to the genome with miniprot, keeps the alignments that HMMER's `hmmsearch`
//! confirms, and calls each BUSCO gene single-copy, duplicated, fragmented, interspaced or missing. Here the alignment is this program's
//! own (`seq::spliced`), so miniprot is not needed; `hmmsearch` still is, and a lineage dataset has to be on disk (it is a download that
//! the owner has not yet allowed).

pub mod classify;
pub mod cli;
pub mod hmm;
pub mod lineage;
pub mod report;
pub mod run;

#[cfg(test)]
pub(crate) mod testing;
