//! `helixloom t1k`: genotype the KIR and HLA genes (or any gene with many alleles) from sequencing reads, after T1K (Song, Bai, Liu, Li
//! and Li, *Genome Research* 2023, 33(6):923-931, doi:10.1101/gr.277585.122). T1K is under the MIT licence (copyright 2021 Li Song, Bo Li
//! and Heng Li), as HelixLoom is; this was written anew in Rust from its source as it was read on the web, and from the paper. See
//! `docs/T1K.md` for what is ported, what is this program's own choice, and what was not done or not tried.
//!
//! The steps:
//! * `extract`: the candidate reads, those that share seeds with an allele (stage 0);
//! * `kmer`, `chain`, `seqset`, `pair`, `align`: each read is put on the alleles it fits: shared k-mers on one diagonal, extended to the
//!   ends of the read, scored with the bases that agree, the mates paired (the reads' side of stage 1);
//! * `geno`, `em`: the reads that fit the same alleles are grouped, the alleles that those groups share form a class, and the
//!   abundance of each class is estimated by expectation-maximisation;
//! * `select`, `report`: the alleles of each gene are chosen, ranked and given a quality, and written.

mod align;
mod chain;
pub mod cli;
mod em;
mod extract;
mod geno;
mod kmer;
mod pair;
mod report;
mod run;
mod select;
mod seqset;
#[cfg(test)]
mod tests;
