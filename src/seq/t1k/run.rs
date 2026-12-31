//! Stage 1, the genotype (`Genotyper.cpp`): the reads are put on the alleles, the abundance of each allele is estimated, and the alleles of
//! each gene are chosen.

use super::geno::{Geno, Params};
use super::kmer::clean;
use super::seqset::{exons_of, SeqSet};
use crate::seq::variants::reads::Read;
use std::collections::HashMap;

/// k of the index of the genotyper: the argument of T1K's `Genotyper(11)`.
const K: usize = 11;

#[derive(Clone, Debug)]
pub struct RefSeq {
    pub name: String,
    pub seq: Vec<u8>,
    pub exons: Vec<(i32, i32)>,
}

pub struct Outcome {
    /// One line for each gene (see `Geno::genotype_line`).
    pub genotype: String,
    /// The alleles, one to a line: the name, a space, the quality.
    pub alleles: String,
    /// For each read or pair: did it fit an allele?
    pub aligned: Vec<bool>,
    pub log: Vec<String>,
}

/// The alleles of a FASTA file: a name is the first word of the header; the rest of it, when it is the number of exons and the start and
/// end of each (as `t1k build` writes it), gives the exons.
pub fn parse_reference(text: &str) -> Result<Vec<RefSeq>, String> {
    let refs: Vec<RefSeq> = crate::pipeline::steps::read_fasta(text)
        .into_iter()
        .map(|(header, seq)| {
            let (name, comment) = header
                .split_once(char::is_whitespace)
                .unwrap_or((&header, ""));
            RefSeq {
                name: name.to_string(),
                seq,
                exons: exons_of(comment),
            }
        })
        .filter(|r| !r.seq.is_empty())
        .collect();
    if refs.is_empty() {
        return Err("The reference holds no sequences.".to_string());
    }
    // Without a `*` every allele would be a gene of its own (and the work of comparing genes grows with the square of their number).
    if let Some(r) = refs.iter().find(|r| !r.name.contains('*')) {
        return Err(format!(
            "The name of an allele must be GENE*ALLELE, and {} has no `*`. (The files of IPD-IMGT/HLA and IPD-KIR have the name in the second word of the header, as in `>HLA:HLA00001 A*01:01:01:01 3503 bp`: rename the headers.)",
            r.name
        ));
    }
    Ok(refs)
}

/// The set of alleles; an allele with the same bases as an earlier one is that one, which then counts twice.
pub fn reference_set(refs: &[RefSeq], k: usize, ref_sim: f64, relax: bool) -> SeqSet {
    let mut set = SeqSet::new(k);
    set.ref_sim = ref_sim;
    set.relax = relax;
    let mut seen: HashMap<Vec<u8>, usize> = HashMap::new();
    for r in refs {
        let bases = clean(&r.seq);
        if let Some(&i) = seen.get(&bases) {
            set.seqs[i].weight += 1;
        } else {
            seen.insert(bases, set.seqs.len());
            set.add(&r.name, &r.seq, 1, r.exons.clone());
        }
    }
    set.merge_dna_weights();
    set
}

/// Genotype the reads (`second` holds the second mate of each when they are in pairs).
pub fn genotype(
    refs: &[RefSeq],
    first: &[Read],
    second: Option<&[Read]>,
    params: Params,
    relax: bool,
) -> Result<Outcome, String> {
    if second.is_some_and(|s| s.len() != first.len()) {
        return Err("The two files of mates have different numbers of reads.".to_string());
    }
    let mut set = reference_set(refs, K, params.ref_sim, relax);
    let mut log = vec![format!("{} alleles of the reference.", set.seqs.len())];

    // Every different read is put on the alleles once, however many times it is in the data.
    let mut ids: HashMap<Vec<u8>, usize> = HashMap::new();
    let mut distinct: Vec<(Vec<u8>, u32)> = Vec::new();
    let mut id_of = |r: &Read| {
        let bases = clean(&r.seq);
        let id = *ids.entry(bases.clone()).or_insert_with(|| {
            distinct.push((bases, 0));
            distinct.len() - 1
        });
        distinct[id].1 += 1;
        id
    };
    let first_ids: Vec<usize> = first.iter().map(&mut id_of).collect();
    let second_ids: Option<Vec<usize>> = second.map(|s| s.iter().map(&mut id_of).collect());
    let placed: Vec<_> = distinct
        .iter()
        .map(|(s, w)| set.assign_read(s, *w))
        .collect();
    let read_len = first
        .iter()
        .chain(second.into_iter().flatten())
        .map(|r| r.seq.len())
        .max()
        .unwrap_or(0);
    log.push(format!("Found {} read fragments.", first.len()));

    let mut geno = Geno::new(&set, params, read_len);
    let mut aligned = Vec::with_capacity(first.len());
    for (i, r) in first.iter().enumerate() {
        let ov2 = second_ids.as_ref().map(|ids| placed[ids[i]].as_slice());
        let frags = set.fragments(&placed[first_ids[i]], ov2);
        let has_n = |r: &Read| clean(&r.seq).contains(&b'N');
        let n = has_n(r) || second.is_some_and(|s| has_n(&s[i]));
        // Only a read that was used: not one that fits more than `-n` alleles or lies over an N of an allele.
        aligned.push(geno.add_read(&frags, n));
    }
    geno.finalize();
    let groups = geno.groups.len();
    let fits = aligned.iter().filter(|&&a| a).count();
    log.push(format!(
        "{fits} read fragments fit an allele, in {groups} groups."
    ));
    let rounds = geno.quantify();
    log.push(format!("Finished the abundance in {rounds} rounds."));
    geno.drop_unlikely();
    geno.select();

    let mut genotype = String::new();
    let mut alleles = String::new();
    for g in 0..geno.genes.len() {
        genotype.push_str(&geno.genotype_line(g));
        genotype.push('\n');
        for (name, quality) in geno.representatives(g) {
            alleles.push_str(&format!("{name} {quality}\n"));
        }
    }
    Ok(Outcome {
        genotype,
        alleles,
        aligned,
        log,
    })
}
