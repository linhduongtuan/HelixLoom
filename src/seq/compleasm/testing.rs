//! A small genome with genes of every kind, a lineage that names them, and a stand-in for `hmmsearch`: what the tests of a whole
//! run share.

use crate::seq::spliced::testing::{make, Made, Rng, AMINO};
use crate::seq::spliced::Genome;
use std::path::PathBuf;

/// The genes of the lineage, in the order of their ids, and what the genome holds of each:
/// 1: one copy; 2: one copy on the reverse strand; 3: the first two-fifths of it; 4: two copies; 5: none;
/// 6: a copy with introns and a copy without.
pub const GENES: [&str; 6] = ["1at1", "2at1", "3at1", "4at1", "5at1", "6at1"];

const RESIDUES: usize = 300;
const CUTS: [usize; 3] = [150, 401, 640];
const INTRONS: [usize; 3] = [80, 150, 60];

/// The genome and the true protein of each gene (index 0 for `1at1`).
pub fn genome() -> (Genome, Vec<Vec<u8>>) {
    let gene = |seed: u64, reverse: bool| make(seed, RESIDUES, &CUTS, &INTRONS, reverse);
    let (g1, g2, g3, g4, g5, g6) = (
        gene(1, false),
        gene(2, true),
        gene(3, false),
        gene(4, false),
        gene(5, false),
        gene(6, false),
    );
    let retro: Made = make(6, RESIDUES, &[], &[], false);
    // gene 3: the contig is cut inside the intron after its second exon, which leaves 133 of its 300 residues
    let fragment = g3.genome.seqs[0][..g3.exons[1].1 + 100].to_vec();
    let contigs: Vec<(&str, Vec<u8>)> = vec![
        ("c1", g1.genome.seqs[0].clone()),
        ("c2", g2.genome.seqs[0].clone()),
        ("c3", fragment),
        ("c4", g4.genome.seqs[0].clone()),
        ("c5", g4.genome.seqs[0].clone()),
        ("c6", g6.genome.seqs[0].clone()),
        ("c7", retro.genome.seqs[0].clone()),
    ];
    let genome = Genome {
        names: contigs.iter().map(|(n, _)| n.to_string()).collect(),
        seqs: contigs.into_iter().map(|(_, s)| s).collect(),
    };
    let proteins = vec![
        g1.protein, g2.protein, g3.protein, g4.protein, g5.protein, g6.protein,
    ];
    (genome, proteins)
}

/// The reference proteins of the lineage: for each gene three, each a copy of the true protein with an eighth of its residues changed.
pub fn references(proteins: &[Vec<u8>]) -> Vec<(String, Vec<u8>)> {
    let mut rng = Rng(99);
    let mut out = Vec::new();
    for (gene, protein) in GENES.iter().zip(proteins) {
        for k in 0..3 {
            let changed: Vec<u8> = protein
                .iter()
                .map(|&r| {
                    if rng.below(100) < 12 {
                        AMINO[rng.below(20)]
                    } else {
                        r
                    }
                })
                .collect();
            out.push((format!("{gene}_9_0:00000{k}"), changed));
        }
    }
    out
}

/// A table of `hmmsearch --domtblout` for the sequences of `fasta` against a profile of `model` residues: each sequence scores 200
/// and covers the profile from 1 to its own length.
pub fn table(fasta: &str, model: usize) -> String {
    let mut out = String::new();
    let mut name = String::new();
    let mut length = 0;
    let flush = |name: &str, length: usize, out: &mut String| {
        if !name.is_empty() {
            let to = length.min(model);
            out.push_str(&format!(
                "{name} - {length} gene - {model} 1e-50 200.0 0.0 1 1 1e-40 1e-40 200.0 0.0 1 {to} 1 {length} 1 {length} 0.99 desc\n"
            ));
        }
    };
    for line in fasta.lines() {
        if let Some(head) = line.strip_prefix('>') {
            flush(&name, length, &mut out);
            (name, length) = (head.trim().to_string(), 0);
        } else {
            length += line.trim().len();
        }
    }
    flush(&name, length, &mut out);
    out
}

/// The dataset on disk: a folder named `<label>_odb12` with `scores_cutoff` (100 for every gene), the reference proteins and an
/// empty profile for each gene. The folder is new and is removed by the caller.
pub fn lineage(label: &str, proteins: &[(String, Vec<u8>)]) -> PathBuf {
    let dir = std::env::temp_dir()
        .join(format!(
            "helixloom-compleasm-{label}-{}",
            std::process::id()
        ))
        .join("mini_odb12");
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(dir.join("hmms")).unwrap();
    std::fs::write(
        dir.join("scores_cutoff"),
        GENES
            .iter()
            .map(|g| format!("{g}\t100.0\n"))
            .collect::<String>(),
    )
    .unwrap();
    let faa: String = proteins
        .iter()
        .map(|(n, s)| format!(">{n}\n{}\n", String::from_utf8_lossy(s)))
        .collect();
    std::fs::write(dir.join("refseq_db.faa"), faa).unwrap();
    for g in GENES {
        std::fs::write(dir.join("hmms").join(format!("{g}.hmm")), "HMMER3/f\n").unwrap();
    }
    dir
}
