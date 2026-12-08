//! The files of a run, in the layout compleasm writes them: `summary.txt`, `full_table.tsv`, `full_table_busco_format.tsv` and
//! `detected_genes.gff`. A table says one line for each copy of a gene that was found and `Missing` for a gene that was not.

use super::classify::{Call, Hit, Label, Summary};
use super::lineage::Odb;
use super::run::Gene;
use std::fmt::Write as _;

/// The calls of the genes, for the counts.
fn calls(genes: &[Gene]) -> Vec<Call> {
    genes.iter().map(|g| g.call.clone()).collect()
}

/// `summary.txt`.
pub fn summary(lineage: &str, odb: Odb, genes: &[Gene], retrocopy: bool) -> String {
    format!(
        "# helixloom compleasm {}, after compleasm (docs/COMPLEASM.md)\n# The lineage dataset is: {lineage} ({odb:?}, {} genes)\n{}",
        env!("CARGO_PKG_VERSION"),
        genes.len(),
        Summary::of(&calls(genes)).text(lineage, retrocopy)
    )
}

/// 1-based and inclusive, as a GFF and a table of coordinates have it.
fn span(h: &Hit) -> (usize, usize) {
    (h.start + 1, h.end)
}

/// The exons as `start_end_strand` joined by `|`, 1-based.
fn codons(h: &Hit) -> String {
    h.exons
        .iter()
        .map(|&(s, e)| format!("{}_{}_{}", s + 1, e, h.strand))
        .collect::<Vec<_>>()
        .join("|")
}

fn fraction(h: &Hit) -> f64 {
    if h.model_len == 0 {
        0.0
    } else {
        h.mapped as f64 / h.model_len as f64
    }
}

/// `full_table.tsv`.
pub fn full_table(genes: &[Gene]) -> String {
    let mut out = String::from(
        "Gene\tStatus\tSequence\tGene Start\tGene End\tStrand\tScore\tLength\tIdentity\tFraction\tFrameshift events\tBest gene\tCodons\n",
    );
    for g in genes {
        if g.call.hits.is_empty() {
            let _ = writeln!(out, "{}\t{}", g.id, g.call.label.name());
        }
        for h in &g.call.hits {
            let (s, e) = span(h);
            let _ = writeln!(
                out,
                "{}\t{}\t{}\t{s}\t{e}\t{}\t{}\t{}\t{:.3}\t{:.3}\t{}\t{}\t{}",
                g.id,
                g.call.label.name(),
                h.contig,
                h.strand,
                h.score,
                h.mapped,
                h.identity,
                fraction(h),
                h.frameshifts,
                h.protein,
                codons(h)
            );
        }
    }
    out
}

/// The status BUSCO's table calls a label: a single copy is Complete, and an interspaced gene is Fragmented.
fn busco_status(label: Label) -> &'static str {
    match label {
        Label::Single => "Complete",
        Label::Interspaced => "Fragmented",
        other => other.name(),
    }
}

/// `full_table_busco_format.tsv`.
pub fn busco_table(lineage: &str, genes: &[Gene]) -> String {
    let mut out = format!(
        "# helixloom compleasm {}\n# The lineage dataset is: {lineage}\n# Busco id\tStatus\tSequence\tGene Start\tGene End\tStrand\tScore\tLength\n",
        env!("CARGO_PKG_VERSION")
    );
    for g in genes {
        if g.call.hits.is_empty() {
            let _ = writeln!(out, "{}\tMissing", g.id);
        }
        for h in &g.call.hits {
            let (s, e) = span(h);
            let _ = writeln!(
                out,
                "{}\t{}\t{}\t{s}\t{e}\t{}\t{}\t{}",
                g.id,
                busco_status(g.call.label),
                h.contig,
                h.strand,
                h.score,
                h.mapped
            );
        }
    }
    out
}

/// `detected_genes.gff`: an `mRNA` for each copy found and a `CDS` for each of its exons. The copies after the first of a gene
/// have `_2`, `_3` ... after the gene's id in `ID`.
pub fn gff(genes: &[Gene]) -> String {
    let mut out = String::from("##gff-version 3\n");
    for g in genes {
        for (k, h) in g.call.hits.iter().enumerate() {
            let id = if k == 0 {
                g.id.clone()
            } else {
                format!("{}_{}", g.id, k + 1)
            };
            let (s, e) = span(h);
            let _ = writeln!(
                out,
                "{}\t.\tmRNA\t{s}\t{e}\t.\t{}\t.\tID={id};Gene={};Status={};",
                h.contig,
                h.strand,
                g.id,
                g.call.label.name()
            );
            // the phase is the bases to skip to reach the first whole codon of an exon, counted along the gene (the other way on '-')
            let mut order: Vec<&(usize, usize)> = h.exons.iter().collect();
            if h.strand == '-' {
                order.reverse();
            }
            let mut coded = 0;
            let mut phases = Vec::new();
            for &&(xs, xe) in &order {
                phases.push(((3 - coded % 3) % 3, xs, xe));
                coded += xe - xs;
            }
            phases.sort_by_key(|&(_, xs, _)| xs);
            for (phase, xs, xe) in phases {
                let _ = writeln!(
                    out,
                    "{}\t.\tCDS\t{}\t{xe}\t.\t{}\t{phase}\tParent={id};",
                    h.contig,
                    xs + 1,
                    h.strand
                );
            }
        }
    }
    out
}

#[cfg(test)]
mod tests;
