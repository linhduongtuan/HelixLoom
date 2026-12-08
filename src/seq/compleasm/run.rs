//! One run of the whole: the reference proteins of a lineage aligned to the genome, each gene's alignments confirmed by its HMM,
//! and each gene called. The alignment is `seq::spliced`; the search of the HMMs is a function the caller gives (the program
//! `hmmsearch` in a real run).

use super::classify::{classify, Call, Hit};
use super::hmm;
use super::lineage::{gene_of, Lineage};
use crate::seq::par::par_queue;
use crate::seq::spliced::{self, index::word_length, Alignment, Genome, Index, Params};
use std::collections::BTreeMap;

/// An alignment of a reference protein as a hit, with what it translates to (the HMM step searches that).
type Candidate = (Hit, Vec<u8>);

pub struct Options {
    pub retrocopy: bool,
    pub params: Params,
}

/// A gene of the lineage and what was made of it.
#[derive(Clone, Debug, PartialEq)]
pub struct Gene {
    pub id: String,
    pub call: Call,
}

pub struct Outcome {
    /// Every gene of the lineage, by id.
    pub genes: Vec<Gene>,
    /// The mean identity of the best alignment of each gene that was found.
    pub mean_identity: Option<f64>,
    /// How many reference proteins were aligned.
    pub proteins: usize,
}

/// A hit as the aligner's alignment gives it, before the HMM has seen it (its `mapped`, `model_len` and `translated_len` are 0).
fn hit_of(name: &str, genome: &Genome, a: &Alignment) -> Hit {
    Hit {
        protein: name.to_string(),
        p_start: a.p_start,
        p_end: a.p_end,
        contig: genome.names[a.contig].clone(),
        start: a.start,
        end: a.end,
        strand: a.strand,
        score: a.score,
        identity: a.identity,
        introns: a.introns,
        frameshifts: a.frameshifts,
        mapped: 0,
        model_len: 0,
        translated_len: 0,
        exons: a.exons.clone(),
    }
}

/// Run the lineage on the genome. `search(gene, fasta)` gives the text of the `--domtblout` table of the gene's profile searched
/// with the FASTA (it is called from several threads at once).
pub fn run(
    genome: &Genome,
    lineage: &Lineage,
    options: &Options,
    search: &(dyn Fn(&str, &str) -> Result<String, String> + Sync),
) -> Result<Outcome, String> {
    let proteins: Vec<(String, Vec<u8>)> = lineage
        .proteins()?
        .into_iter()
        .filter(|(name, _)| lineage.scores.contains_key(gene_of(name)))
        .collect();
    if proteins.is_empty() {
        return Err(format!(
            "No reference protein of {} belongs to a gene of its scores_cutoff.",
            lineage.name
        ));
    }
    let index = Index::build(genome, word_length(genome.bases()))?;
    let aligned = par_queue(&proteins, |(_, protein)| {
        spliced::align(&index, genome, protein, &options.params)
    });
    // the alignments of each gene, with what each translates to
    let mut by_gene: BTreeMap<&str, Vec<Candidate>> = BTreeMap::new();
    for ((name, _), alignments) in proteins.iter().zip(&aligned) {
        for a in alignments {
            by_gene
                .entry(gene_of(name))
                .or_default()
                .push((hit_of(name, genome, a), a.translated.clone()));
        }
    }
    let genes: Vec<(&str, Vec<Candidate>)> = by_gene.into_iter().collect();
    let called = par_queue(
        &genes,
        |(gene, candidates)| -> Result<(String, Call), String> {
            let cutoff = lineage.scores[*gene];
            let hits = hmm::confirm(candidates.clone(), cutoff, &mut |fasta| search(gene, fasta))?;
            let call = classify(
                &hits,
                lineage.lengths.get(*gene),
                lineage.odb,
                options.retrocopy,
            );
            Ok(((*gene).to_string(), call))
        },
    );
    let mut found: BTreeMap<String, Call> = BTreeMap::new();
    for c in called {
        let (id, call) = c?;
        found.insert(id, call);
    }
    let mut ids: Vec<&String> = lineage.scores.keys().collect();
    ids.sort();
    let genes: Vec<Gene> = ids
        .into_iter()
        .map(|id| Gene {
            id: id.clone(),
            call: found
                .remove(id)
                .unwrap_or_else(|| classify(&[], None, lineage.odb, options.retrocopy)),
        })
        .collect();
    let identities: Vec<f64> = genes
        .iter()
        .filter_map(|g| g.call.hits.first().map(|h| h.identity))
        .collect();
    let mean_identity =
        (!identities.is_empty()).then(|| identities.iter().sum::<f64>() / identities.len() as f64);
    Ok(Outcome {
        genes,
        mean_identity,
        proteins: proteins.len(),
    })
}

#[cfg(test)]
mod tests;
