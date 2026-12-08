//! A protein aligned to a genome across its introns: the program's own, written from the idea of miniprot (Li, Bioinformatics 2023;
//! MIT) and not from its code, which was not read. Words of amino acids shared by the protein and the six frames of the genome
//! anchor it; the anchors that lie one after another in a gene are chained (a step that skips a stretch of genome costs by its size
//! and kind, an intron the least for its length); each chain is turned into exons, with every intron cut where the residues on both
//! sides and the splice sites (`GT` ... `AG`) score best; and a protein's alignments at several places, which are its copies in
//! the genome, are told apart and ranked.
//!
//! What it does not do (the module was compared with no other program, only with genes made up for the tests): it finds no exon
//! shorter than about a dozen residues unless a neighbour carries it, makes no alignment of a protein that shares no word of five
//! residues with its gene, takes no protein insertion longer than 40 residues, and indexes about 8 bytes for every base of the genome.

pub mod chain;
pub mod code;
pub mod index;
pub mod refine;

pub use index::Index;

/// A genome as contigs of bases in capitals (A, C, G, T, and N for everything else).
#[derive(Clone, Debug, Default)]
pub struct Genome {
    pub names: Vec<String>,
    pub seqs: Vec<Vec<u8>>,
}

impl Genome {
    /// The contigs of FASTA text: the first word of a header is the name, letters only are kept, `U` is read as `T` and any
    /// letter that is not A, C, G or T becomes N.
    pub fn from_fasta(text: &str) -> Result<Genome, String> {
        let mut g = Genome::default();
        for line in text.lines() {
            if let Some(head) = line.strip_prefix('>') {
                g.names
                    .push(head.split_whitespace().next().unwrap_or("").to_string());
                g.seqs.push(Vec::new());
            } else if let Some(seq) = g.seqs.last_mut() {
                seq.extend(line.bytes().filter(u8::is_ascii_alphabetic).map(|b| {
                    match b.to_ascii_uppercase() {
                        c @ (b'A' | b'C' | b'G' | b'T') => c,
                        b'U' => b'T',
                        _ => b'N',
                    }
                }));
            } else if !line.trim().is_empty() {
                return Err(
                    "The genome does not start with a FASTA header (a line that begins with `>`)."
                        .into(),
                );
            }
        }
        // a record with no bases goes with its name, so that the names stay with their sequences
        (g.names, g.seqs) = g
            .names
            .into_iter()
            .zip(g.seqs)
            .filter(|(_, s)| !s.is_empty())
            .unzip();
        if g.names.iter().any(String::is_empty) {
            return Err("A contig of the genome has no name.".into());
        }
        // the reports say where a gene is by the contig's name
        let mut seen = std::collections::HashSet::new();
        if let Some(twice) = g.names.iter().find(|n| !seen.insert(n.as_str())) {
            return Err(format!(
                "Two contigs of the genome are named {twice}: each needs a name of its own."
            ));
        }
        if g.seqs.is_empty() {
            return Err("The genome has no sequence.".into());
        }
        Ok(g)
    }

    pub fn bases(&self) -> usize {
        self.seqs.iter().map(Vec::len).sum()
    }
}

#[derive(Clone, Debug)]
pub struct Params {
    /// The least score of a chain of anchors that is taken up. A chain scores about the number of residues its words cover less what
    /// its steps cost, so an exact stretch of 20 residues scores 20.
    pub min_chain: i32,
    /// The longest intron, in bases.
    pub max_intron: usize,
    /// A copy of a protein's best alignment is kept when it scores this share of the best; and one that covers another part
    /// of the protein is kept when it reaches `min_score`.
    pub outs: f64,
    pub min_score: i32,
    /// At most this many alignments of one protein.
    pub max_alignments: usize,
}

impl Default for Params {
    fn default() -> Params {
        Params {
            min_chain: 20,
            max_intron: 100_000,
            outs: 0.95,
            min_score: 40,
            max_alignments: 8,
        }
    }
}

/// One alignment of a protein to the genome.
#[derive(Clone, Debug, PartialEq)]
pub struct Alignment {
    pub contig: usize,
    pub strand: char,
    /// The span on the forward strand, from base `start` (counted from 0) up to but not including `end`.
    pub start: usize,
    pub end: usize,
    /// The coding stretches on the forward strand, in order along the contig.
    pub exons: Vec<(usize, usize)>,
    /// The residues of the protein covered, counted from 0, up to but not including `p_end`.
    pub p_start: usize,
    pub p_end: usize,
    /// BLOSUM62 summed over the residues aligned, less the price of each frameshift and of each insertion or deletion; an intron costs
    /// nothing, so that a gene and its copy without introns (a retrocopy) score alike.
    pub score: i32,
    /// Of the residues aligned, the share that are the same.
    pub identity: f64,
    pub introns: usize,
    pub frameshifts: usize,
    /// What the exons code for, the twenty amino acids only (a stop or an unknown base is left out).
    pub translated: Vec<u8>,
}

fn overlap(a: (usize, usize), b: (usize, usize)) -> usize {
    a.1.min(b.1).saturating_sub(a.0.max(b.0))
}

/// The alignments of `protein` (letters) in `genome`, best first. Two at one place of the genome (the span from the first exon to
/// the last, introns included, on either strand, more than half over a better one's) are one, and the better is kept;
/// one that covers the same residues as a better one elsewhere is a copy and is kept when it scores at least `params.outs` of it.
pub fn align(index: &Index, genome: &Genome, protein: &[u8], params: &Params) -> Vec<Alignment> {
    let protein: Vec<u8> = protein.iter().map(u8::to_ascii_uppercase).collect();
    let protein = &protein[..];
    let anchors = chain::anchors_of(index, protein);
    let chains = chain::chains(&anchors, protein.len(), index.k, params);
    let mut found: Vec<Alignment> = chains
        .iter()
        .filter_map(|c| {
            let seq = &genome.seqs[c.contig as usize];
            refine::refine(c, seq, protein, index.k, params.max_intron)
        })
        .collect();
    found.sort_by_key(|a| std::cmp::Reverse(a.score));
    let mut kept: Vec<Alignment> = Vec::new();
    for a in found {
        if kept.len() >= params.max_alignments || a.score < params.min_score {
            continue;
        }
        let span = a.end - a.start;
        let same_place = kept.iter().any(|b| {
            b.contig == a.contig && 2 * overlap((a.start, a.end), (b.start, b.end)) > span
        });
        if same_place {
            continue;
        }
        let covered = a.p_end - a.p_start;
        let best_over = kept
            .iter()
            .filter(|b| 2 * overlap((a.p_start, a.p_end), (b.p_start, b.p_end)) > covered)
            .map(|b| b.score)
            .max();
        if best_over.is_none_or(|s| f64::from(a.score) >= params.outs * f64::from(s)) {
            kept.push(a);
        }
    }
    kept
}

#[cfg(test)]
pub(crate) mod testing;
#[cfg(test)]
mod tests;
