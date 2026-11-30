//! Pan-genome-wide association, after Scoary (Brynildsrud, Bohlin, Scheffer and Eldholm, *Genome Biology* 2016, 17:238). `helixloom
//! pangwas`.
//!
//! Which genes go with a trait: for each gene, how many isolates with and without the trait have it, Fisher's exact test with the Bonferroni
//! and Benjamini-Hochberg corrections and, because isolates are related, the pairwise comparisons of Read and Nee (1995) and Maddison (2000)
//! on a tree (the most pairs of isolates, whose paths share no branch, that differ in both the gene and the trait, and a binomial test of how
//! many of them go one way), with a permutation test of the trait's labels.
//!
//! * **the tables** (`input`): the gene presence/absence table that Roary writes, the trait table, a list of isolates;
//! * **the numbers** (`stats`): Fisher, the binomial test, the corrections;
//! * **the tree** (`pairs`): the pairwise comparisons;
//! * **the output** (`output`): the results table of a trait.
//!
//! Scoary is under the GPL (version 3) and HelixLoom is MIT: **none of its source was read or copied**. This is written from its paper and
//! its README. Scoary was not run, so nothing says the numbers are the same. Not built: a window, reading VCF or LS-BSR output, writing the
//! reduced gene table, stopping permutations early.

pub mod cli;
pub mod input;
pub mod output;
pub mod pairs;
pub mod stats;

use crate::seq::par::par_map;
use crate::seq::tree::{upgma, Node, Rng};
pub use input::{Matrix, Trait};
pub use pairs::{Pairs, Phylogeny, State};
pub use stats::Table;
use stats::{binomial, ln_benjamini_hochberg, ln_bonferroni, ln_fisher, LnFactorials};
use std::collections::HashMap;

/// A filter of Scoary's `-c`: which value must be at or under the cut-off.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Filter {
    Individual,
    Bonferroni,
    Benjamini,
    BestPairwise,
    /// Both the best and the worst pairwise p value.
    EntirePairwise,
    Empirical,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Options {
    /// A gene is reported when it passes every one.
    pub cuts: Vec<(Filter, f64)>,
    pub permutations: usize,
    pub max_hits: Option<usize>,
    /// Join genes that are in the same isolates.
    pub collapse: bool,
    pub pairwise: bool,
    pub seed: u64,
}

impl Default for Options {
    fn default() -> Self {
        Options {
            cuts: vec![(Filter::Individual, 0.05)],
            permutations: 0,
            max_hits: None,
            collapse: false,
            pairwise: true,
            seed: 1,
        }
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct Pairwise {
    pub pairs: Pairs,
    /// The binomial p value with the most supporting pairs, and with the fewest.
    pub best_p: f64,
    pub worst_p: f64,
    /// The largest p value of any number of supporting pairs from the fewest to the most: 1 when that range holds a half.
    pub entire_p: f64,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Hit {
    pub gene: String,
    pub other: String,
    pub annotation: String,
    pub table: Table,
    /// The natural logarithms of the p value of Fisher's exact test, of its Bonferroni value and of its Benjamini-Hochberg value.
    pub ln_p: f64,
    pub ln_bonferroni: f64,
    pub ln_benjamini: f64,
    pub pairwise: Option<Pairwise>,
    pub empirical: Option<f64>,
}

impl Hit {
    /// Fisher's p value (0 where it is too small for a number).
    pub fn p(&self) -> f64 {
        self.ln_p.exp()
    }

    pub fn bonferroni(&self) -> f64 {
        self.ln_bonferroni.exp()
    }

    pub fn benjamini(&self) -> f64 {
        self.ln_benjamini.exp()
    }
}

/// What one trait gave.
#[derive(Clone, Debug, PartialEq)]
pub struct Report {
    pub name: String,
    /// The isolates with a value for the trait, and those of them that have it.
    pub isolates: usize,
    pub positive: usize,
    pub tested: usize,
    pub hits: Vec<Hit>,
}

/// Refuses filters and permutations that lack what they need.
pub fn check(o: &Options) -> Result<(), String> {
    let asks = |wanted: &[Filter]| o.cuts.iter().any(|(f, _)| wanted.contains(f));
    if asks(&[Filter::Empirical]) && o.permutations == 0 {
        return Err("The P filter ranks permutations: ask for them with -e.".into());
    }
    if !o.pairwise && asks(&[Filter::BestPairwise, Filter::EntirePairwise]) {
        return Err(
            "The PW and EPW filters need the pairwise comparisons (leave out --no_pairwise)."
                .into(),
        );
    }
    if !o.pairwise && o.permutations > 0 {
        return Err("The permutations count pairs on the tree: leave out --no_pairwise.".into());
    }
    Ok(())
}

/// The tree made when none is given: UPGMA of the share of genes in which two isolates differ.
pub fn upgma_tree(matrix: &Matrix) -> Result<Node, String> {
    let genes = matrix.genes.len();
    // each isolate's genes as bits, so that two are compared a word at a time
    let isolates: Vec<usize> = (0..matrix.isolates.len()).collect();
    let bits: Vec<Vec<u64>> = isolates
        .iter()
        .map(|&i| {
            let mut words = vec![0u64; genes.div_ceil(64)];
            for (g, gene) in matrix.genes.iter().enumerate() {
                words[g / 64] |= u64::from(gene.present[i]) << (g % 64);
            }
            words
        })
        .collect();
    let distances = par_map(&isolates, |&i| {
        bits.iter()
            .map(|other| {
                let differ: u32 = bits[i]
                    .iter()
                    .zip(other)
                    .map(|(a, b)| (a ^ b).count_ones())
                    .sum();
                f64::from(differ) / genes.max(1) as f64
            })
            .collect::<Vec<f64>>()
    });
    // ponytail: `upgma` takes time with the cube of the isolates (some seconds for a few thousand); a nearest-neighbour chain would not
    upgma(&matrix.isolates, &distances).ok_or_else(|| "A tree needs at least two isolates.".into())
}

/// A gene, or several that are in the same isolates, with the isolates that have it among those used.
struct Unit {
    gene: String,
    other: String,
    annotation: String,
    present: Vec<bool>,
}

fn add(to: &mut String, more: &str) {
    if !more.is_empty() {
        if !to.is_empty() {
            to.push_str("; ");
        }
        to.push_str(more);
    }
}

/// The genes that some of the isolates used have and some lack: the others say nothing about the trait.
fn units(matrix: &Matrix, used: &[usize], collapse: bool) -> Vec<Unit> {
    let mut found: Vec<Unit> = Vec::new();
    let mut same: HashMap<Vec<bool>, usize> = HashMap::new();
    for gene in &matrix.genes {
        let present: Vec<bool> = used.iter().map(|&i| gene.present[i]).collect();
        if present.iter().all(|&p| p == present[0]) {
            continue;
        }
        if collapse {
            if let Some(&at) = same.get(&present) {
                add(&mut found[at].gene, &gene.name);
                add(&mut found[at].other, &gene.other);
                add(&mut found[at].annotation, &gene.annotation);
                continue;
            }
            same.insert(present.clone(), found.len());
        }
        found.push(Unit {
            gene: gene.name.clone(),
            other: gene.other.clone(),
            annotation: gene.annotation.clone(),
            present,
        });
    }
    found
}

/// Every order of the items as likely as every other (Fisher and Yates).
fn shuffle<T>(items: &mut [T], random: &mut Rng) {
    for i in (1..items.len()).rev() {
        items.swap(i, random.below(i + 1));
    }
}

/// Whether the gene goes with the trait (an odds ratio of 1 or more) rather than against it.
fn goes_with(table: &Table) -> bool {
    table.odds_ratio() >= 1.0
}

/// The isolates and a gene as the tree is asked about them.
struct Placed<'a> {
    tree: &'a Phylogeny,
    /// The isolates with a value, among `all` of them.
    used: &'a [usize],
    all: usize,
}

impl Placed<'_> {
    fn states(&self, present: &[bool], with: &[bool]) -> Vec<State> {
        let mut states = vec![None; self.all];
        for ((&i, &gene), &value) in self.used.iter().zip(present).zip(with) {
            states[i] = Some((gene, value));
        }
        states
    }

    /// The share of `permutations` relabellings of the trait whose share of supporting pairs reaches the observed one, as
    /// `(r + 1) / (N + 1)` (North, Curtis and Sham 2002). Each relabelling is read in its own direction, as the observed data are: holding
    /// the observed direction would let chance pass more often than the cut-off says.
    fn empirical(
        &self,
        present: &[bool],
        with: &[bool],
        observed: Pairs,
        permutations: usize,
        seed: u64,
    ) -> f64 {
        let mut random = Rng::new(seed);
        let mut labels = with.to_vec();
        let reached = (0..permutations)
            .filter(|_| {
                shuffle(&mut labels, &mut random);
                let table = Table::count(present, labels.iter().map(|&w| Some(w)));
                let (total, supporting) = self
                    .tree
                    .supporting(&self.states(present, &labels), goes_with(&table));
                // supporting / total >= the observed share, without dividing
                u64::from(supporting) * u64::from(observed.total.max(1))
                    >= u64::from(observed.supporting) * u64::from(total.max(1))
            })
            .count();
        (reached + 1) as f64 / (permutations + 1) as f64
    }
}

/// The genes that pass the filters of `o` for a trait, best first. `tree` must be over the isolates of `matrix`, in their order; it is needed
/// for the pairwise comparisons.
pub fn analyse(
    matrix: &Matrix,
    found: &Trait,
    tree: Option<&Phylogeny>,
    o: &Options,
) -> Result<Report, String> {
    check(o)?;
    let tree = match (o.pairwise, tree) {
        (true, None) => return Err("The pairwise comparisons need a tree.".into()),
        (true, tree) => tree,
        (false, _) => None,
    };
    let (used, with): (Vec<usize>, Vec<bool>) = found
        .values
        .iter()
        .enumerate()
        .filter_map(|(i, v)| v.map(|v| (i, v)))
        .unzip();
    let positive = with.iter().filter(|&&w| w).count();
    for (count, lacking) in [(positive, "with"), (used.len() - positive, "without")] {
        if count == 0 {
            return Err(format!(
                "The trait '{}' has no isolate {lacking} it among those with a value, so there is nothing to compare.",
                found.name
            ));
        }
    }
    let units = units(matrix, &used, o.collapse);
    let factorials = LnFactorials::new(used.len());
    let tables: Vec<Table> = units
        .iter()
        .map(|u| Table::count(&u.present, with.iter().map(|&w| Some(w))))
        .collect();
    let ln_p: Vec<f64> = tables.iter().map(|t| ln_fisher(&factorials, t)).collect();
    let ln_benjamini = ln_benjamini_hochberg(&ln_p);
    let passes = |hit: &Hit, stage: &[Filter]| {
        o.cuts
            .iter()
            .filter(|(f, _)| stage.contains(f))
            .all(|&(f, cut)| {
                let pair = hit.pairwise.as_ref();
                let value = match f {
                    Filter::Individual => Some(hit.p()),
                    Filter::Bonferroni => Some(hit.bonferroni()),
                    Filter::Benjamini => Some(hit.benjamini()),
                    Filter::BestPairwise => pair.map(|w| w.best_p),
                    Filter::EntirePairwise => pair.map(|w| w.entire_p),
                    Filter::Empirical => hit.empirical,
                };
                value.is_some_and(|v| v <= cut)
            })
    };
    // the cheap tests first: only the genes that pass them are looked at on the tree
    let mut kept: Vec<(usize, Hit)> = units
        .iter()
        .enumerate()
        .map(|(i, u)| {
            let hit = Hit {
                gene: u.gene.clone(),
                other: u.other.clone(),
                annotation: u.annotation.clone(),
                table: tables[i],
                ln_p: ln_p[i],
                ln_bonferroni: ln_bonferroni(ln_p[i], units.len()),
                ln_benjamini: ln_benjamini[i],
                pairwise: None,
                empirical: None,
            };
            (i, hit)
        })
        .filter(|(_, hit)| {
            passes(
                hit,
                &[Filter::Individual, Filter::Bonferroni, Filter::Benjamini],
            )
        })
        .collect();
    if let Some(tree) = tree {
        let placed = Placed {
            tree,
            used: &used,
            all: matrix.isolates.len(),
        };
        let compared = par_map(&kept, |(i, hit)| {
            let states = placed.states(&units[*i].present, &with);
            let pairs = tree.compare(&states, goes_with(&hit.table));
            let test = |supporting| binomial(&factorials, supporting, pairs.total);
            let fewest = pairs.total - pairs.opposing;
            // there are no more pairs than half the isolates, so the factorials reach
            Pairwise {
                pairs,
                best_p: test(pairs.supporting),
                worst_p: test(fewest),
                // the number of the range that is nearest a half has the largest p value
                entire_p: test((pairs.total / 2).clamp(fewest, pairs.supporting)),
            }
        });
        for ((_, hit), pairwise) in kept.iter_mut().zip(compared) {
            hit.pairwise = Some(pairwise);
        }
        kept.retain(|(_, hit)| passes(hit, &[Filter::BestPairwise, Filter::EntirePairwise]));
        if o.permutations > 0 {
            let ranked = par_map(&kept, |(i, hit)| {
                let observed = hit
                    .pairwise
                    .as_ref()
                    .map_or_else(Pairs::default, |w| w.pairs);
                // a stream of its own for each gene, so that the cores do not change the answer
                let seed = o
                    .seed
                    .wrapping_add((*i as u64 + 1).wrapping_mul(0x9E37_79B9_7F4A_7C15));
                placed.empirical(&units[*i].present, &with, observed, o.permutations, seed)
            });
            for ((_, hit), empirical) in kept.iter_mut().zip(ranked) {
                hit.empirical = Some(empirical);
            }
            kept.retain(|(_, hit)| passes(hit, &[Filter::Empirical]));
        }
    }
    let best = |h: &Hit| h.pairwise.as_ref().map_or(1.0, |w| w.best_p);
    // a stable sort: genes that tie keep the order of the table
    kept.sort_by(|(_, a), (_, b)| a.ln_p.total_cmp(&b.ln_p).then(best(a).total_cmp(&best(b))));
    kept.truncate(o.max_hits.unwrap_or(usize::MAX));
    Ok(Report {
        name: found.name.clone(),
        isolates: used.len(),
        positive,
        tested: units.len(),
        hits: kept.into_iter().map(|(_, hit)| hit).collect(),
    })
}

#[cfg(test)]
mod tests;
