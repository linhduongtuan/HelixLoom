//! The search for a tree in the manner of IQ-TREE's stochastic algorithm (Nguyen, Schmidt, von Haeseler and Minh, *Mol. Biol. Evol.*
//! 32:268-274, 2015; the paper only, none of its program's source was read): a hill climb over nearest-neighbour interchanges that
//! makes every interchange that helps in one round, each scored from the four subtrees around its branch (`nni`, `parts`); then the
//! best trees found so far (a few, each with splits of its own) are perturbed with random interchanges and climbed again, over and
//! over, until a number of perturbations in a row has found nothing better than the best tree. Every number that is not the data's
//! is a constant of this file or of `Settings`, and the random numbers come from a seed: the same alignment gives the same tree.
//! Written for the processor; where the likelihood is on GPUs, which keep no parts of the whole tree, the older search does the work.

mod climb;
#[cfg(test)]
mod measure;
mod newton;
mod nni;
mod parts;
mod smooth;
#[cfg(test)]
mod tests;

use super::{Matrix, Sites, Tree};
use crate::seq::tree::{splits, Rng};
use climb::{climb, movable};
use parts::Cache;
use smooth::smooth;
use std::collections::HashSet;

/// How many local tops are kept, as IQ-TREE keeps them.
const KEPT: usize = 5;
/// Perturbations in a row that must find nothing better for the search to stop, as IQ-TREE's.
const STALL: usize = 100;
/// The share of a tree's inner branches that are given a random interchange in a perturbation, as IQ-TREE's 0.5 (n - 3).
const PERTURBED: f64 = 0.5;
/// The fewest random interchanges of a perturbation.
const FEWEST_PERTURBED: f64 = 2.0;
const SEED: u64 = 20_261_209;
/// What a search may take in memory, in bytes: beyond it the older search is used.
const MEMORY: f64 = 1.5e9;
/// How many times the parts of the tree (`Cache::bytes`) a whole search takes: measured at 2.4 on 40 tips, from 200 to 6,000
/// patterns (the weights of a scan, the partials of the whole tree and the copies of the workers make up the rest).
const PEAK_OVER_PARTS: f64 = 2.5;
/// The work a search may do, as hill climbs times inner branches times patterns: what sets the most climbs for a tree.
/// (Measured on a Mac with ten cores: see `docs/TREES.md`.)
const WORK: f64 = 4.0e7;
/// The fewest and the most climbs, whatever the size: the first climb from the starting tree is always made.
const FEWEST_CLIMBS: usize = 6;
const MOST_CLIMBS: usize = 1000;
/// Walks that set the branch lengths of the tree that is returned, at the most.
const FINAL_SMOOTHINGS: usize = 8;

/// The model and the alignment, which a search holds fixed.
pub(super) struct Env<'a> {
    pub(super) sites: &'a Sites,
    pub(super) q: &'a Matrix,
    pub(super) freqs: &'a [f64; 4],
}

#[derive(Clone, Debug)]
pub(super) struct Settings {
    pub(super) seed: u64,
    /// Local tops kept.
    pub(super) kept: usize,
    /// Perturbations in a row without a better tree that end the search.
    pub(super) stall: usize,
    /// Hill climbs at the most (the first one included).
    pub(super) climbs: usize,
    /// The share of the inner branches that a perturbation gives a random interchange.
    pub(super) perturbed: f64,
}

impl Settings {
    /// The settings for a tree with this many tips and an alignment with this many patterns: as many climbs as `WORK` allows
    /// for a tree of that size, so that the time a search takes does not grow with the square of the tree.
    pub(super) fn for_size(tips: usize, patterns: usize) -> Settings {
        let per_climb = (tips.max(4) - 3) as f64 * patterns.max(1) as f64;
        Settings {
            seed: SEED,
            kept: KEPT,
            stall: STALL,
            climbs: ((WORK / per_climb) as usize).clamp(FEWEST_CLIMBS, MOST_CLIMBS),
            perturbed: PERTURBED,
        }
    }
}

/// What a search found.
pub(super) struct Found {
    #[cfg_attr(not(test), allow(dead_code))]
    pub(super) ln_l: f64,
    /// In words: how many climbs and why it stopped.
    pub(super) report: String,
}

/// Why the stochastic search cannot be used for this tree and alignment, if it cannot: it would not fit in memory.
pub(super) fn unsuitable(tree: &Tree, sites: &Sites) -> Option<String> {
    let bytes = Cache::bytes(tree, sites) * PEAK_OVER_PARTS;
    (bytes > MEMORY).then(|| {
        format!(
            "the search would take about {:.1} GB of memory",
            bytes / 1e9
        )
    })
}

/// A local top: a tree that no interchange helps, with the splits that tell it from another.
struct Top {
    tree: Tree,
    ln_l: f64,
    splits: HashSet<Vec<usize>>,
}

/// The best trees found, best first, each a different shape.
struct Tops {
    list: Vec<Top>,
    kept: usize,
    names: Vec<String>,
}

impl Tops {
    fn offer(&mut self, tree: &Tree, ln_l: f64) {
        let key = splits(&tree.to_node(&self.names), &self.names);
        let top = Top {
            tree: tree.clone(),
            ln_l,
            splits: key,
        };
        match self.list.iter().position(|t| t.splits == top.splits) {
            // the same shape again: the lengths are better, or they are not
            Some(at) if self.list[at].ln_l >= ln_l => return,
            Some(at) => {
                self.list.remove(at);
            }
            None if self.list.len() >= self.kept
                && self.list.last().is_some_and(|w| w.ln_l >= ln_l) =>
            {
                return
            }
            None => {}
        }
        self.list.push(top);
        self.list.sort_by(|a, b| b.ln_l.total_cmp(&a.ln_l));
        self.list.truncate(self.kept);
    }

    fn best(&self) -> Option<&Top> {
        self.list.first()
    }
}

/// Gives `count` random interchanges to `tree`; the branches they were made on.
fn perturb(tree: &mut Tree, rng: &mut Rng, count: usize) -> Vec<(usize, usize)> {
    let mut made = Vec::new();
    for _ in 0..count {
        let edges = movable(tree);
        if edges.is_empty() {
            break;
        }
        let (u, v) = edges[rng.below(edges.len())];
        if tree.swap_across(u, v, rng.below(2)) {
            made.push((u, v));
        }
    }
    made
}

/// Searches for the tree of highest likelihood, starting from `tree`, which is replaced by the best found, with its branch lengths set.
pub(super) fn search(
    tree: &mut Tree,
    sites: &Sites,
    q: &Matrix,
    freqs: &[f64; 4],
    settings: &Settings,
) -> Found {
    let env = Env { sites, q, freqs };
    let inner = movable(tree).len();
    if inner == 0 {
        let ln_l = smooth(tree, &env, FINAL_SMOOTHINGS);
        return Found {
            ln_l,
            report: "stochastic nearest-neighbour search: no inner branch that an interchange could change, so the tree is the only one of its shape".into(),
        };
    }
    let first = climb(tree, &env, None);
    let mut tops = Tops {
        list: Vec::new(),
        kept: settings.kept.max(1),
        names: (0..tree.tips).map(|i| i.to_string()).collect(),
    };
    tops.offer(tree, first);
    let mut rng = Rng::new(settings.seed);
    let (mut climbs, mut stalled) = (1, 0);
    // never fewer than two: one interchange from a top is climbed back to that top (a tree of five tips, which has fifteen shapes,
    // is searched in vain by perturbations of one, as the tests found)
    let count = ((tree.tips.max(3) - 3) as f64 * settings.perturbed)
        .round()
        .max(FEWEST_PERTURBED) as usize;
    // with one inner branch the climb has tried all three trees there are
    let searching = inner >= 2;
    while searching && stalled < settings.stall && climbs < settings.climbs {
        let at = rng.below(tops.list.len());
        let mut next = tops.list[at].tree.clone();
        let tags = perturb(&mut next, &mut rng, count);
        let ln_l = climb(&mut next, &env, Some(tags));
        climbs += 1;
        let best = tops.best().map_or(f64::NEG_INFINITY, |t| t.ln_l);
        stalled = if ln_l > best + super::NNI_MIN_GAIN {
            0
        } else {
            stalled + 1
        };
        tops.offer(&next, ln_l);
    }
    if let Some(top) = tops.best() {
        *tree = top.tree.clone();
    }
    let ln_l = smooth(tree, &env, FINAL_SMOOTHINGS);
    let why = if !searching {
        "the one inner branch has only three trees, and the climb tried them".to_string()
    } else if stalled >= settings.stall {
        format!(
            "{} perturbations in a row found nothing better",
            settings.stall
        )
    } else {
        format!(
            "the limit of {} climbs, set by the size of the tree and the alignment, was reached",
            settings.climbs
        )
    };
    Found {
        ln_l,
        report: format!(
            "stochastic nearest-neighbour search: {climbs} hill climbs, ln L {ln_l:.2} (the first climb alone: {first:.2}); stopped because {why}"
        ),
    }
}
