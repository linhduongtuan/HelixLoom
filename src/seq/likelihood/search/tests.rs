//! The search of the shape of a tree: each part against the whole tree's likelihood, then the search against every tree there is.

use super::climb::{made, movable, scored, select};
use super::newton::best_length;
use super::nni::{Move, Quartet};
use super::parts::Cache;
use super::smooth::smooth;
use super::*;
use crate::seq::likelihood::tests::{caterpillar, random_case, simulated, tree_of};
use crate::seq::likelihood::{
    golden, improve_topology, ml_tree, ml_tree_with, optimize_edges, rate_matrix,
    sites as columns_of, Climb, EdgeScan, MAX_BRANCH, MIN_BRANCH,
};
use crate::seq::msa::Msa;

/// A random tree and an alignment evolved along it (gaps and ambiguity codes in it), the columns of it, and an HKY85 matrix for them.
fn setup(tips: usize, columns: usize, seed: u64) -> (Tree, Sites, Matrix) {
    let (tree, msa) = random_case(tips, columns, seed);
    let sites = columns_of(&msa).expect("columns");
    let q = rate_matrix(2.0, &sites.freqs);
    (tree, sites, q)
}

/// Every branch of `tree` set well, by sweeps of the plain golden-section search of `optimize_edges`: the likelihood of its shape, to
/// about 1e-4.
fn fitted(tree: &Tree, sites: &Sites, q: &Matrix) -> f64 {
    let mut tree = tree.clone();
    let edges = tree.edges();
    optimize_edges(&mut tree, &edges, 15, sites, q, &sites.freqs);
    tree.ln_likelihood(sites, q, &sites.freqs)
}

/// Every branch of `tree` set to its best length, to nine digits of the length and until a sweep gains nothing: the log-likelihood of
/// the tree's shape, which two trees of one shape reach whatever lengths they start from.
fn exact_fit(tree: &Tree, sites: &Sites, q: &Matrix) -> f64 {
    let mut tree = tree.clone();
    let freqs = sites.freqs;
    let mut last = f64::NEG_INFINITY;
    for _ in 0..200 {
        for (a, b) in tree.edges() {
            let scan = EdgeScan::new(&tree, a, b, sites, q, &freqs);
            let best = golden(
                |x| scan.ln_likelihood(sites, q, x.exp()),
                MIN_BRANCH.ln(),
                MAX_BRANCH.ln(),
                1e-9,
            );
            tree.set_length(a, b, best.exp());
        }
        let now = tree.ln_likelihood(sites, q, &freqs);
        if now - last < 1e-10 {
            return now;
        }
        last = now;
    }
    last
}

/// Every unrooted tree of `tips` tips (each tip is added in the middle of every branch of the trees of one tip fewer), every
/// branch 0.1 long: 15 for five tips, 105 for six.
fn all_shapes(tips: usize) -> Vec<Tree> {
    let mut all = vec![vec![(0, tips, 0.1), (1, tips, 0.1), (2, tips, 0.1)]];
    for k in 3..tips {
        let middle = tips + k - 2;
        all = all
            .iter()
            .flat_map(|edges| {
                (0..edges.len()).map(move |at| {
                    let mut grown = edges.clone();
                    let (a, b, l) = grown[at];
                    grown[at] = (a, middle, l);
                    grown.push((middle, b, l));
                    grown.push((k, middle, l));
                    grown
                })
            })
            .collect();
    }
    all.iter().map(|edges| tree_of(tips, edges)).collect()
}

/// The likelihood of the best of all the trees of `tips` tips, to 1e-9: every shape is set well, and the best few are set to the end.
fn best_of_all(tips: usize, sites: &Sites, q: &Matrix) -> f64 {
    let mut ranked: Vec<(f64, Tree)> = all_shapes(tips)
        .into_iter()
        .map(|t| (fitted(&t, sites, q), t))
        .collect();
    ranked.sort_by(|a, b| b.0.total_cmp(&a.0));
    let top = ranked[0].0;
    ranked
        .iter()
        .filter(|r| r.0 > top - 1.0)
        .take(6)
        .map(|r| exact_fit(&r.1, sites, q))
        .fold(f64::NEG_INFINITY, f64::max)
}

fn shape(tree: &Tree) -> HashSet<Vec<usize>> {
    let names: Vec<String> = (0..tree.tips).map(|i| i.to_string()).collect();
    splits(&tree.to_node(&names), &names)
}

/// A tree that is a tree: every branch stored at both ends, once, with one length, and every node reached from tip 0.
fn is_a_tree(tree: &Tree) -> bool {
    let nodes = tree.adj.len();
    let ends: usize = tree.adj.iter().map(Vec::len).sum();
    let once = tree.adj.iter().enumerate().all(|(a, edges)| {
        edges.iter().all(|&(b, l)| {
            edges.iter().filter(|e| e.0 == b).count() == 1
                && tree.adj[b].iter().filter(|e| e.0 == a && e.1 == l).count() == 1
        })
    });
    let mut seen = vec![false; nodes];
    let mut stack = vec![0usize];
    while let Some(at) = stack.pop() {
        if !std::mem::replace(&mut seen[at], true) {
            stack.extend(tree.adj[at].iter().map(|e| e.0));
        }
    }
    ends == 2 * (nodes - 1) && once && seen.iter().all(|&s| s)
}

/// The search with the settings for the size of the tree, and this seed.
fn run(tree: &mut Tree, sites: &Sites, q: &Matrix, seed: u64) -> Found {
    let settings = Settings {
        seed,
        ..Settings::for_size(tree.tips, sites.patterns.len())
    };
    search(tree, sites, q, &sites.freqs, &settings)
}

#[test]
fn there_are_three_shapes_of_four_tips_fifteen_of_five_and_a_hundred_and_five_of_six() {
    for (tips, count) in [(4usize, 3usize), (5, 15), (6, 105)] {
        let all = all_shapes(tips);
        assert_eq!(all.len(), count);
        assert!(all.iter().all(is_a_tree));
        let distinct: HashSet<Vec<Vec<usize>>> = all
            .iter()
            .map(|t| {
                let mut s: Vec<Vec<usize>> = shape(t).into_iter().collect();
                s.sort();
                s
            })
            .collect();
        assert_eq!(distinct.len(), count);
    }
    // the chain that the tests start from is a tree (it had a branch twice, and a node alone, before)
    for tips in [4, 5, 9, 30] {
        assert!(is_a_tree(&caterpillar(tips)), "{tips} tips");
    }
}

#[test]
fn the_local_score_of_every_interchange_is_the_likelihood_of_the_whole_tree_with_those_five_branches_set(
) {
    let mut checked = 0;
    for (tips, columns, seed) in [
        (5usize, 200usize, 11u64),
        (8, 300, 12),
        (13, 250, 13),
        (21, 150, 14),
    ] {
        let (tree, sites, q) = setup(tips, columns, seed);
        let freqs = sites.freqs;
        let env = Env {
            sites: &sites,
            q: &q,
            freqs: &freqs,
        };
        let cache = Cache::new(&tree, &sites, &q);
        for (u, v) in movable(&tree) {
            let here = Quartet::of(&tree, &cache, u, v).expect("an inner branch");
            let whole = tree.ln_likelihood(&sites, &q, &freqs);
            assert!(
                (here.ln_l(&env) - whole).abs() < 1e-8,
                "{tips} tips, {u}-{v}, as it is"
            );
            for which in 0..2 {
                let mut other = here.swapped(which);
                let local = other.fit(&env);
                let mut real = tree.clone();
                assert!(real.swap_across(u, v, which));
                for ((a, b), length) in other.lengths() {
                    assert!(
                        real.adj[a].iter().any(|e| e.0 == b),
                        "the branch {a}-{b} is in the tree after the swap"
                    );
                    real.set_length(a, b, length);
                }
                let whole = real.ln_likelihood(&sites, &q, &freqs);
                assert!(
                    (local - whole).abs() < 1e-8,
                    "{tips} tips, {u}-{v}, swap {which}: {local} against {whole}"
                );
                checked += 1;
            }
        }
    }
    assert!(checked > 40, "{checked}");
}

#[test]
fn the_five_branches_come_out_as_the_sweep_over_the_whole_tree_sets_them() {
    for (tips, columns, seed) in [(6usize, 300usize, 41u64), (11, 250, 42), (17, 200, 43)] {
        let (tree, sites, q) = setup(tips, columns, seed);
        let freqs = sites.freqs;
        let env = Env {
            sites: &sites,
            q: &q,
            freqs: &freqs,
        };
        let cache = Cache::new(&tree, &sites, &q);
        for (u, v) in movable(&tree) {
            let here = Quartet::of(&tree, &cache, u, v).expect("an inner branch");
            for which in 0..2 {
                let local = here.swapped(which).fit(&env);
                let mut real = tree.clone();
                assert!(real.swap_across(u, v, which));
                let around = real.around(u, v);
                assert_eq!(around.len(), 5);
                optimize_edges(&mut real, &around, 1, &sites, &q, &freqs);
                let whole = real.ln_likelihood(&sites, &q, &freqs);
                // the same sweep, in the same order, with Newton's method in place of golden-section search: a length is found
                // to a millionth of its logarithm by one and to a thousandth by the other
                assert!(
                    (local - whole).abs() < 2e-3,
                    "{tips} tips, {u}-{v}, swap {which}: {local} against {whole}"
                );
            }
        }
    }
}

#[test]
fn newtons_method_finds_the_length_that_golden_section_search_finds_from_any_start() {
    for (tips, columns, seed) in [(4usize, 150usize, 51u64), (9, 300, 52), (15, 200, 53)] {
        let (tree, sites, q) = setup(tips, columns, seed);
        let freqs = sites.freqs;
        let env = Env {
            sites: &sites,
            q: &q,
            freqs: &freqs,
        };
        for (a, b) in tree.edges() {
            let scan = EdgeScan::new(&tree, a, b, &sites, &q, &freqs);
            let by_golden = golden(
                |x| scan.ln_likelihood(&sites, &q, x.exp()),
                MIN_BRANCH.ln(),
                MAX_BRANCH.ln(),
                1e-9,
            )
            .exp();
            let top = scan.ln_likelihood(&sites, &q, by_golden);
            for start in [MIN_BRANCH, 0.001, 0.1, 1.0, MAX_BRANCH, 1000.0] {
                let found = best_length(&scan, &env, start);
                let got = scan.ln_likelihood(&sites, &q, found);
                assert!(
                    (got - top).abs() < 1e-6,
                    "{tips} tips, branch {a}-{b} from {start}: {got} at {found} against {top} at {by_golden}"
                );
            }
        }
    }
}

#[test]
fn smoothing_the_tree_reaches_what_sweeps_of_the_whole_tree_reach_and_never_lowers_the_likelihood()
{
    for (tips, columns, seed) in [
        (4usize, 200usize, 61u64),
        (9, 300, 62),
        (16, 250, 63),
        (30, 120, 64),
    ] {
        let (truth, sites, q) = setup(tips, columns, seed);
        let freqs = sites.freqs;
        let env = Env {
            sites: &sites,
            q: &q,
            freqs: &freqs,
        };
        // from lengths that are all wrong, on the true shape and on a chain of the tips
        for start in [truth.clone(), caterpillar(tips)] {
            let flat = tree_of(
                tips,
                &start
                    .edges()
                    .iter()
                    .map(|&(a, b)| (a, b, 0.1))
                    .collect::<Vec<_>>(),
            );
            let mut by_walks = flat.clone();
            let mut last = by_walks.ln_likelihood(&sites, &q, &freqs);
            for _ in 0..30 {
                let now = smooth(&mut by_walks, &env, 1);
                assert!(now >= last - 1e-9, "{tips} tips: {last} then {now}");
                last = now;
            }
            let mut by_sweeps = flat;
            let edges = by_sweeps.edges();
            optimize_edges(&mut by_sweeps, &edges, 30, &sites, &q, &freqs);
            let sweeps = by_sweeps.ln_likelihood(&sites, &q, &freqs);
            assert!(
                (last - sweeps).abs() < 5e-3,
                "{tips} tips: {last} by walks, {sweeps} by sweeps"
            );
            assert!(last >= sweeps - 1e-3);
        }
    }
}

#[test]
fn from_a_chain_of_tips_and_from_several_seeds_the_search_ends_on_the_best_of_all_trees_where_the_older_climb_can_stop_short(
) {
    // short alignments, whose best tree the data hardly settle, are where a climb can end on a tree that is not the best
    let cases = [
        (5usize, 30usize, 75u64),
        (6, 30, 62),
        (6, 30, 69),
        (6, 150, 55),
        (5, 60, 21),
        (6, 60, 22),
    ];
    let mut older_fell_short = Vec::new();
    for (tips, columns, seed) in cases {
        let (_, sites, q) = setup(tips, columns, seed);
        let freqs = sites.freqs;
        let best = best_of_all(tips, &sites, &q);
        let all = all_shapes(tips);
        let starts = [
            caterpillar(tips),
            all[0].clone(),
            all[all.len() - 1].clone(),
        ];
        for (n, start) in starts.iter().enumerate() {
            let mut start = start.clone();
            let edges = start.edges();
            optimize_edges(&mut start, &edges, 2, &sites, &q, &freqs);
            if n == 0 {
                let mut older = start.clone();
                improve_topology(&mut older, &sites, &q, &freqs);
                if exact_fit(&older, &sites, &q) < best - 1e-6 {
                    older_fell_short.push((tips, columns, seed));
                }
            }
            for seed in [SEED, 1, 2] {
                let mut tree = start.clone();
                run(&mut tree, &sites, &q, seed);
                assert!(is_a_tree(&tree));
                let got = exact_fit(&tree, &sites, &q);
                assert!(
                    (got - best).abs() < 1e-6,
                    "{tips} tips, {columns} columns, start {n}, seed {seed}: {got} against the best of all, {best}"
                );
            }
        }
    }
    assert!(
        !older_fell_short.is_empty(),
        "the older climb reached the best tree from the chain in every case: it was meant to stop short in some"
    );
}

#[test]
fn the_same_seed_gives_the_same_tree_and_the_same_likelihood_twice() {
    let (_, sites, q) = setup(14, 250, 71);
    let mut start = caterpillar(14);
    let edges = start.edges();
    optimize_edges(&mut start, &edges, 2, &sites, &q, &sites.freqs);
    let (mut a, mut b) = (start.clone(), start.clone());
    let (found_a, found_b) = (run(&mut a, &sites, &q, 5), run(&mut b, &sites, &q, 5));
    assert_eq!(found_a.ln_l.to_bits(), found_b.ln_l.to_bits());
    assert_eq!(found_a.report, found_b.report);
    assert_eq!(a.adj, b.adj);
    // the whole program's answer, from the alignment: the same tree written the same way
    let msa = simulated();
    let (x, y) = (
        ml_tree(&msa).expect("a tree"),
        ml_tree(&msa).expect("a tree"),
    );
    assert_eq!(x.tree.newick(), y.tree.newick());
    assert_eq!(x.best.ln_l.to_bits(), y.best.ln_l.to_bits());
    assert_eq!(x.search, y.search);
}

#[test]
fn the_search_is_never_worse_than_the_older_one_on_twenty_random_cases() {
    let (mut better, mut equal) = (0, 0);
    for seed in 0..20u64 {
        let tips = 8 + (seed as usize * 5) % 9;
        let columns = 100 + 25 * (seed as usize % 8);
        let (_, sites, q) = setup(tips, columns, 300 + seed);
        let freqs = sites.freqs;
        let mut start = caterpillar(tips);
        let edges = start.edges();
        optimize_edges(&mut start, &edges, 2, &sites, &q, &freqs);
        let mut older = start.clone();
        improve_topology(&mut older, &sites, &q, &freqs);
        let mut newer = start;
        run(&mut newer, &sites, &q, SEED);
        let (old_l, new_l) = (fitted(&older, &sites, &q), fitted(&newer, &sites, &q));
        assert!(
            new_l >= old_l - 1e-3,
            "case {seed} ({tips} tips, {columns} columns): {new_l} against the older search's {old_l}"
        );
        if new_l > old_l + 1e-3 {
            better += 1;
        } else {
            equal += 1;
        }
    }
    // from a chain of tips the older climb cannot be right every time
    assert!(better >= 1, "{better} better, {equal} equal");
}

/// A move that was scored with these nodes and that gain, and nothing else that `select` looks at.
fn fake(nodes: [usize; 6], gain: f64) -> Move {
    Move {
        u: nodes[0],
        v: nodes[1],
        x: nodes[2],
        y: nodes[4],
        gain,
        ln_l: -100.0 + gain,
        lengths: [((0, 0), 0.1); 5],
        nodes,
    }
}

#[test]
fn two_interchanges_that_touch_are_not_both_made_from_the_same_scores() {
    let moves = [
        // the branch 10-11, with 12 and 13 at one end and 14 and 15 at the other
        fake([10, 11, 12, 13, 14, 15], 5.0),
        // the next branch along: shares the node 11
        fake([11, 16, 17, 18, 19, 20], 4.5),
        // a branch a step away, whose own neighbour is the first one's neighbour 12
        fake([30, 31, 12, 32, 33, 34], 4.0),
        // far from all of them
        fake([40, 41, 42, 43, 44, 45], 1.0),
        // far, but worse than the one that it touches
        fake([46, 47, 42, 48, 49, 50], 0.5),
    ];
    let chosen = select(&moves);
    let gains: Vec<f64> = chosen.iter().map(|m| m.gain).collect();
    assert_eq!(gains, vec![5.0, 1.0]);
}

#[test]
fn a_round_makes_every_interchange_that_helps_and_leaves_alone_those_that_touch_a_better_one() {
    let (truth, sites, q) = setup(60, 500, 81);
    let freqs = sites.freqs;
    let env = Env {
        sites: &sites,
        q: &q,
        freqs: &freqs,
    };
    let mut wrong = truth;
    let mut rng = Rng::new(9);
    assert!(!perturb(&mut wrong, &mut rng, 8).is_empty());
    let edges = wrong.edges();
    optimize_edges(&mut wrong, &edges, 3, &sites, &q, &freqs);
    let before = wrong.ln_likelihood(&sites, &q, &freqs);
    let found = scored(&wrong, &env, &movable(&wrong));
    let chosen = select(&found);
    assert!(
        chosen.len() >= 2 && chosen.len() < found.len(),
        "{} of {} chosen",
        chosen.len(),
        found.len()
    );
    // none of the chosen shares a node with another
    for (i, a) in chosen.iter().enumerate() {
        for b in &chosen[i + 1..] {
            assert!(a.nodes.iter().all(|n| !b.nodes.contains(n)));
        }
    }
    // each that was left out touches one that was chosen, and that one does better
    for m in found
        .iter()
        .filter(|m| !chosen.iter().any(|c| std::ptr::eq(*c, *m)))
    {
        assert!(chosen
            .iter()
            .any(|c| c.gain >= m.gain && c.nodes.iter().any(|n| m.nodes.contains(n))));
    }
    // made together they are a tree, and higher than the first alone
    let all = made(&wrong, &chosen);
    assert!(is_a_tree(&all));
    let after = all.ln_likelihood(&sites, &q, &freqs);
    assert!(after > before + chosen[0].gain, "{before} then {after}");
    // the first of them alone gives the likelihood it was scored with
    let one = made(&wrong, &chosen[..1]);
    assert!((one.ln_likelihood(&sites, &q, &freqs) - chosen[0].ln_l).abs() < 1e-8);
    // and the climb from there goes on to a tree that is a tree and is higher still
    let mut tree = wrong.clone();
    let ln_l = climb::climb(&mut tree, &env, None);
    assert!(
        is_a_tree(&tree) && ln_l > after - 1e-6,
        "{ln_l} against {after}"
    );
}

#[test]
fn the_best_trees_are_kept_one_of_each_shape_best_first() {
    let all = all_shapes(6);
    let mut tops = Tops {
        list: Vec::new(),
        kept: 5,
        names: (0..6).map(|i| i.to_string()).collect(),
    };
    for (k, tree) in all.iter().take(7).enumerate() {
        tops.offer(tree, -(k as f64));
    }
    let kept: Vec<f64> = tops.list.iter().map(|t| t.ln_l).collect();
    assert_eq!(kept, vec![0.0, -1.0, -2.0, -3.0, -4.0]);
    // a tree of a shape that is there, no better: not added; better: replaces it
    tops.offer(&all[2], -9.0);
    assert_eq!(tops.list.len(), 5);
    tops.offer(&all[2], 0.5);
    assert_eq!(tops.list.len(), 5);
    assert_eq!(tops.best().map(|t| t.ln_l), Some(0.5));
    // a new shape worse than the worst: not added; better than it: the worst goes
    tops.offer(&all[9], -10.0);
    assert!(tops.list.iter().all(|t| t.ln_l > -5.0));
    tops.offer(&all[9], -2.5);
    assert_eq!(tops.list.len(), 5);
    assert!(tops.list.iter().any(|t| t.ln_l == -2.5) && tops.list.iter().all(|t| t.ln_l != -4.0));
    assert!(tops.list.windows(2).all(|w| w[0].ln_l >= w[1].ln_l));
}

#[test]
fn a_perturbation_makes_the_interchanges_it_is_asked_for_and_leaves_a_tree() {
    let (tree, _, _) = setup(20, 50, 91);
    let mut rng = Rng::new(3);
    let mut moved = tree.clone();
    let tags = perturb(&mut moved, &mut rng, 8);
    assert_eq!(tags.len(), 8);
    assert!(is_a_tree(&moved));
    assert_ne!(shape(&moved), shape(&tree));
    let mut none = tree.clone();
    assert!(perturb(&mut none, &mut rng, 0).is_empty());
    assert_eq!(none.adj, tree.adj);
    // a tree with nothing to interchange stays as it is
    let mut star = Tree {
        adj: (0..5)
            .map(|_| vec![(5, 0.1)])
            .chain(std::iter::once((0..5).map(|i| (i, 0.1)).collect()))
            .collect(),
        tips: 5,
    };
    assert!(perturb(&mut star, &mut rng, 4).is_empty());
}

#[test]
fn the_number_of_climbs_follows_the_size_of_the_work_and_stays_between_its_bounds() {
    let climbs = |tips, patterns| Settings::for_size(tips, patterns).climbs;
    assert_eq!(climbs(4, 100), MOST_CLIMBS);
    assert_eq!(climbs(2000, 100_000), FEWEST_CLIMBS);
    let mut last = usize::MAX;
    for tips in [5, 10, 20, 40, 100, 200, 400, 1000] {
        let now = climbs(tips, 3000);
        assert!(now <= last && (FEWEST_CLIMBS..=MOST_CLIMBS).contains(&now));
        last = now;
    }
    assert!(
        climbs(100, 3000) > STALL,
        "a hundred tips are searched until the search stalls"
    );
    assert!(
        climbs(200, 5000) < STALL,
        "two hundred tips with a long alignment are cut short"
    );
}

#[test]
fn a_branch_of_no_length_a_saturated_one_and_columns_that_repeat_are_no_trouble() {
    let (mut tree, msa) = random_case(9, 200, 31);
    let edges = tree.edges();
    for (at, length) in [(0usize, 0.0), (4, 0.0), (7, 1000.0)] {
        tree.set_length(edges[at].0, edges[at].1, length);
    }
    // two tips on one node, both of no length: where they differ in a column, nothing can be the state of that node
    let cherry = (tree.tips..tree.adj.len())
        .find(|&n| tree.adj[n].iter().filter(|e| e.0 < tree.tips).count() >= 2)
        .expect("a pair of tips on a node");
    let pair: Vec<usize> = tree.adj[cherry]
        .iter()
        .map(|e| e.0)
        .filter(|&t| t < tree.tips)
        .take(2)
        .collect();
    for tip in pair {
        tree.set_length(cherry, tip, 0.0);
    }
    let sites = columns_of(&msa).expect("columns");
    let q = rate_matrix(2.0, &sites.freqs);
    let before = tree.ln_likelihood(&sites, &q, &sites.freqs);
    assert!(before.is_finite());
    let found = run(&mut tree, &sites, &q, SEED);
    assert!(is_a_tree(&tree));
    assert!(
        found.ln_l.is_finite() && found.ln_l >= before - 1e-9,
        "{before} then {}",
        found.ln_l
    );
    // every column twice over: twice the log-likelihood, and the same tree
    let doubled = Msa {
        names: msa.names.clone(),
        rows: msa
            .rows
            .iter()
            .map(|r| r.iter().flat_map(|&c| [c, c]).collect())
            .collect(),
    };
    let (alone, twice) = (
        ml_tree(&msa).expect("a tree"),
        ml_tree(&doubled).expect("a tree"),
    );
    assert!((twice.best.ln_l - 2.0 * alone.best.ln_l).abs() < 0.5);
    let names = msa.names.clone();
    assert_eq!(splits(&alone.tree, &names), splits(&twice.tree, &names));
    // an alignment of one kind of column, and of five
    let one = Msa {
        names: (0..7).map(|k| format!("t{k}")).collect(),
        rows: (0..7).map(|k| vec![b"ACGTACG"[k]; 5]).collect(),
    };
    assert!(ml_tree(&one).expect("a tree").best.ln_l.is_finite());
    let same = Msa {
        rows: vec![b"AAAAA".to_vec(); 7],
        ..one
    };
    assert!(ml_tree(&same).expect("a tree").best.ln_l.is_finite());
}

#[test]
fn three_and_four_tips_have_nothing_or_little_to_search_and_no_panic() {
    let (tree, sites, q) = setup(3, 60, 33);
    let mut three = tree.clone();
    let found = run(&mut three, &sites, &q, SEED);
    assert!(found.ln_l.is_finite());
    assert!(found.report.contains("no inner branch"), "{}", found.report);
    assert_eq!(shape(&three), shape(&tree));
    for tips in [3usize, 4] {
        let (_, msa) = random_case(tips, 80, 34 + tips as u64);
        let result = ml_tree(&msa).expect("a tree");
        assert!(result.best.ln_l.is_finite());
        assert!(result.search.starts_with("stochastic"), "{}", result.search);
    }
    // four tips: the one inner branch has three trees, and the climb tries all three
    let (four, sites, q) = setup(4, 300, 36);
    let mut wrong = four.clone();
    assert!(wrong.swap_across(4, 5, 0));
    let found = run(&mut wrong, &sites, &q, SEED);
    assert!(
        found.report.contains("only three trees"),
        "{}",
        found.report
    );
    let best = all_shapes(4)
        .iter()
        .map(|t| exact_fit(t, &sites, &q))
        .fold(f64::NEG_INFINITY, f64::max);
    assert!((exact_fit(&wrong, &sites, &q) - best).abs() < 1e-6);
}

#[test]
fn a_node_with_one_child_and_a_node_with_many_are_kept_and_not_interchanged() {
    let (tree, msa) = random_case(7, 150, 38);
    let sites = columns_of(&msa).expect("columns");
    let q = rate_matrix(2.0, &sites.freqs);
    // a node with two neighbours on a branch (what a rooted tree's root leaves behind)
    let mut one_child = tree.clone();
    let (a, b) = one_child.edges()[2];
    let length = one_child.length(a, b);
    let middle = one_child.adj.len();
    one_child
        .adj
        .push(vec![(a, length / 2.0), (b, length / 2.0)]);
    for (from, to) in [(a, b), (b, a)] {
        if let Some(e) = one_child.adj[from].iter_mut().find(|e| e.0 == to) {
            *e = (middle, length / 2.0);
        }
    }
    assert!(is_a_tree(&one_child));
    let before = one_child.ln_likelihood(&sites, &q, &sites.freqs);
    assert!(before.is_finite());
    let found = run(&mut one_child, &sites, &q, SEED);
    assert!(is_a_tree(&one_child));
    assert!(found.ln_l >= before - 1e-9);
    assert_eq!(
        one_child.adj[middle].len(),
        2,
        "the node with one child is where it was"
    );
    // six tips on one node: no inner branch at all
    let mut star = Tree {
        adj: (0..6)
            .map(|_| vec![(6, 0.1)])
            .chain(std::iter::once((0..6).map(|i| (i, 0.1)).collect()))
            .collect(),
        tips: 6,
    };
    let (_, star_msa) = random_case(6, 100, 39);
    let star_sites = columns_of(&star_msa).expect("columns");
    let star_q = rate_matrix(1.0, &star_sites.freqs);
    let found = run(&mut star, &star_sites, &star_q, SEED);
    assert!(found.ln_l.is_finite() && found.report.contains("no inner branch"));
}

#[test]
fn the_report_says_which_search_was_made_and_why_the_older_one_was_used() {
    let msa = simulated();
    let names = msa.names.clone();
    let newer = ml_tree(&msa).expect("a tree");
    assert!(
        newer
            .search
            .starts_with("stochastic nearest-neighbour search"),
        "{}",
        newer.search
    );
    assert!(newer.search.contains("hill climbs"));
    let older = ml_tree_with(&msa, |_| None, Climb::OneAtATime).expect("a tree");
    assert!(
        older.search.contains("one interchange at a time"),
        "{}",
        older.search
    );
    assert!(older.search.contains("asked for"));
    for found in [&newer, &older] {
        assert!(splits(&found.tree, &names).contains(&vec![2, 3]));
    }
    let (tree, sites, _) = setup(10, 100, 40);
    assert_eq!(unsuitable(&tree, &sites), None);
    assert_eq!(
        Cache::bytes(&tree, &sites),
        2.0 * (tree.edges().len() as f64) * sites.patterns.len() as f64 * 40.0
    );
}

mod guards;
