//! Tests of the guards of the search, written after a review: each fails when the guard it is named for is taken out
//! (the one on the degrees of nodes in `nni.rs` is three checks that cover each other, so none fails when only one is taken out).
use super::*;

/// A tree that is a tree, whose inner nodes all have three neighbours.
fn binary(tree: &Tree) -> bool {
    is_a_tree(tree) && tree.adj[tree.tips..].iter().all(|n| n.len() == 3)
}

#[test]
fn two_improving_interchanges_a_step_apart_are_not_made_together_and_the_tree_stays_a_tree() {
    // Real trees, a few interchanges off the truth: in most of them two moves that both help have different branches but share
    // a neighbour (so a rule that looked at the two ends of each branch only would take both, and the second would find the
    // subtree it was to trade already gone).
    let (mut apart, mut broken_without) = (0, 0);
    for seed in 0..40u64 {
        let tips = 24 + (seed % 5) as usize * 10;
        let (truth, sites, q) = setup(tips, 300, 7000 + seed);
        let freqs = sites.freqs;
        let env = Env {
            sites: &sites,
            q: &q,
            freqs: &freqs,
        };
        let mut wrong = truth;
        perturb(
            &mut wrong,
            &mut Rng::new(seed + 1),
            4 + (seed % 12) as usize,
        );
        let edges = wrong.edges();
        optimize_edges(&mut wrong, &edges, 2, &sites, &q, &freqs);
        let found = scored(&wrong, &env, &movable(&wrong));
        for (i, a) in found.iter().enumerate() {
            for b in &found[i + 1..] {
                let ends = [a.u, a.v].iter().any(|n| [b.u, b.v].contains(n));
                if !ends && a.nodes.iter().any(|n| b.nodes.contains(n)) {
                    apart += 1;
                }
            }
        }
        let chosen = select(&found);
        assert!(
            binary(&made(&wrong, &chosen)),
            "seed {seed}: the moves chosen do not make a tree"
        );
        // what taking every move whose branch does not touch a chosen one would have made
        let mut ends: HashSet<usize> = HashSet::new();
        let by_ends: Vec<&Move> = found
            .iter()
            .filter(|m| {
                let free = !m.nodes[..2].iter().any(|n| ends.contains(n));
                if free {
                    ends.extend(m.nodes[..2].iter().copied());
                }
                free
            })
            .collect();
        broken_without += usize::from(!binary(&made(&wrong, &by_ends)));
    }
    assert!(
        apart > 0,
        "no two moves a step apart came up: the test says nothing"
    );
    assert!(
        broken_without > 0,
        "taking both would have been harmless on all of them"
    );
}

#[test]
fn a_branch_of_no_length_is_as_short_as_a_branch_may_be_in_the_parts_as_it_is_in_the_whole_tree() {
    let (mut tree, msa) = random_case(9, 200, 31);
    let edges = tree.edges();
    for at in [0usize, 4] {
        tree.set_length(edges[at].0, edges[at].1, 0.0);
    }
    // two tips on one node, both of no length: where they differ in a column, one state must still be possible at the node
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
    let freqs = sites.freqs;
    let env = Env {
        sites: &sites,
        q: &q,
        freqs: &freqs,
    };
    let whole = tree.ln_likelihood(&sites, &q, &freqs);
    assert!(whole.is_finite());
    let cache = Cache::new(&tree, &sites, &q);
    for (u, v) in movable(&tree) {
        let here = Quartet::of(&tree, &cache, u, v).expect("an inner branch");
        let local = here.ln_l(&env);
        assert!(
            (local - whole).abs() < 1e-8,
            "{u}-{v}: {local} against {whole}"
        );
    }
}

#[test]
fn newtons_method_does_not_need_a_start_that_is_a_length() {
    for (tips, columns, seed) in [(9usize, 300usize, 52u64), (15, 200, 53)] {
        let (tree, sites, q) = setup(tips, columns, seed);
        let freqs = sites.freqs;
        let env = Env {
            sites: &sites,
            q: &q,
            freqs: &freqs,
        };
        for (a, b) in tree.edges() {
            let scan = EdgeScan::new(&tree, a, b, &sites, &q, &freqs);
            let best = golden(
                |x| scan.ln_likelihood(&sites, &q, x.exp()),
                MIN_BRANCH.ln(),
                MAX_BRANCH.ln(),
                1e-9,
            );
            let top = scan.ln_likelihood(&sites, &q, best.exp());
            // no length, a length below zero, no number, and beyond the longest: as good as from a start that is a length
            for start in [0.0, -1.0, f64::NAN, f64::INFINITY, 1e300] {
                let got = scan.ln_likelihood(&sites, &q, best_length(&scan, &env, start));
                assert!(
                    (top - got).abs() < 1e-9,
                    "{tips} tips, branch {a}-{b} from {start}: {got} against {top}"
                );
            }
        }
    }
}

/// `tree` with the inner branch `u`-`v` taken out: `v`'s other neighbours go to `u`, which has four or more neighbours then
/// (`v` stays as a node of no neighbours, so that the numbering holds).
fn contracted(tree: &Tree, u: usize, v: usize) -> Tree {
    let mut out = tree.clone();
    let moved: Vec<(usize, f64)> = out.adj[v].iter().copied().filter(|e| e.0 != u).collect();
    out.adj[u].retain(|e| e.0 != v);
    for &(w, l) in &moved {
        out.adj[u].push((w, l));
        out.adj[w]
            .iter_mut()
            .filter(|e| e.0 == v)
            .for_each(|e| *e = (u, l));
    }
    out.adj[v].clear();
    out
}

#[test]
fn a_node_of_four_neighbours_beside_inner_nodes_is_left_as_it_is_while_the_rest_is_searched() {
    let (tree, msa) = random_case(10, 200, 38);
    let sites = columns_of(&msa).expect("columns");
    let q = rate_matrix(2.0, &sites.freqs);
    let (u, v) = *tree
        .edges()
        .iter()
        .find(|&&(a, b)| a >= tree.tips && b >= tree.tips)
        .expect("an inner branch");
    let mut four = contracted(&tree, u, v);
    let before = four.ln_likelihood(&sites, &q, &sites.freqs);
    let found = run(&mut four, &sites, &q, SEED);
    assert_eq!(
        four.adj[u].len(),
        4,
        "the node of four neighbours is where it was"
    );
    assert!(four.adj[tree.tips..]
        .iter()
        .enumerate()
        .all(|(k, n)| tree.tips + k == v || n.len() == 3 || tree.tips + k == u));
    assert!(found.ln_l >= before - 1e-9);
    assert!((four.ln_likelihood(&sites, &q, &sites.freqs) - found.ln_l).abs() < 1e-6);
}

#[test]
fn a_tree_that_a_search_would_not_fit_in_memory_is_left_to_the_older_search_and_says_why() {
    // 100 tips have 394 directions of branches: a search takes 2.5 times the parts at 40 bytes a pattern, so it is past 1.5 GB
    // from about 38,000 patterns on (the patterns themselves are not looked at, so empty ones stand in for them)
    let (tree, msa) = random_case(100, 20, 3);
    let mut sites = columns_of(&msa).expect("columns");
    sites.patterns = vec![Vec::new(); 30_000];
    assert_eq!(unsuitable(&tree, &sites), None);
    sites.patterns = vec![Vec::new(); 40_000];
    let why = unsuitable(&tree, &sites).expect("too much for the memory");
    assert!(why.contains("1.6 GB"), "{why}");
}

#[test]
fn a_round_whose_moves_together_score_lower_than_the_best_alone_takes_the_best_alone() {
    // 36 tips and 30 columns, 14 interchanges off the truth (found by trying 1500 such cases: in 4 of them a round of several
    // moves, made together, ended lower than its best move made alone). Without the fall-back to the best move the climb stops
    // 1.5 below where it stops with it. The number is where the climb ends today, so it is a pin on this one path: if the
    // search is changed on purpose, take the new number, but it must not be lower than the best move alone would have given.
    let (mut wrong, sites, q) = setup(36, 30, 8000 + 492);
    perturb(&mut wrong, &mut Rng::new(492 + 1), 14);
    let freqs = sites.freqs;
    let env = Env {
        sites: &sites,
        q: &q,
        freqs: &freqs,
    };
    let ln_l = climb::climb(&mut wrong, &env, None);
    assert!(ln_l > -490.3, "the climb ended at {ln_l}");
    assert!(is_a_tree(&wrong));
}
