use super::*;
use crate::seq::newick::NwTree;
use crate::seq::pangwas::input::Gene;

/// A gene table and a trait over isolates `s1`, `s2` …: each gene a name and a string of '1' and '0', the trait '1', '0' or '-'.
fn data(genes: &[(&str, &str)], measured: &str) -> (Matrix, Trait) {
    let n = measured.len();
    let matrix = Matrix {
        isolates: (1..=n).map(|i| format!("s{i}")).collect(),
        genes: genes
            .iter()
            .map(|(name, pattern)| {
                assert_eq!(pattern.len(), n, "{name}");
                Gene {
                    name: name.to_string(),
                    other: format!("{name}_other"),
                    annotation: format!("{name} protein"),
                    present: pattern.bytes().map(|b| b == b'1').collect(),
                }
            })
            .collect(),
    };
    let found = Trait {
        name: "resistant".into(),
        values: measured
            .bytes()
            .map(|b| (b != b'-').then_some(b == b'1'))
            .collect(),
    };
    (matrix, found)
}

/// A balanced tree over the isolates in order.
fn balanced(names: &[String]) -> String {
    if names.len() == 1 {
        return names[0].clone();
    }
    let (left, right) = names.split_at(names.len().div_ceil(2));
    format!("({},{})", balanced(left), balanced(right))
}

fn tree_of(newick: &str, matrix: &Matrix) -> Phylogeny {
    let node = NwTree::parse_all(&format!("{newick};")).unwrap()[0].to_node();
    Phylogeny::new(&node, &matrix.isolates).unwrap()
}

fn all(cuts: &[(Filter, f64)]) -> Options {
    Options {
        cuts: cuts.to_vec(),
        pairwise: false,
        ..Options::default()
    }
}

fn names(r: &Report) -> Vec<&str> {
    r.hits.iter().map(|h| h.gene.as_str()).collect()
}

fn near(got: f64, want: f64) {
    assert!((got - want).abs() < 1e-9, "got {got}, want {want}");
}

#[test]
fn a_hit_holds_the_table_the_p_values_and_the_names() {
    let (m, t) = data(&[("a", "11110000"), ("b", "11101000")], "11110000");
    let r = analyse(&m, &t, None, &all(&[(Filter::Individual, 1.0)])).unwrap();
    assert_eq!(
        (r.name.as_str(), r.isolates, r.positive, r.tested),
        ("resistant", 8, 4, 2)
    );
    let a = &r.hits[0];
    assert_eq!(
        (a.gene.as_str(), a.other.as_str(), a.annotation.as_str()),
        ("a", "a_other", "a protein")
    );
    assert_eq!(
        a.table,
        Table {
            with_present: 4,
            without_present: 0,
            with_absent: 0,
            without_absent: 4
        }
    );
    near(a.p(), 2.0 / 70.0);
    near(a.bonferroni(), 4.0 / 70.0);
    near(a.benjamini(), 4.0 / 70.0);
    near(r.hits[1].p(), 34.0 / 70.0);
    near(r.hits[1].bonferroni(), 68.0 / 70.0);
    near(r.hits[1].benjamini(), 34.0 / 70.0);
    assert_eq!((a.pairwise.as_ref(), a.empirical), (None, None));
}

#[test]
fn genes_in_every_isolate_used_or_in_none_are_not_tested() {
    // the last isolate has no value for the trait: a gene it alone lacks, or has, says nothing
    let (m, t) = data(
        &[
            ("core", "1111110"),
            ("none", "0000001"),
            ("part", "1110000"),
        ],
        "111000-",
    );
    let r = analyse(&m, &t, None, &all(&[(Filter::Individual, 1.0)])).unwrap();
    assert_eq!((r.isolates, r.positive, r.tested), (6, 3, 1));
    assert_eq!(names(&r), ["part"]);
    assert_eq!(r.hits[0].table.without_absent, 3);
}

#[test]
fn a_trait_that_is_the_same_in_every_isolate_is_refused() {
    let (m, t) = data(&[("a", "1100")], "111-");
    let err = analyse(&m, &t, None, &all(&[(Filter::Individual, 1.0)])).unwrap_err();
    assert!(
        err.contains("resistant") && err.contains("without"),
        "{err}"
    );
    let (m, t) = data(&[("a", "1100")], "00--");
    let err = analyse(&m, &t, None, &all(&[(Filter::Individual, 1.0)])).unwrap_err();
    assert!(err.contains("with it"), "{err}");
}

#[test]
fn collapsing_joins_genes_that_are_in_the_same_isolates_and_tests_them_once() {
    let (m, t) = data(
        &[
            ("a", "11100010"),
            ("b", "10101010"),
            // the same as "a" in every isolate that is used
            ("c", "11100011"),
        ],
        "1110000-",
    );
    let each = analyse(&m, &t, None, &all(&[(Filter::Individual, 1.0)])).unwrap();
    assert_eq!(each.tested, 3);
    let o = Options {
        collapse: true,
        ..all(&[(Filter::Individual, 1.0)])
    };
    let r = analyse(&m, &t, None, &o).unwrap();
    assert_eq!(r.tested, 2);
    let joined = r.hits.iter().find(|h| h.gene.contains("a")).unwrap();
    assert_eq!(
        (
            joined.gene.as_str(),
            joined.other.as_str(),
            joined.annotation.as_str()
        ),
        ("a; c", "a_other; c_other", "a protein; c protein")
    );
    near(joined.bonferroni(), joined.p() * 2.0);
}

#[test]
fn each_naive_filter_keeps_the_genes_at_or_under_its_cut() {
    let (m, t) = data(&[("a", "11110000"), ("b", "11101000")], "11110000");
    let kept = |cuts: &[(Filter, f64)]| -> Vec<String> {
        let r = analyse(&m, &t, None, &all(cuts)).unwrap();
        r.hits.iter().map(|h| h.gene.clone()).collect()
    };
    assert_eq!(kept(&[(Filter::Individual, 0.05)]), ["a"]);
    assert_eq!(kept(&[(Filter::Individual, 2.0 / 70.0 + 1e-12)]), ["a"]);
    assert!(kept(&[(Filter::Individual, 0.02)]).is_empty());
    assert!(kept(&[(Filter::Bonferroni, 0.05)]).is_empty());
    assert_eq!(kept(&[(Filter::Bonferroni, 0.06)]), ["a"]);
    assert_eq!(kept(&[(Filter::Benjamini, 0.5)]), ["a", "b"]);
    assert_eq!(kept(&[(Filter::Benjamini, 0.1)]), ["a"]);
    // every filter must be passed
    assert!(kept(&[(Filter::Individual, 1.0), (Filter::Bonferroni, 0.01)]).is_empty());
}

/// Nine places where gene and trait change together: eight cherries with one pair of the supporting kind, and a clade of four
/// in which one pair of either kind can be taken.
fn many_changes() -> (Matrix, Trait, String) {
    let genes = format!("{}{}", "10".repeat(8), "1100");
    let measured = format!("{}{}", "10".repeat(8), "1010");
    let (m, t) = data(&[("g", &genes)], &measured);
    let cherries: Vec<String> = (0..8)
        .map(|i| format!("(s{},s{})", 2 * i + 1, 2 * i + 2))
        .collect();
    let tree = format!("({},((s17,s18),(s19,s20)))", balanced(&cherries));
    (m, t, tree)
}

#[test]
fn the_pairwise_comparisons_give_the_range_of_p_values_and_filter_on_it() {
    let (m, t, newick) = many_changes();
    let tree = tree_of(&newick, &m);
    let run = |cuts: &[(Filter, f64)]| {
        let o = Options {
            cuts: cuts.to_vec(),
            ..Options::default()
        };
        analyse(&m, &t, Some(&tree), &o).unwrap()
    };
    let r = run(&[(Filter::Individual, 1.0)]);
    let found = r.hits[0].pairwise.clone().unwrap();
    assert_eq!(
        found.pairs,
        Pairs {
            total: 9,
            supporting: 9,
            opposing: 1
        }
    );
    near(found.best_p, 2.0 / 512.0);
    near(found.worst_p, 20.0 / 512.0);
    assert_eq!(run(&[(Filter::BestPairwise, 0.01)]).hits.len(), 1);
    assert_eq!(run(&[(Filter::BestPairwise, 0.001)]).hits.len(), 0);
    assert_eq!(run(&[(Filter::EntirePairwise, 0.01)]).hits.len(), 0);
    assert_eq!(run(&[(Filter::EntirePairwise, 0.05)]).hits.len(), 1);
}

#[test]
fn a_gene_that_goes_against_the_trait_counts_the_other_pairs_as_supporting() {
    // the gene is in the isolates without the trait: its odds ratio is under 1
    let (m, t) = data(&[("g", "10101010")], "01010101");
    let tree = tree_of("(((s1,s2),(s3,s4)),((s5,s6),(s7,s8)))", &m);
    let o = Options {
        cuts: vec![(Filter::Individual, 1.0)],
        ..Options::default()
    };
    let r = analyse(&m, &t, Some(&tree), &o).unwrap();
    let found = r.hits[0].pairwise.clone().unwrap();
    assert_eq!(
        (
            found.pairs.total,
            found.pairs.supporting,
            found.pairs.opposing
        ),
        (4, 4, 0)
    );
    near(found.best_p, 0.125);
}

#[test]
fn the_lineage_gene_passes_fishers_test_and_fails_the_pairwise_one() {
    // 32 isolates in two clades of 16; the causal gene changes in every cherry of the first clade, the lineage gene once
    let measured = format!("{}{}", "10".repeat(8), "0".repeat(16));
    let lineage = format!("{}{}", "1".repeat(16), "0".repeat(16));
    let (m, t) = data(&[("causal", &measured), ("lineage", &lineage)], &measured);
    let tree = tree_of(&balanced(&m.isolates), &m);
    let run = |cuts: &[(Filter, f64)]| {
        let o = Options {
            cuts: cuts.to_vec(),
            ..Options::default()
        };
        analyse(&m, &t, Some(&tree), &o).unwrap()
    };
    let naive = run(&[(Filter::Individual, 0.05)]);
    assert_eq!(names(&naive), ["causal", "lineage"]);
    let causal = naive.hits[0].pairwise.clone().unwrap();
    let marker = naive.hits[1].pairwise.clone().unwrap();
    assert_eq!((causal.pairs.total, causal.pairs.supporting), (8, 8));
    assert_eq!((marker.pairs.total, marker.best_p), (1, 1.0));
    assert_eq!(names(&run(&[(Filter::EntirePairwise, 0.05)])), ["causal"]);
}

#[test]
fn hits_come_by_p_value_then_by_the_best_pairwise_p_value_and_can_be_cut_off() {
    // "near" and "far" have the same table, and so the same naive p value; only "far" changes in many places
    let measured = "1010101011110000";
    let near_ = "0000000011110000";
    let far = "1010101000000000";
    let (m, t) = data(
        &[("near", near_), ("far", far), ("strong", measured)],
        measured,
    );
    let tree = tree_of(&balanced(&m.isolates), &m);
    let o = Options {
        cuts: vec![(Filter::Individual, 1.0)],
        ..Options::default()
    };
    let r = analyse(&m, &t, Some(&tree), &o).unwrap();
    let pair = |g: &str| {
        r.hits
            .iter()
            .find(|h| h.gene == g)
            .and_then(|h| h.pairwise.clone())
            .unwrap()
    };
    assert_eq!(r.hits[1].ln_p, r.hits[2].ln_p);
    assert_eq!((pair("far").pairs.total, pair("near").pairs.total), (4, 1));
    assert!(pair("far").best_p < pair("near").best_p);
    assert_eq!(names(&r), ["strong", "far", "near"]);
    let two = Options {
        max_hits: Some(2),
        ..o
    };
    assert_eq!(
        names(&analyse(&m, &t, Some(&tree), &two).unwrap()),
        ["strong", "far"]
    );
}

#[test]
fn permuting_the_trait_ranks_the_association_among_those_by_chance() {
    let measured = "10".repeat(16);
    // a cherry of one kind for each cherry of the other
    let unrelated = "1001".repeat(8);
    // with the trait in ten cherries and against it in six
    let partly = format!("{}{}", "10".repeat(10), "01".repeat(6));
    let (m, t) = data(
        &[
            ("linked", &measured),
            ("unrelated", &unrelated),
            ("partly", &partly),
        ],
        &measured,
    );
    let tree = tree_of(&balanced(&m.isolates), &m);
    let o = Options {
        cuts: vec![(Filter::Individual, 1.0)],
        permutations: 199,
        ..Options::default()
    };
    let r = analyse(&m, &t, Some(&tree), &o).unwrap();
    let value = |r: &Report, g: &str| {
        r.hits
            .iter()
            .find(|h| h.gene == g)
            .and_then(|h| h.empirical)
            .unwrap()
    };
    let (linked, other) = (value(&r, "linked"), value(&r, "unrelated"));
    assert!(linked <= 0.05, "{linked}");
    assert!(other > 0.2, "{other}");
    // (r + 1) / (N + 1)
    for p in [linked, other] {
        let times = p * 200.0;
        assert!((times - times.round()).abs() < 1e-9 && times >= 1.0, "{p}");
    }
    assert_eq!(analyse(&m, &t, Some(&tree), &o).unwrap(), r);
    let again = Options {
        seed: 99,
        ..o.clone()
    };
    // a gene that chance reaches sometimes, and not always, tells the seeds apart
    let in_between = value(&r, "partly");
    assert!(in_between > linked && in_between < other, "{in_between}");
    assert_ne!(
        value(&analyse(&m, &t, Some(&tree), &again).unwrap(), "partly"),
        in_between
    );
    // none of 19 reaching it is a value of exactly 0.05, which that cut-off keeps
    let few = Options {
        cuts: vec![(Filter::Empirical, 0.05)],
        permutations: 19,
        ..o.clone()
    };
    let r = analyse(&m, &t, Some(&tree), &few).unwrap();
    assert_eq!((names(&r), value(&r, "linked")), (vec!["linked"], 0.05));
    let cut = Options {
        cuts: vec![(Filter::Empirical, 0.05)],
        ..o
    };
    assert_eq!(
        names(&analyse(&m, &t, Some(&tree), &cut).unwrap()),
        ["linked"]
    );
}

#[test]
fn a_permutation_that_ties_the_observed_share_counts_against_it() {
    // each of the six ways to place the two isolates with the trait among four gives a share of 1, in one direction or the other, as
    // the observed one does
    let (m, t) = data(&[("g", "1100")], "1100");
    let tree = tree_of("((s1,s2),(s3,s4))", &m);
    let o = Options {
        cuts: vec![(Filter::Individual, 1.0)],
        permutations: 300,
        ..Options::default()
    };
    let r = analyse(&m, &t, Some(&tree), &o).unwrap();
    let p = r.hits[0].empirical.unwrap();
    assert_eq!(p, 1.0);
}

#[test]
fn filters_that_need_what_was_not_asked_for_are_refused() {
    let (m, t, newick) = many_changes();
    let tree = tree_of(&newick, &m);
    let refused = |o: Options, tree: Option<&Phylogeny>, needle: &str| {
        let err = analyse(&m, &t, tree, &o).unwrap_err();
        assert!(err.contains(needle), "{err}");
    };
    refused(all(&[(Filter::BestPairwise, 0.05)]), None, "pairwise");
    refused(all(&[(Filter::EntirePairwise, 0.05)]), None, "pairwise");
    refused(all(&[(Filter::Empirical, 0.05)]), None, "permutations");
    refused(Options::default(), None, "tree");
    let o = Options {
        permutations: 5,
        ..all(&[(Filter::Individual, 0.05)])
    };
    refused(o, Some(&tree), "permutations");
}

#[test]
fn the_tree_from_the_genes_joins_the_isolates_that_share_the_most() {
    let (m, _) = data(
        &[("a", "1100"), ("b", "1100"), ("c", "0011"), ("d", "1000")],
        "0000",
    );
    let tree = upgma_tree(&m).unwrap();
    let newick = tree.newick();
    // s1 and s2 differ in one gene of four, s3 and s4 in none
    assert!(newick.contains("(s3:0.000000,s4:0.000000)"), "{newick}");
    assert!(newick.contains("(s1:0.125000,s2:0.125000)"), "{newick}");
    let (one, _) = data(&[("a", "1")], "0");
    assert!(upgma_tree(&one).is_err());
}

#[test]
fn more_isolates_than_a_word_of_bits_are_told_apart() {
    // the 70th isolate differs from the rest only in the 70th gene; the 6th, which all have, sits at the same bit of the first word
    let n = 70;
    let genes: Vec<(String, String)> = (0..70)
        .map(|g| {
            let pattern: String = (0..n)
                .map(|i| {
                    if g == 5 || (i == g && g == 69) {
                        '1'
                    } else {
                        '0'
                    }
                })
                .collect();
            (format!("g{g}"), pattern)
        })
        .collect();
    let borrowed: Vec<(&str, &str)> = genes
        .iter()
        .map(|(a, b)| (a.as_str(), b.as_str()))
        .collect();
    let (m, _) = data(&borrowed, &"0".repeat(n));
    let tree = upgma_tree(&m).unwrap();
    // it joins last, at half of one gene in 70
    let last = tree
        .children
        .iter()
        .find(|c| c.name == "s70")
        .expect("joined at the root");
    assert!((last.length - 0.5 / 70.0).abs() < 1e-9, "{}", last.length);
}

#[test]
fn a_shuffle_makes_every_order_about_as_often_as_every_other() {
    let mut random = Rng::new(11);
    let mut seen: HashMap<[u8; 4], usize> = HashMap::new();
    for _ in 0..24_000 {
        let mut order = [0, 1, 2, 3];
        shuffle(&mut order, &mut random);
        *seen.entry(order).or_default() += 1;
    }
    assert_eq!(seen.len(), 24);
    assert!(seen.values().all(|&n| (850..1150).contains(&n)), "{seen:?}");
}

#[test]
fn the_best_p_value_counts_the_supporting_pairs_and_not_all_pairs() {
    // two supporting pairs and one opposing, and no other way to take three
    let (m, t) = data(&[("g", "101010")], "101001");
    let tree = tree_of("((s1,s2),((s3,s4),(s5,s6)))", &m);
    let o = Options {
        cuts: vec![(Filter::Individual, 1.0)],
        ..Options::default()
    };
    let r = analyse(&m, &t, Some(&tree), &o).unwrap();
    let found = r.hits[0].pairwise.clone().unwrap();
    assert_eq!(
        (
            found.pairs.total,
            found.pairs.supporting,
            found.pairs.opposing
        ),
        (3, 2, 1)
    );
    assert_eq!((found.best_p, found.worst_p), (1.0, 1.0));
}

#[test]
fn a_range_of_pairs_that_holds_a_half_passes_the_best_filter_and_not_the_entire_one() {
    // eight clades, in each of which the one pair can be taken of either kind
    let (m, t) = data(&[("g", &"1100".repeat(8))], &"1010".repeat(8));
    let tree = tree_of(&balanced(&m.isolates), &m);
    let run = |cut: Filter| {
        let o = Options {
            cuts: vec![(cut, 0.05)],
            ..Options::default()
        };
        analyse(&m, &t, Some(&tree), &o).unwrap().hits
    };
    let best = run(Filter::BestPairwise);
    let found = best[0].pairwise.clone().unwrap();
    assert_eq!(
        (
            found.pairs.total,
            found.pairs.supporting,
            found.pairs.opposing
        ),
        (8, 8, 8)
    );
    near(found.best_p, 2.0 / 256.0);
    near(found.worst_p, 2.0 / 256.0);
    near(found.entire_p, 1.0);
    assert!(run(Filter::EntirePairwise).is_empty());
}

#[test]
fn the_chance_of_an_unrelated_gene_passing_the_permutations_is_no_more_than_the_cut_off() {
    // made-up genes and traits that have nothing to do with each other, 40 isolates
    let mut random = Rng::new(5);
    let (mut trials, mut passed) = (0, 0);
    while trials < 600 {
        let mut coins = || -> String {
            (0..40)
                .map(|_| if random.below(2) == 1 { '1' } else { '0' })
                .collect()
        };
        let (gene, measured) = (coins(), coins());
        let (m, t) = data(&[("g", &gene)], &measured);
        let tree = tree_of(&balanced(&m.isolates), &m);
        let o = Options {
            cuts: vec![(Filter::Individual, 1.0)],
            permutations: 99,
            seed: trials + 1,
            ..Options::default()
        };
        let r = analyse(&m, &t, Some(&tree), &o).unwrap();
        trials += 1;
        passed += u32::from(r.hits[0].empirical.unwrap() <= 0.05);
    }
    // 30 are expected at most; 43 and more was what holding the observed direction gave
    assert!(passed <= 36, "{passed} of {trials}");
}

#[test]
fn genes_whose_p_values_are_too_small_for_a_number_still_come_in_their_order() {
    // 1,100 isolates, half with the trait; one gene has one exception on each side, and comes first in the table
    let measured = format!("{}{}", "1".repeat(550), "0".repeat(550));
    let but_one = format!("{}01{}", "1".repeat(549), "0".repeat(549));
    let (m, t) = data(&[("but_one", &but_one), ("perfect", &measured)], &measured);
    let r = analyse(&m, &t, None, &all(&[(Filter::Individual, 0.05)])).unwrap();
    assert_eq!(names(&r), ["perfect", "but_one"]);
    assert_eq!((r.hits[0].p(), r.hits[1].p()), (0.0, 0.0));
    assert!(r.hits[0].ln_p < r.hits[1].ln_p);
}

#[test]
fn an_odds_ratio_of_one_counts_the_pairs_of_gene_and_trait_together_as_supporting() {
    // two isolates of each of the four kinds; two pairs of one kind can be taken and one of the other
    let (m, t) = data(&[("g", "10101100")], "10100011");
    let tree = tree_of("(((s1,s2),(s3,s4)),((s5,s6),(s7,s8)))", &m);
    let o = Options {
        cuts: vec![(Filter::Individual, 1.0)],
        ..Options::default()
    };
    let r = analyse(&m, &t, Some(&tree), &o).unwrap();
    near(r.hits[0].table.odds_ratio(), 1.0);
    let found = r.hits[0].pairwise.clone().unwrap();
    assert_eq!(
        (
            found.pairs.total,
            found.pairs.supporting,
            found.pairs.opposing
        ),
        (3, 2, 1)
    );
}
