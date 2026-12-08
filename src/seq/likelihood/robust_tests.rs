//! What a large or a strange tree must not do: run out of small numbers, crash, or depend on lengths that are no place to start from.

use super::ancestral::reconstruct;
use super::*;
use crate::seq::tree::Rng;

fn names(n: usize) -> Vec<String> {
    (0..n).map(|i| format!("t{i}")).collect()
}

/// An alignment of one column.
fn column(bases: &[u8]) -> Msa {
    Msa {
        names: names(bases.len()),
        rows: bases.iter().map(|&b| vec![b]).collect(),
    }
}

fn leaf(i: usize, length: f64) -> Node {
    Node {
        name: format!("t{i}"),
        length,
        support: None,
        children: Vec::new(),
    }
}

/// `n` tips hung on a chain of inner nodes, the root with three neighbours, every branch `length`.
fn chain(n: usize, length: f64) -> Node {
    let joined = |children| Node {
        length,
        ..Node::inner(children)
    };
    let mut below = joined(vec![leaf(0, length), leaf(1, length)]);
    for i in 2..n - 2 {
        below = joined(vec![below, leaf(i, length)]);
    }
    Node::inner(vec![below, leaf(n - 2, length), leaf(n - 1, length)])
}

fn jc() -> Fit {
    Fit {
        kind: Kind::Jc69,
        ln_l: 0.0,
        bic: 0.0,
        kappa: 1.0,
        freqs: [0.25; 4],
    }
}

#[test]
fn the_likelihood_of_a_thousand_tips_on_one_node_is_the_one_worked_out_by_hand() {
    let n = 1000;
    let msa = column(&vec![b'A'; n]);
    let star = Node::inner((0..n).map(|i| leaf(i, 1.0)).collect());
    let tree = Tree::from_node(&star, &msa.names).unwrap();
    let sites = sites(&msa).unwrap();
    let (q, freqs) = (rate_matrix(1.0, &[0.25; 4]), [0.25; 4]);
    // all tips A, JC69: ln(1/4 (P(A to A)^n + 3 P(C to A)^n)), and the second term is nothing beside the first
    let by_hand = 0.25f64.ln() + n as f64 * expm(&q, 1.0)[0][0].ln();
    let whole = tree.ln_likelihood(&sites, &q, &freqs);
    assert!(
        (whole - by_hand).abs() < 1e-9 * by_hand.abs(),
        "{whole} {by_hand}"
    );
    let one = EdgeScan::new(&tree, 0, n, &sites, &q, &freqs).ln_likelihood(&sites, &q, 1.0);
    assert!(
        (one - by_hand).abs() < 1e-9 * by_hand.abs(),
        "{one} {by_hand}"
    );
}

#[test]
fn a_chain_of_seven_hundred_tips_has_a_likelihood_and_any_branch_of_it_gives_the_same() {
    let n = 700;
    let msa = column(&(0..n).map(|i| b"ACGT"[i % 4]).collect::<Vec<_>>());
    let sites = sites(&msa).unwrap();
    let tree = Tree::from_node(&chain(n, 0.1), &msa.names).unwrap();
    let (q, freqs) = (rate_matrix(1.0, &[0.25; 4]), [0.25; 4]);
    let whole = tree.ln_likelihood(&sites, &q, &freqs);
    // far below the least number there is, which is about e to the -744
    assert!(whole.is_finite() && whole < -745.0, "{whole}");
    for (a, b) in tree.edges().into_iter().step_by(199) {
        let scan = EdgeScan::new(&tree, a, b, &sites, &q, &freqs);
        let one = scan.ln_likelihood(&sites, &q, tree.length(a, b));
        assert!(
            (one - whole).abs() < 1e-9 * whole.abs(),
            "{a}-{b}: {one} {whole}"
        );
    }
}

#[test]
fn a_column_that_is_there_twice_counts_twice_in_what_is_taken_out_of_a_large_tree() {
    let n = 700;
    let first: Vec<u8> = (0..n).map(|i| b"ACGT"[i % 4]).collect();
    let second: Vec<u8> = (0..n).map(|i| b"ACGT"[(i / 3) % 4]).collect();
    let tree = Node::inner((0..n).map(|i| leaf(i, 0.1)).collect());
    let (q, freqs) = (rate_matrix(1.0, &[0.25; 4]), [0.25; 4]);
    let of = |columns: &[&Vec<u8>]| {
        let msa = Msa {
            names: names(n),
            rows: (0..n)
                .map(|i| columns.iter().map(|c| c[i]).collect())
                .collect(),
        };
        let sites = sites(&msa).unwrap();
        let tree = Tree::from_node(&tree, &msa.names).unwrap();
        let whole = tree.ln_likelihood(&sites, &q, &freqs);
        let one = EdgeScan::new(&tree, 0, n, &sites, &q, &freqs).ln_likelihood(&sites, &q, 0.1);
        assert!((one - whole).abs() < 1e-9 * whole.abs(), "{one} {whole}");
        whole
    };
    let (a, b) = (of(&[&first]), of(&[&second]));
    let together = of(&[&first, &second, &first]);
    assert!(
        (together - (2.0 * a + b)).abs() < 1e-9 * together.abs(),
        "{together}"
    );
}

#[test]
fn the_order_of_the_neighbours_of_a_node_makes_no_difference() {
    // 500 A and 300 C on one node: when the C come first, the likelihood of A falls below the least number before its own tips are met
    let (q, freqs) = (rate_matrix(1.0, &[0.25; 4]), [0.25; 4]);
    let p = expm(&q, 0.1);
    let (same, other) = (p[0][0].ln(), p[0][1].ln());
    let logs = [
        500.0 * same + 300.0 * other,
        500.0 * other + 300.0 * same,
        800.0 * other,
        800.0 * other,
    ];
    let rest: f64 = logs.iter().map(|l| (l - logs[0]).exp()).sum();
    let by_hand = 0.25f64.ln() + logs[0] + rest.ln();
    let a_first: Vec<u8> = (0..800)
        .map(|i| if i < 500 { b'A' } else { b'C' })
        .collect();
    let c_first: Vec<u8> = (0..800)
        .map(|i| if i < 300 { b'C' } else { b'A' })
        .collect();
    for bases in [a_first, c_first] {
        let msa = column(&bases);
        let star = Node::inner((0..800).map(|i| leaf(i, 0.1)).collect());
        let sites = sites(&msa).unwrap();
        let tree = Tree::from_node(&star, &msa.names).unwrap();
        let whole = tree.ln_likelihood(&sites, &q, &freqs);
        assert!(
            (whole - by_hand).abs() < 1e-9 * by_hand.abs(),
            "{whole} {by_hand}"
        );
        let one = EdgeScan::new(&tree, 7, 800, &sites, &q, &freqs).ln_likelihood(&sites, &q, 0.1);
        assert!(
            (one - by_hand).abs() < 1e-9 * by_hand.abs(),
            "{one} {by_hand}"
        );
        let p = reconstruct(&msa, &star, &jc())
            .unwrap()
            .probabilities(0, 0)
            .unwrap();
        assert!(p[0] > 0.999, "{p:?}");
    }
}

#[test]
fn a_length_of_nothing_in_the_file_stays_a_very_short_branch() {
    // two A and three C on one node, the file saying that the C are where the node is: started from 0.1 the fit lands elsewhere
    let rest = "ACGT".repeat(9) + "ACG";
    let msa = Msa {
        names: names(5),
        rows: (0..5)
            .map(|i| format!("{}{rest}", if i < 2 { 'A' } else { 'C' }).into_bytes())
            .collect(),
    };
    let star = Node::inner(
        (0..5)
            .map(|i| leaf(i, if i < 2 { 0.025 } else { 0.0 }))
            .collect(),
    );
    let ln_l = fit_tree(&msa, &star).unwrap().1.ln_l;
    assert!(ln_l > -68.0, "{ln_l}");
}

#[test]
fn the_bic_of_a_given_tree_counts_the_branches_that_it_has() {
    let msa = Msa {
        names: names(5),
        rows: ["ACGTAGGA", "ACGAACGT", "TCGTACGT", "ACGTACGG", "ACGTACCT"]
            .map(|r| r.as_bytes().to_vec())
            .to_vec(),
    };
    let star = Node::inner((0..5).map(|i| leaf(i, 0.1)).collect());
    let best = fit_tree(&msa, &star).unwrap().1;
    let free = 5 + usize::from(best.kind.free_kappa()) + if best.kind.free_freqs() { 3 } else { 0 };
    let by_hand = free as f64 * 8f64.ln() - 2.0 * best.ln_l;
    assert!((best.bic - by_hand).abs() < 1e-9, "{} {by_hand}", best.bic);
}

#[test]
fn a_node_with_one_child_adds_nothing_to_the_bic() {
    let msa = Msa {
        names: names(4),
        rows: ["ACGTAGGA", "ACGAACGT", "TCGTACGT", "ACGTACGG"]
            .map(|r| r.as_bytes().to_vec())
            .to_vec(),
    };
    let tree = |first: Node| {
        let pair = Node::inner(vec![first, leaf(1, 0.1)]);
        Node::inner(vec![pair, leaf(2, 0.1), leaf(3, 0.1)])
    };
    let plain = fit_tree(&msa, &tree(leaf(0, 0.1))).unwrap().1;
    let mut wrapped = leaf(0, 0.1);
    for _ in 0..3 {
        wrapped = Node {
            length: 0.1,
            ..Node::inner(vec![wrapped])
        };
    }
    let chained = fit_tree(&msa, &tree(wrapped)).unwrap().1;
    assert!(
        (plain.bic - chained.bic).abs() < 0.05,
        "{} against {}",
        chained.bic,
        plain.bic
    );
}

#[test]
fn branches_of_no_length_lose_no_state_of_a_large_tree() {
    // 800 A on one node and 1,000 C on another, both joined to a third (which has one more A) by branches of no length: seen from
    // the third, each group has all but one of its states too small to be written down, and each a different one left
    let (a, c) = (800, 1000);
    let mut bases = vec![b'A'; a];
    bases.extend(vec![b'C'; c]);
    bases.push(b'A');
    let msa = column(&bases);
    let group = |tips: std::ops::Range<usize>| Node {
        length: 0.0,
        ..Node::inner(tips.map(|i| leaf(i, 0.1)).collect())
    };
    let root = Node::inner(vec![group(0..a), group(a..a + c), leaf(a + c, 0.1)]);
    let (q, freqs) = (rate_matrix(1.0, &[0.25; 4]), [0.25; 4]);
    let (p, short) = (expm(&q, 0.1), expm(&q, MIN_BRANCH));
    let sum = |terms: [f64; 4]| {
        let most = terms.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        most + terms.iter().map(|t| (t - most).exp()).sum::<f64>().ln()
    };
    // in logarithms: each group's four, carried over a branch as short as a branch may be, and the three met in the middle
    let carried = |tips: usize, base: usize| {
        let at: [f64; 4] = std::array::from_fn(|s| tips as f64 * p[s][base].ln());
        std::array::from_fn::<f64, 4, _>(|r| sum(std::array::from_fn(|s| short[r][s].ln() + at[s])))
    };
    let (from_a, from_c) = (carried(a, 0), carried(c, 1));
    let by_hand = sum(std::array::from_fn(|r| {
        0.25f64.ln() + from_a[r] + from_c[r] + p[r][0].ln()
    }));
    let sites = sites(&msa).unwrap();
    let tree = Tree::from_node(&root, &msa.names).unwrap();
    let whole = tree.ln_likelihood(&sites, &q, &freqs);
    assert!(
        (whole - by_hand).abs() < 1e-9 * by_hand.abs(),
        "{whole} {by_hand}"
    );
}

#[test]
fn an_ancestor_with_a_thousand_neighbours_still_gets_its_probabilities() {
    let n = 1000;
    let star = Node::inner((0..n).map(|i| leaf(i, 1.0)).collect());
    let found = reconstruct(&column(&vec![b'A'; n]), &star, &jc()).unwrap();
    let p = found.probabilities(0, 0).unwrap();
    assert!(p[0] > 0.999, "{p:?}");
}

#[test]
fn a_branch_of_any_length_is_taken_as_saturated_and_is_not_a_crash() {
    let tree = Node::inner(vec![leaf(0, 1e20), leaf(1, f64::INFINITY), leaf(2, 0.1)]);
    let found = reconstruct(&column(b"CCA"), &tree, &jc()).unwrap();
    // the two far tips say nothing; the near one is A
    let p = found.probabilities(0, 0).unwrap();
    assert!(
        p[0] > 0.8 && (p.iter().sum::<f64>() - 1.0).abs() < 1e-5,
        "{p:?}"
    );
}

#[test]
fn lengths_that_are_no_place_to_start_from_make_no_difference_to_the_fit() {
    // seven sequences, each a changed copy of the one before it
    let mut rng = Rng::new(5);
    let mut seq: Vec<u8> = (0..200).map(|_| b"ACGT"[rng.below(4)]).collect();
    let mut rows = Vec::new();
    for _ in 0..7 {
        for b in seq.iter_mut() {
            if rng.below(10) == 0 {
                *b = b"ACGT"[rng.below(4)];
            }
        }
        rows.push(seq.clone());
    }
    let msa = Msa {
        names: names(7),
        rows,
    };
    let usual = fit_tree(&msa, &chain(7, 0.1)).unwrap().1.ln_l;
    // wherever it starts, a given tree is gone over until it gains no more
    for length in [0.0, -1.0, 1e-3, 4.9, 1e20, f64::INFINITY, f64::NAN] {
        let found = fit_tree(&msa, &chain(7, length)).unwrap().1.ln_l;
        assert!(
            (found - usual).abs() < 0.01,
            "{length}: {found} against {usual}"
        );
    }
}

#[test]
fn two_sequences_of_one_name_are_refused_by_both_tree_searches() {
    let msa = Msa {
        names: vec!["a".into(), "a".into(), "b".into()],
        rows: vec![
            b"ACGTACGTACGTACGTACGT".to_vec(),
            b"ACGTACGTACGAACGTACGT".to_vec(),
            b"ACGTTCGTACGTACGAACGT".to_vec(),
        ],
    };
    let ml = ml_tree(&msa).err().unwrap();
    assert!(ml.contains("named a"), "{ml}");
    let sampled = bayes::bayes_tree(&msa, &bayes::Settings::default())
        .err()
        .unwrap();
    assert!(sampled.contains("named a"), "{sampled}");
}
