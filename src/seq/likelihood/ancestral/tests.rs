use super::*;
use crate::seq::likelihood::Kind;

fn leaf(name: &str, length: f64) -> Node {
    Node {
        name: name.into(),
        length,
        support: None,
        children: Vec::new(),
    }
}

fn inner(length: f64, children: Vec<Node>) -> Node {
    Node {
        length,
        ..Node::inner(children)
    }
}

/// `((t0:0.1,t1:0.2):0.05,t2:0.3,t3:0.15)`: the tree of the brute-force test of `likelihood`. The root is `Node1` (with `t2` and `t3`),
/// the inner node below it `Node2` (with `t0` and `t1`).
fn four() -> Node {
    inner(
        0.0,
        vec![
            inner(0.05, vec![leaf("t0", 0.1), leaf("t1", 0.2)]),
            leaf("t2", 0.3),
            leaf("t3", 0.15),
        ],
    )
}

/// The alignment of four sequences `t0` to `t3` that has these columns, each written as the four letters that go down it.
fn columns(each: &[&str]) -> Msa {
    Msa {
        names: (0..4).map(|i| format!("t{i}")).collect(),
        rows: (0..4)
            .map(|i| each.iter().map(|c| c.as_bytes()[i]).collect())
            .collect(),
    }
}

fn model(kind: Kind, kappa: f64, freqs: [f64; 4]) -> Fit {
    Fit {
        kind,
        ln_l: 0.0,
        bic: 0.0,
        kappa,
        freqs,
    }
}

fn jc() -> Fit {
    model(Kind::Jc69, 1.0, [0.25; 4])
}

/// What each base's probability is at the root and at the inner node, by summing over every pair of bases there: the whole joint
/// distribution of `four()`, which has no other inner node to sum over.
fn brute(tips: &[u8], fit: &Fit) -> ([f64; 4], [f64; 4]) {
    let q = rate_matrix(fit.kappa, &fit.freqs);
    let p = |t: f64| expm(&q, t);
    let (p0, p1, p2, p3, joint_branch) = (p(0.1), p(0.2), p(0.3), p(0.15), p(0.05));
    let fits = |letter: u8, m: &Matrix, from: usize| match state(letter) {
        4 => 1.0,
        s => m[from][usize::from(s)],
    };
    let mut joint = [[0.0; 4]; 4];
    for (r, row) in joint.iter_mut().enumerate() {
        for (i, slot) in row.iter_mut().enumerate() {
            *slot = fit.freqs[r]
                * joint_branch[r][i]
                * fits(tips[2], &p2, r)
                * fits(tips[3], &p3, r)
                * fits(tips[0], &p0, i)
                * fits(tips[1], &p1, i);
        }
    }
    let total: f64 = joint.iter().flatten().sum();
    (
        std::array::from_fn(|r| joint[r].iter().sum::<f64>() / total),
        std::array::from_fn(|i| (0..4).map(|r| joint[r][i]).sum::<f64>() / total),
    )
}

const COLUMNS: [&str; 7] = ["AAAA", "AACC", "AGCT", "A-GG", "----", "GAAC", "TTCC"];

#[test]
fn the_probabilities_are_those_of_a_sum_over_every_state_of_the_other_inner_node() {
    let msa = columns(&COLUMNS);
    for fit in [
        jc(),
        model(Kind::Hky85, 4.0, [0.1, 0.2, 0.3, 0.4]),
        model(Kind::F81, 1.0, [0.4, 0.1, 0.2, 0.3]),
    ] {
        let found = reconstruct(&msa, &four(), &fit).expect("a reconstruction");
        for (c, text) in COLUMNS.iter().enumerate() {
            if text.bytes().all(|b| b == b'-') {
                continue;
            }
            let (root, below) = brute(text.as_bytes(), &fit);
            for (which, want) in [(0, root), (1, below)] {
                let got = found.probabilities(which, c).expect("probabilities");
                for s in 0..4 {
                    assert!(
                        (got[s] - want[s]).abs() < 1e-5,
                        "{} column {c} node {which}: {got:?} against {want:?}",
                        fit.kind.label()
                    );
                }
                assert!((got.iter().sum::<f64>() - 1.0).abs() < 1e-5);
            }
        }
    }
}

#[test]
fn the_state_of_each_node_is_the_one_its_tips_agree_on_and_a_column_without_a_base_is_a_gap() {
    let msa = columns(&["AAGG", "AAGG", "CCTT", "----", "GGGG"]);
    let found = reconstruct(&msa, &four(), &jc()).expect("a reconstruction");
    assert_eq!(found.sequence(1, 0.0), b"AAC-G");
    assert_eq!(found.sequence(0, 0.0), b"GGT-G");
    assert_eq!(found.columns(), 5);
    assert_eq!(found.probabilities(0, 3), None);
    assert_eq!(found.probabilities(0, 5), None, "past the last column");
    assert_eq!(found.probabilities(2, 0), None, "no third inner node");
    // the same column twice has the same answer
    assert_eq!(found.probabilities(1, 0), found.probabilities(1, 1));
}

#[test]
fn a_base_less_probable_than_the_least_asked_for_is_written_n() {
    let msa = columns(&["AGCT", "AAAA"]);
    let found = reconstruct(&msa, &four(), &jc()).expect("a reconstruction");
    for node in 0..2 {
        let plain = found.sequence(node, 0.0);
        assert!(plain.iter().all(|b| b"ACGT".contains(b)));
        let careful = found.sequence(node, 0.999);
        assert_eq!(careful[0], b'N', "four different bases, node {node}");
        assert_eq!(careful[1], b'A', "four equal bases, node {node}");
    }
}

#[test]
fn the_inner_nodes_are_named_in_the_order_the_tree_is_read_and_the_tree_is_written_with_them() {
    let found = reconstruct(&columns(&["AAAA"]), &four(), &jc()).expect("a reconstruction");
    let names: Vec<(&str, usize)> = found
        .ancestors
        .iter()
        .map(|a| (a.name.as_str(), a.tips))
        .collect();
    assert_eq!(names, [("Node1", 4), ("Node2", 2)]);
    assert_eq!(
        newick_with_names(&found.tree),
        "((t0:0.1,t1:0.2)Node2:0.05,t2:0.3,t3:0.15)Node1;"
    );
    // a name that Newick uses is quoted
    let mut odd = four();
    odd.children[1].name = "it's (t2)".into();
    assert!(newick_with_names(&odd).contains("'it''s (t2)':0.3"));
}

#[test]
fn a_tree_drawn_from_another_inner_node_gives_the_same_probabilities_at_the_same_places() {
    // the same tree, rooted at the node that has t2 and t3 beside it
    let other = inner(
        0.0,
        vec![
            inner(0.05, vec![leaf("t2", 0.3), leaf("t3", 0.15)]),
            leaf("t0", 0.1),
            leaf("t1", 0.2),
        ],
    );
    let msa = columns(&COLUMNS);
    let fit = model(Kind::Hky85, 3.0, [0.3, 0.2, 0.2, 0.3]);
    let (a, b) = (
        reconstruct(&msa, &four(), &fit).expect("one"),
        reconstruct(&msa, &other, &fit).expect("the other"),
    );
    for c in 0..msa.columns() {
        // Node1 of the first and Node2 of the second are the node beside t2 and t3, and the other way round
        for (x, y) in [(0, 1), (1, 0)] {
            match (a.probabilities(x, c), b.probabilities(y, c)) {
                (Some(p), Some(q)) => assert!((0..4).all(|s| (p[s] - q[s]).abs() < 1e-5), "{c}"),
                (None, None) => {}
                (p, q) => panic!("column {c}: {p:?} against {q:?}"),
            }
        }
    }
}

#[test]
fn the_columns_may_be_worked_a_few_at_a_time_and_give_the_same_answer() {
    // columns made by a generator that uses its high bits
    let mut seed = 7u64;
    let mut next = |n: u64| {
        seed = seed
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (seed >> 33) % n
    };
    let each: Vec<String> = (0..60)
        .map(|_| {
            (0..4)
                .map(|_| b"ACGT-"[next(5) as usize] as char)
                .collect::<String>()
        })
        .collect();
    let refs: Vec<&str> = each.iter().map(String::as_str).collect();
    let msa = columns(&refs);
    let fit = model(Kind::Hky85, 2.5, [0.25, 0.25, 0.25, 0.25]);
    let whole = reconstruct(&msa, &four(), &fit).expect("whole");
    for chunk in [1, 7, 1000] {
        assert_eq!(
            reconstruct_in(&msa, &four(), &fit, chunk).expect("a chunk"),
            whole,
            "{chunk} at a time"
        );
    }
}

#[test]
fn what_cannot_be_reconstructed_is_said() {
    let fit = jc();
    let refused = |msa: &Msa, tree: &Node, wanted: &str| {
        let why = reconstruct(msa, tree, &fit).unwrap_err();
        assert!(why.contains(wanted), "{wanted:?} is not in {why:?}");
    };
    let msa = columns(&["AAAA"]);
    // a tip that is not a sequence
    let mut renamed = four();
    renamed.children[1].name = "zz".into();
    refused(&msa, &renamed, "not the alignment's sequences");
    // a sequence that the tree leaves out
    let mut five = columns(&["AAAAA"]);
    five.names.push("t4".into());
    five.rows = (0..5).map(|_| b"A".to_vec()).collect();
    refused(&five, &four(), "not the alignment's sequences");
    // a tip twice
    let mut twice = four();
    twice.children[2].name = "t2".into();
    refused(&msa, &twice, "not the alignment's sequences");
    // the alignment's own names twice, and the tree with the same two tips
    let mut same = columns(&["AAAA"]);
    same.names[3] = "t2".into();
    let mut both = four();
    both.children[2].name = "t2".into();
    refused(&same, &both, "not the alignment's sequences");
    // a sequence named as an inner node is, and sequences of different lengths
    let mut clash = columns(&["AAAA"]);
    clash.names[1] = "Node12".into();
    refused(&clash, &four(), "a name this gives to an inner node");
    clash.names[1] = "Nodes".into();
    let mut renamed = four();
    renamed.children[0].children[1].name = "Nodes".into();
    assert!(
        reconstruct(&clash, &renamed, &fit).is_ok(),
        "only Node and a number clash"
    );
    let mut ragged = columns(&["AAAA", "CCCC"]);
    ragged.rows[2].pop();
    refused(&ragged, &four(), "not all the same length");
    // nothing to go on
    refused(&columns(&["----"]), &four(), "holds a base");
    let mut two = columns(&["AAAA"]);
    (two.names, two.rows) = (two.names[..2].to_vec(), two.rows[..2].to_vec());
    refused(&two, &four(), "at least three");
}

#[test]
fn a_root_of_two_branches_is_taken_out_and_nothing_else_changes() {
    let total = |n: &Node| -> f64 {
        fn go(n: &Node) -> f64 {
            n.length + n.children.iter().map(go).sum::<f64>()
        }
        go(n)
    };
    // ((t0,t1):0.2,(t2,t3):0.3)
    let rooted = inner(
        0.0,
        vec![
            inner(0.2, vec![leaf("t0", 0.1), leaf("t1", 0.1)]),
            inner(0.3, vec![leaf("t2", 0.1), leaf("t3", 0.1)]),
        ],
    );
    let free = unrooted(&rooted).expect("unrooted");
    assert_eq!(free.children.len(), 3);
    assert_eq!(free.leaf_count(), 4);
    assert!((total(&free) - total(&rooted)).abs() < 1e-12);
    let joined = free.children.last().expect("the joined branch");
    assert!((joined.length - 0.5).abs() < 1e-12, "{}", joined.length);
    // a leaf on one side: ((t0,t1):0.1,t2:0.2)
    let small = inner(
        0.0,
        vec![
            inner(0.1, vec![leaf("t0", 0.1), leaf("t1", 0.1)]),
            leaf("t2", 0.2),
        ],
    );
    let free = unrooted(&small).expect("unrooted");
    assert_eq!(
        (free.children.len(), free.children[2].name.as_str()),
        (3, "t2")
    );
    assert!((free.children[2].length - 0.3).abs() < 1e-12);
    // a tree that has three branches at its root is left alone, and one of two tips has nothing to reconstruct
    assert_eq!(unrooted(&four()).expect("as it was"), four());
    let pair = inner(0.0, vec![leaf("a", 0.1), leaf("b", 0.1)]);
    assert!(unrooted(&pair).unwrap_err().contains("fewer than three"));
}

#[test]
fn a_tree_given_keeps_its_shape_and_gets_lengths_a_model_and_a_reconstruction() {
    use crate::seq::likelihood::fit_tree;
    use crate::seq::tree::splits;
    let msa = columns(&[
        "AACC", "AACC", "AACC", "GGTT", "GGTT", "AAAA", "ACCC", "TTTT", "CGGG", "AAGG", "A-CC",
    ]);
    // rooted, every length 1: the lengths are the program's to find
    let given = inner(
        0.0,
        vec![
            inner(1.0, vec![leaf("t0", 1.0), leaf("t1", 1.0)]),
            inner(1.0, vec![leaf("t2", 1.0), leaf("t3", 1.0)]),
        ],
    );
    let (tree, fit) = fit_tree(&msa, &given).expect("a fit");
    assert_eq!(splits(&tree, &msa.names), splits(&given, &msa.names));
    assert_eq!(tree.children.len(), 3, "an unrooted tree");
    fn lengths(n: &Node, out: &mut Vec<f64>) {
        out.push(n.length);
        n.children.iter().for_each(|c| lengths(c, out));
    }
    let mut all = Vec::new();
    tree.children.iter().for_each(|c| lengths(c, &mut all));
    assert!(
        all.iter().all(|&l| l > 0.0 && l < 5.01 && l != 1.0),
        "{all:?}"
    );
    assert!(fit.ln_l.is_finite() && fit.ln_l < 0.0, "{}", fit.describe());
    assert!(reconstruct(&msa, &tree, &fit).is_ok());
    // the same refusals as a reconstruction
    let mut other = given.clone();
    other.children[1].children[1].name = "zz".into();
    assert!(fit_tree(&msa, &other).unwrap_err().contains("each once"));
    assert!(fit_tree(&columns(&["----"]), &given)
        .unwrap_err()
        .contains("holds a base"));
}
