use super::*;
use crate::seq::newick::NwTree;
use crate::seq::tree::Rng;

/// A tree whose leaf names say what they show: "AB" gene and trait, "ab" neither, "Ab" the gene only, "aB" the trait only, and
/// anything else an isolate that is not used; a number after it keeps the names apart.
fn states_of(newick: &str) -> (Phylogeny, Vec<State>) {
    let tree = NwTree::parse_all(newick).unwrap()[0].to_node();
    fn leaves(n: &crate::seq::tree::Node, out: &mut Vec<String>) {
        if n.is_leaf() {
            out.push(n.name.clone());
        }
        n.children.iter().for_each(|c| leaves(c, out));
    }
    let mut names = Vec::new();
    leaves(&tree, &mut names);
    let states = names
        .iter()
        .map(|n| match n.get(..2) {
            Some("AB") => Some((true, true)),
            Some("ab") => Some((false, false)),
            Some("Ab") => Some((true, false)),
            Some("aB") => Some((false, true)),
            _ => None,
        })
        .collect();
    (Phylogeny::new(&tree, &names).unwrap(), states)
}

fn compare(newick: &str, positive: bool) -> (u32, u32, u32) {
    let (tree, states) = states_of(newick);
    let p = tree.compare(&states, positive);
    (p.total, p.supporting, p.opposing)
}

#[test]
fn two_pairs_that_share_a_branch_cannot_both_be_taken() {
    // Fig. 2 of the paper: the outer two make a supporting pair and the inner two an opposing one, and one pair is the most
    assert_eq!(compare("((AB1,Ab1),(aB1,ab1));", true), (1, 1, 1));
}

#[test]
fn a_gene_and_trait_that_split_the_tree_in_two_make_one_pair() {
    // Fig. 3a of the paper: a single change on the branch at the root can explain all of it
    let one = "((((AB1,AB2),AB3),((AB4,AB5),AB6)),(((ab1,ab2),ab3),((ab4,ab5),(ab6,ab7))));";
    assert_eq!(compare(one, true), (1, 1, 0));
}

#[test]
fn a_gene_and_trait_that_change_together_in_many_places_make_a_pair_each() {
    // Fig. 3b of the paper: ten pairs, all supporting, from ten isolates with both and eleven with neither
    let many = "((((AB1,ab1),(AB2,ab2)),((AB3,ab3),(AB4,ab4))),((((AB5,ab5),(AB6,ab6)),((AB7,ab7),(AB8,ab8))),\
                (((AB9,ab9),(AB10,ab10)),ab11)));";
    assert_eq!(compare(many, true), (10, 10, 0));
}

#[test]
fn the_direction_says_which_pairs_support() {
    let tree = "((AB1,ab1),((AB2,ab2),(Ab3,aB3)));";
    assert_eq!(compare(tree, true), (3, 2, 1));
    assert_eq!(compare(tree, false), (3, 1, 2));
}

#[test]
fn among_the_most_pairs_each_kind_is_counted_as_high_as_it_can_be() {
    // one pair on each side of the root at most, and either kind can be both of them
    let tree = "(((AB1,Ab1),(aB1,ab1)),((AB2,aB2),(Ab2,ab2)));";
    assert_eq!(compare(tree, true), (2, 2, 2));
    // two pairs of the same kind beat one pair, whatever its kind
    assert_eq!(compare("((Ab1,aB1),(Ab2,aB2));", true), (2, 0, 2));
}

#[test]
fn an_isolate_that_is_not_used_is_passed_over() {
    assert_eq!(compare("((AB1,x1),(x2,ab1));", true), (1, 1, 0));
    assert_eq!(compare("((AB1,ab1),(x1,x2));", true), (1, 1, 0));
    assert_eq!(compare("(x1,x2);", true), (0, 0, 0));
    assert_eq!(compare("(AB1,x1);", true), (0, 0, 0));
}

#[test]
fn pairs_may_meet_in_a_node_with_many_branches_but_never_share_one() {
    // a star: as many pairs as there are of the scarcer state of each kind, since no two share a branch
    assert_eq!(
        compare("(AB1,AB2,AB3,ab1,ab2,Ab1,aB1,aB2);", true),
        (3, 2, 1)
    );
    // one branch to a pair of clades: only one pair passes through it, and one pair stays inside each side
    assert_eq!(compare("((AB1,AB2),ab1,ab2);", true), (1, 1, 0));
}

#[test]
fn the_isolates_of_the_tree_must_be_those_asked_for_and_each_once() {
    let tree = NwTree::parse_all("((a,b),(c,a));").unwrap()[0].to_node();
    let err = Phylogeny::new(&tree, &["a".into(), "b".into()]).unwrap_err();
    assert!(err.contains("'a'") && err.contains("twice"), "{err}");
    let tree = NwTree::parse_all("(a,b);").unwrap()[0].to_node();
    let err = Phylogeny::new(&tree, &["a".into(), "b".into(), "z".into()]).unwrap_err();
    assert!(err.contains("'z'"), "{err}");
    // a leaf that no isolate is named for is left out
    let tree = NwTree::parse_all("((a,b),other);").unwrap()[0].to_node();
    let made = Phylogeny::new(&tree, &["a".into(), "b".into()]).unwrap();
    let p = made.compare(&[Some((true, true)), Some((false, false))], true);
    assert_eq!(p.total, 1);
}

// --- every way of taking pairs, to check the fast count against ---

/// A random tree of `leaves` leaves, with nodes of two to `widest` branches, as edges: the parent of each node but the root.
fn random_tree(rng: &mut Rng, leaves: usize, widest: usize) -> (Vec<Option<usize>>, usize) {
    let mut parent: Vec<Option<usize>> = vec![None; leaves];
    let mut roots: Vec<usize> = (0..leaves).collect();
    while roots.len() > 1 {
        let take = (2 + rng.below(widest - 1)).min(roots.len());
        let node = parent.len();
        parent.push(None);
        for _ in 0..take {
            let child = roots.swap_remove(rng.below(roots.len()));
            parent[child] = Some(node);
        }
        roots.push(node);
    }
    (parent, roots[0])
}

/// The edges (each named by its lower node) on the path between two leaves.
fn path(parent: &[Option<usize>], mut a: usize, mut b: usize) -> u64 {
    let up = |mut n: usize| {
        let mut chain = vec![n];
        while let Some(p) = parent[n] {
            chain.push(p);
            n = p;
        }
        chain
    };
    let (ca, cb) = (up(a), up(b));
    let meet = *ca.iter().find(|n| cb.contains(n)).unwrap();
    let mut edges = 0u64;
    for start in [&mut a, &mut b] {
        while *start != meet {
            edges |= 1 << *start;
            *start = parent[*start].unwrap();
        }
    }
    edges
}

/// The best (pairs, agreeing) and (pairs, disagreeing) over every set of contrasting pairs that share no edge.
fn every_way(pairs: &[(u64, u32, bool)], used: u64, leaves: u32, from: usize) -> [(u32, u32); 2] {
    let mut best = [(0, 0); 2];
    for (i, &(edges, mask, agrees)) in pairs.iter().enumerate().skip(from) {
        if used & edges != 0 || leaves & mask != 0 {
            continue;
        }
        let rest = every_way(pairs, used | edges, leaves | mask, i + 1);
        let with = [
            (rest[0].0 + 1, rest[0].1 + u32::from(agrees)),
            (rest[1].0 + 1, rest[1].1 + u32::from(!agrees)),
        ];
        best = [best[0].max(with[0]), best[1].max(with[1])];
    }
    best
}

fn node_of(parent: &[Option<usize>], at: usize, leaves: usize) -> crate::seq::tree::Node {
    let mut n = crate::seq::tree::Node::inner(
        (0..parent.len())
            .filter(|&c| parent[c] == Some(at))
            .map(|c| node_of(parent, c, leaves))
            .collect(),
    );
    if at < leaves {
        n.name = format!("L{at}");
    }
    n
}

#[test]
fn on_random_trees_the_count_is_that_of_every_way_of_taking_pairs() {
    let mut rng = Rng::new(7);
    for trial in 0..3_000 {
        let leaves = 2 + rng.below(8);
        let widest = 2 + trial % 4;
        let (parent, root) = random_tree(&mut rng, leaves, widest);
        let states: Vec<State> = (0..leaves)
            .map(|_| {
                let k = rng.below(5);
                (k < 4).then_some((k & 2 != 0, k & 1 != 0))
            })
            .collect();
        let mut pairs = Vec::new();
        for a in 0..leaves {
            for b in a + 1..leaves {
                if let (Some(x), Some(y)) = (states[a], states[b]) {
                    if x.0 != y.0 && x.1 != y.1 {
                        let mask = (1u32 << a) | (1 << b);
                        pairs.push((path(&parent, a, b), mask, x.0 == x.1));
                    }
                }
            }
        }
        let want = every_way(&pairs, 0, 0, 0);
        let names: Vec<String> = (0..leaves).map(|i| format!("L{i}")).collect();
        let tree = Phylogeny::new(&node_of(&parent, root, leaves), &names).unwrap();
        let got = tree.compare(&states, true);
        assert_eq!(
            (got.total, got.supporting, got.opposing),
            (want[0].0, want[0].1, want[1].1),
            "trial {trial}: parents {parent:?}, states {states:?}"
        );
        assert_eq!(want[0].0, want[1].0);
    }
}
