use super::*;
use crate::seq::tree::Rng;
use std::path::{Path, PathBuf};

fn args(a: &[&str]) -> Vec<String> {
    a.iter().map(|s| s.to_string()).collect()
}

fn folder(name: &str) -> PathBuf {
    let dir =
        std::env::temp_dir().join(format!("helixloom-ancestral-{name}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

fn put_file(dir: &Path, name: &str, text: &str) -> String {
    let path = dir.join(name);
    std::fs::write(&path, text).unwrap();
    path.to_string_lossy().into_owned()
}

/// `seq` with about `rate` of its bases changed to another.
fn mutate(seq: &[u8], rate: f64, rng: &mut Rng) -> Vec<u8> {
    seq.iter()
        .map(|&b| {
            if (rng.below(1000) as f64) < rate * 1000.0 {
                *b"ACGT"
                    .iter()
                    .filter(|&&x| x != b)
                    .nth(rng.below(3))
                    .unwrap()
            } else {
                b
            }
        })
        .collect()
}

const COLUMNS: usize = 300;
const TREE: &str = "((a:0.05,b:0.05):0.05,(c:0.05,d:0.05):0.05,e:0.1);";

/// Five sequences that came down `TREE`, as an aligned FASTA file, and the tree as a file.
fn five(dir: &Path) -> (String, String) {
    let mut rng = Rng::new(5);
    let root: Vec<u8> = (0..COLUMNS).map(|_| b"ACGT"[rng.below(4)]).collect();
    let ab = mutate(&root, 0.05, &mut rng);
    let cd = mutate(&root, 0.05, &mut rng);
    let mut text = String::new();
    for (name, seq) in [
        ("a", mutate(&ab, 0.05, &mut rng)),
        ("b", mutate(&ab, 0.05, &mut rng)),
        ("c", mutate(&cd, 0.05, &mut rng)),
        ("d", mutate(&cd, 0.05, &mut rng)),
        ("e", mutate(&root, 0.1, &mut rng)),
    ] {
        text.push_str(&format!(">{name}\n{}\n", String::from_utf8(seq).unwrap()));
    }
    (
        put_file(dir, "five.fa", &text),
        put_file(dir, "five.nwk", TREE),
    )
}

fn fault(a: &[&str]) -> String {
    run_inner(&args(a)).unwrap_err()
}

/// The sequences in the FASTA text, by name.
fn sequences(text: &str) -> Vec<(String, String)> {
    text.lines()
        .collect::<Vec<_>>()
        .chunks(2)
        .map(|c| (c[0].trim_start_matches('>').to_string(), c[1].to_string()))
        .collect()
}

#[test]
fn a_run_on_a_tree_writes_the_sequences_the_tree_and_the_probabilities() {
    let dir = folder("tree");
    let (alignment, tree) = five(&dir);
    let (nwk, table) = (dir.join("o.nwk"), dir.join("p.tsv"));
    let (shown, said) = run_inner(&args(&[
        "--tree",
        &tree,
        "--tree-out",
        nwk.to_str().unwrap(),
        "--probabilities",
        table.to_str().unwrap(),
        &alignment,
    ]))
    .unwrap();
    let found = sequences(&shown);
    let names: Vec<&str> = found.iter().map(|(n, _)| n.as_str()).collect();
    assert_eq!(names, ["Node1", "Node2", "Node3"]);
    assert!(found.iter().all(|(_, s)| s.len() == COLUMNS));
    assert!(said[0].starts_with("Model "), "{said:?}");
    assert!(said[1].contains("3 inner nodes, 300 columns"), "{said:?}");

    // Node2 is the node of a and b: where they have the same base, it has that base
    let text = std::fs::read_to_string(&alignment).unwrap();
    let rows = sequences(&text);
    let agree: Vec<usize> = (0..COLUMNS)
        .filter(|&c| rows[0].1.as_bytes()[c] == rows[1].1.as_bytes()[c])
        .collect();
    let same = agree
        .iter()
        .filter(|&&c| found[1].1.as_bytes()[c] == rows[0].1.as_bytes()[c])
        .count();
    assert!(same * 100 >= agree.len() * 98, "{same} of {}", agree.len());

    assert_eq!(
        std::fs::read_to_string(&nwk).unwrap().trim_end(),
        said[2].trim_start_matches("Tree: ")
    );
    assert!(
        said[2].contains("Node2") && said[2].contains("(a:"),
        "{said:?}"
    );
    let probabilities = std::fs::read_to_string(&table).unwrap();
    let lines: Vec<Vec<&str>> = probabilities
        .lines()
        .skip(1)
        .map(|l| l.split('\t').collect())
        .collect();
    assert_eq!(
        probabilities.lines().next(),
        Some("node\tcolumn\tA\tC\tG\tT")
    );
    assert_eq!(lines.len(), 3 * COLUMNS);
    for line in lines {
        let sum: f64 = line[2..].iter().map(|p| p.parse::<f64>().unwrap()).sum();
        assert!((sum - 1.0).abs() < 1e-3, "{line:?}");
    }
}

#[test]
fn without_a_tree_the_maximum_likelihood_tree_is_used_and_a_minimum_writes_n() {
    let dir = folder("ml");
    let (alignment, _) = five(&dir);
    let out = dir.join("out.fa");
    let (shown, said) = run_inner(&args(&[
        "--out",
        out.to_str().unwrap(),
        "--min-probability=1",
        &alignment,
    ]))
    .unwrap();
    assert_eq!(shown, "");
    assert!(said[1].contains("3 inner nodes"), "{said:?}");
    let found = sequences(&std::fs::read_to_string(&out).unwrap());
    assert_eq!(found.len(), 3);
    // no probability is quite 1
    assert!(found.iter().all(|(_, s)| s.bytes().all(|b| b == b'N')));
}

#[test]
fn what_is_asked_wrongly_is_refused_and_says_why() {
    let dir = folder("faults");
    let (alignment, tree) = five(&dir);
    let ragged = put_file(&dir, "ragged.fa", ">a\nACGT\n>b\nACG\n>c\nACGT\n");
    let empty = put_file(&dir, "empty.fa", "nothing here\n");
    let protein = put_file(
        &dir,
        "protein.fa",
        ">a\nMKVLAAGIVG\n>b\nMKVLAAGIVG\n>c\nMKVLTAGIVG\n",
    );
    let two = put_file(&dir, "two.nwk", "((a,b),c,d);((a,c),b,d);");
    let wrong = put_file(&dir, "wrong.nwk", "((a,b),(c,d),z);");
    let gone = dir.join("gone.fa");
    let gone = gone.to_str().unwrap();
    let same = dir.join("same.out");
    let same = same.to_str().unwrap();
    for (given, wanted) in [
        (vec![], "Name the alignment"),
        (vec![&alignment[..], &alignment[..]], "Name one alignment"),
        (vec!["--min-probability", "2", &alignment], "from 0 to 1"),
        (vec!["--min-probability=x", &alignment], "from 0 to 1"),
        (vec!["--tree"], "--tree needs a value"),
        (vec!["--frob", &alignment], "--frob is not an option"),
        (vec!["--out", &alignment, &alignment], "is read by this run"),
        (
            vec!["--tree-out", &tree, "--tree", &tree, &alignment],
            "is read by this run",
        ),
        (
            vec!["--out", same, "--tree-out", same, &alignment],
            "asked for twice",
        ),
        (vec![gone], "Could not read"),
        (vec![&ragged], "not all the same length"),
        (vec![&empty], "No sequence found"),
        (vec![&protein], "looks like protein"),
        (vec!["--tree", &two, &alignment], "holds 2 trees"),
        (
            vec!["--tree", &wrong, &alignment],
            "not the alignment's sequences",
        ),
        (vec!["--tree", gone, &alignment], "Could not read"),
    ] {
        let why = fault(&given);
        assert!(
            why.contains(wanted),
            "{given:?}: {wanted:?} is not in {why:?}"
        );
    }
}

#[test]
fn nothing_is_written_when_a_file_cannot_be_and_help_is_not_a_failure() {
    let dir = folder("write");
    let (alignment, tree) = five(&dir);
    let bad = dir.join("nowhere").join("x.fa");
    let good = dir.join("good.nwk");
    let why = fault(&[
        "--tree",
        &tree,
        "--tree-out",
        good.to_str().unwrap(),
        "--out",
        bad.to_str().unwrap(),
        &alignment,
    ]);
    assert!(why.contains("Could not write"), "{why}");
    assert!(!good.exists(), "the other file is written only if both are");
    assert_eq!(run(&args(&["--help"])), 0);
    assert_eq!(run(&[]), 0);
}

#[test]
fn gaps_in_the_file_are_kept_and_a_column_of_gaps_has_no_base() {
    let dir = folder("gaps");
    let alignment = put_file(
        &dir,
        "gaps.fa",
        ">a one\nAC-GT-A\n>b\nAC-GT-A\n>c\nAG-GA-A\n>d two\nAG-GA-T\n",
    );
    let table = dir.join("p.tsv");
    let (shown, _) = run_inner(&args(&[
        "--probabilities",
        table.to_str().unwrap(),
        &alignment,
    ]))
    .unwrap();
    let found = sequences(&shown);
    assert_eq!(found.len(), 2);
    for (_, seq) in &found {
        assert_eq!(seq.len(), 7);
        assert_eq!(&seq[2..3], "-");
        assert_eq!(&seq[5..6], "-");
    }
    let table = std::fs::read_to_string(&table).unwrap();
    assert_eq!(
        table.lines().count(),
        1 + 2 * 5,
        "the header, and 5 columns of 2 nodes"
    );
    assert!(!table.contains("\t3\t") && !table.contains("\t6\t"));
}

#[test]
fn a_length_that_the_file_does_not_give_is_not_read_as_one_it_does() {
    let tree = read_tree("(a,b:0.2,c);").unwrap();
    let lengths: Vec<f64> = tree.children.iter().map(|c| c.length).collect();
    assert!(
        lengths[0].is_nan() && lengths[1] == 0.2 && lengths[2].is_nan(),
        "{lengths:?}"
    );
    // and a rooted tree of no lengths at all is fitted
    let dir = folder("no-lengths");
    let (alignment, _) = five(&dir);
    let tree = put_file(&dir, "none.nwk", "((a,b),((c,d),e));");
    let out = dir.join("out.nwk").to_string_lossy().into_owned();
    run_inner(&args(&["--tree", &tree, "--tree-out", &out, &alignment])).unwrap();
    let written = std::fs::read_to_string(out).unwrap();
    assert!(!written.contains("NaN"), "{written}");
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn an_output_that_cannot_be_put_is_refused_before_the_work() {
    let dir = folder("place");
    // an alignment that the work would refuse for another reason, had it begun
    let protein = put_file(&dir, "p.fa", ">a\nMKWF\n>b\nMKWY\n>c\nMKWF\n");
    let sub = dir.to_string_lossy().into_owned();
    assert!(fault(&["--probabilities", &sub, &protein]).contains("not a plain file"));
    assert!(fault(&["--out", "", &protein]).contains("empty name"));
    let _ = std::fs::remove_dir_all(&dir);
}
