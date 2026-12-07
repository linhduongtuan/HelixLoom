use super::*;
use crate::seq::mashtree::tests::{dna, family, fasta, folder, put_file, reads};
use crate::seq::tree::Rng;
use std::path::Path;

fn args(a: &[&str]) -> Vec<String> {
    a.iter().map(|s| s.to_string()).collect()
}

fn ran(a: &[String]) -> (String, Vec<String>) {
    let (out, said) = run_inner(a).unwrap();
    (String::from_utf8(out).unwrap(), said)
}

fn fault(a: &[String]) -> String {
    run_inner(a).unwrap_err()
}

/// Four genomes ((a,b),(c,d)) as files, given in the order d, a, c, b.
fn four(dir: &Path) -> Vec<String> {
    let mut rng = Rng::new(31);
    let family = family(&mut rng);
    let paths: Vec<String> = family
        .iter()
        .zip(["a", "b", "c", "d"])
        .map(|(s, n)| put_file(dir, &format!("{n}.fa"), fasta(s)))
        .collect();
    [3, 0, 2, 1].map(|i| paths[i].clone()).to_vec()
}

fn with(files: &[String], more: &[&str]) -> Vec<String> {
    let mut all = args(more);
    all.extend_from_slice(files);
    all
}

#[test]
fn a_run_writes_a_tree_and_the_distances() {
    let dir = folder("cli");
    let files = four(&dir);
    let (tree, said) = ran(&with(&files, &["--sketch-size", "1000"]));
    assert!(said.is_empty(), "{said:?}");
    assert!(tree.ends_with(");\n"), "{tree}");
    for n in ["a:", "b:", "c:", "d:"] {
        assert!(tree.contains(n), "{tree}");
    }
    let matrix = dir.join("m.tsv");
    let out_tree = dir.join("t.nwk");
    let (nothing, _) = ran(&with(
        &files,
        &[
            "--sketch-size=1000",
            "--outmatrix",
            matrix.to_str().unwrap(),
            "--outtree",
            out_tree.to_str().unwrap(),
        ],
    ));
    assert_eq!(nothing, "");
    assert_eq!(std::fs::read_to_string(&out_tree).unwrap(), tree);
    let table = std::fs::read_to_string(&matrix).unwrap();
    let rows: Vec<Vec<&str>> = table.lines().map(|l| l.split('\t').collect()).collect();
    assert_eq!(rows[0], ["", "a", "b", "c", "d"]);
    assert_eq!(rows.len(), 5);
    assert_eq!(rows[1][0], "a");
    assert_eq!(rows[1][1], "0.00000000");
    assert_eq!(rows[1][2], rows[2][1]);
    let d = |i: usize, j: usize| rows[i + 1][j + 1].parse::<f64>().unwrap();
    assert!(d(0, 1) < d(0, 2) && d(2, 3) < d(1, 3), "{table}");
    // nothing left behind by the way the files are written
    assert!(std::fs::read_dir(&dir).unwrap().all(|e| !e
        .unwrap()
        .file_name()
        .to_string_lossy()
        .ends_with(".tmp")));
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn the_order_and_the_list_of_files_are_followed() {
    let dir = folder("order");
    let files = four(&dir);
    let matrix = dir.join("m.tsv");
    let m = matrix.to_str().unwrap();
    let first_line = |a: &[String]| {
        run_inner(a).unwrap();
        std::fs::read_to_string(&matrix)
            .unwrap()
            .lines()
            .next()
            .unwrap()
            .to_string()
    };
    let base = ["--sketch-size", "500", "--outmatrix", m];
    let header = |more: &[&str]| {
        let mut a = args(&base);
        a.extend(args(more));
        a.extend_from_slice(&files);
        first_line(&a)
    };
    assert_eq!(header(&[]), "\ta\tb\tc\td");
    assert_eq!(header(&["--sort-order", "ABC"]), "\ta\tb\tc\td");
    assert_eq!(header(&["--sort-order", "input-order"]), "\td\ta\tc\tb");
    let random = header(&["--sort-order", "random", "--seed", "7"]);
    assert_eq!(header(&["--sort-order", "random", "--seed", "7"]), random);
    // names from a list, blank lines and spaces at the ends passed over; after those given
    let list = put_file(
        &dir,
        "list.txt",
        format!("\u{feff}{}\n\n  {}  \r\n{}\n", files[1], files[2], files[3]),
    );
    let mut a = args(&base);
    a.extend(args(&[
        "--sort-order",
        "input-order",
        "--file-of-files",
        &list,
    ]));
    a.push(files[0].clone());
    assert_eq!(first_line(&a), "\td\ta\tc\tb");
    assert!(fault(&args(&[
        "--file-of-files",
        dir.join("no").to_str().unwrap()
    ]))
    .starts_with("Could not read"));
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn support_is_written_on_the_branch_when_asked() {
    let dir = folder("support");
    let files = four(&dir);
    for flag in ["--bootstrap", "--jackknife"] {
        let (tree, _) = ran(&with(&files, &["--sketch-size", "1000", flag, "4"]));
        assert!(tree.contains(")100:"), "{flag}: {tree}");
    }
    let (plain, _) = ran(&with(&files, &["--sketch-size", "1000"]));
    assert!(!plain.contains(")100"), "{plain}");
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn what_cannot_be_run_is_said() {
    let dir = folder("faults");
    let files = four(&dir);
    let one = &files[..1];
    assert!(fault(one).contains("two genomes or more"));
    assert!(fault(&args(&[])).contains("two genomes or more"));
    for (more, part) in [
        (&["--bootstrap", "2", "--jackknife", "2"][..], "not both"),
        (&["--kmerlength", "33"], "from 1 to 32"),
        (&["--kmerlength", "0"], "from 1 to 32"),
        (&["--sketch-size", "0"], "above 0"),
        (&["--truncLength", "0"], "above 0"),
        (&["--numcpus", "0"], "above 0"),
        (&["--bootstrap", "0"], "above 0"),
        (&["--mindepth", "-1"], "not a whole number"),
        (&["--seed", "x"], "not a whole number"),
        (&["--sort-order", "size"], "ABC, random or input-order"),
        (&["--tree"], "is not an option"),
    ] {
        assert!(fault(&with(&files, more)).contains(part), "{more:?}");
    }
    let mut last = files.clone();
    last.push("--outtree".into());
    assert!(fault(&last).contains("needs a value"));
    // two files that would have one name
    let other = dir.join("other");
    std::fs::create_dir(&other).unwrap();
    let twin = put_file(&other, "a.fasta", ">x\nACGTACGTACGTACGTACGTACGT\n");
    let mut a = files.clone();
    a.push(twin);
    assert!(fault(&a).contains("would both be named a "));
    // or that would have one once cut
    let aa = put_file(&dir, "aa.fa", ">x\nACGTACGTACGTACGTACGTACGT\n");
    let ab = put_file(&dir, "ab.fa", ">x\nACGTACGTACGTACGTACGTACGT\n");
    assert!(fault(&args(&["--truncLength", "1", &aa, &ab])).contains("(or raise --truncLength)"));
    assert!(run_inner(&args(&[&aa, &ab])).is_ok());
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn an_input_is_never_written_over() {
    let dir = folder("over");
    let files = four(&dir);
    let before = std::fs::read(&files[0]).unwrap();
    let list = put_file(&dir, "list.txt", files.join("\n"));
    for flag in ["--outtree", "--outmatrix"] {
        assert!(fault(&with(&files, &[flag, &files[0]])).contains("not written over"));
        let a = args(&["--file-of-files", &list, flag, &list]);
        assert!(fault(&a).contains("not written over"));
        assert!(fault(&with(&files, &[flag, dir.to_str().unwrap()])).contains("not a plain file"));
    }
    let same = dir.join("out");
    let same = same.to_str().unwrap();
    // one file by two spellings, not there yet
    let dotted = format!("{}/./out", dir.display());
    let capital = format!("{}/OUT", dir.display());
    for other in [same, &dotted, &capital] {
        let a = with(&files, &["--outtree", same, "--outmatrix", other]);
        assert!(fault(&a).contains("name one file"), "{other}");
    }
    assert!(!dir.join("out").exists());
    assert_eq!(std::fs::read(&files[0]).unwrap(), before);
    // when one output cannot be written, neither is
    let tree = dir.join("t.nwk");
    let nowhere = dir.join("none/m.tsv");
    assert!(fault(&with(
        &files,
        &[
            "--sketch-size",
            "100",
            "--outtree",
            tree.to_str().unwrap(),
            "--outmatrix",
            nowhere.to_str().unwrap()
        ]
    ))
    .starts_with("Could not write"));
    assert!(!tree.exists());
    // and the other way round: the tree cannot be written, so the table is not either
    let table = dir.join("m.tsv");
    let nowhere = dir.join("none/t.nwk");
    assert!(fault(&with(
        &files,
        &[
            "--sketch-size",
            "100",
            "--outmatrix",
            table.to_str().unwrap(),
            "--outtree",
            nowhere.to_str().unwrap()
        ]
    ))
    .starts_with("Could not write"));
    assert!(!table.exists());
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn the_warnings_are_given_when_there_is_cause() {
    let dir = folder("warnings");
    let mut rng = Rng::new(41);
    let genome = dna(3000, &mut rng);
    let a = put_file(&dir, "a.fa", fasta(&genome));
    let few = put_file(&dir, "few.fq", reads(&genome, 20, 0.0, &mut rng));
    let thin = put_file(&dir, "thin.fq", reads(&genome, 1, 0.0, &mut rng));
    let said = |more: &[&str], files: &[&String]| {
        let mut all = args(more);
        all.extend(files.iter().map(|f| f.to_string()));
        ran(&all).1.join("\n")
    };
    // 3000 bases cannot give 10000 hashes; an assembly that is small says nothing of it
    let text = said(&[], &[&a, &few]);
    assert!(text.contains("few.fq: only ") && text.contains("fewer than the sketch size 10000"));
    assert!(!text.contains("a.fa"), "{text}");
    assert!(!text.contains("short for genomes"), "{text}");
    assert_eq!(said(&["--sketch-size", "100"], &[&a, &few]), "");
    // k = 9 against 5 000 000 bases
    let text = said(&["--kmerlength", "9", "--sketch-size", "100"], &[&a, &few]);
    assert!(
        text.contains("k = 9 is short for genomes of 5000000 bases"),
        "{text}"
    );
    assert_eq!(
        said(
            &[
                "--kmerlength",
                "9",
                "--sketch-size",
                "100",
                "--genomesize",
                "1000"
            ],
            &[&a, &few]
        ),
        ""
    );
    // the depth found, or that none was
    let text = said(&["--mindepth", "0", "--sketch-size", "100"], &[&a, &few]);
    assert!(text.contains("few.fq: k-mers seen fewer than "), "{text}");
    let text = said(&["--mindepth", "0", "--sketch-size", "100"], &[&a, &thin]);
    assert!(
        text.contains("thin.fq: the counts of its k-mers show no valley"),
        "{text}"
    );
    std::fs::remove_dir_all(&dir).ok();
}
