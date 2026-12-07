use super::*;
use std::path::{Path, PathBuf};

fn args(a: &[&str]) -> Vec<String> {
    a.iter().map(|s| s.to_string()).collect()
}

/// An empty folder of this test's own.
fn folder(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("helixloom-pangwas-{name}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

#[test]
fn a_table_packed_with_gzip_is_read_as_the_plain_one() {
    use std::io::Write;
    let dir = folder("packed");
    let plain = put(&dir, "a.csv", "x,y\n1,2\n");
    let mut e = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
    e.write_all(b"x,y\n1,2\n").unwrap();
    let gz = dir.join("a.csv.gz");
    std::fs::write(&gz, e.finish().unwrap()).unwrap();
    assert_eq!(read(&plain).unwrap(), read(gz.to_str().unwrap()).unwrap());
    std::fs::remove_dir_all(&dir).ok();
}

fn put(dir: &Path, name: &str, text: &str) -> String {
    let path = dir.join(name);
    std::fs::write(&path, text).unwrap();
    path.to_string_lossy().into_owned()
}

/// Sixteen isolates: "causal" goes with the trait in every cherry, "lineage" is in the first half.
fn files(dir: &Path) -> (String, String) {
    let names: Vec<String> = (1..=16).map(|i| format!("s{i}")).collect();
    let row = |gene: &str, has: &dyn Fn(usize) -> bool| {
        let cells: Vec<&str> = (0..16).map(|i| if has(i) { "id" } else { "" }).collect();
        format!("{gene},,,{}\n", cells.join(","))
    };
    let mut genes = format!("Gene,Non-unique Gene name,Annotation,{}\n", names.join(","));
    genes += &row("causal", &|i| i % 2 == 0);
    genes += &row("lineage", &|i| i < 8);
    genes += &row("core", &|_| true);
    let mut traits = ",resistant,same,half way\n".to_string();
    for (i, n) in names.iter().enumerate() {
        traits += &format!("{n},{},1,{}\n", u8::from(i % 2 == 0), u8::from(i < 8));
    }
    (
        put(dir, "genes.csv", &genes),
        put(dir, "traits.csv", &traits),
    )
}

#[test]
fn every_option_is_read() {
    let d = parse(&args(&["-g", "g.csv", "-t", "t.csv"])).unwrap();
    assert_eq!((d.genes.as_str(), d.traits.as_str()), ("g.csv", "t.csv"));
    assert_eq!((d.outdir.as_str(), d.start, d.delimiter), (".", 15, ','));
    assert_eq!(d.options, Options::default());
    assert!(d.tree.is_none() && d.restrict.is_none() && !d.write_tree);
    let a = parse(&args(&[
        "--genes",
        "g",
        "--traits",
        "t",
        "--outdir",
        "o",
        "--newicktree",
        "n",
        "--upgma_tree",
        "--start_col",
        "4",
        "--delimiter",
        "tab",
        "--restrict_to",
        "r",
        "--correction",
        "I",
        "B",
        "BH",
        "PW",
        "EPW",
        "P",
        "--p_value_cutoff",
        "1E-1",
        "0.2",
        "0.3",
        "0.4",
        "0.5",
        "0.6",
        "--permute",
        "100",
        "--max_hits",
        "7",
        "--collapse",
        "--seed",
        "5",
    ]))
    .unwrap();
    assert_eq!(
        (a.outdir.as_str(), a.start, a.delimiter, a.write_tree),
        ("o", 4, '\t', true)
    );
    assert_eq!(
        (a.tree.as_deref(), a.restrict.as_deref()),
        (Some("n"), Some("r"))
    );
    assert_eq!(
        a.options,
        Options {
            cuts: vec![
                (Filter::Individual, 0.1),
                (Filter::Bonferroni, 0.2),
                (Filter::Benjamini, 0.3),
                (Filter::BestPairwise, 0.4),
                (Filter::EntirePairwise, 0.5),
                (Filter::Empirical, 0.6),
            ],
            permutations: 100,
            max_hits: Some(7),
            collapse: true,
            pairwise: true,
            seed: 5,
        }
    );
    let short = parse(&args(&[
        "-g",
        "g",
        "-t",
        "t",
        "-o",
        "o",
        "-n",
        "n",
        "-u",
        "-s",
        "2",
        "-r",
        "r",
        "-c",
        "B",
        "EPW",
        "-p",
        "1E-8",
        "-e",
        "9",
        "-m",
        "1",
        "--delimiter",
        ";",
    ]))
    .unwrap();
    // one cut-off is used for every filter
    assert_eq!(
        short.options.cuts,
        vec![(Filter::Bonferroni, 1e-8), (Filter::EntirePairwise, 1e-8)]
    );
    assert_eq!((short.delimiter, short.options.permutations), (';', 9));
    let typed = parse(&args(&["-g", "g", "-t", "t", "--delimiter", "\\t"])).unwrap();
    assert_eq!(typed.delimiter, '\t');
    let none = parse(&args(&["-g", "g", "-t", "t", "--no_pairwise", "-p", "1"])).unwrap();
    assert!(!none.options.pairwise);
    assert_eq!(none.options.cuts, vec![(Filter::Individual, 1.0)]);
}

#[test]
fn arguments_that_do_not_fit_are_refused() {
    let refused = |a: &[&str], needle: &str| {
        let mut full = vec!["-g", "g", "-t", "t"];
        full.extend_from_slice(a);
        let err = parse(&args(&full)).err().unwrap_or_default();
        assert!(err.contains(needle), "{a:?}: {err}");
    };
    assert!(parse(&args(&["-t", "t"])).err().unwrap().contains("-g"));
    assert!(parse(&args(&["-g", "g"])).err().unwrap().contains("-t"));
    refused(&["--wrong"], "--wrong");
    refused(&["stray"], "stray");
    refused(&["-c", "X"], "X");
    refused(&["-c"], "-c");
    refused(&["-p"], "-p");
    refused(&["-p", "2"], "between 0 and 1");
    refused(&["-p", "x"], "between 0 and 1");
    refused(&["-c", "I", "B", "-p", "0.1", "0.2", "0.3"], "one for each");
    refused(&["-p", "0.1", "0.2"], "one for each");
    refused(&["-e", "x"], "whole number");
    refused(&["-m", "0"], "at least 1");
    refused(&["-s", "1"], "at least 2");
    refused(&["--delimiter", "::"], "one character");
    refused(&["--delimiter", "\""], "one character");
    refused(&["-o"], "needs a value");
    refused(&["-c", "P"], "permutations");
    refused(&["--no_pairwise", "-c", "PW"], "pairwise");
    refused(&["--no_pairwise", "-e", "5"], "permutations");
}

#[test]
fn results_are_written_for_each_trait_and_a_trait_that_cannot_be_tested_is_passed_over() {
    let dir = folder("run");
    let (genes, traits) = files(&dir);
    let out = dir.join("out");
    let out_s = out.to_string_lossy().into_owned();
    let log = run_inner(&args(&[
        "-g", &genes, "-t", &traits, "-o", &out_s, "-s", "4", "-u", "-p", "0.05", "-c", "I",
    ]))
    .unwrap();
    assert!(
        log.contains("resistant") && log.contains("16 isolates"),
        "{log}"
    );
    assert!(
        log.contains("same") && log.contains("no isolate without it"),
        "{log}"
    );
    let found = std::fs::read_to_string(out.join("resistant.results.csv")).unwrap();
    let rows: Vec<&str> = found.lines().collect();
    assert_eq!(rows.len(), 2, "{found}");
    assert!(
        rows[1].starts_with("causal,,,8,0,0,8,100.00,100.00,inf,"),
        "{found}"
    );
    assert!(!out.join("same.results.csv").exists());
    // "half way" is the lineage gene itself: significant by Fisher's test, one pair on the tree
    let half = std::fs::read_to_string(out.join("half_way.results.csv")).unwrap();
    assert!(
        half.lines().nth(1).unwrap().starts_with("lineage,"),
        "{half}"
    );
    let tree = std::fs::read_to_string(out.join("upgma.nwk")).unwrap();
    assert!(
        tree.trim_end().ends_with(';') && tree.contains("s16"),
        "{tree}"
    );
    std::fs::remove_dir_all(dir).unwrap();
}

#[test]
fn a_tree_of_ones_own_and_a_subset_of_the_isolates_can_be_given() {
    let dir = folder("tree");
    let (genes, traits) = files(&dir);
    // a ladder of the first eight isolates
    let ladder = "(((((((s1,s2),s3),s4),s5),s6),s7),s8);";
    let tree = put(&dir, "t.nwk", ladder);
    let keep = put(&dir, "keep.csv", "s1,s2,s3,s4,s5,s6,s7,s8\n");
    let out = dir.join("out").to_string_lossy().into_owned();
    let log = run_inner(&args(&[
        "-g", &genes, "-t", &traits, "-o", &out, "-s", "4", "-n", &tree, "-r", &keep, "-p", "1",
    ]))
    .unwrap();
    assert!(log.contains("8 isolates"), "{log}");
    let found = std::fs::read_to_string(Path::new(&out).join("resistant.results.csv")).unwrap();
    // the lineage gene is in every isolate kept, so only the causal one is tested
    assert_eq!(found.lines().count(), 2, "{found}");
    assert!(
        found
            .lines()
            .nth(1)
            .unwrap()
            .starts_with("causal,,,4,0,0,4,"),
        "{found}"
    );
    // on the ladder each next two isolates make a pair that shares no branch with those before
    assert!(found.contains(",4,4,0,"), "{found}");
    // without the subset, the tree lacks isolates of the gene table
    let err = run_inner(&args(&[
        "-g", &genes, "-t", &traits, "-o", &out, "-s", "4", "-n", &tree,
    ]))
    .unwrap_err();
    assert!(err.contains("s9"), "{err}");
    let wrong = put(&dir, "wrong.csv", "s1,zz\n");
    let err = run_inner(&args(&[
        "-g", &genes, "-t", &traits, "-s", "4", "-r", &wrong,
    ]))
    .unwrap_err();
    assert!(err.contains("zz"), "{err}");
    let one = put(&dir, "one.csv", "s1\n");
    let err = run_inner(&args(&["-g", &genes, "-t", &traits, "-s", "4", "-r", &one])).unwrap_err();
    assert!(err.contains("fewer than two"), "{err}");
    std::fs::remove_dir_all(dir).unwrap();
}

#[test]
fn when_no_trait_can_be_tested_or_a_file_is_missing_it_fails() {
    let dir = folder("fail");
    let (genes, _) = files(&dir);
    let flat = put(&dir, "flat.csv", ",a\ns1,1\ns2,1\n");
    let out = dir.join("out").to_string_lossy().into_owned();
    let err = run_inner(&args(&["-g", &genes, "-t", &flat, "-s", "4", "-o", &out])).unwrap_err();
    assert!(err.contains("No trait"), "{err}");
    let err = run_inner(&args(&["-g", "/nowhere/g.csv", "-t", &flat])).unwrap_err();
    assert!(err.contains("/nowhere/g.csv"), "{err}");
    assert_eq!(run(&args(&["-g", "/nowhere/g.csv", "-t", &flat])), 1);
    assert_eq!(run(&args(&["--help"])), 0);
    assert_eq!(run(&[]), 0);
    std::fs::remove_dir_all(dir).unwrap();
}

#[test]
fn two_traits_whose_names_make_the_same_file_do_not_overwrite_each_other() {
    let dir = folder("names");
    let (genes, _) = files(&dir);
    let mut text = ",a b,a_b,A_B\n".to_string();
    for i in 1..=16 {
        let (odd, first) = (i % 2, u8::from(i <= 8));
        text += &format!("s{i},{odd},{first},{first}\n");
    }
    let traits = put(&dir, "t.csv", &text);
    let out = dir.join("out");
    run_inner(&args(&[
        "-g",
        &genes,
        "-t",
        &traits,
        "-s",
        "4",
        "-o",
        &out.to_string_lossy(),
        "--no_pairwise",
        "-u",
    ]))
    .unwrap();
    let first = std::fs::read_to_string(out.join("a_b.results.csv")).unwrap();
    let second = std::fs::read_to_string(out.join("a_b_2.results.csv")).unwrap();
    assert!(first.contains("causal,") && second.contains("lineage,"));
    // a name that differs only in capitals would be the same file on some computers
    assert!(out.join("A_B_3.results.csv").exists());
    // the tree of the genes can be asked for when it is not used
    assert!(out.join("upgma.nwk").exists());
    std::fs::remove_dir_all(dir).unwrap();
}
