use super::*;
use std::path::{Path, PathBuf};

fn args(a: &[&str]) -> Vec<String> {
    a.iter().map(|s| s.to_string()).collect()
}

fn folder(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("helixloom-trim-{name}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

fn put_file(dir: &Path, name: &str, bytes: impl AsRef<[u8]>) -> String {
    let path = dir.join(name);
    std::fs::write(&path, bytes).unwrap();
    path.to_string_lossy().into_owned()
}

fn fault(a: &[&str]) -> String {
    run_inner(&args(a)).unwrap_err()
}

/// Columns 1 to 5; the third is gaps in three of four, the last has a gap in one; the headers carry descriptions.
const FILE: &str = ">a first\nAC-GT\n>b\nACAGA\n>c some more\nAG--T\n>d\nAT-TT\n";

#[test]
fn a_run_writes_the_trimmed_alignment_the_columns_and_what_it_did() {
    let dir = folder("run");
    let alignment = put_file(&dir, "in.fa", FILE);
    let (shown, said) = run_inner(&args(&["--max-gaps", "0.5", &alignment])).unwrap();
    assert_eq!(
        shown,
        ">a\nACGT\n>b\nACGA\n>c\nAGT\n>d\nATTT\n".replace(">c\nAGT", ">c\nAG-T")
    );
    assert_eq!(said, ["Kept 4 of 5 columns and 4 of 4 sequences."]);

    let (out, list) = (dir.join("out.fa"), dir.join("cols.txt"));
    let (nothing, said) = run_inner(&args(&[
        "--min-coverage=0.9",
        "--out",
        out.to_str().unwrap(),
        "--columns",
        list.to_str().unwrap(),
        &alignment,
    ]))
    .unwrap();
    assert_eq!(nothing, "");
    assert_eq!(said[0], "Kept 5 of 5 columns and 1 of 4 sequences.");
    assert_eq!(said[1], "Taken out: a, c, d.");
    assert_eq!(std::fs::read_to_string(&out).unwrap(), ">b\nACAGA\n");
    assert_eq!(std::fs::read_to_string(&list).unwrap(), "1\n2\n3\n4\n5\n");
}

#[test]
fn gzip_is_read() {
    let dir = folder("gz");
    let mut packed = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
    packed.write_all(FILE.as_bytes()).unwrap();
    let alignment = put_file(&dir, "in.fa.gz", packed.finish().unwrap());
    let (shown, _) = run_inner(&args(&["--max-gaps=0.5", &alignment])).unwrap();
    assert!(shown.starts_with(">a\nACGT\n"), "{shown}");
}

#[test]
fn what_is_asked_wrongly_is_refused_and_says_why() {
    let dir = folder("faults");
    let alignment = put_file(&dir, "in.fa", FILE);
    let ragged = put_file(&dir, "ragged.fa", ">a\nACGT\n>b\nACG\n");
    let nothing = put_file(&dir, "nothing.fa", "no sequences\n");
    let all_gaps = put_file(&dir, "gaps.fa", ">a\nA-\n>b\n-A\n");
    let out = dir.join("x");
    let out = out.to_str().unwrap();
    let gone = dir.join("gone.fa");
    let gone = gone.to_str().unwrap();
    for (given, wanted) in [
        (vec![], "Name the alignment"),
        (vec!["--max-gaps=0.5"], "Name the alignment"),
        (
            vec!["--max-gaps=0.5", &alignment, &alignment],
            "Name one alignment",
        ),
        (vec![&alignment[..]], "Give a rule"),
        (vec!["--keep-at-least=0.5", &alignment], "Give a rule"),
        (vec!["--max-gaps=1", &alignment], "Give a rule"),
        (
            vec!["--max-gaps=1.5", &alignment],
            "--max-gaps is a number from 0 to 1",
        ),
        (
            vec!["--min-coverage", "x", &alignment],
            "--min-coverage is a number",
        ),
        (
            vec!["--min-conservation"],
            "--min-conservation needs a value",
        ),
        (vec!["--frob", &alignment], "--frob is not an option"),
        (
            vec!["--max-gaps=0.5", "--out", &alignment, &alignment],
            "is the alignment",
        ),
        (
            vec!["--max-gaps=0.5", "--columns", &alignment, &alignment],
            "is the alignment",
        ),
        (
            vec!["--max-gaps=0.5", "--out", out, "--columns", out, &alignment],
            "asked for twice",
        ),
        (vec!["--max-gaps=0.5", gone], "Could not read"),
        (vec!["--max-gaps=0.5", &ragged], "not all the same length"),
        (vec!["--max-gaps=0.5", &nothing], "No sequence found"),
        (vec!["--max-gaps=0", &all_gaps], "No column is kept"),
    ] {
        let why = fault(&given);
        assert!(
            why.contains(wanted),
            "{given:?}: {wanted:?} is not in {why:?}"
        );
    }
    assert!(!Path::new(out).exists());
}

#[test]
fn help_is_not_a_failure() {
    assert_eq!(run(&args(&["--help"])), 0);
    assert_eq!(run(&[]), 0);
}

#[test]
fn one_new_file_named_two_ways_is_asked_for_twice_and_nothing_is_written() {
    let dir = folder("two-ways");
    let alignment = put_file(&dir, "in.fa", FILE);
    let out = format!("{}/out.fa", dir.display());
    let again = format!("{}/./out.fa", dir.display());
    let said = fault(&[
        "--max-gaps",
        "0.5",
        "--out",
        &out,
        "--columns",
        &again,
        &alignment,
    ]);
    assert!(said.contains("asked for twice"), "{said}");
    assert!(!Path::new(&out).exists());
}
