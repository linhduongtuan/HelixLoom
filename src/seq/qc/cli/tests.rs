use super::*;
use crate::seq::minimap::sim::genome;
use std::path::PathBuf;

fn args(a: &[&str]) -> Vec<String> {
    a.iter().map(|s| s.to_string()).collect()
}

fn folder(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("helixloom-qc-{name}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

fn fastq(n: usize) -> String {
    (0..n)
        .map(|i| {
            let seq = genome(120, 300 + i as u32);
            format!(
                "@r{i}\n{}\n+\n{}\n",
                String::from_utf8_lossy(&seq),
                "I".repeat(seq.len())
            )
        })
        .collect()
}

#[test]
fn every_option_is_read() {
    let a = parse(&args(&["a.fq"])).unwrap();
    assert_eq!(
        (a.format.as_str(), a.title.as_str(), a.output.clone()),
        ("html", "Read quality report", None)
    );
    assert_eq!(a.options, Options::default());
    let a = parse(&args(&[
        "--format",
        "json",
        "-o",
        "o.json",
        "--title",
        "Run 4",
        "--length_bins",
        "8",
        "--adapter",
        "TruSeq=AGATCGGAAGAGC",
        "--adapter",
        "ACGTACGT",
        "a.fq",
        "b.fq",
    ]))
    .unwrap();
    assert_eq!(
        (a.format.as_str(), a.output.as_deref(), a.title.as_str()),
        ("json", Some("o.json"), "Run 4")
    );
    assert_eq!(a.options.length_bins, 8);
    assert_eq!(a.options.adapters.len(), 2);
    assert_eq!(
        (
            a.options.adapters[0].name.as_str(),
            a.options.adapters[0].seq.as_slice()
        ),
        ("TruSeq", &b"AGATCGGAAGAGC"[..])
    );
    assert_eq!(a.options.adapters[1].name, "ACGTACGT");
    assert_eq!(a.files, ["a.fq", "b.fq"]);
    // a small-letter adapter is read as capitals
    assert_eq!(
        parse(&args(&["--adapter", "n=acgtac", "a.fq"]))
            .unwrap()
            .options
            .adapters[0]
            .seq,
        b"ACGTAC"
    );
}

#[test]
fn arguments_that_do_not_fit_are_refused() {
    let refused = |a: &[&str], needle: &str| {
        let err = parse(&args(a)).err().unwrap_or_default();
        assert!(err.contains(needle), "{a:?}: {err}");
    };
    refused(&[], "Name the READS");
    refused(&["a.fq", "--wrong"], "--wrong");
    refused(&["a.fq", "--format"], "needs a value");
    refused(&["a.fq", "--format", "pdf"], "html, text, tsv or json");
    refused(&["a.fq", "--adapter", "ACG"], "at least four bases");
    refused(&["a.fq", "--adapter", "ACGTXYZ"], "A, C, G, T");
    refused(&["a.fq", "--adapter", "a\tb=ACGTACGT"], "without tabs");
    refused(&["a.fq", "--length_bins", "0"], "from 1");
    refused(&["a.fq", "--length_bins", "many"], "from 1");
}

#[test]
fn a_page_is_written_to_a_file_and_the_other_forms_follow_the_format() {
    let dir = folder("run");
    std::fs::write(dir.join("r.fq"), fastq(40)).unwrap();
    let r = dir.join("r.fq").to_string_lossy().into_owned();
    let go = |format: &str| {
        let out = dir
            .join(format!("report.{format}"))
            .to_string_lossy()
            .into_owned();
        let body = run_inner(&args(&["--format", format, "-o", &out, &r])).unwrap();
        assert_eq!(std::fs::read_to_string(&out).unwrap(), body);
        body
    };
    assert!(go("html").starts_with("<!doctype html>"));
    assert!(go("text").starts_with("Read quality report\n"));
    assert!(go("tsv").starts_with("metric\tvalue\n"));
    assert!(go("json").starts_with("{\"reads\":40"));
}

#[test]
fn reads_of_several_files_are_one_set_and_fasta_is_read_too() {
    let dir = folder("many");
    std::fs::write(dir.join("a.fq"), fastq(10)).unwrap();
    std::fs::write(
        dir.join("b.fasta"),
        format!(
            ">x\n{}\n>y\n{}\n",
            String::from_utf8_lossy(&genome(90, 1)),
            String::from_utf8_lossy(&genome(95, 2))
        ),
    )
    .unwrap();
    let (a, b) = (
        dir.join("a.fq").to_string_lossy().into_owned(),
        dir.join("b.fasta").to_string_lossy().into_owned(),
    );
    let out = dir.join("o.json").to_string_lossy().into_owned();
    let body = run_inner(&args(&["--format", "json", "-o", &out, &a, &b])).unwrap();
    assert!(body.starts_with("{\"reads\":12,\"bases\":1385"), "{body}");
    assert!(body.contains("\"has_quality\":true"), "{body}");
}

#[test]
fn files_that_cannot_be_read_are_named_and_the_exit_code_says_so() {
    let dir = folder("faults");
    std::fs::write(dir.join("bad.txt"), "hello\n").unwrap();
    let err = run_inner(&args(&["no-such.fq"])).err().unwrap();
    assert!(err.contains("Could not read no-such.fq"), "{err}");
    let err = run_inner(&args(&[&dir.join("bad.txt").to_string_lossy()]))
        .err()
        .unwrap();
    assert!(err.contains("neither FASTA nor FASTQ"), "{err}");
    assert_eq!(run(&args(&["no-such.fq"])), 1);
    assert_eq!(run(&args(&["--wrong"])), 1);
    assert_eq!(run(&[]), 0);
    assert_eq!(run(&args(&["-h"])), 0);
}

#[test]
fn the_help_names_every_option() {
    for flag in [
        "--format",
        "-o, --output",
        "--title",
        "--adapter",
        "--length_bins",
        "-h, --help",
    ] {
        assert!(
            USAGE.lines().any(|l| l.trim_start().starts_with(flag)),
            "{flag}"
        );
    }
}
