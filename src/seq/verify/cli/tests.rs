use super::*;
use crate::seq::minimap::sim::genome;
use crate::seq::variants::sim::{covering, plant};
use std::path::PathBuf;

fn args(a: &[&str]) -> Vec<String> {
    a.iter().map(|s| s.to_string()).collect()
}

fn folder(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("helixloom-verify-{name}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

fn fastq(reads: &[crate::seq::variants::reads::Read]) -> String {
    reads
        .iter()
        .map(|r| {
            format!(
                "@{}\n{}\n+\n{}\n",
                r.name,
                String::from_utf8_lossy(&r.seq),
                "5".repeat(r.seq.len())
            )
        })
        .collect()
}

/// Files for a plasmid and reads of a sample that differs from it at `snps`.
fn files(name: &str, snps: &[usize]) -> (String, String, PathBuf) {
    let dir = folder(name);
    let plasmid = genome(3000, 41);
    std::fs::write(
        dir.join("expected.fa"),
        format!(">pTest a plasmid\n{}\n", String::from_utf8_lossy(&plasmid)),
    )
    .unwrap();
    let sample = plant(&plasmid, snps, &[], &[]);
    std::fs::write(
        dir.join("reads.fq"),
        fastq(&covering(&sample, 70, 800, 0.01, 25, 42)),
    )
    .unwrap();
    (
        dir.join("expected.fa").to_string_lossy().into_owned(),
        dir.join("reads.fq").to_string_lossy().into_owned(),
        dir,
    )
}

#[test]
fn every_option_is_read() {
    let a = parse(&args(&["expected.fa", "r.fq"])).unwrap();
    assert_eq!(
        (a.expected.as_str(), a.reads.len(), a.format.as_str()),
        ("expected.fa", 1, "text")
    );
    assert_eq!(a.options, Options::default());
    let a = parse(&args(&[
        "-c",
        "--min_depth",
        "8",
        "--min_coverage",
        "95",
        "--max_differences",
        "2",
        "--end_margin",
        "12",
        "--min_mapq",
        "20",
        "--min_quality",
        "30",
        "--format",
        "json",
        "-o",
        "out.json",
        "--consensus",
        "c.fa",
        "expected.fa",
        "a.fq",
        "b.fq",
    ]))
    .unwrap();
    assert_eq!(
        a.options,
        Options {
            min_depth: 8,
            min_coverage: 0.95,
            max_differences: 2,
            circular: true,
            min_mapq: 20,
            call_quality: 30.0,
            end_margin: 12,
        }
    );
    assert_eq!(
        (
            a.format.as_str(),
            a.output.as_deref(),
            a.consensus.as_deref()
        ),
        ("json", Some("out.json"), Some("c.fa"))
    );
    assert_eq!(a.reads, ["a.fq", "b.fq"]);
    assert!(
        parse(&args(&["--circular", "e", "r"]))
            .unwrap()
            .options
            .circular
    );
    assert_eq!(
        parse(&args(&["--output", "o", "e", "r"]))
            .unwrap()
            .output
            .as_deref(),
        Some("o")
    );
}

#[test]
fn arguments_that_do_not_fit_are_refused() {
    let refused = |a: &[&str], needle: &str| {
        let err = parse(&args(a)).err().unwrap_or_default();
        assert!(err.contains(needle), "{a:?}: {err}");
    };
    refused(&[], "EXPECTED");
    refused(&["e.fa"], "READS");
    refused(&["e", "r", "--wrong"], "--wrong");
    refused(&["e", "r", "--min_depth"], "needs a value");
    refused(&["e", "r", "--min_depth", "many"], "needs a number");
    refused(&["e", "r", "--format", "xml"], "text, tsv or json");
}

#[test]
fn a_sequence_that_the_reads_show_to_be_right_passes_and_the_report_is_written() {
    let (e, r, dir) = files("pass", &[]);
    let out = dir.join("report.txt").to_string_lossy().into_owned();
    let cons = dir.join("consensus.fa").to_string_lossy().into_owned();
    let (report, body) = run_inner(&args(&["-o", &out, "--consensus", &cons, &e, &r])).unwrap();
    assert!(report.pass, "{body}");
    assert_eq!(std::fs::read_to_string(&out).unwrap(), body);
    assert!(body.starts_with("Sequence verification: PASS"), "{body}");
    assert!(body.contains("pTest: 3000 bases"), "{body}");
    let c = std::fs::read_to_string(&cons).unwrap();
    assert!(c.starts_with(">pTest consensus\n"), "{c}");
}

#[test]
fn a_difference_fails_it_and_the_formats_carry_it() {
    let (e, r, dir) = files("fail", &[1500]);
    let go = |format: &str| {
        let out = dir
            .join(format!("out.{format}"))
            .to_string_lossy()
            .into_owned();
        let (rep, body) = run_inner(&args(&["--format", format, "-o", &out, &e, &r])).unwrap();
        assert!(!rep.pass);
        body
    };
    assert!(go("text").contains("substitution at 1501"));
    let tsv = go("tsv");
    assert!(tsv.lines().nth(1).unwrap().ends_with("FAIL"), "{tsv}");
    let json = go("json");
    assert!(
        json.contains("\"verdict\":\"FAIL\"") && json.contains("\"pos\":1501"),
        "{json}"
    );
    // one difference is allowed
    let out = dir.join("lenient.txt").to_string_lossy().into_owned();
    assert!(
        run_inner(&args(&["--max_differences", "1", "-o", &out, &e, &r]))
            .unwrap()
            .0
            .pass
    );
}

#[test]
fn the_exit_code_is_0_for_pass_2_for_fail_and_1_for_an_error() {
    let (e, r, dir) = files("exit", &[1500]);
    let out = dir.join("o.txt").to_string_lossy().into_owned();
    assert_eq!(run(&args(&["-o", &out, &e, &r])), 2);
    assert_eq!(
        run(&args(&["--max_differences", "1", "-o", &out, &e, &r])),
        0
    );
    assert_eq!(run(&args(&["no-such.fa", &r])), 1);
    assert_eq!(run(&args(&["--wrong"])), 1);
    assert_eq!(run(&[]), 0);
    assert_eq!(run(&args(&["--help"])), 0);
}

#[test]
fn files_that_cannot_be_used_are_named() {
    let dir = folder("faults");
    std::fs::write(dir.join("none.fa"), "no header\n").unwrap();
    std::fs::write(dir.join("r.fq"), "@r\nACGT\n+\nIIII\n").unwrap();
    let r = dir.join("r.fq").to_string_lossy().into_owned();
    let err = run_inner(&args(&["no-such.fa", &r])).err().unwrap();
    assert!(err.contains("Could not read no-such.fa"), "{err}");
    let err = run_inner(&args(&[&dir.join("none.fa").to_string_lossy(), &r]))
        .err()
        .unwrap();
    assert!(err.contains("holds no sequence"), "{err}");
}

#[test]
fn the_help_names_every_option() {
    for flag in [
        "-c, --circular",
        "--min_depth",
        "--min_coverage",
        "--max_differences",
        "--end_margin",
        "--min_mapq",
        "--min_quality",
        "--format",
        "-o, --output",
        "--consensus",
        "-h, --help",
    ] {
        assert!(
            USAGE.lines().any(|l| l.trim_start().starts_with(flag)),
            "{flag}"
        );
    }
}
