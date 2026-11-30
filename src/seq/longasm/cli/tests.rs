use super::*;
use crate::seq::dna::revcom;
use crate::seq::minimap::sim::{genome, noisy, Rng};
use crate::seq::minimap::{map_read, Index, Options};
use std::path::{Path, PathBuf};

fn args(a: &[&str]) -> Vec<String> {
    a.iter().map(|s| s.to_string()).collect()
}

fn folder(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("helixloom-longasm-{name}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

/// FASTA of reads of 2,000 to 3,000 bases of the circle `g`, `cover` times it, with `error` of each kind.
fn circle_reads(dir: &Path, name: &str, g: &[u8], cover: usize, error: f64, seed: u32) -> String {
    let mut r = Rng::new(seed);
    let mut text = String::new();
    for i in 0..g.len() * cover / 2500 {
        let (start, len) = (r.below(g.len()), 2000 + r.below(1000));
        let part: Vec<u8> = (start..start + len).map(|k| g[k % g.len()]).collect();
        let part = noisy(&part, error, error, error, &mut r);
        let part = if i % 2 == 0 { part } else { revcom(&part) };
        text += &format!(">{name}{i}\n{}\n", String::from_utf8_lossy(&part));
    }
    let path = dir.join(format!("{name}.fasta"));
    std::fs::write(&path, text).unwrap();
    path.to_string_lossy().into_owned()
}

#[test]
fn every_option_is_read() {
    let d = parse(&args(&["a.fasta"])).unwrap();
    assert_eq!(d.params, Params::default());
    assert_eq!(d.corrected, ["a.fasta"]);
    assert!(d.raw.is_empty() && d.output.is_none() && d.bridge);
    let a = parse(&args(&[
        "-o",
        "out",
        "--raw",
        "r1",
        "--raw",
        "r2",
        "--genome-size",
        "60k",
        "--coverage",
        "30",
        "--min-overlap",
        "700",
        "--min-identity",
        "85.5",
        "--max-overhang",
        "300",
        "--min-coverage",
        "2",
        "--max-coverage",
        "90",
        "--max-diff",
        "50",
        "--fuzz",
        "150",
        "--max-tip",
        "3",
        "--max-bubble",
        "8",
        "--min-reads",
        "5",
        "--min-links",
        "4",
        "--no-bridge",
        "-k",
        "17",
        "-w",
        "7",
        "c1",
        "c2",
    ]))
    .unwrap();
    assert_eq!(a.corrected, ["c1", "c2"]);
    assert_eq!(a.raw, ["r1", "r2"]);
    assert_eq!((a.output.as_deref(), a.bridge), (Some("out"), false));
    let mut want = Params {
        genome_size: Some(60_000),
        coverage: 30,
        k: 17,
        w: 7,
        min_overlap: 700,
        min_identity: 0.855,
        max_overhang: 300,
        min_coverage: 2,
        max_coverage: Some(90),
        max_diff: Some(50),
        fuzz: 150,
        max_tip: 3,
        max_bubble: 8,
        min_reads: 5,
        ..Params::default()
    };
    want.bridge.min_links = 4;
    assert_eq!(a.params, want);
}

#[test]
fn arguments_that_do_not_fit_are_refused() {
    let refused = |a: &[&str], needle: &str| {
        let err = parse(&args(a)).err().unwrap_or_default();
        assert!(err.contains(needle), "{a:?}: {err}");
    };
    refused(&[], "--raw");
    refused(&["-o", "x"], "--raw");
    refused(&["a", "--wrong"], "--wrong");
    refused(&["a", "--coverage"], "needs a value");
    refused(&["a", "--coverage", "x"], "whole number");
    refused(&["a", "--coverage", "0"], "at least 1");
    refused(&["a", "--min-reads", "0"], "at least 1");
    refused(&["a", "--min-links", "0"], "at least 1");
    refused(&["a", "--genome-size", "big"], "60k");
    refused(&["a", "--min-identity", "101"], "between 0 and 100");
    refused(&["a", "--min-identity", "x"], "between 0 and 100");
    refused(&["a", "-k", "0"], "from 1 to 32");
    refused(&["a", "-k", "33"], "from 1 to 32");
    refused(&["a", "-w", "0"], "1 or more");
    assert!(parse(&args(&["--raw", "r"])).is_ok());
}

#[test]
fn corrected_reads_are_assembled_into_a_fasta_of_contigs() {
    let dir = folder("corrected");
    let g = genome(12_000, 61);
    let reads = circle_reads(&dir, "c", &g, 20, 0.0, 1);
    let out = dir.join("contigs.fasta").to_string_lossy().into_owned();
    let log = run_inner(&args(&[&reads, "-o", &out])).unwrap();
    assert!(log.contains("1 contig (1 circular)"), "{log}");
    assert!(log.contains("12000 bases"), "{log}");
    let text = std::fs::read_to_string(&out).unwrap();
    let mut lines = text.lines();
    let head = lines.next().unwrap();
    assert!(
        head.starts_with(">contig_1 length=12000 reads=") && head.ends_with(" circular=true"),
        "{head}"
    );
    let seq: String = lines.collect();
    assert_eq!(seq.len(), 12_000);
    assert!(text.lines().all(|l| l.len() <= 80 || l.starts_with('>')));
    std::fs::remove_dir_all(dir).unwrap();
}

#[test]
fn raw_reads_alone_are_corrected_first() {
    let dir = folder("raw");
    let g = genome(10_000, 62);
    let raw = circle_reads(&dir, "n", &g, 30, 0.03, 2);
    let out = dir.join("contigs.fasta").to_string_lossy().into_owned();
    let log = run_inner(&args(&["--raw", &raw, "-o", &out])).unwrap();
    assert!(log.contains("corrected"), "{log}");
    let text = std::fs::read_to_string(&out).unwrap();
    assert_eq!(text.matches('>').count(), 1, "{log}\n{text}");
    let seq: Vec<u8> = text.lines().skip(1).collect::<String>().into_bytes();
    let o = Options {
        cigar: true,
        ..Options::default()
    };
    let truth = [&g[..], &g[..]].concat();
    let index = Index::build(vec![("g".to_string(), truth)], &o).unwrap();
    let hits = map_read(&index, &seq, &o, &|_| false);
    let base = hits[0].base.as_ref().unwrap();
    let identity = base.matches as f64 / base.block as f64;
    assert!(identity > 0.99, "{identity}");
    assert!(seq.len().abs_diff(10_000) < 150, "{}", seq.len());
    std::fs::remove_dir_all(dir).unwrap();
}

#[test]
fn raw_reads_with_corrected_reads_join_contigs_unless_told_not_to() {
    let dir = folder("bridge");
    let g = genome(20_000, 63);
    // corrected reads on either side of a gap: two lines, 0..9,000 and 10,000..20,000
    let mut text = String::new();
    for (k, (from, to)) in [(0usize, 9000usize), (10_000, 20_000)]
        .into_iter()
        .enumerate()
    {
        for (i, start) in (from..to - 1500).step_by(200).enumerate() {
            let end = (start + 2500).min(to);
            let s = String::from_utf8_lossy(&g[start..end]).into_owned();
            text += &format!(">c{k}_{i}\n{s}\n");
        }
    }
    let corrected = dir.join("c.fasta");
    std::fs::write(&corrected, text).unwrap();
    let corrected = corrected.to_string_lossy().into_owned();
    let raw = dir.join("r.fasta");
    let spans: String = (0..4)
        .map(|i| {
            let s = &g[6000 + i * 100..13_000 + i * 100];
            format!(">r{i}\n{}\n", String::from_utf8_lossy(s))
        })
        .collect();
    std::fs::write(&raw, spans).unwrap();
    let raw = raw.to_string_lossy().into_owned();
    let out = dir.join("out.fasta").to_string_lossy().into_owned();
    let log = run_inner(&args(&[&corrected, "--raw", &raw, "-o", &out])).unwrap();
    assert!(log.contains("1 link"), "{log}");
    assert_eq!(
        std::fs::read_to_string(&out).unwrap().matches('>').count(),
        1
    );
    let log = run_inner(&args(&[
        &corrected,
        "--raw",
        &raw,
        "-o",
        &out,
        "--no-bridge",
    ]))
    .unwrap();
    assert!(log.contains("0 links"), "{log}");
    assert_eq!(
        std::fs::read_to_string(&out).unwrap().matches('>').count(),
        2
    );
    std::fs::remove_dir_all(dir).unwrap();
}

#[test]
fn what_cannot_be_read_or_gives_nothing_fails_with_the_reason() {
    let dir = folder("fail");
    let err = run_inner(&args(&["/nowhere/reads.fasta"])).unwrap_err();
    assert!(err.contains("/nowhere/reads.fasta"), "{err}");
    let two = dir.join("two.fasta");
    std::fs::write(
        &two,
        format!(
            ">a\n{}\n>b\n{}\n",
            String::from_utf8_lossy(&genome(1500, 64)),
            String::from_utf8_lossy(&genome(1500, 65))
        ),
    )
    .unwrap();
    let two = two.to_string_lossy().into_owned();
    let err = run_inner(&args(&[&two])).unwrap_err();
    assert!(err.contains("No contig"), "{err}");
    assert_eq!(run(&args(&[&two])), 1);
    assert_eq!(run(&args(&["--help"])), 0);
    assert_eq!(run(&[]), 0);
    std::fs::remove_dir_all(dir).unwrap();
}

#[test]
fn a_file_name_that_holds_a_comma_is_one_file() {
    let dir = folder("comma");
    let g = genome(9000, 66);
    let reads = circle_reads(&dir, "run1,rep2", &g, 20, 0.0, 5);
    let out = dir.join("contigs.fasta").to_string_lossy().into_owned();
    run_inner(&args(&[&reads, "-o", &out])).unwrap();
    run_inner(&args(&[&reads, "--raw", &reads, "-o", &out])).unwrap();
    std::fs::remove_dir_all(dir).unwrap();
}
