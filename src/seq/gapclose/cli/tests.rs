use super::*;
use crate::seq::minimap::sim::{genome, read as sim_read, Rng};
use std::path::PathBuf;

fn args(a: &[&str]) -> Vec<String> {
    a.iter().map(|s| s.to_string()).collect()
}

fn folder(name: &str) -> PathBuf {
    let dir =
        std::env::temp_dir().join(format!("helixloom-gapclose-{name}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

#[test]
fn a_flag_that_takes_no_value_refuses_one() {
    for flag in ["--g_check=false", "--correct=no"] {
        let err = parse(&args(&[
            "--scaff", "s", "--reads", "r", "--output", "o", flag,
        ]))
        .err()
        .unwrap_or_default();
        assert!(err.contains("takes no value"), "{flag}: {err}");
    }
}

#[test]
fn every_option_is_read() {
    let a = parse(&args(&[
        "--scaff", "s.fa", "--reads", "r.fq", "--output", "out",
    ]))
    .unwrap();
    assert_eq!(
        (a.scaff.as_str(), a.reads.len(), a.output.as_str()),
        ("s.fa", 1, "out")
    );
    assert_eq!(a.options, Options::default());
    let a = parse(&args(&[
        "--scaff",
        "s.fa",
        "--reads",
        "r1.fq",
        "--reads",
        "r2.fq",
        "--output",
        "out",
        "--tgstype",
        "pb",
        "--min_idy",
        "0.5",
        "--min_match",
        "250",
        "--max_candidate",
        "7",
        "--min_nread",
        "2",
        "--max_nread",
        "9",
        "--g_check",
        "--correct",
        "--flank",
        "1500",
        "--min_gap",
        "10",
        "--qs_a",
        "2",
        "--qs_b",
        "3",
    ]))
    .unwrap();
    assert_eq!(a.reads, ["r1.fq", "r2.fq"]);
    assert_eq!(
        a.options,
        Options {
            read_type: ReadType::Pb,
            flank: 1500,
            min_gap: 10,
            min_idy: 0.5,
            min_match: 250,
            max_candidate: 7,
            min_nread: 2,
            max_nread: Some(9),
            qs_a: 2.0,
            qs_b: 3.0,
            g_check: true,
            correct: true,
        }
    );
}

#[test]
fn the_kind_of_read_sets_the_defaults_that_an_option_then_overrides_in_any_order() {
    let pb = parse(&args(&[
        "--scaff",
        "s",
        "--reads",
        "r",
        "--output",
        "o",
        "--tgstype",
        "pb",
    ]))
    .unwrap();
    assert_eq!((pb.options.min_idy, pb.options.min_match), (0.2, 200));
    let over = parse(&args(&[
        "--min_idy",
        "0.4",
        "--scaff",
        "s",
        "--reads",
        "r",
        "--output",
        "o",
        "--tgstype",
        "pb",
    ]))
    .unwrap();
    assert_eq!((over.options.min_idy, over.options.min_match), (0.4, 200));
    // -1 is no limit, as the README's default is
    let none = parse(&args(&[
        "--scaff",
        "s",
        "--reads",
        "r",
        "--output",
        "o",
        "--max_nread",
        "-1",
    ]))
    .unwrap();
    assert_eq!(none.options.max_nread, None);
    let equals = parse(&args(&[
        "--scaff=s",
        "--reads=r",
        "--output=o",
        "--min_nread=3",
    ]))
    .unwrap();
    assert_eq!((equals.scaff.as_str(), equals.options.min_nread), ("s", 3));
}

#[test]
fn arguments_that_do_not_fit_are_refused() {
    let refused = |a: &[&str], needle: &str| {
        let err = parse(&args(a)).err().unwrap_or_default();
        assert!(err.contains(needle), "{a:?}: {err}");
    };
    refused(&[], "--scaff");
    refused(&["--scaff", "s"], "--output");
    refused(&["--scaff", "s", "--output", "o"], "--reads");
    refused(
        &["--scaff", "s", "--reads", "r", "--output", "o", "--wrong"],
        "--wrong",
    );
    refused(
        &[
            "--scaff",
            "s",
            "--reads",
            "r",
            "--output",
            "o",
            "--tgstype",
            "hifi",
        ],
        "ont or pb",
    );
    refused(
        &[
            "--scaff",
            "s",
            "--reads",
            "r",
            "--output",
            "o",
            "--min_idy",
            "high",
        ],
        "needs a number",
    );
    refused(
        &[
            "--scaff",
            "s",
            "--reads",
            "r",
            "--output",
            "o",
            "--min_nread",
        ],
        "needs a value",
    );
}

#[test]
fn two_files_are_written_and_what_was_done_is_told() {
    let dir = folder("run");
    let truth = genome(9000, 31);
    let scaffold = [&truth[..4000], &[b'N'; 100][..], &truth[4800..]].concat();
    std::fs::write(
        dir.join("s.fa"),
        format!(
            ">scaf1 sample\n{}\n>tail\nACGT\n",
            String::from_utf8_lossy(&scaffold)
        ),
    )
    .unwrap();
    let mut r = Rng::new(32);
    let fastq: String = (0..30)
        .map(|i| {
            let start = r.below(9000 - 6000 + 1);
            let seq = sim_read(&truth, start, 6000, i % 2 == 0, 0.0, &mut r);
            format!(
                "@r{i}\n{}\n+\n{}\n",
                String::from_utf8_lossy(&seq),
                "I".repeat(seq.len())
            )
        })
        .collect();
    std::fs::write(dir.join("r.fq"), fastq).unwrap();
    let prefix = dir.join("out").to_string_lossy().into_owned();
    let (s, rd) = (
        dir.join("s.fa").to_string_lossy().into_owned(),
        dir.join("r.fq").to_string_lossy().into_owned(),
    );
    let told = run_inner(&args(&["--scaff", &s, "--reads", &rd, "--output", &prefix])).unwrap();
    assert!(
        told.contains("2 scaffolds, 1 gaps")
            && told.contains("1 closed (800 bases put in for 100 N)"),
        "{told}"
    );
    let out = std::fs::read_to_string(format!("{prefix}.scaff_seq")).unwrap();
    let rows = crate::pipeline::steps::read_fasta(&out);
    // the header is kept whole, the sequence is written in lines of 80, and the scaffold without a gap is as it was
    assert_eq!(rows[0].0, "scaf1 sample");
    assert_eq!(rows[0].1, truth);
    assert!(out
        .lines()
        .filter(|l| !l.starts_with('>'))
        .all(|l| l.len() <= 80));
    assert_eq!(rows[1], ("tail".to_string(), b"ACGT".to_vec()));
    let details = std::fs::read_to_string(format!("{prefix}.gap_fill_details")).unwrap();
    assert!(
        details.starts_with(
            ">scaf1 sample\n1\t4000\tS\t1\t4000\n4001\t4800\tF\n4801\t9000\tS\t4101\t8300\n"
        ),
        "{details}"
    );
    assert!(details.ends_with(">tail\n1\t4\tS\t1\t4\n"), "{details}");
}

#[test]
fn files_that_cannot_be_used_are_named() {
    let dir = folder("faults");
    std::fs::write(dir.join("empty.fa"), "no header here\n").unwrap();
    std::fs::write(dir.join("r.fq"), "@r\nACGT\n+\nIIII\n").unwrap();
    let o = dir.join("o").to_string_lossy().into_owned();
    let go = |scaff: &str| {
        run_inner(&args(&[
            "--scaff",
            scaff,
            "--reads",
            &dir.join("r.fq").to_string_lossy(),
            "--output",
            &o,
        ]))
        .unwrap_err()
    };
    assert!(go("no-such.fa").contains("Could not read no-such.fa"));
    assert!(go(&dir.join("empty.fa").to_string_lossy()).contains("holds no sequences"));
}

#[test]
fn the_help_names_every_option() {
    for flag in [
        "--scaff",
        "--reads",
        "--output",
        "--tgstype",
        "--min_idy",
        "--min_match",
        "--max_candidate",
        "--min_nread",
        "--max_nread",
        "--g_check",
        "--correct",
        "--flank",
        "--min_gap",
        "--qs_a",
        "-h, --help",
    ] {
        assert!(
            USAGE.lines().any(|l| l.trim_start().starts_with(flag)),
            "{flag}"
        );
    }
}

#[test]
fn a_most_of_reads_below_minus_one_is_refused() {
    let err = parse(&args(&[
        "--scaff",
        "s",
        "--reads",
        "r",
        "--output",
        "o",
        "--max_nread",
        "-2",
    ]))
    .err()
    .unwrap_or_default();
    assert!(err.contains("-1 (no limit)"), "{err}");
}

#[test]
fn each_reason_for_leaving_a_gap_is_told_with_its_count() {
    let said = tell(&Summary {
        scaffolds: 1,
        gaps: 10,
        no_read: 1,
        too_few: 2,
        too_many: 3,
        rejected: 4,
        ..Summary::default()
    });
    assert!(
        said.contains(
            "left: 1 (no read bridges them), 2 (too few reads), 3 (too many reads), 4 (no candidate accepted)"
        ),
        "{said}"
    );
}
