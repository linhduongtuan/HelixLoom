use super::*;
use crate::seq::minimap::sim::genome;
use crate::seq::variants::sam;
use std::path::PathBuf;

fn args(a: &[&str]) -> Vec<String> {
    a.iter().map(|s| s.to_string()).collect()
}

fn folder(name: &str) -> PathBuf {
    let dir =
        std::env::temp_dir().join(format!("helixloom-subalign-{name}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

#[test]
fn every_option_is_read() {
    let d = parse(&args(&["ref.fa", "reads.fq"])).unwrap();
    assert_eq!(d.options, Options::default());
    assert_eq!(
        (d.reference.as_str(), d.reads.len(), d.output),
        ("ref.fa", 1, None)
    );
    let a = parse(&args(&[
        "-o", "x.sam", "-n", "14", "-m", "4", "-I", "16", "-f", "100", "r", "a", "b",
    ]))
    .unwrap();
    assert_eq!(
        a.options,
        Options {
            subreads: 14,
            min_votes: 4,
            max_indel: 16,
            most_repeats: 100,
        }
    );
    assert_eq!(
        (a.output.as_deref(), a.reference.as_str()),
        (Some("x.sam"), "r")
    );
    assert_eq!(a.reads, ["a", "b"]);
}

#[test]
fn arguments_that_do_not_fit_are_refused() {
    let refused = |a: &[&str], needle: &str| {
        let err = parse(&args(a)).err().unwrap_or_default();
        assert!(err.contains(needle), "{a:?}: {err}");
    };
    refused(&[], "REFERENCE");
    refused(&["ref"], "READS");
    refused(&["r", "x", "--wrong"], "--wrong");
    refused(&["r", "x", "-n"], "needs a value");
    refused(&["r", "x", "-n", "ten"], "whole number");
}

#[test]
fn reads_are_aligned_to_a_reference_file_into_sam() {
    let dir = folder("run");
    let g = genome(2000, 61);
    let put = |name: &str, text: String| {
        let path = dir.join(name);
        std::fs::write(&path, text).unwrap();
        path.to_string_lossy().into_owned()
    };
    let text = |s: &[u8]| String::from_utf8_lossy(s).into_owned();
    let reference = put("ref.fasta", format!(">chr one\n{}\n", text(&g)));
    let reads = put(
        "reads.fastq",
        format!(
            "@r1\n{}\n+\n{}\n@r2\n{}\n+\n{}\n",
            text(&g[100..200]),
            "I".repeat(100),
            text(&genome(100, 62)),
            "I".repeat(100)
        ),
    );
    let more = put("more.fasta", format!(">r3\n{}\n", text(&g[900..980])));
    let out = dir.join("out.sam").to_string_lossy().into_owned();
    let log = run_inner(&args(&[&reference, &reads, &more, "-o", &out])).unwrap();
    assert!(log.contains("3 reads") && log.contains("2 mapped"), "{log}");
    let found = sam::parse(&std::fs::read_to_string(&out).unwrap()).unwrap();
    assert_eq!(found.targets, [("chr".to_string(), 2000)]);
    let placed: Vec<(&str, Option<&str>, usize)> = found
        .records
        .iter()
        .map(|r| (r.name.as_str(), r.target.as_deref(), r.pos))
        .collect();
    assert_eq!(
        placed,
        [
            ("r1", Some("chr"), 100),
            ("r2", None, 0),
            ("r3", Some("chr"), 900)
        ]
    );
    let err = run_inner(&args(&["/nowhere/ref.fasta", &reads])).unwrap_err();
    assert!(err.contains("/nowhere/ref.fasta"), "{err}");
    assert_eq!(run(&args(&["/nowhere/ref.fasta", &reads])), 1);
    assert_eq!(run(&args(&["--help"])), 0);
    assert_eq!(run(&[]), 0);
    std::fs::remove_dir_all(dir).unwrap();
}

#[test]
fn a_reader_that_stops_early_is_no_error_and_another_failure_is() {
    struct Closed(std::io::ErrorKind);
    impl std::io::Write for Closed {
        fn write(&mut self, _: &[u8]) -> std::io::Result<usize> {
            Err(self.0.into())
        }
        fn flush(&mut self) -> std::io::Result<()> {
            Ok(())
        }
    }
    assert!(to_standard_output("a\n", &mut Closed(std::io::ErrorKind::BrokenPipe)).is_ok());
    let err =
        to_standard_output("a\n", &mut Closed(std::io::ErrorKind::PermissionDenied)).unwrap_err();
    assert!(err.contains("Could not write the SAM"), "{err}");
    let mut kept = Vec::new();
    to_standard_output("a\n", &mut kept).unwrap();
    assert_eq!(kept, b"a\n");
}
