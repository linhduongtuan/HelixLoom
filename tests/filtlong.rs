//! `helixloom filtlong` as a program: its help and version, its exit codes, the standard input and output, and a reader that stops early.

use std::io::Write;
use std::path::PathBuf;
use std::process::{Command, Output, Stdio};

const BIN: &str = env!("CARGO_BIN_EXE_helixloom");

fn read(name: &str, len: usize, q: u8) -> String {
    // bases that differ from read to read, with no help from a random generator
    let seq: String = (0..len)
        .map(|i| ["A", "C", "G", "T"][(i * 7 + name.len() * 3 + i / 5) % 4])
        .collect();
    let qual = String::from_utf8(vec![q + 33; len]).unwrap();
    format!("@{name}\n{seq}\n+\n{qual}\n")
}

fn folder(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!(
        "helixloom-filtlong-bin-{name}-{}",
        std::process::id()
    ));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

fn run(args: &[&str]) -> Output {
    Command::new(BIN)
        .arg("filtlong")
        .args(args)
        .output()
        .unwrap()
}

fn text(bytes: &[u8]) -> String {
    String::from_utf8_lossy(bytes).into_owned()
}

#[test]
fn help_and_the_version_are_printed_and_no_arguments_is_the_help() {
    for args in [&["--help"][..], &["-h"], &[], &["reads.fq", "--help"]] {
        let out = run(args);
        assert!(out.status.success(), "{args:?}");
        assert!(
            text(&out.stdout).starts_with("Usage: helixloom filtlong"),
            "{args:?}"
        );
    }
    let out = run(&["--version"]);
    assert!(out.status.success());
    assert_eq!(
        text(&out.stdout),
        format!("helixloom filtlong {}\n", env!("CARGO_PKG_VERSION"))
    );
}

#[test]
fn a_file_is_filtered_to_the_standard_output_and_the_work_is_told_on_the_standard_error() {
    let dir = folder("file");
    let path = dir.join("reads.fastq");
    let all = [
        read("a", 2000, 30),
        read("bb", 500, 30),
        read("ccc", 2000, 3),
    ]
    .concat();
    std::fs::write(&path, &all).unwrap();
    let out = run(&["-l", "1kb", "-q", "80", &path.to_string_lossy()]);
    assert!(out.status.success(), "{}", text(&out.stderr));
    assert_eq!(text(&out.stdout), read("a", 2000, 30));
    let told = text(&out.stderr);
    assert!(
        told.contains("3 reads")
            && told.contains("1 too short")
            && told.contains("1 mean quality too low"),
        "{told}"
    );
}

#[test]
fn a_fault_is_a_message_and_the_exit_code_1_and_nothing_on_the_standard_output() {
    let out = run(&["no-such-reads.fastq"]);
    assert_eq!(out.status.code(), Some(1));
    assert!(out.stdout.is_empty());
    assert!(text(&out.stderr).contains("Could not read no-such-reads.fastq"));
    let out = run(&["--trim", "no-such-reads.fastq"]);
    assert_eq!(out.status.code(), Some(1));
    assert!(text(&out.stderr).contains("need a reference"));
    let out = run(&["--wrong", "x"]);
    assert_eq!(out.status.code(), Some(1));
    assert!(text(&out.stderr).contains("--wrong is not an option"));
}

#[test]
fn the_standard_input_is_the_reads_and_nothing_is_left_in_the_temporary_folder() {
    let before = leftovers();
    let mut child = Command::new(BIN)
        .args(["filtlong", "-t", "2000", "-"])
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    let all = [read("good", 2000, 30), read("poor", 2000, 5)].concat();
    child
        .stdin
        .take()
        .unwrap()
        .write_all(all.as_bytes())
        .unwrap();
    let out = child.wait_with_output().unwrap();
    assert!(out.status.success(), "{}", text(&out.stderr));
    assert_eq!(text(&out.stdout), read("good", 2000, 30));
    assert!(leftovers() <= before);
}

/// The files of the reads that programs of this kind have left in the temporary folder.
fn leftovers() -> usize {
    std::fs::read_dir(std::env::temp_dir())
        .unwrap()
        .filter(|e| {
            e.as_ref()
                .unwrap()
                .file_name()
                .to_string_lossy()
                .starts_with("helixloom-filtlong-")
                && e.as_ref()
                    .unwrap()
                    .file_name()
                    .to_string_lossy()
                    .ends_with(".reads")
        })
        .count()
}

#[cfg(unix)]
#[test]
fn a_reader_that_stops_early_ends_the_program_quietly() {
    use std::io::Read as _;
    let dir = folder("pipe");
    let path = dir.join("reads.fastq");
    // 5,000 reads of 1,000 bases: far more than a pipe holds
    let all: String = (0..5000)
        .map(|i| read(&format!("r{i}"), 1000, 20))
        .collect();
    std::fs::write(&path, all).unwrap();
    let mut child = Command::new(BIN)
        .args(["filtlong", &path.to_string_lossy()])
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    let mut stdout = child.stdout.take().unwrap();
    let mut first = [0u8; 100];
    stdout.read_exact(&mut first).unwrap();
    assert_eq!(first[0], b'@');
    drop(stdout);
    let out = child.wait_with_output().unwrap();
    assert!(
        out.status.success(),
        "{:?} {}",
        out.status,
        text(&out.stderr)
    );
    assert!(out.stderr.is_empty(), "{}", text(&out.stderr));
}

#[test]
fn verbose_writes_a_line_a_piece_and_then_the_summary_to_the_standard_error() {
    let dir = folder("verbose");
    let path = dir.join("reads.fastq");
    std::fs::write(&path, [read("a", 1500, 30), read("bb", 700, 30)].concat()).unwrap();
    let out = run(&["--verbose", "-l", "1000", &path.to_string_lossy()]);
    assert!(out.status.success());
    let said = text(&out.stderr);
    let lines: Vec<&str> = said.lines().collect();
    assert_eq!(lines.len(), 3, "{said}");
    assert!(
        lines[0].starts_with("a\t1-1500\t1500\t99.90\t99.90\t"),
        "{said}"
    );
    assert!(
        lines[0].ends_with("\tkept") && lines[1].ends_with("\ttoo short"),
        "{said}"
    );
    assert!(
        lines[2].starts_with("2 reads, 2200 bases in; 1 reads or pieces, 1500 bases kept"),
        "{said}"
    );
}
