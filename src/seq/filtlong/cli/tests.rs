use super::*;
use crate::seq::dna::revcom;
use crate::seq::filtlong::score::Weights;
use crate::seq::minimap::sim::genome;
use std::path::PathBuf;

fn args(a: &[&str]) -> Vec<String> {
    a.iter().map(|s| s.to_string()).collect()
}

fn folder(name: &str) -> PathBuf {
    let dir =
        std::env::temp_dir().join(format!("helixloom-filtlong-{name}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

fn fq(header: &str, seq: &[u8], q: u8) -> String {
    let qual = String::from_utf8(vec![q + 33; seq.len()]).unwrap();
    format!("@{header}\n{}\n+\n{qual}\n", String::from_utf8_lossy(seq))
}

fn fasta(header: &str, seq: &[u8]) -> String {
    format!(">{header}\n{}\n", String::from_utf8_lossy(seq))
}

/// The answer, what went to the standard output and what went to the standard error.
fn go(a: &[&str], stdin: &str) -> (Result<String, String>, String, String) {
    let (mut out, mut err) = (Vec::new(), Vec::new());
    let answer = run_with(&args(a), &mut stdin.as_bytes(), &mut out, &mut err);
    (
        answer,
        String::from_utf8(out).unwrap(),
        String::from_utf8(err).unwrap(),
    )
}

#[test]
fn every_option_is_read() {
    let d = parse(&args(&["reads.fq"])).unwrap();
    assert_eq!(d.options, Options::default());
    assert_eq!(
        (
            d.input.as_str(),
            d.verbose,
            d.assembly,
            d.short_1,
            d.short_2
        ),
        ("reads.fq", false, None, None, None)
    );
    let a = parse(&args(&[
        "-t",
        "500m",
        "-p",
        "90",
        "-l",
        "1kb",
        "-L",
        "100kb",
        "-q",
        "80",
        "--min_window_q",
        "60",
        "--length_weight",
        "2",
        "--mean_q_weight",
        "3",
        "--window_q_weight",
        "0.5",
        "--window_size",
        "100",
        "--split",
        "1k",
        "--trim",
        "--verbose",
        "-a",
        "asm.fa",
        "-",
    ]))
    .unwrap();
    assert_eq!(
        a.options,
        Options {
            target_bases: Some(500_000_000),
            keep_percent: Some(90.0),
            min_length: Some(1000),
            max_length: Some(100_000),
            min_mean_q: Some(80.0),
            min_window_q: Some(60.0),
            weights: Weights {
                length: 2.0,
                mean_q: 3.0,
                window_q: 0.5
            },
            window_size: 100,
            trim: true,
            split: Some(1000),
        }
    );
    assert_eq!(
        (a.input.as_str(), a.verbose, a.assembly.as_deref()),
        ("-", true, Some("asm.fa"))
    );
    let long = parse(&args(&[
        "--target_bases",
        "1.5g",
        "--keep_percent",
        "50",
        "--min_length",
        "500",
        "--max_length",
        "2kb",
        "--min_mean_q",
        "70",
        "--short_1",
        "a.fq",
        "--short_2",
        "b.fq",
        "x.fq",
    ]))
    .unwrap();
    assert_eq!(
        (long.options.target_bases, long.options.max_length),
        (Some(1_500_000_000), Some(2000))
    );
    assert_eq!(
        (long.short_1.as_deref(), long.short_2.as_deref()),
        (Some("a.fq"), Some("b.fq"))
    );
    let short = parse(&args(&["-1", "r1.fq", "-2", "r2.fq", "x.fq"])).unwrap();
    assert_eq!(
        (short.short_1.as_deref(), short.short_2.as_deref()),
        (Some("r1.fq"), Some("r2.fq"))
    );
}

#[test]
fn arguments_that_do_not_fit_are_refused() {
    let refused = |a: &[&str], needle: &str| {
        let err = parse(&args(a)).err().unwrap_or_default();
        assert!(err.contains(needle), "{a:?}: {err}");
    };
    refused(&[], "Name the READS");
    refused(&["-t", "5"], "Name the READS");
    refused(&["a.fq", "b.fq"], "one file");
    refused(&["a.fq", "--wrong"], "--wrong");
    refused(&["a.fq", "-t"], "needs a value");
    refused(&["a.fq", "-t", "lots"], "-t: 'lots' is not a size");
    refused(&["a.fq", "-p", "half"], "needs a number");
    refused(&["a.fq", "-q", "inf"], "needs a number");
    refused(&["a.fq", "--length_weight", "NaN"], "needs a number");
    refused(&["a.fq", "-2", "b.fq"], "-2 needs -1");
    refused(&["a.fq", "-a", "x.fa", "-1", "y.fq"], "not both");
}

#[test]
fn what_cannot_be_asked_is_refused_before_any_file_is_read() {
    for (a, needle) in [
        (vec!["-p", "0", "none.fq"], "--keep_percent"),
        (vec!["-q", "120", "none.fq"], "--min_mean_q"),
        (vec!["--trim", "none.fq"], "need a reference"),
        (vec!["--split", "5", "none.fq"], "need a reference"),
        (vec!["--window_size", "0", "none.fq"], "--window_size"),
    ] {
        let (answer, out, _) = go(&a, "");
        let err = answer.unwrap_err();
        assert!(
            err.contains(needle) && !err.contains("Could not read"),
            "{a:?}: {err}"
        );
        assert!(out.is_empty());
    }
}

#[test]
fn a_fastq_file_is_filtered_to_the_standard_output_and_the_work_is_told() {
    let dir = folder("file");
    let path = dir.join("reads.fastq");
    let text = [
        fq("a", &genome(2000, 1), 30),
        fq("b", &genome(500, 2), 30),
        fq("c", &genome(2000, 3), 5),
    ]
    .concat();
    std::fs::write(&path, &text).unwrap();
    let p = path.to_string_lossy().into_owned();
    let (answer, out, err) = go(&["-l", "1kb", "-q", "80", &p], "");
    assert_eq!(out, fq("a", &genome(2000, 1), 30));
    let told = answer.unwrap();
    assert!(
        told.contains("3 reads, 4500 bases in")
            && told.contains("1 reads or pieces, 2000 bases kept"),
        "{told}"
    );
    assert!(
        told.contains("1 too short") && told.contains("1 mean quality too low"),
        "{told}"
    );
    assert!(err.is_empty());
    // only what happened is told
    assert!(
        !told.contains("too long")
            && !told.contains("not among the best")
            && !told.contains("window quality"),
        "{told}"
    );
    // --verbose writes a line a piece to the standard error
    let (_, _, err) = go(&["-l", "1kb", "--verbose", &p], "");
    assert_eq!(err.lines().count(), 3);
    assert!(err.lines().next().unwrap().starts_with("a\t1-2000\t2000\t"));
}

#[test]
fn the_standard_input_may_be_the_reads() {
    let text = [fq("a", &genome(1500, 4), 25), fq("b", &genome(1500, 5), 10)].concat();
    let (answer, out, _) = go(&["-t", "1500", "-"], &text);
    assert!(answer.is_ok());
    assert_eq!(out, fq("a", &genome(1500, 4), 25));
}

#[test]
fn an_assembly_judges_the_reads_and_trim_and_split_cut_them() {
    let dir = folder("assembly");
    let asm = genome(5000, 6);
    std::fs::write(dir.join("asm.fa"), fasta("chr", &asm)).unwrap();
    let junk = genome(80, 7);
    let read = [&asm[..400], &junk[..], &revcom(&asm[2000..2400])].concat();
    let reads = dir.join("reads.fastq");
    std::fs::write(&reads, fq("r", &read, 8)).unwrap();
    let (a, r) = (
        dir.join("asm.fa").to_string_lossy().into_owned(),
        reads.to_string_lossy().into_owned(),
    );
    let (answer, out, _) = go(&["-a", &a, "--split", "50", &r], "");
    assert!(answer.is_ok());
    let names: Vec<String> = out.lines().step_by(4).map(String::from).collect();
    assert_eq!(names, ["@r_1-400", "@r_481-880"]);
    // with no cutting the read is judged whole
    let (_, out, _) = go(&["-a", &a, "-q", "95", &r], "");
    assert!(out.is_empty());
}

#[test]
fn short_reads_judge_the_reads_and_both_files_are_used_and_fasta_reads_come_out_as_fasta() {
    let dir = folder("short");
    let g = genome(2000, 8);
    // the first file has the first half of the genome in reads of 100 bases at 4 times, the second file the whole of it on the other strand
    let (mut one, mut two) = (String::new(), String::new());
    for pass in 0..4 {
        for (i, start) in (0..1900).step_by(50).enumerate() {
            if start < 1000 {
                one += &fq(&format!("p{pass}_{i}"), &g[start..start + 100], 30);
            }
            two += &fq(&format!("p{pass}_{i}"), &revcom(&g[start..start + 100]), 30);
        }
    }
    let (f1, f2) = (dir.join("a_1.fq"), dir.join("a_2.fq"));
    std::fs::write(&f1, one).unwrap();
    std::fs::write(&f2, two).unwrap();
    let long = dir.join("long.fasta");
    std::fs::write(
        &long,
        [
            fasta("good", &g[100..1500]),
            fasta("junk", &genome(1400, 9)),
        ]
        .concat(),
    )
    .unwrap();
    let (s1, s2, l) = (
        f1.to_string_lossy().into_owned(),
        f2.to_string_lossy().into_owned(),
        long.to_string_lossy().into_owned(),
    );
    // with both files all of "good" is supported; with the first alone about two thirds of it is
    let (answer, out, _) = go(&["-1", &s1, "-2", &s2, "-q", "95", &l], "");
    assert!(answer.is_ok(), "{answer:?}");
    assert_eq!(out, fasta("good", &g[100..1500]));
    let (_, out, _) = go(&["-1", &s1, "-q", "95", &l], "");
    assert!(out.is_empty());
    // short reads seen fewer times than needed give no 16-mer
    let few = dir.join("few.fq");
    // seen twice is not enough: a 16-mer must be seen 3 times
    std::fs::write(
        &few,
        [fq("only", &g[..100], 30), fq("again", &g[..100], 30)].concat(),
    )
    .unwrap();
    let (answer, _, _) = go(&["-1", &few.to_string_lossy(), &l], "");
    assert!(answer.unwrap_err().contains("seen 3 times"));
}

#[test]
fn packed_reads_are_filtered_as_the_plain_ones_are() {
    use std::io::Write;
    let dir = folder("packed");
    let text = fq("long", &genome(300, 1), 30) + &fq("short", &genome(50, 2), 30);
    let plain = dir.join("reads.fastq");
    std::fs::write(&plain, &text).unwrap();
    let mut e = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
    e.write_all(text.as_bytes()).unwrap();
    let gz = dir.join("reads.fastq.gz");
    std::fs::write(&gz, e.finish().unwrap()).unwrap();
    let kept = |path: &PathBuf| {
        let (answer, out, _) = go(&["-l", "100", &path.to_string_lossy()], "");
        answer.unwrap();
        out
    };
    assert_eq!(kept(&gz), kept(&plain));
    assert!(kept(&gz).starts_with("@long"));
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn files_that_cannot_be_used_are_named() {
    let dir = folder("faults");
    // a file that begins as gzip does and is cut off: an error, and nothing written
    let gz = dir.join("reads.fastq.gz");
    std::fs::write(&gz, [0x1f, 0x8b, 8, 0, 0, 0]).unwrap();
    let (answer, out, _) = go(&[&gz.to_string_lossy()], "");
    let err = answer.unwrap_err();
    assert!(err.contains("Could not read"), "{err}");
    assert!(out.is_empty());
    let reads = dir.join("fine.fastq");
    std::fs::write(&reads, fq("a", &genome(100, 1), 30)).unwrap();
    let (answer, _, _) = go(&["-a", "no-such-assembly.fa", &reads.to_string_lossy()], "");
    assert!(answer
        .unwrap_err()
        .contains("Could not read no-such-assembly.fa"));
    let (answer, _, _) = go(&["no-such-reads.fq"], "");
    assert!(answer
        .unwrap_err()
        .contains("Could not read no-such-reads.fq"));
    let (answer, _, _) = go(&["-"], "this is not a read file\n");
    assert!(answer.unwrap_err().contains("neither FASTA nor FASTQ"));
}

#[test]
fn a_reader_that_goes_is_noted_and_ends_the_work_and_another_failure_is_not_that() {
    struct Closed(std::io::ErrorKind);
    impl Write for Closed {
        fn write(&mut self, _: &[u8]) -> std::io::Result<usize> {
            Err(self.0.into())
        }
        fn flush(&mut self) -> std::io::Result<()> {
            Err(self.0.into())
        }
    }
    let mut gentle = Gentle::new(Closed(std::io::ErrorKind::BrokenPipe));
    assert!(!gentle.closed);
    assert_eq!(
        gentle.write(b"abc").unwrap_err().kind(),
        std::io::ErrorKind::BrokenPipe
    );
    assert!(gentle.closed);
    let mut broken = Gentle::new(Closed(std::io::ErrorKind::BrokenPipe));
    assert!(broken.flush().is_err() && broken.closed);
    let mut refusing = Gentle::new(Closed(std::io::ErrorKind::PermissionDenied));
    assert!(refusing.write(b"abc").is_err() && refusing.flush().is_err() && !refusing.closed);
    let mut kept = Gentle::new(Vec::new());
    kept.write_all(b"abc").unwrap();
    kept.flush().unwrap();
    assert_eq!((kept.inner.as_slice(), kept.closed), (&b"abc"[..], false));
}

#[test]
fn the_standard_input_is_copied_to_a_file_that_goes_when_it_is_done_with() {
    let spool = Spool::copy(&mut "@r\nAC\n+\nII\n".as_bytes()).unwrap();
    let path = spool.0.clone();
    assert_eq!(std::fs::read_to_string(&path).unwrap(), "@r\nAC\n+\nII\n");
    let other = Spool::copy(&mut "x".as_bytes()).unwrap();
    assert_ne!(other.0, path);
    drop(spool);
    assert!(!path.exists() && other.0.exists());
    // a failure part way leaves nothing behind
    struct Breaks(bool);
    impl Read for Breaks {
        fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
            if self.0 {
                return Err(std::io::Error::other("it broke"));
            }
            self.0 = true;
            buf[..3].copy_from_slice(b"abc");
            Ok(3)
        }
    }
    let path = std::env::temp_dir().join(format!(
        "helixloom-filtlong-test-{}-break.reads",
        std::process::id()
    ));
    let _ = std::fs::remove_file(&path);
    let err = Spool::copy_into(path.clone(), &mut Breaks(false))
        .err()
        .unwrap();
    assert!(err.contains("it broke"), "{err}");
    assert!(!path.exists());
    // a file already there is not written over
    std::fs::write(&path, "mine").unwrap();
    let err = Spool::copy_into(path.clone(), &mut "x".as_bytes())
        .err()
        .unwrap();
    assert!(err.contains("Could not make"), "{err}");
    assert_eq!(std::fs::read_to_string(&path).unwrap(), "mine");
    std::fs::remove_file(&path).unwrap();
}

#[test]
fn the_reads_are_looked_at_before_a_reference_is_read_and_must_be_a_file_or_the_standard_input() {
    // both are wrong: it is the reads that are named
    let (answer, _, _) = go(&["-a", "no-such-assembly.fa", "no-such-reads.fq"], "");
    assert!(answer.unwrap_err().contains("no-such-reads.fq"));
    let dir = folder("notfile");
    let (answer, out, _) = go(&[&dir.to_string_lossy()], "");
    let err = answer.unwrap_err();
    assert!(
        err.contains("is not a file") && err.contains("standard input"),
        "{err}"
    );
    assert!(out.is_empty());
    // a text that is not reads is found before the reference, too
    let (answer, _, _) = go(&["-a", "no-such-assembly.fa", "-"], "hello\n");
    assert!(answer.unwrap_err().contains("neither FASTA nor FASTQ"));
}

#[test]
fn an_option_may_be_given_with_an_equals_sign_and_the_options_may_end_with_two_dashes() {
    let a = parse(&args(&[
        "--target_bases=1.5g",
        "--keep_percent=50",
        "--trim",
        "--split=500",
        "-a",
        "x.fa",
        "r.fq",
    ]))
    .unwrap();
    assert_eq!(
        (a.options.target_bases, a.options.keep_percent),
        (Some(1_500_000_000), Some(50.0))
    );
    assert_eq!(
        (a.options.split, a.options.trim, a.input.as_str()),
        (Some(500), true, "r.fq")
    );
    // everything after -- is a file, whatever it looks like
    let a = parse(&args(&["-l", "5", "--", "-odd.fq"])).unwrap();
    assert_eq!(
        (a.input.as_str(), a.options.min_length),
        ("-odd.fq", Some(5))
    );
    assert!(parse(&args(&["--", "a.fq", "b.fq"]))
        .err()
        .unwrap()
        .contains("one file"));
    for (a, needle) in [
        (vec!["--trim=yes", "r.fq"], "takes no value"),
        (vec!["--verbose=1", "r.fq"], "takes no value"),
        (vec!["--target_bases=", "r.fq"], "not a size"),
        (vec!["-t", "-p", "r.fq"], "-t: '-p' is not a size"),
        (vec!["-a", "x", "-a", "y", "r.fq"], "-a was given twice"),
        (vec!["-1", "x", "-1", "y", "r.fq"], "-1 was given twice"),
        (
            vec!["-1", "x", "-2", "y", "-2", "z", "r.fq"],
            "-2 was given twice",
        ),
    ] {
        let err = parse(&args(&a)).err().unwrap_or_default();
        assert!(err.contains(needle), "{a:?}: {err}");
    }
}

#[test]
fn every_option_is_in_the_help_at_the_head_of_a_line() {
    for flag in [
        "-t, --target_bases",
        "-p, --keep_percent",
        "-l, --min_length",
        "-L, --max_length",
        "-q, --min_mean_q",
        "--min_window_q",
        "-a, --assembly",
        "-1, --short_1",
        "-2, --short_2",
        "--trim",
        "--split",
        "--length_weight",
        "--mean_q_weight",
        "--window_q_weight",
        "--window_size",
        "--verbose",
        "--version",
        "-h, --help",
    ] {
        assert!(
            USAGE.lines().any(|l| l.trim_start().starts_with(flag)),
            "{flag}"
        );
    }
    // what a user must know that is not an option (the help wraps its lines, so it is looked at as one line)
    let one_line = USAGE.split_whitespace().collect::<Vec<_>>().join(" ");
    for said in [
        "copied to a temporary file",
        "keeps nothing",
        "packed with gzip or not",
        "FASTA reads are allowed",
    ] {
        assert!(one_line.contains(said), "{said}");
    }
}

#[test]
fn a_file_name_with_an_equals_sign_is_a_file_and_one_after_a_single_dash_is_not_an_option() {
    let a = parse(&args(&["reads=1.fq"])).unwrap();
    assert_eq!(a.input, "reads=1.fq");
    let a = parse(&args(&["-a", "x=y.fa", "r.fq"])).unwrap();
    assert_eq!(
        (a.assembly.as_deref(), a.input.as_str()),
        (Some("x=y.fa"), "r.fq")
    );
    let err = parse(&args(&["-t=5", "r.fq"])).err().unwrap();
    assert!(err.contains("-t=5 is not an option"), "{err}");
}
