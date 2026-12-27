//! No input is written over, all the files are put or none, and bad input is an error and not a panic.

use super::super::cli::{parse, Failure};
use super::support::*;

const ENDINGS: [&str; 4] = [
    "blocklist",
    "contaminant.blastout",
    "filt.fastq.gz",
    "stats",
];

fn nothing_new(dir: &std::path::Path, before: &[String]) {
    assert_eq!(listing(dir), before, "something was written");
}

#[test]
fn an_output_that_is_an_input_is_refused_before_anything_is_read_or_written() {
    for ending in ENDINGS {
        let dir = folder(&format!("guard-{ending}"));
        let content = fastq_of(&simulate(4));
        let input = put(&dir, &format!("x.{ending}"), content.as_bytes());
        let before = listing(&dir);
        let e = go(&["-p", "x", "-o", s(&dir), &input]).unwrap_err();
        assert!(matches!(e, Failure::Usage(_)), "{ending}: {e:?}");
        assert!(e.message().contains("not written over"), "{e:?}");
        assert_eq!(std::fs::read_to_string(&input).unwrap(), content);
        nothing_new(&dir, &before);
    }
}

#[test]
fn another_name_of_the_same_file_is_the_same_file() {
    let dir = folder("guard-names");
    let content = fastq_of(&simulate(4));
    let input = put(&dir, "x.stats", content.as_bytes());
    let crooked = dir.join(".").join("x.stats");
    let before = listing(&dir);
    let e = go(&["-p", "x", "-o", s(&dir), s(&crooked)]).unwrap_err();
    assert_eq!(e.code(), 2, "{e:?}");
    assert_eq!(std::fs::read_to_string(&input).unwrap(), content);
    nothing_new(&dir, &before);
}

#[test]
fn the_adapters_file_is_not_written_over_either() {
    let dir = folder("guard-adapters");
    let list = put(&dir, "x.blocklist", b">a\nACGTACGTTGCAAGGCTT\n");
    let input = put(&dir, "reads.fastq", fastq_of(&simulate(4)).as_bytes());
    let before = listing(&dir);
    let e = go(&["-p", "x", "-o", s(&dir), "--adapters", &list, &input]).unwrap_err();
    assert_eq!(e.code(), 2, "{e:?}");
    assert_eq!(std::fs::read(&list).unwrap(), b">a\nACGTACGTTGCAAGGCTT\n");
    nothing_new(&dir, &before);
}

#[test]
fn a_place_that_holds_a_folder_is_refused_before_the_work() {
    let dir = folder("guard-folder");
    let input = put(&dir, "reads.fastq", fastq_of(&simulate(4)).as_bytes());
    std::fs::create_dir(dir.join("reads.stats")).unwrap();
    let before = listing(&dir);
    let e = go(&["-o", s(&dir), &input]).unwrap_err();
    assert_eq!(e.code(), 2, "{e:?}");
    assert!(e.message().contains("not a plain file"), "{e:?}");
    nothing_new(&dir, &before);
}

#[test]
fn files_that_are_there_are_replaced_by_a_run_that_ends_well_and_kept_by_one_that_does_not() {
    let dir = folder("guard-replace");
    let reads = fastq_of(&simulate(6));
    let good = put(&dir, "a.fastq", reads.as_bytes());
    let packed = gz(reads.as_bytes());
    let cut = put(&dir, "b.fastq.gz", &packed[..packed.len() / 2]);
    let old = put(&dir, "a.blocklist", b"old\n");
    // the second input is damaged: no file of the first is put, and the old one stays
    let e = go(&["-o", s(&dir), &good, &cut]).unwrap_err();
    assert_eq!(e.code(), 1, "{e:?}");
    assert!(e.message().contains("cut short"), "{e:?}");
    assert_eq!(std::fs::read(&old).unwrap(), b"old\n");
    assert_eq!(listing(&dir), ["a.blocklist", "a.fastq", "b.fastq.gz"]);
    go(&["-o", s(&dir), &good]).unwrap();
    assert_eq!(text(&dir, "a.blocklist").lines().count(), 3);
    assert_eq!(listing(&dir).len(), 6);
}

#[test]
fn a_gzip_file_cut_short_is_an_error_and_nothing_is_written() {
    let dir = folder("cut");
    let packed = gz(fastq_of(&simulate(12)).as_bytes());
    for (name, keep) in [
        ("half.fastq.gz", packed.len() / 2),
        ("nocrc.fastq.gz", packed.len() - 4),
        ("onebyte.fastq.gz", 1),
    ] {
        let input = put(&dir, name, &packed[..keep]);
        let out = dir.join("out");
        let e = go(&["-o", s(&out), &input]).unwrap_err();
        assert_eq!(e.code(), 1, "{name}: {e:?}");
        assert!(e.message().contains(name), "{e:?}");
        assert!(
            !out.exists() || listing(&out).is_empty(),
            "{name}: {:?}",
            listing(&out)
        );
    }
}

#[test]
fn empty_input_is_no_reads_and_four_files_of_zeros() {
    let dir = folder("empty");
    for (name, bytes) in [
        ("zero.fastq", Vec::new()),
        ("blank.fq", b"\n\n  \n".to_vec()),
        ("packed.fastq.gz", gz(b"")),
        ("header.fasta", b">only a header\n".to_vec()),
    ] {
        let input = put(&dir, name, &bytes);
        let out = dir.join(format!("out-{name}"));
        let said = go(&["-o", s(&out), &input]).unwrap();
        let stem = name.split('.').next().unwrap();
        let stats = text(&out, &format!("{stem}.stats"));
        let reads = if name == "header.fasta" { "1" } else { "0" };
        assert_eq!(stat(&stats, "reads_in"), reads, "{name}");
        assert_eq!(stat(&stats, "reads_removed"), "0");
        assert_eq!(stat(&stats, "hits_reported"), "0");
        if reads == "0" {
            assert_eq!(stat(&stats, "percent_reads_removed"), "NA");
            assert!(said[0].contains("holds no reads"), "{said:?}");
        }
        assert_eq!(listing(&out).len(), 4);
        assert_eq!(text(&out, &format!("{stem}.blocklist")), "");
    }
    // a header and no bases is a read of no bases, and is kept
    assert_eq!(
        gunzip(&dir.join("out-header.fasta").join("header.filt.fastq.gz")),
        "@only a header\n\n+\n\n"
    );
    // a file named .bam that holds nothing is what a failed run of another program leaves
    let bam = put(&dir, "none.bam", b"");
    let e = go(&["-o", s(&dir.join("o")), &bam]).unwrap_err();
    assert_eq!(e.code(), 1);
    assert!(e.message().contains("not a BAM file"), "{e:?}");
}

#[test]
fn names_with_blanks_repeat_and_reads_of_no_bases_are_handled_one_read_at_a_time() {
    let dir = folder("names-edge");
    let clean = clean_bases(0);
    let with = simulated(1, Plant::Inside).seq;
    let q = |n: usize| "5".repeat(n);
    let text_in = format!(
        "@r1 first comment  with  blanks\n{}\n+\n{}\n@r2\twith a tab\n{}\n+\n{}\n@empty\n\n+\n\n@dup\n{}\n+\n{}\n@dup\n{}\n+\n{}\n@empty2\n\n+\n\n",
        String::from_utf8_lossy(&clean), q(clean.len()),
        String::from_utf8_lossy(&with), q(with.len()),
        String::from_utf8_lossy(&clean), q(clean.len()),
        String::from_utf8_lossy(&with), q(with.len()),
    );
    let input = put(&dir, "reads.fastq", text_in.as_bytes());
    go(&["-o", s(&dir), &input]).unwrap();
    // the name is the header up to the first blank; each record is judged for itself, so only the second dup goes
    assert_eq!(text(&dir, "reads.blocklist"), "r2\ndup\n");
    let kept = gunzip(&dir.join("reads.filt.fastq.gz"));
    let expected = format!(
        "@r1 first comment  with  blanks\n{}\n+\n{}\n@empty\n\n+\n\n@dup\n{}\n+\n{}\n@empty2\n\n+\n\n",
        String::from_utf8_lossy(&clean), q(clean.len()), String::from_utf8_lossy(&clean), q(clean.len())
    );
    assert_eq!(kept, expected);
    let stats = text(&dir, "reads.stats");
    assert_eq!(
        (
            stat(&stats, "reads_in"),
            stat(&stats, "reads_removed"),
            stat(&stats, "reads_kept")
        ),
        ("6".into(), "2".into(), "4".into())
    );
    let table = text(&dir, "reads.contaminant.blastout");
    assert_eq!(
        table
            .lines()
            .map(|l| l.split('\t').next().unwrap())
            .collect::<Vec<_>>(),
        ["r2", "dup"]
    );
}

#[test]
fn input_that_is_not_what_it_says_is_an_error_and_names_the_file_and_the_record() {
    let dir = folder("bad-input");
    let good = fastq_record("a", b"ACGTACGTAC", b"IIIIIIIIII");
    let cases: [(&str, String, &str); 9] = [
        (
            "text.fastq",
            "hello world\n".into(),
            "not FASTQ, FASTA or BAM",
        ),
        (
            "short.fastq",
            format!("{good}@b\nACGT\n+\nIII\n"),
            "record 2: bases and qualities differ",
        ),
        (
            "long.fastq",
            format!("{good}@b\nACG\n+\nIIII\n"),
            "record 2: bases and qualities differ",
        ),
        (
            "noplus.fastq",
            format!("{good}@b\nACGT\nIIII\nIIII\n"),
            "record 2 has no + line",
        ),
        (
            "cut.fastq",
            format!("{good}@b\nACGT\n"),
            "record 2 is cut short",
        ),
        (
            "noat.fastq",
            format!("{good}b\nACGT\n+\nIIII\n"),
            "record 2 does not begin with @",
        ),
        (
            "nameless.fastq",
            format!("{good}@\nACGT\n+\nIIII\n"),
            "record 2 has no name",
        ),
        (
            "space.fastq",
            "@a\nAC GT\n+\nIIIII\n".into(),
            "character that is no part of a sequence",
        ),
        (
            "sam.fastq",
            "@HD\tVN:1.6\n@SQ\tSN:x\tLN:5\nr\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII\n".into(),
            "record 1",
        ),
    ];
    for (name, content, said) in cases {
        let input = put(&dir, name, content.as_bytes());
        let out = dir.join("out");
        let e = go(&["-o", s(&out), &input]).unwrap_err();
        assert_eq!(e.code(), 1, "{name}: {e:?}");
        assert!(
            e.message().contains(said) && e.message().contains(name),
            "{name}: {e:?}"
        );
        assert!(!out.exists() || listing(&out).is_empty(), "{name}");
    }
    let e = go(&["-o", s(&dir), s(&dir.join("nowhere.fastq"))]).unwrap_err();
    assert_eq!(e.code(), 1);
    let e = go(&["-o", s(&dir.join("o")), s(&dir)]).unwrap_err();
    assert_eq!(e.code(), 1);
    assert!(e.message().contains("not a plain file"), "{e:?}");
}

#[test]
fn the_command_line_is_checked_before_any_file_is_looked_at() {
    let bad: [&[&str]; 14] = [
        &["-l", "0", "x.fq"],
        &["-l", "many", "x.fq"],
        &["-l", "-3", "x.fq"],
        &["-m", "0", "x.fq"],
        &["-m", "100.5", "x.fq"],
        &["-m", "NaN", "x.fq"],
        &["-t", "x", "x.fq"],
        &["-p", "", "x.fq"],
        &["-p", "a", "x.fq", "y.fq"],
        &["-f", "report.txt", "-r", "reads.fq"],
        &["-z", "x.fq"],
        &["-p"],
        &["-p", "a"],
        &["-"],
    ];
    for args in bad {
        let e = parse(&words(args)).unwrap_err();
        assert!(!e.is_empty(), "{args:?}");
    }
    for args in [
        &["-l", "30", "x.fq"][..],
        &["--min-length=30", "--min-match=90.5", "-t", "0", "x.fq"],
        &["--", "-odd.fq"],
    ] {
        assert!(parse(&words(args)).is_ok(), "{args:?}");
    }
    let shown = format!(
        "{:?}",
        parse(&words(&[
            "--min-length=30",
            "--min-match",
            "90.5",
            "--threads=4",
            "x.fq"
        ]))
        .unwrap()
    );
    assert!(
        shown.contains("min_length: 30")
            && shown.contains("min_identity: 90.5")
            && shown.contains("threads: 4"),
        "{shown}"
    );
    let e = go(&["-f", "report.txt", "-r", "reads.fq"]).unwrap_err();
    assert_eq!(e.code(), 2);
    assert!(e.message().contains("not built"), "{e:?}");
    // nothing named: the mode of the original that takes every file of the folder is not done
    assert!(go(&["-p", "x"])
        .unwrap_err()
        .message()
        .contains("No input file"));
}
