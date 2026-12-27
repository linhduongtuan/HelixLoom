//! The command on reads simulated like HiFi reads, with the adapter planted at places that are known.

use super::super::cli::{run, run_with};
use super::super::index::SMRTBELL;
use super::super::run::Batching;
use super::support::*;
use crate::seq::dna::revcom;
use crate::seq::minimap::sim::genome;

const FILES: [&str; 4] = [
    "reads.blocklist",
    "reads.contaminant.blastout",
    "reads.filt.fastq.gz",
    "reads.stats",
];

fn planted(reads: &[Sim]) -> Vec<&Sim> {
    reads.iter().filter(|r| r.plant != Plant::Clean).collect()
}

fn clean(reads: &[Sim]) -> Vec<Sim> {
    reads
        .iter()
        .filter(|r| r.plant == Plant::Clean)
        .cloned()
        .collect()
}

#[test]
fn exactly_the_planted_reads_are_removed_and_the_rest_come_through_in_order() {
    let dir = folder("planted");
    let reads = simulate(36);
    let input = put(&dir, "reads.fastq", fastq_of(&reads).as_bytes());
    let out = dir.join("out");
    go(&["-o", s(&out), &input]).unwrap();
    // the four files, and nothing else
    assert_eq!(listing(&out), FILES);
    let gone = planted(&reads);
    assert_eq!(gone.len(), 21);
    let names: Vec<&str> = gone.iter().map(|r| r.name.as_str()).collect();
    assert_eq!(
        text(&out, "reads.blocklist").lines().collect::<Vec<_>>(),
        names
    );
    assert_eq!(
        gunzip(&out.join("reads.filt.fastq.gz")),
        fastq_of(&clean(&reads))
    );
}

#[test]
fn the_table_has_the_coordinates_of_what_was_planted_in_blast_columns() {
    let dir = folder("table");
    let reads = simulate(36);
    let input = put(&dir, "reads.fastq", fastq_of(&reads).as_bytes());
    go(&["-o", s(&dir), &input]).unwrap();
    let table = text(&dir, "reads.contaminant.blastout");
    let gone = planted(&reads);
    assert_eq!(table.lines().count(), gone.len());
    for (line, r) in table.lines().zip(gone) {
        let f: Vec<&str> = line.split('\t').collect();
        assert_eq!(f.len(), 12, "{line}");
        let (at, reverse) = r.at.unwrap();
        let wrong = matches!(r.plant, Plant::OneError | Plant::ReverseOneError);
        assert_eq!((f[0], f[1]), (r.name.as_str(), "SMRTbell_blunt_adapter"));
        let (identity, mismatches, score) = if wrong {
            ("97.778", "1", "85")
        } else {
            ("100.000", "0", "90")
        };
        assert_eq!(
            (f[2], f[3], f[4], f[5]),
            (identity, "45", mismatches, "0"),
            "{line}"
        );
        assert_eq!(
            (f[6].to_string(), f[7].to_string()),
            ((at + 1).to_string(), (at + 45).to_string()),
            "{line}"
        );
        assert_eq!(
            (f[8], f[9]),
            if reverse { ("45", "1") } else { ("1", "45") },
            "{line}"
        );
        assert_eq!((f[10], f[11]), ("-", score), "{line}");
    }
}

#[test]
fn the_statistics_are_the_planted_counts() {
    let dir = folder("stats");
    let reads = simulate(36);
    let input = put(&dir, "reads.fastq", fastq_of(&reads).as_bytes());
    go(&["-o", s(&dir), &input]).unwrap();
    let stats = text(&dir, "reads.stats");
    let bases = |rs: &[&Sim]| rs.iter().map(|r| r.seq.len()).sum::<usize>().to_string();
    let all: Vec<&Sim> = reads.iter().collect();
    let gone = planted(&reads);
    assert_eq!(stat(&stats, "input"), input);
    assert_eq!(stat(&stats, "adapters"), "built-in");
    assert_eq!(
        (
            stat(&stats, "min_length"),
            stat(&stats, "min_identity_percent")
        ),
        ("44".into(), "97".into())
    );
    assert_eq!(stat(&stats, "reads_in"), "36");
    assert_eq!(stat(&stats, "reads_removed"), "21");
    assert_eq!(stat(&stats, "reads_kept"), "15");
    assert_eq!(stat(&stats, "percent_reads_removed"), "58.3333");
    assert_eq!(stat(&stats, "bases_in"), bases(&all));
    assert_eq!(stat(&stats, "bases_removed"), bases(&gone));
    assert_eq!(stat(&stats, "hits_reported"), "21");
    let kept: usize = clean(&reads).iter().map(|r| r.seq.len()).sum();
    assert_eq!(stat(&stats, "bases_kept"), kept.to_string());
}

#[test]
fn a_longer_minimum_removes_nothing_and_a_perfect_one_removes_the_exact_copies_only() {
    let dir = folder("limits");
    let reads = simulate(36);
    let input = put(&dir, "reads.fastq", fastq_of(&reads).as_bytes());
    go(&["-p", "long", "-l", "46", "-o", s(&dir), &input]).unwrap();
    assert_eq!(text(&dir, "long.blocklist"), "");
    assert_eq!(text(&dir, "long.contaminant.blastout"), "");
    assert_eq!(gunzip(&dir.join("long.filt.fastq.gz")), fastq_of(&reads));
    go(&["-p", "exact", "-m", "100", "-o", s(&dir), &input]).unwrap();
    let exact: Vec<&str> = planted(&reads)
        .iter()
        .filter(|r| !matches!(r.plant, Plant::OneError | Plant::ReverseOneError))
        .map(|r| r.name.as_str())
        .collect();
    assert_eq!(exact.len(), 15);
    assert_eq!(
        text(&dir, "exact.blocklist").lines().collect::<Vec<_>>(),
        exact
    );
    assert_eq!(
        stat(&text(&dir, "exact.stats"), "min_identity_percent"),
        "100"
    );
}

#[test]
fn the_answer_does_not_depend_on_the_threads_nor_on_the_size_of_a_batch() {
    let dir = folder("same");
    let reads = simulate(24);
    let input = put(&dir, "reads.fastq.gz", &gz(fastq_of(&reads).as_bytes()));
    let mut seen: Vec<Vec<Vec<u8>>> = Vec::new();
    for (n, extra) in [
        vec![],
        vec!["-t", "1"],
        vec!["-t", "3"],
        vec!["-t", "64"],
        vec!["-t", "0"],
    ]
    .into_iter()
    .enumerate()
    {
        let out = dir.join(format!("out{n}"));
        let mut args = vec!["-o", s(&out), &input];
        args.extend(extra);
        go(&args).unwrap();
        seen.push(
            FILES
                .iter()
                .map(|f| std::fs::read(out.join(f)).unwrap())
                .collect(),
        );
    }
    for (n, batching) in [(1, 1), (3, 1000), (5, 200_000), (1_000_000, 1)]
        .into_iter()
        .enumerate()
    {
        let out = dir.join(format!("batch{n}"));
        let args = words(&["-t", "2", "-o", s(&out), &input]);
        run_with(
            &args,
            Batching {
                reads: batching.0,
                bases: batching.1,
            },
        )
        .unwrap();
        seen.push(
            FILES
                .iter()
                .map(|f| std::fs::read(out.join(f)).unwrap())
                .collect(),
        );
    }
    // the same, byte for byte, the packed file too
    assert!(seen.iter().all(|files| *files == seen[0]));
    assert_eq!(seen[0][0].iter().filter(|&&b| b == b'\n').count(), 14);
}

#[test]
fn a_prefix_and_an_output_folder_name_the_files_and_the_folder_is_made() {
    let dir = folder("names");
    let reads = simulate(6);
    let input = put(&dir, "reads.fastq", fastq_of(&reads).as_bytes());
    let out = dir.join("deep").join("er");
    go(&["-p", "mine", "-o", s(&out), &input]).unwrap();
    assert_eq!(
        listing(&out),
        [
            "mine.blocklist",
            "mine.contaminant.blastout",
            "mine.filt.fastq.gz",
            "mine.stats"
        ]
    );
    assert_eq!(text(&out, "mine.blocklist").lines().count(), 3);
}

#[test]
fn without_a_prefix_each_input_gives_its_own_from_its_name() {
    let dir = folder("stems");
    let reads = simulate(6);
    let one = put(&dir, "first.fastq.gz", &gz(fastq_of(&reads).as_bytes()));
    let two = put(&dir, "second.run.FQ", fastq_of(&reads).as_bytes());
    let three = put(&dir, "third.fa", fasta_of(&reads).as_bytes());
    let out = dir.join("out");
    let said = go(&["-o", s(&out), &one, &two, &three]).unwrap();
    assert_eq!(said.len(), 3);
    let stems = ["first", "second.run", "third"];
    let expected: Vec<String> = stems
        .iter()
        .flat_map(|s| {
            [
                "blocklist",
                "contaminant.blastout",
                "filt.fastq.gz",
                "stats",
            ]
            .map(|e| format!("{s}.{e}"))
        })
        .collect();
    assert_eq!(listing(&out), expected);
    for stem in stems {
        assert_eq!(text(&out, &format!("{stem}.blocklist")).lines().count(), 3);
    }
}

#[test]
fn a_prefix_with_several_inputs_and_two_inputs_with_one_stem_are_refused_and_nothing_is_written() {
    let dir = folder("clash");
    let reads = fastq_of(&simulate(3));
    let a = put(&dir, "a/x.fastq", reads.as_bytes());
    let b = put(&dir, "b/x.fastq.gz", &gz(reads.as_bytes()));
    let before = listing(&dir);
    let e = go(&["-p", "y", &a, &b]).unwrap_err();
    assert_eq!(e.code(), 2, "{e:?}");
    let e = go(&["-o", s(&dir), &a, &b]).unwrap_err();
    assert_eq!(e.code(), 2);
    assert!(e.message().contains("same prefix"), "{e:?}");
    assert_eq!(listing(&dir), before);
    assert_eq!(listing(&dir.join("a")), ["x.fastq"]);
}

#[test]
fn adapters_given_replace_the_built_in_one_and_both_strands_of_each_are_searched() {
    let dir = folder("adapters");
    let mine = genome(60, 77);
    let (a, b, c) = (clean_bases(0), clean_bases(1), clean_bases(2));
    let records = [
        ("plain", a.clone()),
        ("mine", put_in(&b, &mine, 100)),
        ("mine_reversed", put_in(&c, &revcom(&mine), 300)),
        ("builtin", put_in(&a, SMRTBELL, 200)),
    ];
    let fastq: String = records
        .iter()
        .map(|(n, s)| fastq_record(n, s, &vec![b'5'; s.len()]))
        .collect();
    let input = put(&dir, "reads.fastq", fastq.as_bytes());
    let list = put(
        &dir,
        "mine.fa",
        format!(">custom some words\n{}\n", String::from_utf8_lossy(&mine)).as_bytes(),
    );
    go(&["-p", "default", "-o", s(&dir), &input]).unwrap();
    assert_eq!(text(&dir, "default.blocklist"), "builtin\n");
    go(&["-p", "own", "-o", s(&dir), "--adapters", &list, &input]).unwrap();
    assert_eq!(text(&dir, "own.blocklist"), "mine\nmine_reversed\n");
    let table = text(&dir, "own.contaminant.blastout");
    let rows: Vec<Vec<&str>> = table.lines().map(|l| l.split('\t').collect()).collect();
    assert_eq!(
        (rows[0][1], rows[0][3], rows[0][6], rows[0][8], rows[0][9]),
        ("custom", "60", "101", "1", "60")
    );
    assert_eq!(
        (rows[1][1], rows[1][6], rows[1][8], rows[1][9]),
        ("custom", "301", "60", "1")
    );
    assert_eq!(stat(&text(&dir, "own.stats"), "adapters"), list);
}

#[test]
fn adapters_in_several_files_or_packed_are_all_searched() {
    let dir = folder("adapters2");
    let (one, two) = (genome(50, 78), genome(70, 79));
    let fa = |s: &[u8]| format!(">x\n{}\n", String::from_utf8_lossy(s));
    let first = put(&dir, "one.fa.gz", &gz(fa(&one).as_bytes()));
    let second = put(&dir, "two.fa", fa(&two).as_bytes());
    let reads = [
        put_in(&clean_bases(3), &one, 50),
        put_in(&clean_bases(4), &two, 60),
        clean_bases(5),
    ];
    let fastq: String = reads
        .iter()
        .enumerate()
        .map(|(i, s)| fastq_record(&format!("r{i}"), s, &vec![b'5'; s.len()]))
        .collect();
    let input = put(&dir, "reads.fastq", fastq.as_bytes());
    go(&[
        "-o",
        s(&dir),
        "--adapters",
        &first,
        "--adapters",
        &second,
        &input,
    ])
    .unwrap();
    assert_eq!(text(&dir, "reads.blocklist"), "r0\nr1\n");
    assert_eq!(
        stat(&text(&dir, "reads.stats"), "adapters"),
        format!("{first},{second}")
    );
}

#[test]
fn bad_adapters_are_work_that_failed_and_leave_nothing() {
    let dir = folder("badadapters");
    let input = put(&dir, "reads.fastq", fastq_of(&simulate(3)).as_bytes());
    let out = dir.join("out");
    let cases = [
        (">a\nACGTACGTXCGTACGT\n", "letter X"),
        (">a\nACGT\n", "4 bases"),
        ("", "no FASTA record"),
        ("ACGTACGTACGTACGT\n", "no FASTA record"),
    ];
    for (n, (content, said)) in cases.into_iter().enumerate() {
        let list = put(&dir, &format!("bad{n}.fa"), content.as_bytes());
        let e = go(&["-o", s(&out), "--adapters", &list, &input]).unwrap_err();
        assert_eq!((e.code(), e.message().contains(said)), (1, true), "{e:?}");
    }
    let e = go(&[
        "-o",
        s(&out),
        "--adapters",
        s(&dir.join("not-there.fa")),
        &input,
    ])
    .unwrap_err();
    assert_eq!(e.code(), 1);
    assert!(!out.exists());
}

#[test]
fn the_exit_codes_are_0_for_help_2_for_a_wrong_command_and_1_for_work_that_failed() {
    assert_eq!(run(&[]), 0);
    assert_eq!(run(&words(&["--help"])), 0);
    assert_eq!(run(&words(&["--no-such-option", "x.fq"])), 2);
    assert_eq!(run(&words(&["/no/such/reads.fastq"])), 1);
    let dir = folder("codes");
    let input = put(&dir, "reads.fastq", fastq_of(&simulate(3)).as_bytes());
    assert_eq!(run(&words(&["-o", s(&dir), &input])), 0);
}

#[test]
fn a_setting_at_which_the_seeds_could_miss_a_hit_is_said_and_the_defaults_say_nothing_of_it() {
    let dir = folder("note");
    let input = put(&dir, "reads.fastq", fastq_of(&simulate(3)).as_bytes());
    let said = go(&["-o", s(&dir), &input]).unwrap();
    assert_eq!(said.len(), 1, "{said:?}");
    assert!(
        said[0].starts_with(&input) && said[0].contains("3 reads, 1 removed"),
        "{said:?}"
    );
    let said = go(&["-o", s(&dir), "-l", "20", "-m", "90", &input]).unwrap();
    assert_eq!(said.len(), 2, "{said:?}");
    assert!(said[0].contains("11 matching bases"), "{said:?}");
}

#[test]
fn a_read_with_two_adapters_is_one_read_removed_and_two_hits_in_the_table_and_one_name_in_the_blocklist(
) {
    let dir = folder("two-hits");
    let (a, b, c) = (genome(300, 71), genome(300, 72), genome(300, 73));
    let two = [
        a.clone(),
        SMRTBELL.to_vec(),
        b.clone(),
        revcom(SMRTBELL),
        c.clone(),
    ]
    .concat();
    let one = [b.clone(), SMRTBELL.to_vec(), c.clone()].concat();
    let quals = |seq: &[u8]| vec![b'I'; seq.len()];
    let input = [
        fastq_record("two", &two, &quals(&two)),
        fastq_record("clean", &a, &quals(&a)),
        fastq_record("one", &one, &quals(&one)),
    ]
    .concat();
    let input = put(&dir, "reads.fastq", input.as_bytes());
    go(&["-o", s(&dir), &input]).unwrap();
    assert_eq!(text(&dir, "reads.blocklist"), "two\none\n");
    let table = text(&dir, "reads.contaminant.blastout");
    let rows: Vec<Vec<&str>> = table.lines().map(|l| l.split('\t').collect()).collect();
    let places: Vec<(&str, &str, &str)> = rows.iter().map(|f| (f[0], f[6], f[8])).collect();
    // the first in `two` is at 300 (from 1: 301..345), the second after another 300 (646..690), on the other strand
    assert_eq!(
        places,
        [
            ("two", "301", "1"),
            ("two", "646", "45"),
            ("one", "301", "1")
        ]
    );
    let stats = text(&dir, "reads.stats");
    assert_eq!(stat(&stats, "reads_removed"), "2");
    assert_eq!(stat(&stats, "hits_reported"), "3");
}
