//! The command line: the files it writes, what it refuses, and that it never writes over what it reads.

use super::sim::{cov_text, dup, gzip, hap, simulate, Folder, Noise};
use crate::seq::flagger::cli::{parse, run, run_inner, USAGE};
use crate::seq::variants::bam;
use crate::seq::variants::sam::parse as parse_sam;

const FILES: [&str; 7] = [
    "final_flagger_prediction.bed",
    "prediction_summary_final.tsv",
    "emission_initial.tsv",
    "emission_final.tsv",
    "transition_initial.tsv",
    "transition_final.tsv",
    "loglikelihood.tsv",
];

fn go(args: &[&str]) -> Result<Vec<String>, String> {
    run_inner(&args.iter().map(|a| a.to_string()).collect::<Vec<_>>())
}

fn exit(args: &[&str]) -> i32 {
    run(&args.iter().map(|a| a.to_string()).collect::<Vec<_>>())
}

/// A coverage file of `contigs` contigs, each with a short block of half coverage.
fn cov_file(contigs: usize) -> String {
    let mut text = String::new();
    for i in 0..contigs {
        let (coverage, _) = simulate(
            &[hap(1500), dup(300), hap(1500)],
            30.0,
            3.0,
            Noise::Gaussian(1.2),
            7 + i as u32,
        );
        text.push_str(&cov_text(&format!("ctg{i}"), &coverage));
    }
    text
}

fn outputs(folder: &Folder, dir: &str) -> Vec<String> {
    FILES
        .iter()
        .map(|f| folder.read(&format!("{dir}/{f}")))
        .collect()
}

#[test]
fn the_usage_names_every_option_and_help_is_not_an_error() {
    for flag in [
        "--cov",
        "--bam",
        "--sam",
        "--assembly",
        "--reads",
        "--output-dir",
        "--preset",
        "--window-len",
        "--expected-coverage",
        "--label-names",
        "--collapsed-comps",
        "--iterations",
        "--tolerance",
        "--min-block-len",
        "--track-name",
        "--threads",
        "--write-cov",
        "--count-secondary",
        "--help",
    ] {
        assert!(USAGE.contains(flag), "{flag} is not in the usage");
    }
    assert!(USAGE.contains("not run") || USAGE.contains("was not run"));
    assert_eq!(exit(&["--help"]), 0);
    assert_eq!(exit(&[]), 0);
    assert_eq!(exit(&["--cov", "x", "-h"]), 0);
}

#[test]
fn bad_arguments_are_refused_before_any_file_is_read_and_exit_with_2() {
    let cases: [&[&str]; 30] = [
        &["--output-dir", "o"],
        &["--cov", "a.cov"],
        &["--cov", "a.cov", "--bam", "b.bam", "--output-dir", "o"],
        &[
            "--cov",
            "a.cov",
            "--assembly",
            "a.fa",
            "--reads",
            "r.fq",
            "--output-dir",
            "o",
        ],
        &["--assembly", "a.fa", "--output-dir", "o"],
        &["--reads", "r.fq", "--output-dir", "o"],
        &[
            "--cov",
            "a.cov",
            "--output-dir",
            "o",
            "--write-cov",
            "w.cov",
        ],
        &["--cov", "a.cov", "--output-dir", "o", "--count-secondary"],
        &["--cov", "a.cov", "--output-dir", "o", "--bogus"],
        &["--cov", "a.cov", "--output-dir", "o", "stray"],
        &["--cov"],
        &["--cov", "a.cov", "--output-dir", "o", "--window-len", "0"],
        &["--cov", "a.cov", "--output-dir", "o", "--window-len", "ten"],
        &["--cov", "a.cov", "--output-dir", "o", "--preset", "clr"],
        &[
            "--cov",
            "a.cov",
            "--output-dir",
            "o",
            "--expected-coverage",
            "-3",
        ],
        &[
            "--cov",
            "a.cov",
            "--output-dir",
            "o",
            "--expected-coverage",
            "0",
        ],
        &[
            "--cov",
            "a.cov",
            "--output-dir",
            "o",
            "--label-names",
            "A,B,C",
        ],
        &[
            "--cov",
            "a.cov",
            "--output-dir",
            "o",
            "--label-names",
            "A,B,C,A",
        ],
        &[
            "--cov",
            "a.cov",
            "--output-dir",
            "o",
            "--label-names",
            "A,B,C,",
        ],
        &[
            "--cov",
            "a.cov",
            "--output-dir",
            "o",
            "--collapsed-comps",
            "0",
        ],
        &["--cov", "a.cov", "--output-dir", "o", "--iterations", "0"],
        &["--cov", "a.cov", "--output-dir", "o", "--tolerance", "-1"],
        &["--cov", "a.cov", "--output-dir", "o", "--tolerance", "NaN"],
        &[
            "--cov",
            "a.cov",
            "--output-dir",
            "o",
            "--min-block-len",
            "1,2",
        ],
        &[
            "--cov",
            "a.cov",
            "--output-dir",
            "o",
            "--min-block-len",
            "1,2,x",
        ],
        &["--cov", "a.cov", "--output-dir", "o", "--track-name", "a b"],
        &["--cov", "a.cov", "--output-dir", "o", "--threads", "0"],
        &["--cov", "a.cov", "--output-dir", "o", "--threads", "many"],
        &["--cov", "a.cov", "--output-dir", "", "--window-len", "5"],
        &["--cov", "", "--output-dir", "o"],
    ];
    for args in cases {
        let owned: Vec<String> = args.iter().map(|a| a.to_string()).collect();
        assert!(parse(&owned).is_err(), "{args:?} was taken");
        assert_eq!(exit(args), 2, "{args:?}");
    }
}

#[test]
fn work_that_fails_exits_with_1_and_writes_nothing() {
    let folder = Folder::new("fails");
    let out = folder.path("out");
    assert_eq!(
        exit(&["--cov", &folder.path("not-there.cov"), "--output-dir", &out]),
        1
    );
    let empty = folder.put("empty.cov", "");
    assert_eq!(exit(&["--cov", &empty, "--output-dir", &out]), 1);
    let cut = folder.put("cut.cov.gz", &gzip(&cov_file(3))[..200]);
    assert_eq!(exit(&["--cov", &cut, "--output-dir", &out]), 1);
    let blank = folder.put("zero.cov", ">a 100\n");
    // nothing is covered and no coverage was given to start from
    assert_eq!(
        exit(&["--cov", &blank, "--output-dir", &out, "--window-len", "10"]),
        1
    );
    for f in FILES {
        assert!(!folder.has(&format!("out/{f}")), "{f} was written");
    }
}

#[test]
fn a_run_writes_the_seven_files_in_a_folder_it_makes_and_says_what_it_did() {
    let folder = Folder::new("files");
    let cov = folder.put("in.cov", cov_file(2));
    let out = folder.path("a/b/out");
    let said = go(&["--cov", &cov, "--output-dir", &out, "--window-len", "20"]).unwrap();
    for f in FILES {
        assert!(!folder.read(&format!("a/b/out/{f}")).is_empty(), "{f}");
    }
    let text = said.join("\n");
    assert!(
        text.contains("2 contigs")
            && text.contains("window length 20")
            && text.contains("estimated"),
        "{text}"
    );
    let bed = folder.read("a/b/out/final_flagger_prediction.bed");
    assert!(
        bed.starts_with("track name=\"hmm_flagger\" visibility=2 itemRgb=\"On\"\n"),
        "{bed}"
    );
    // a file of an earlier run is replaced, and one that is not the run's is left
    folder.put("a/b/out/emission_final.tsv", "old");
    folder.put("a/b/out/notes.txt", "mine");
    go(&["--cov", &cov, "--output-dir", &out, "--window-len", "20"]).unwrap();
    assert_ne!(folder.read("a/b/out/emission_final.tsv"), "old");
    assert_eq!(folder.read("a/b/out/notes.txt"), "mine");
}

#[test]
fn a_gzip_file_gives_the_answer_of_the_plain_one() {
    let folder = Folder::new("gz");
    let text = cov_file(2);
    let plain = folder.put("a.cov", &text);
    let packed = folder.put("b.cov.gz", gzip(&text));
    go(&[
        "--cov",
        &plain,
        "--output-dir",
        &folder.path("p"),
        "--window-len",
        "20",
    ])
    .unwrap();
    go(&[
        "--cov",
        &packed,
        "--output-dir",
        &folder.path("g"),
        "--window-len",
        "20",
    ])
    .unwrap();
    assert_eq!(outputs(&folder, "p"), outputs(&folder, "g"));
}

#[test]
fn the_same_run_twice_gives_files_that_are_the_same_byte_for_byte() {
    let folder = Folder::new("same");
    // many contigs, so that the parts that are worked on side by side are put together in more than one place
    let cov = folder.put("in.cov", cov_file(40));
    for dir in ["one", "two"] {
        go(&[
            "--cov",
            &cov,
            "--output-dir",
            &folder.path(dir),
            "--window-len",
            "20",
        ])
        .unwrap();
    }
    assert_eq!(outputs(&folder, "one"), outputs(&folder, "two"));
}

#[test]
fn label_names_the_track_name_the_minimum_blocks_and_the_presets_are_used() {
    let folder = Folder::new("names");
    let cov = folder.put("in.cov", cov_file(1));
    let out = folder.path("out");
    let said = go(&[
        "--cov",
        &cov,
        "--output-dir",
        &out,
        "--window-len",
        "20",
        "--label-names",
        "Error,Duplicated,Haploid,Collapsed",
        "--track-name",
        "mine",
        "--min-block-len",
        "0,100000,0",
    ])
    .unwrap();
    let bed = folder.read("out/final_flagger_prediction.bed");
    assert!(bed.starts_with("track name=\"mine\""), "{bed}");
    assert!(bed.contains("\tHaploid\t"), "{bed}");
    // the half-coverage block of 300 bases is shorter than 100000, so it is Haploid and the contig is one block
    assert_eq!(bed.lines().count(), 2, "{bed}");
    assert!(folder
        .read("out/prediction_summary_final.tsv")
        .contains("\tError\tDuplicated\tHaploid\tCollapsed\tUnk\n"));
    assert!(said.join("\n").contains("min-block-len"), "{said:?}");
    // a preset sets the window length, and --window-len wins over it
    let said = go(&["--cov", &cov, "--output-dir", &out, "--preset", "ont-r10"])
        .unwrap()
        .join("\n");
    assert!(
        said.contains("window length 8000") && said.contains("ont-r10"),
        "{said}"
    );
    let said = go(&[
        "--cov",
        &cov,
        "--output-dir",
        &out,
        "--preset",
        "ont-r10",
        "--window-len",
        "50",
    ])
    .unwrap()
    .join("\n");
    assert!(said.contains("window length 50"), "{said}");
    // neither: hifi
    let said = go(&["--cov", &cov, "--output-dir", &out])
        .unwrap()
        .join("\n");
    assert!(
        said.contains("window length 16000") && said.contains("hifi"),
        "{said}"
    );
    // --threads is taken and not used, and the run says so
    let said = go(&[
        "--cov",
        &cov,
        "--output-dir",
        &out,
        "--threads",
        "3",
        "--window-len",
        "20",
    ])
    .unwrap()
    .join("\n");
    assert!(
        said.contains("--threads") && said.contains("not used"),
        "{said}"
    );
}

#[test]
fn an_input_is_never_written_over_and_nothing_is_written_when_one_output_cannot_be() {
    let folder = Folder::new("guard");
    let out = folder.path("out");
    let text = cov_file(1);
    // the input is where an output would go
    for name in FILES {
        let input = folder.put(&format!("out/{name}"), &text);
        let why = go(&["--cov", &input, "--output-dir", &out, "--window-len", "20"]).unwrap_err();
        assert!(why.contains("not written over"), "{name}: {why}");
        assert_eq!(
            folder.read(&format!("out/{name}")),
            text,
            "{name} was changed"
        );
        for other in FILES.iter().filter(|f| **f != name) {
            assert!(
                !folder.has(&format!("out/{other}")),
                "{other} was written beside {name}"
            );
        }
        std::fs::remove_file(&input).unwrap();
    }
    // the same file by another name: a dot in the way
    let input = folder.put("out/emission_final.tsv", &text);
    let way = format!("{}/./emission_final.tsv", out);
    assert!(go(&["--cov", &way, "--output-dir", &out, "--window-len", "20"]).is_err());
    assert_eq!(folder.read("out/emission_final.tsv"), text);
    let _ = input;
    std::fs::remove_file(folder.path("out/emission_final.tsv")).unwrap();
    // an output that is a folder: none of the files is written
    std::fs::create_dir_all(folder.path("out/loglikelihood.tsv")).unwrap();
    let cov = folder.put("in.cov", &text);
    let why = go(&["--cov", &cov, "--output-dir", &out, "--window-len", "20"]).unwrap_err();
    assert!(why.contains("loglikelihood.tsv"), "{why}");
    assert!(
        !folder.has("out/final_flagger_prediction.bed") && !folder.has("out/emission_final.tsv")
    );
}

const SAM: &str = "@SQ\tSN:c1\tLN:20\n@SQ\tSN:c2\tLN:10\n\
    r1\t0\tc1\t1\t60\t10M\t*\t0\t0\tAAAAAAAAAA\tIIIIIIIIII\n\
    r2\t16\tc2\t3\t60\t5M\t*\t0\t0\tAAAAA\tIIIII\n\
    r3\t256\tc2\t3\t0\t5M\t*\t0\t0\t*\t*\n";
const SAM_COV: &str = ">c1 20\n1\t10\t1\n11\t20\t0\n>c2 10\n1\t2\t0\n3\t7\t1\n8\t10\t0\n";

#[test]
fn a_sam_or_a_bam_file_gives_the_coverage_file_that_was_counted_by_hand() {
    let folder = Folder::new("alignments");
    let sam = folder.put("a.sam", SAM);
    let parsed = parse_sam(SAM).unwrap();
    let bam_path = folder.put("a.bam", bam::testing::bam(&parsed.targets, &parsed.records));
    for (flag, path) in [("--sam", &sam), ("--bam", &bam_path)] {
        let out = folder.path("out");
        let cov = folder.path("w.cov");
        let said = go(&[
            flag,
            path,
            "--output-dir",
            &out,
            "--window-len",
            "5",
            "--expected-coverage",
            "1",
            "--write-cov",
            &cov,
        ])
        .unwrap();
        assert_eq!(folder.read("w.cov"), SAM_COV, "{flag}");
        assert!(said.join("\n").contains("secondary"), "{said:?}");
        std::fs::remove_file(&cov).unwrap();
    }
    // the secondary alignment counts when asked: c2 bases 3 to 7 twice
    let cov = folder.path("w2.cov");
    go(&[
        "--sam",
        &sam,
        "--output-dir",
        &folder.path("out"),
        "--window-len",
        "5",
        "--expected-coverage",
        "1",
        "--write-cov",
        &cov,
        "--count-secondary",
    ])
    .unwrap();
    assert!(folder
        .read("w2.cov")
        .contains(">c2 10\n1\t2\t0\n3\t7\t2\n8\t10\t0\n"));
    // a coverage file made from the alignments is the one that --cov takes, with the same answer
    let a = folder.path("viasam");
    let b = folder.path("viacov");
    go(&[
        "--sam",
        &sam,
        "--output-dir",
        &a,
        "--window-len",
        "5",
        "--expected-coverage",
        "1",
        "--write-cov",
        &folder.path("x.cov"),
    ])
    .unwrap();
    go(&[
        "--cov",
        &folder.path("x.cov"),
        "--output-dir",
        &b,
        "--window-len",
        "5",
        "--expected-coverage",
        "1",
    ])
    .unwrap();
    assert_eq!(outputs(&folder, "viasam"), outputs(&folder, "viacov"));
}

#[test]
fn the_coverage_file_is_not_written_over_the_alignments_or_over_an_answer_file() {
    let folder = Folder::new("guardcov");
    let sam = folder.put("a.sam", SAM);
    let out = folder.path("out");
    let why = go(&[
        "--sam",
        &sam,
        "--output-dir",
        &out,
        "--window-len",
        "5",
        "--expected-coverage",
        "1",
        "--write-cov",
        &sam,
    ])
    .unwrap_err();
    assert!(why.contains("not written over"), "{why}");
    assert_eq!(folder.read("a.sam"), SAM);
    let clash = folder.path("out/final_flagger_prediction.bed");
    let why = go(&[
        "--sam",
        &sam,
        "--output-dir",
        &out,
        "--window-len",
        "5",
        "--expected-coverage",
        "1",
        "--write-cov",
        &clash,
    ])
    .unwrap_err();
    assert!(why.contains("both"), "{why}");
    assert!(
        !folder.has("out/final_flagger_prediction.bed") && !folder.has("out/emission_final.tsv")
    );
}

#[test]
fn alignments_that_are_not_sorted_and_a_file_that_is_not_alignments_exit_with_1() {
    let folder = Folder::new("badalignments");
    let unsorted = "@SQ\tSN:c1\tLN:20\n@SQ\tSN:c2\tLN:10\n\
        a\t0\tc1\t1\t60\t5M\t*\t0\t0\tAAAAA\tIIIII\n\
        b\t0\tc2\t1\t60\t5M\t*\t0\t0\tAAAAA\tIIIII\n\
        c\t0\tc1\t7\t60\t5M\t*\t0\t0\tAAAAA\tIIIII\n";
    let sam = folder.put("u.sam", unsorted);
    assert_eq!(
        exit(&[
            "--sam",
            &sam,
            "--output-dir",
            &folder.path("o"),
            "--window-len",
            "5",
            "--expected-coverage",
            "1"
        ]),
        1
    );
    let junk = folder.put("junk.bam", "this is not a BAM file\n");
    assert_eq!(
        exit(&[
            "--bam",
            &junk,
            "--output-dir",
            &folder.path("o"),
            "--window-len",
            "5",
            "--expected-coverage",
            "1"
        ]),
        1
    );
    assert!(!folder.has("o/emission_final.tsv"));
}

#[test]
fn an_assembly_and_every_reads_file_are_never_written_over_either() {
    let folder = Folder::new("guardasm");
    let out = folder.path("out");
    let fasta = ">c1\nACGTACGTAC\n";
    let fastq = "@r\nACGT\n+\nIIII\n";
    let reads = folder.put("r.fq", fastq);
    // the assembly is where an answer file goes
    let asm = folder.put("out/emission_final.tsv", fasta);
    let why = go(&["--assembly", &asm, "--reads", &reads, "--output-dir", &out]).unwrap_err();
    assert!(why.contains("not written over"), "{why}");
    assert_eq!(folder.read("out/emission_final.tsv"), fasta);
    assert!(!folder.has("out/final_flagger_prediction.bed"));
    // so is the second of two reads files
    let second = folder.put("out/loglikelihood.tsv", fastq);
    let plain = folder.put("a.fa", fasta);
    let both = format!("{reads},{second}");
    let why = go(&["--assembly", &plain, "--reads", &both, "--output-dir", &out]).unwrap_err();
    assert!(why.contains("not written over"), "{why}");
    assert_eq!(folder.read("out/loglikelihood.tsv"), fastq);
    // and the coverage file may not be either
    let why = go(&[
        "--assembly",
        &plain,
        "--reads",
        &reads,
        "--output-dir",
        &out,
        "--write-cov",
        &reads,
    ])
    .unwrap_err();
    assert!(why.contains("not written over"), "{why}");
    assert_eq!(folder.read("r.fq"), fastq);
}

#[test]
fn a_folder_that_cannot_take_the_answer_is_found_out_before_the_work_and_nothing_is_made() {
    let folder = Folder::new("preflight");
    // the input is not there: had the work come first, the error would be about it
    let missing = folder.path("nothing.sam");
    let out = folder.path("out");
    let why = go(&[
        "--sam",
        &missing,
        "--output-dir",
        &out,
        "--write-cov",
        &folder.path("no/such/x.cov"),
    ])
    .unwrap_err();
    assert!(why.contains("is not there"), "{why}");
    assert!(!folder.has("out"));
    // --write-cov in the folder of the answer is made with it, and `./out` is `out`
    let beside = format!("{}/./x.cov", out);
    let why = go(&[
        "--sam",
        &missing,
        "--output-dir",
        &out,
        "--write-cov",
        &beside,
    ])
    .unwrap_err();
    assert!(why.contains("nothing.sam"), "{why}");
    // --output-dir below a file is no folder
    let file = folder.put("plain", "x");
    let why = go(&["--cov", &missing, "--output-dir", &format!("{file}/sub")]).unwrap_err();
    assert!(why.contains("is not a folder"), "{why}");
    assert!(!folder.has("out"));
}

#[cfg(unix)]
#[test]
fn a_read_only_folder_is_found_out_before_the_work() {
    use std::os::unix::fs::PermissionsExt;
    let folder = Folder::new("readonly");
    let ro = folder.path("ro");
    std::fs::create_dir_all(&ro).unwrap();
    std::fs::set_permissions(&ro, std::fs::Permissions::from_mode(0o555)).unwrap();
    // whoever can write there anyway (root) cannot be tested
    let can = std::fs::File::create(format!("{ro}/t")).is_ok();
    let got = go(&[
        "--cov",
        &folder.path("nothing.cov"),
        "--output-dir",
        &format!("{ro}/out"),
    ]);
    std::fs::set_permissions(&ro, std::fs::Permissions::from_mode(0o755)).unwrap();
    if !can {
        let why = got.unwrap_err();
        assert!(why.contains("Could not write in the folder"), "{why}");
    }
}

#[test]
fn bases_in_no_run_of_a_cov_file_are_said_to_be_taken_as_zero() {
    let folder = Folder::new("gaps");
    let gap = folder.put("gap.cov", ">g 1000\n1 100 30\n901 1000 30\n");
    let said = go(&[
        "--cov",
        &gap,
        "--output-dir",
        &folder.path("o"),
        "--window-len",
        "100",
    ])
    .unwrap()
    .join("\n");
    assert!(
        said.contains("800 bases of 1 contigs are in no run"),
        "{said}"
    );
    let whole = folder.put("whole.cov", ">g 1000\n1 1000 30\n");
    let said = go(&[
        "--cov",
        &whole,
        "--output-dir",
        &folder.path("p"),
        "--window-len",
        "100",
    ])
    .unwrap()
    .join("\n");
    assert!(!said.contains("in no run"), "{said}");
}
