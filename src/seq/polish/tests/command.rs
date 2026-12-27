//! The command line: what it writes, what it refuses, and that it never writes over what it reads.

use crate::seq::polish::cli::{run, run_inner};
use crate::seq::polish::tests::sim::{
    exact_line, fasta, fastq_of, genome, gzip, of_samples, paf, samples_flat, seq, with_errors,
    Folder, Rng,
};
use crate::seq::polish::Seq;

fn go(args: &[&str]) -> Result<Vec<String>, String> {
    run_inner(&args.iter().map(|a| a.to_string()).collect::<Vec<_>>())
}

fn exit(args: &[&str]) -> i32 {
    run(&args.iter().map(|a| a.to_string()).collect::<Vec<_>>())
}

struct Files {
    folder: Folder,
    reads: String,
    overlaps: String,
    targets: String,
    truth: Vec<u8>,
    draft: Vec<u8>,
    read_seqs: Vec<Seq>,
}

/// A genome, a draft of it, reads from it, and the files of the three.
fn files(name: &str) -> Files {
    let folder = Folder::new(name);
    let truth = genome(2000, 31);
    let mut r = Rng::new(5);
    let draft = with_errors(&truth, 0.03, &mut r);
    let read_seqs = of_samples(&samples_flat(&truth, 20, 800, 1200, 0.08, &mut r));
    let reads = folder.put("reads.fastq", fastq_of(&read_seqs, 'I'));
    let targets = folder.put("draft.fa", fasta(&[("ctg", &draft)]));
    let overlaps = folder.put("ov.paf", paf(&[seq("ctg", &draft)], &read_seqs, true));
    Files {
        folder,
        reads,
        overlaps,
        targets,
        truth,
        draft,
        read_seqs,
    }
}

fn polished_bases(text: &str) -> Vec<u8> {
    text.lines().nth(1).unwrap().as_bytes().to_vec()
}

#[test]
fn a_run_writes_the_polished_sequence_with_its_tags_to_the_file_asked_for() {
    let f = files("basic");
    let out = f.folder.path("polished.fa");
    let said = go(&[
        &f.reads,
        &f.overlaps,
        &f.targets,
        "-o",
        &out,
        "--no-trimming",
    ])
    .unwrap();
    let text = f.folder.text("polished.fa");
    assert!(text.starts_with(">ctg LN:i:"), "{text}");
    assert!(
        text.contains(" RC:i:") && text.contains(" XC:f:"),
        "{}",
        &text[..60]
    );
    let after = crate::seq::polish::tests::sim::edit_distance(&polished_bases(&text), &f.truth);
    let before = crate::seq::polish::tests::sim::edit_distance(&f.draft, &f.truth);
    assert!(after * 5 <= before, "{after} of {before}");
    assert!(said.iter().any(|l| l.contains("windows")), "{said:?}");
}

#[test]
fn files_packed_with_gzip_are_read_as_they_are() {
    let f = files("gz");
    let reads = f.folder.put(
        "reads.fastq.gz",
        gzip(&std::fs::read_to_string(&f.reads).unwrap()),
    );
    let ov = f.folder.put(
        "ov.paf.gz",
        gzip(&std::fs::read_to_string(&f.overlaps).unwrap()),
    );
    let tg = f.folder.put(
        "draft.fa.gz",
        gzip(&std::fs::read_to_string(&f.targets).unwrap()),
    );
    go(&[&reads, &ov, &tg, "-o", &f.folder.path("a.fa")]).unwrap();
    go(&[
        &f.reads,
        &f.overlaps,
        &f.targets,
        "-o",
        &f.folder.path("b.fa"),
    ])
    .unwrap();
    assert_eq!(f.folder.text("a.fa"), f.folder.text("b.fa"));
}

#[test]
fn the_flags_are_those_of_the_readme_by_their_short_and_long_names_and_with_an_equals_sign() {
    let f = files("flags");
    let out = f.folder.path("o.fa");
    let base = [
        f.reads.as_str(),
        f.overlaps.as_str(),
        f.targets.as_str(),
        "-o",
        out.as_str(),
    ];
    let with = |extra: &[&str]| go(&[&base[..], extra].concat());
    with(&[
        "-u", "-w", "300", "-q", "5", "-e", "0.2", "-m", "5", "-x", "-4", "-g", "-3", "-t", "2",
    ])
    .unwrap();
    with(&[
        "--include-unpolished",
        "--window-length",
        "300",
        "--quality-threshold=5",
        "--error-threshold=0.2",
        "--match=5",
        "--mismatch=-4",
        "--gap=-3",
        "--threads=2",
        "--no-trimming",
    ])
    .unwrap();
    // 300-base windows: 7 for a draft of about 2000
    let text = f.folder.text("o.fa");
    assert!(text.contains(" XC:f:"), "{text}");
}

#[test]
fn the_window_option_changes_the_windows_that_are_made() {
    let f = files("window");
    let out = f.folder.path("o.fa");
    let windows = |w: &str| {
        let said = go(&[&f.reads, &f.overlaps, &f.targets, "-o", &out, "-w", w])
            .unwrap()
            .join("\n");
        let n = f.draft.len().div_ceil(w.parse().unwrap());
        let line = said
            .lines()
            .find(|l| l.contains("windows polished"))
            .unwrap()
            .to_string();
        let polished: usize = line.split(" of ").next().unwrap().parse().unwrap();
        assert!(
            line.contains(&format!(" of {n} windows polished")),
            "{line}"
        );
        assert!(polished + 2 >= n, "{line}");
    };
    windows("300");
    windows("1000");
    windows("100000");
}

#[test]
fn dash_or_map_makes_the_overlaps_with_the_programs_own_mapper_and_the_two_ways_agree() {
    let f = files("map");
    go(&[
        &f.reads,
        "-",
        &f.targets,
        "-o",
        &f.folder.path("dash.fa"),
        "--no-trimming",
    ])
    .unwrap();
    go(&[
        "--map",
        &f.reads,
        &f.targets,
        "-o",
        &f.folder.path("map.fa"),
        "--no-trimming",
    ])
    .unwrap();
    let (dash, map) = (f.folder.text("dash.fa"), f.folder.text("map.fa"));
    assert_eq!(dash, map);
    assert!(dash.starts_with(">ctg"), "{dash}");
    let after = crate::seq::polish::tests::sim::edit_distance(&polished_bases(&dash), &f.truth);
    let before = crate::seq::polish::tests::sim::edit_distance(&f.draft, &f.truth);
    assert!(after * 5 <= before, "{after} of {before}");
    // --map and three files, or a file of overlaps and dash, make no sense
    assert!(go(&["--map", &f.reads, &f.overlaps, &f.targets]).is_err());
}

#[test]
fn fragment_correction_with_map_corrects_the_reads_by_each_other() {
    let f = files("fragment");
    let out = f.folder.path("fixed.fa");
    go(&["-f", "--map", &f.reads, &f.reads, "-o", &out]).unwrap();
    let text = f.folder.text("fixed.fa");
    assert!(
        text.lines().filter(|l| l.starts_with('>')).count() > f.read_seqs.len() / 2,
        "{}",
        text.lines().count()
    );
}

#[test]
fn a_file_that_is_to_be_written_is_never_one_that_is_read_and_nothing_is_done_first() {
    let f = files("guard");
    for victim in [&f.reads, &f.overlaps, &f.targets] {
        let before = std::fs::read(victim).unwrap();
        let e = go(&[&f.reads, &f.overlaps, &f.targets, "-o", victim]).unwrap_err();
        assert!(e.contains("is read by this run"), "{e}");
        assert_eq!(std::fs::read(victim).unwrap(), before);
    }
    // the guard comes before the reading: files that are not there at all give the guard's answer, not a missing file's
    let none = f.folder.path("nothing.fa");
    let e = go(&[&none, &f.overlaps, &f.targets, "-o", &none]).unwrap_err();
    assert!(e.contains("is read by this run"), "{e}");
    // another name for one file: a path through the folder's own dot
    let again = format!("{}/./draft.fa", f.folder.path("."));
    let e = go(&[&f.reads, &f.overlaps, &f.targets, "-o", &again]).unwrap_err();
    assert!(e.contains("is read by this run"), "{e}");
    // and a folder cannot be written as a file
    let e = go(&[&f.reads, &f.overlaps, &f.targets, "-o", &f.folder.path(".")]).unwrap_err();
    assert!(
        e.contains("not a plain file") || e.contains("is read by this run"),
        "{e}"
    );
    // in dash mode (no overlaps file) the reads and the targets are still guarded
    let e = go(&["--map", &f.reads, &f.targets, "-o", &f.reads]).unwrap_err();
    assert!(e.contains("is read by this run"), "{e}");
}

#[test]
fn an_output_that_cannot_be_put_is_found_out_and_nothing_is_left_behind() {
    let f = files("noput");
    let out = f.folder.path("no/such/folder/o.fa");
    let e = go(&[&f.reads, &f.overlaps, &f.targets, "-o", &out]).unwrap_err();
    assert!(e.contains("Could not write"), "{e}");
    let left: Vec<_> = std::fs::read_dir(f.folder.path(".")).unwrap().collect();
    assert_eq!(left.len(), 3, "only the three inputs");
}

#[test]
fn bad_arguments_are_exit_2_and_work_that_fails_is_exit_1() {
    let f = files("exit");
    let out = f.folder.path("o.fa");
    assert_eq!(exit(&["--help"]), 0);
    assert_eq!(exit(&[]), 0);
    assert_eq!(exit(&["-h"]), 0);
    assert_eq!(exit(&[&f.reads, &f.overlaps, &f.targets, "-o", &out]), 0);
    let (r, o, t) = (f.reads.as_str(), f.overlaps.as_str(), f.targets.as_str());
    for bad in [
        vec!["--nope", r, o, t],
        vec![r, o],
        vec![r, o, t, t],
        vec![r, o, t, "-w", "0"],
        vec![r, o, t, "-w", "many"],
        vec![r, o, t, "-w"],
        vec![r, o, t, "-e", "2"],
        vec![r, o, t, "-q", "-1"],
        vec![r, o, t, "-g", "4"],
        vec![r, o, t, "-m", "0"],
        vec![r, o, t, "-x", "5"],
        vec![r, o, t, "-t", "-1"],
        vec!["--map", r, o, t],
    ] {
        assert_eq!(exit(&bad), 2, "{bad:?}");
    }
    let missing = f.folder.path("missing.fa");
    assert_eq!(exit(&[&f.reads, &f.overlaps, &missing, "-o", &out]), 1);
}

#[test]
fn files_that_are_empty_cut_short_or_the_wrong_ones_are_errors_with_words_and_no_output() {
    let f = files("bad");
    let out = f.folder.path("o.fa");
    let empty = f.folder.put("empty.txt", "");
    assert!(go(&[&empty, &f.overlaps, &f.targets, "-o", &out])
        .unwrap_err()
        .contains("empty"));
    assert!(go(&[&f.reads, &empty, &f.targets, "-o", &out])
        .unwrap_err()
        .contains("no overlaps"));
    assert!(go(&[&f.reads, &f.overlaps, &empty, "-o", &out])
        .unwrap_err()
        .contains("empty"));
    let cut = f.folder.put("cut.fastq", "@a\nACGT\n+\nIIII\n@b\nAC\n");
    assert!(go(&[&cut, &f.overlaps, &f.targets, "-o", &out])
        .unwrap_err()
        .contains("cut short"));
    let junk = f.folder.put("junk.paf", "this is not an overlap file\n");
    assert!(go(&[&f.reads, &junk, &f.targets, "-o", &out])
        .unwrap_err()
        .contains("PAF, SAM or MHAP"));
    // overlaps of other reads and another target
    let other = f
        .folder
        .put("other.paf", exact_line("nobody", "nowhere", 1000, '+'));
    assert!(go(&[&f.reads, &other, &f.targets, "-o", &out])
        .unwrap_err()
        .contains("None of the overlaps"));
    // a read name that two reads have
    let twice = f
        .folder
        .put("twice.fa", fasta(&[("x", b"ACGT"), ("x", b"ACGT")]));
    assert!(go(&[&twice, &f.overlaps, &f.targets, "-o", &out])
        .unwrap_err()
        .contains("called x"));
    assert!(!std::path::Path::new(&out).exists());
}

#[test]
fn what_it_says_has_the_numbers_of_overlaps_used_and_windows_polished() {
    let f = files("said");
    let said = go(&[
        &f.reads,
        &f.overlaps,
        &f.targets,
        "-o",
        &f.folder.path("o.fa"),
    ])
    .unwrap();
    let all = said.join("\n");
    assert!(
        all.contains("overlaps") && all.contains("windows") && all.contains("polished"),
        "{all}"
    );
}

#[test]
fn a_target_that_no_read_overlaps_is_written_with_dash_u_and_not_without() {
    let f = files("unpolished");
    let both = f.folder.put(
        "two.fa",
        fasta(&[("ctg", &f.draft), ("idle", &genome(300, 77))]),
    );
    let ov = f.folder.put(
        "two.paf",
        paf(
            &[seq("ctg", &f.draft), seq("idle", &genome(300, 77))],
            &f.read_seqs,
            true,
        ),
    );
    let names = |text: String| -> Vec<String> {
        text.lines()
            .filter(|l| l.starts_with('>'))
            .map(|l| l.split_whitespace().next().unwrap().to_string())
            .collect()
    };
    go(&[&f.reads, &ov, &both, "-o", &f.folder.path("a.fa")]).unwrap();
    assert_eq!(names(f.folder.text("a.fa")), [">ctg"]);
    go(&[&f.reads, &ov, &both, "-o", &f.folder.path("b.fa"), "-u"]).unwrap();
    assert_eq!(names(f.folder.text("b.fa")), [">ctg", ">idle"]);
}

#[test]
fn reads_in_fasta_have_no_qualities_to_judge_by_and_are_used_all_the_same() {
    let f = files("fasta-reads");
    let records: Vec<(&str, &[u8])> = f
        .read_seqs
        .iter()
        .map(|s| (s.name.as_str(), s.bases.as_slice()))
        .collect();
    let reads = f.folder.put("reads.fa", fasta(&records));
    let out = f.folder.path("o.fa");
    // a threshold that no read of FASTQ would pass: FASTA is not judged by it
    go(&[
        &reads,
        &f.overlaps,
        &f.targets,
        "-o",
        &out,
        "-q",
        "90",
        "--no-trimming",
    ])
    .unwrap();
    let after = crate::seq::polish::tests::sim::edit_distance(
        &polished_bases(&f.folder.text("o.fa")),
        &f.truth,
    );
    let before = crate::seq::polish::tests::sim::edit_distance(&f.draft, &f.truth);
    assert!(after * 5 <= before, "{after} of {before}");
}
