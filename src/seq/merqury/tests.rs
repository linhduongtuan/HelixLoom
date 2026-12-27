//! Each rule on a case small enough to work out by hand (`tests/phase.rs` the phase blocks); `tests/whole.rs` has reads simulated
//! from known genomes all the way through.

use super::cli::{best, parse, run_inner};
use super::phase::Rules;
use super::trio::Settings;
use super::*;
use crate::seq::minimap::sim::genome;
use std::path::PathBuf;

mod phase;
mod whole;

// ---- helpers ----------------------------------------------------------------------------------------------------------------

fn words(list: &[&str]) -> Vec<String> {
    list.iter().map(|s| (*s).to_string()).collect()
}

fn folder(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("helixloom-merqury-{name}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

fn fasta(dir: &std::path::Path, name: &str, seqs: &[(&str, &[u8])]) -> String {
    let mut text = String::new();
    for (header, seq) in seqs {
        text += &format!(">{header}\n{}\n", std::str::from_utf8(seq).unwrap());
    }
    let path = dir.join(name);
    std::fs::write(&path, text).unwrap();
    path.to_string_lossy().into_owned()
}

fn read(dir: &std::path::Path, name: &str) -> String {
    std::fs::read_to_string(dir.join(name)).unwrap_or_else(|e| panic!("{name}: {e}"))
}

/// The sequence with the base at `at` changed.
fn changed(seq: &[u8], at: usize) -> Vec<u8> {
    let mut out = seq.to_vec();
    out[at] = if out[at] == b'A' { b'C' } else { b'A' };
    out
}

// ---- numbers ----------------------------------------------------------------------------------------------------------------

#[test]
fn numbers_are_printed_as_awk_prints_them() {
    for (x, text) in [
        (43.220219, "43.2202"),
        (4.763909e-5, "4.76391e-05"),
        (100.0, "100"),
        (99.9999999, "100"),
        (91.935483, "91.9355"),
        (0.0001, "0.0001"),
        (0.00001, "1e-05"),
        (1_234_567.0, "1.23457e+06"),
        (123_456.4, "123456"),
        (0.5, "0.5"),
        (0.0, "0"),
        (f64::INFINITY, "inf"),
    ] {
        assert_eq!(g6(x), text, "{x}");
    }
}

#[test]
fn qv_and_best_k_are_the_formulas_of_the_scripts() {
    // k = 21, a thousand of a million k-mers unsupported: E = 1 - (1 - 0.001)^(1/21)
    assert_eq!(qv_fields(1000, 1_000_000, 21), "43.2201\t4.76417e-05");
    assert_eq!(qv_fields(0, 500, 21), "inf\t0");
    assert_eq!(qv_fields(500, 500, 21), "0\t1");
    assert_eq!(qv_fields(0, 0, 21), "na\tna");
    // ln(3e9 * 999) / ln 4, and with 3 letters for compressed reads
    assert_eq!(g6(best_k(3e9, 0.001, false)), "20.7233");
    assert_eq!(g6(best_k(3e9, 0.001, true)), "26.1499");
    assert_eq!(
        best(&words(&["3000000000"])).unwrap(),
        "genome: 3000000000\ntolerable collision rate: 0.001\n20.7233\n"
    );
    assert_eq!(
        best(&words(&["-c", "5e6", "0.01"])).unwrap(),
        "genome: 5e6\ntolerable collision rate: 0.01\n18.2231\n"
    );
    for bad in [
        &[][..],
        &["big"],
        &["0"],
        &["inf"],
        &["100", "0"],
        &["100", "1"],
        // a k below 1, and one that is not a number, are not printed
        &["1", "0.9"],
        &["5000000", "1e-320"],
        &["100", "0.1", "x"],
    ] {
        assert!(best(&words(bad)).is_err(), "{bad:?}");
    }
}

#[test]
fn the_cut_off_is_one_below_the_first_rise_of_the_histogram() {
    let h = |rows: &[(u32, u64)]| rows.iter().copied().collect::<Hist>();
    assert_eq!(
        first_rise(&h(&[(1, 100), (2, 20), (3, 5), (4, 9), (5, 30)])),
        Some(3)
    );
    // equal is not a rise
    assert_eq!(first_rise(&h(&[(1, 9), (2, 9), (3, 12)])), Some(2));
    // a multiplicity that no k-mer has is passed over, and is not 0: the k-mers at 4 are fewer than those at 1, so no rise
    assert_eq!(first_rise(&h(&[(1, 10), (4, 2)])), None);
    assert_eq!(first_rise(&h(&[(1, 10), (4, 20)])), Some(3));
    // nothing before the first multiplicity to rise from
    assert_eq!(first_rise(&h(&[(30, 5)])), None);
    // reads listed twice: every count is even, the odd multiplicities are empty, and the error bump must not be taken for the peak
    assert_eq!(
        first_rise(&h(&[(2, 1000), (4, 100), (6, 10), (8, 3), (10, 40)])),
        Some(9)
    );
    assert_eq!(first_rise(&h(&[(1, 3), (2, 8)])), Some(1));
    assert_eq!(first_rise(&h(&[(1, 5), (2, 3)])), None);
    assert_eq!(first_rise(&h(&[(1, 7)])), None);
    let once = Counts::count(&[b"ACGTTGCA"], 5).unwrap();
    let why = cutoff(&once, None, "the reads", "--cutoff").unwrap_err();
    assert!(why.contains("--cutoff"), "{why}");
    assert_eq!(cutoff(&once, Some(7), "the reads", "--cutoff"), Ok(7));
}

#[test]
fn the_new_accessors_of_the_counter_give_every_k_mer_and_a_part_of_them() {
    let c = Counts::count(&[b"AAAAAAGTC"], 5).unwrap();
    assert_eq!(c.iter().map(|(_, n)| u64::from(n)).sum::<u64>(), c.total());
    assert_eq!(c.iter().count(), c.distinct());
    let twice = c.filtered(|_, n| n > 1);
    assert_eq!((twice.k, twice.distinct(), twice.total()), (5, 1, 2));
}

// ---- one assembly and two, worked out by hand -------------------------------------------------------------------------------

#[test]
fn qv_completeness_and_the_spectra_of_two_assemblies_are_what_a_count_by_hand_gives() {
    // 200 random bases have 186 k-mers of 15 bases, all different
    let g = genome(200, 5);
    let dir = folder("hand");
    // ten exact reads of all of it, and one with a wrong base at 30: 15 k-mers seen once, those they replace 10 times, the rest 11
    let wrong = changed(&g, 30);
    let mut reads: Vec<(&str, &[u8])> = vec![("r", &g); 10];
    reads.push(("e", &wrong));
    let reads = fasta(&dir, "reads.fa", &reads);
    // a: a wrong base at 100, so 15 of its k-mers (86 to 100) are in no read. b: 120 bases and the first 40 again
    let a = fasta(&dir, "a.fasta", &[("ctg one", &changed(&g, 100))]);
    let b = fasta(
        &dir,
        "b.fa",
        &[("long", &g[..120]), ("again", &g[..40]), ("tiny", b"ACGT")],
    );
    let out = dir.join("out").to_string_lossy().into_owned();
    // the cut-off is given: the by-hand numbers are for 9, and the rule is tested on its own above
    let notes = run_inner(&words(&["-k", "15", "--cutoff", "9", &reads, &a, &b, &out])).unwrap();
    assert!(notes[0].contains("more than 9 times"), "{}", notes[0]);

    assert_eq!(
        read(&dir, "out.qv"),
        format!(
            "a\t15\t186\t{}\nb\t0\t132\tinf\t0\nBoth\t15\t318\t{}\n",
            qv_fields(15, 186, 15),
            qv_fields(15, 318, 15)
        )
    );
    // a name ends at its first blank, and a sequence shorter than k has no QV
    assert_eq!(
        read(&dir, "out.a.qv"),
        format!("ctg\t15\t186\t{}\n", qv_fields(15, 186, 15))
    );
    assert_eq!(
        read(&dir, "out.b.qv"),
        "long\t0\t106\tinf\t0\nagain\t0\t26\tinf\t0\ntiny\t0\t0\tna\tna\n"
    );
    let bed: String = (86..=100)
        .map(|i| format!("ctg\t{i}\t{}\n", i + 15))
        .collect();
    assert_eq!(read(&dir, "a_only.bed"), bed);
    assert_eq!(read(&dir, "b_only.bed"), "");
    assert_eq!(
        read(&dir, "out.completeness.stats"),
        "a\tall\t171\t186\t91.9355\nb\tall\t106\t186\t56.9892\nboth\tall\t186\t186\t100\n"
    );
    let head = "Copies\tkmer_multiplicity\tCount\n";
    // the 15 k-mers that a lost are read-only for it; the 15 of the wrong read are for both
    assert_eq!(
        read(&dir, "out.a.spectra-cn.hist"),
        format!("{head}read-only\t1\t15\nread-only\t11\t15\n1\t10\t15\n1\t11\t156\n")
    );
    // 26 k-mers twice in b (of which 16 to 25 were seen 10 times), 80 once, 80 past its end
    assert_eq!(
        read(&dir, "out.b.spectra-cn.hist"),
        format!("{head}read-only\t1\t15\nread-only\t11\t80\n1\t10\t5\n1\t11\t75\n2\t10\t10\n2\t11\t16\n")
    );
    // together: 3 copies of the first 26, 2 of 26 to 85 and 101 to 105, 1 of 86 to 100 (b's) and 106 to 185 (a's)
    assert_eq!(
        read(&dir, "out.spectra-cn.hist"),
        format!("{head}read-only\t1\t15\n1\t11\t95\n2\t10\t5\n2\t11\t60\n3\t10\t10\n3\t11\t16\n")
    );
    assert_eq!(read(&dir, "out.a.only.hist"), "1\t0\t15\n2\t0\t0\n");
    assert_eq!(read(&dir, "out.only.hist"), "1\t0\t15\n2\t0\t0\n");
    assert_eq!(
        read(&dir, "out.spectra-asm.hist"),
        "Assembly\tkmer_multiplicity\tCount\nread-only\t1\t15\na-only\t11\t80\nb-only\t11\t15\nshared\t10\t15\nshared\t11\t76\n"
    );
    assert_eq!(
        read(&dir, "out.dist_only.hist"),
        "a-only\t0\t15\nb-only\t0\t0\nshared\t0\t0\n"
    );
    for stem in [
        "out.a.spectra-cn",
        "out.b.spectra-cn",
        "out.spectra-cn",
        "out.spectra-asm",
    ] {
        for style in ["fl", "ln", "st"] {
            let svg = read(&dir, &format!("{stem}.{style}.svg"));
            assert!(svg.starts_with("<svg") && svg.ends_with("</svg>\n"));
            assert!(svg.contains("kmer_multiplicity") && !svg.contains("NaN"));
        }
    }
    // nothing of a trio
    assert!(!dir.join("cutoffs.txt").exists() && !dir.join("out.hapmers.count").exists());

    // one assembly: no files of both, and spectra-asm is in reads or not
    let one = dir.join("one").to_string_lossy().into_owned();
    run_inner(&words(&["-k", "15", &reads, &b, &one])).unwrap();
    assert!(!dir.join("one.spectra-cn.hist").exists());
    assert_eq!(read(&dir, "one.qv"), "b\t0\t132\tinf\t0\n");
    assert_eq!(
        read(&dir, "one.spectra-asm.hist"),
        "Assembly\tkmer_multiplicity\tCount\nread-only\t1\t15\nread-only\t11\t80\nb\t10\t15\nb\t11\t91\n"
    );
    assert_eq!(read(&dir, "one.dist_only.hist"), "b\t0\t0\n");

    // k-mers that are in an assembly several times and in no read are counted each time
    let strange = genome(40, 99);
    let twice = fasta(&dir, "c.fa", &[("x", &strange), ("y", &strange)]);
    let run = dir.join("two").to_string_lossy().into_owned();
    run_inner(&words(&["-k", "15", &reads, &twice, &run])).unwrap();
    assert_eq!(read(&dir, "two.c.only.hist"), "1\t0\t26\n2\t0\t26\n");
    assert_eq!(read(&dir, "two.qv"), "c\t52\t52\t0\t1\n");
    // the cut-off can be set: above every count, nothing is solid
    let high = dir.join("high").to_string_lossy().into_owned();
    run_inner(&words(&["-k", "15", "--cutoff", "11", &reads, &b, &high])).unwrap();
    assert_eq!(read(&dir, "high.completeness.stats"), "b\tall\t0\t0\tna\n");
    // and "more than", not "as many as"
    let ten = dir.join("ten").to_string_lossy().into_owned();
    run_inner(&words(&["-k", "15", "--cutoff", "10", &reads, &b, &ten])).unwrap();
    assert_eq!(
        read(&dir, "ten.completeness.stats"),
        "b\tall\t91\t171\t53.2164\n"
    );
    let _ = std::fs::remove_dir_all(&dir);
}

// ---- the command line -------------------------------------------------------------------------------------------------------

#[test]
fn the_number_of_words_says_which_run_it_is() {
    let a = parse(&words(&["r1.fq,r2.fq", "asm.fa", "out"])).unwrap();
    assert_eq!(
        (a.k, a.cutoff, a.parents, a.assemblies, a.out.as_str()),
        (21, None, None, words(&["asm.fa"]), "out")
    );
    let a = parse(&words(&["r", "a", "b", "o"])).unwrap();
    assert_eq!((a.parents, a.assemblies), (None, words(&["a", "b"])));
    let a = parse(&words(&["r", "m", "p", "a", "o"])).unwrap();
    assert_eq!(a.parents, Some(["m".into(), "p".into()]));
    assert_eq!(a.assemblies, ["a"]);
    let all = [
        "-k",
        "31",
        "--cutoff",
        "4",
        "--parent-cutoffs",
        "2,3",
        "--hapmer-cutoffs",
        "5,6",
        "--num-switch",
        "7",
        "--short-range",
        "800",
        "--break-at-gaps",
        "-g",
        "5000",
        "r",
        "m",
        "p",
        "a",
        "b",
        "o",
    ];
    let a = parse(&words(&all)).unwrap();
    assert_eq!((a.k, a.cutoff, a.assemblies.len()), (31, Some(4), 2));
    assert_eq!(
        a.trio,
        Settings {
            parent_cutoffs: Some([2, 3]),
            hapmer_cutoffs: Some([5, 6]),
            rules: Rules {
                num_switch: 7,
                short_range: 800,
                break_at_gaps: true
            },
            genome_size: Some(5000),
        }
    );
    assert_eq!(parse(&words(&["r", "a", "o"])).unwrap().trio.rules, {
        let d = Rules::default();
        assert_eq!((d.num_switch, d.short_range), (100, 20_000));
        d
    });
    for (bad, why) in [
        (&["r", "o"][..], "3 to 6"),
        (&["r", "m", "p", "a", "b", "c", "o"], "3 to 6"),
        (&["-k", "33", "r", "a", "o"], "k must be"),
        (&["-k", "x", "r", "a", "o"], "whole number"),
        (&["r", "a", "o", "-k"], "needs a value"),
        (&["--fast", "r", "a", "o"], "not known"),
        (&["--break-at-gaps", "r", "a", "o"], "for a trio"),
        (&["-g", "9", "r", "a", "b", "o"], "for a trio"),
        (&["--parent-cutoffs", "2", "r", "m", "p", "a", "o"], "M,P"),
        (
            &["--num-switch", "0", "r", "m", "p", "a", "o"],
            "at least 1",
        ),
        (&["-g", "0", "r", "m", "p", "a", "o"], "at least 1"),
    ] {
        let said = parse(&words(bad)).unwrap_err();
        assert!(said.contains(why), "{bad:?}: {said}");
    }
}

#[test]
fn bad_files_are_said_and_no_input_is_written_over() {
    let dir = folder("bad");
    let g = genome(300, 8);
    let reads: Vec<(&str, &[u8])> = vec![("r", &g); 4];
    // named as an output of the run that follows would be
    let reads = fasta(&dir, "out.qv", &reads);
    let before = read(&dir, "out.qv");
    let asm = fasta(&dir, "asm.fa", &[("c", &g)]);
    let at = |name: &str| dir.join(name).to_string_lossy().into_owned();
    // reads that all have one multiplicity give no cut-off by the rule: one is given, but where a test is of the rule itself
    let say_rule = |list: &[&str]| run_inner(&words(list)).unwrap_err();
    let say = |list: &[&str]| {
        let mut all = vec!["--cutoff", "1"];
        all.extend_from_slice(list);
        run_inner(&words(&all)).unwrap_err()
    };

    let why = say(&[&reads, &asm, &at("out")]);
    assert!(why.contains("not written over"), "{why}");
    assert_eq!(read(&dir, "out.qv"), before);
    assert!(!dir.join("out.completeness.stats").exists() && !dir.join("asm_only.bed").exists());

    // a forgotten OUT would make the last assembly the name of the outputs
    assert!(say(&[&reads, &asm, &asm]).contains("there already"));
    assert!(say(&[&reads, &asm, &at("no/such/out")]).contains("no folder"));
    assert!(say(&[&reads, &asm, &format!("{}/", at("sub"))]).contains("not a folder"));
    assert!(say(&[&reads, &at("missing.fa"), &at("o")]).contains("Could not read"));
    assert!(say(&[&at("missing.fq"), &asm, &at("o")]).contains("Could not read"));
    let text = dir.join("text.fa");
    std::fs::write(&text, "hello\n").unwrap();
    assert!(say(&[&reads, &text.to_string_lossy(), &at("o")]).contains("neither"));
    let short = fasta(&dir, "short.fa", &[("s", b"ACGT")]);
    assert!(say(&[&reads, &short, &at("o")]).contains("no k-mer"));
    let twice = fasta(&dir, "twice.fa", &[("c 1", &g), ("c 2", &g)]);
    assert!(say(&[&reads, &twice, &at("o")]).contains("two sequences named c"));
    let blank = fasta(&dir, "blank.fa", &[("", &g)]);
    assert!(say(&[&reads, &blank, &at("o")]).contains("no name"));
    std::fs::create_dir(dir.join("other")).unwrap();
    let same = fasta(&dir.join("other"), "ASM.fasta", &[("c", &g)]);
    assert!(say(&[&reads, &asm, &same, &at("o")]).contains("named asm"));
    let tiny = fasta(&dir, "tiny.fa", &[("r", b"ACGT")]);
    assert!(say(&[&tiny, &asm, &at("o")]).contains("no k-mer of"));
    // a parent's file that is not there is said before anything is counted
    let why = say(&[&reads, &reads, &at("nobody.fq"), &asm, &at("o")]);
    assert!(why.contains("nobody.fq"), "{why}");
    // reads seen once each give no cut-off
    let once = fasta(&dir, "once.fa", &[("r", &g)]);
    assert!(say_rule(&[&once, &asm, &at("o")]).contains("--cutoff"));
    assert!(!dir.join("o.qv").exists());

    assert_eq!(cli::run(&words(&["best-k", "1000"])), 0);
    assert_eq!(cli::run(&words(&["best-k"])), 1);
    assert_eq!(cli::run(&words(&["--help"])), 0);
    assert_eq!(cli::run(&words(&["x", "y"])), 1);
    let _ = std::fs::remove_dir_all(&dir);
}

// ---- what a run refuses and what it says ------------------------------------------------------------------------------------

#[test]
fn a_set_of_reads_too_big_to_count_in_memory_is_refused_and_a_big_one_is_said() {
    use super::cli::too_big;
    assert!(too_big("a.fq", 1_000_000_000, 1_000_000_000, "bases").is_ok());
    let why = too_big("a.fq", 1_000_000_001, 1_000_000_000, "bases").unwrap_err();
    assert!(
        why.contains("a.fq")
            && why.contains("1000000001 bases")
            && why.contains("a part of the reads"),
        "{why}"
    );
    assert!(too_big("a.fq.gz", 3_000_000_000, 2_000_000_000, "bytes").is_err());
}

#[test]
fn a_k_too_small_for_the_assembly_and_a_cut_off_inside_the_errors_are_said() {
    use super::cli::{small_k_note, solid_note};
    // best-k: 5 Mb at 0.05 wants 13.3; the default 21 is fine, 8 is not
    assert_eq!(small_k_note(21, 5_000_000), None);
    let why = small_k_note(8, 5_000_000).unwrap();
    assert!(
        why.contains("k = 8") && why.contains("best-k 5000000") && why.contains("16.1089"),
        "{why}"
    );
    assert_eq!(small_k_note(1, 0), None);
    assert_eq!(solid_note(300, 100, 4), None);
    assert!(solid_note(301, 100, 4).unwrap().contains("--cutoff"));

    // ten exact reads of 2,000 bases and one with a wrong base: the rule takes the cut-off 10, and an assembly of 200 bases of it has
    // 186 k-mers against the 1,958 solid k-mers of the reads
    let g = genome(2000, 12);
    let dir = folder("notes");
    let wrong = changed(&g, 1000);
    let mut reads: Vec<(&str, &[u8])> = vec![("r", &g); 10];
    reads.push(("e", &wrong));
    let reads = fasta(&dir, "reads.fa", &reads);
    let part = fasta(&dir, "part.fa", &[("p", &g[..200])]);
    let out = dir.join("out").to_string_lossy().into_owned();
    let notes = run_inner(&words(&["-k", "15", &reads, &part, &out])).unwrap();
    assert!(
        notes
            .iter()
            .any(|n| n.contains("solid k-mers") && n.contains("--cutoff")),
        "{notes:?}"
    );
    // a cut-off that was asked for is the user's: no note about it
    let out = dir.join("out2").to_string_lossy().into_owned();
    let notes = run_inner(&words(&["-k", "15", "--cutoff", "10", &reads, &part, &out])).unwrap();
    assert!(
        !notes.iter().any(|n| n.contains("solid k-mers")),
        "{notes:?}"
    );
    // and an assembly of 200 bases wants a k of 4.6 at 0.05: k = 3 is said to be small
    let out = dir.join("out3").to_string_lossy().into_owned();
    let notes = run_inner(&words(&["-k", "3", "--cutoff", "10", &reads, &part, &out])).unwrap();
    assert!(
        notes.iter().any(|n| n.contains("k = 3 is small")),
        "{notes:?}"
    );
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn a_file_that_begins_with_a_byte_order_mark_is_read_and_an_empty_one_is_called_empty() {
    let g = genome(300, 9);
    let dir = folder("bom");
    let reads: Vec<(&str, &[u8])> = vec![("r", &g); 4];
    let reads = fasta(&dir, "reads.fa", &reads);
    let marked = dir.join("marked.fa");
    std::fs::write(
        &marked,
        format!("\u{feff}>c\n{}\n", String::from_utf8_lossy(&g)),
    )
    .unwrap();
    let out = dir.join("out").to_string_lossy().into_owned();
    let marked = marked.to_string_lossy().into_owned();
    run_inner(&words(&["--cutoff", "1", &reads, &marked, &out])).unwrap();
    assert_eq!(
        read(&dir, "out.qv"),
        format!("marked\t0\t{}\tinf\t0\n", g.len() - 20)
    );
    let empty = dir.join("empty.fa");
    std::fs::write(&empty, "").unwrap();
    let why = run_inner(&words(&[
        "--cutoff",
        "1",
        &reads,
        &empty.to_string_lossy(),
        &format!("{out}2"),
    ]))
    .unwrap_err();
    assert!(why.contains("is empty"), "{why}");
    let _ = std::fs::remove_dir_all(&dir);
}
