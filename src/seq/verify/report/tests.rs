use super::*;
use crate::seq::verify::{Diff, Options};

fn target(name: &str, pass: bool) -> TargetReport {
    TargetReport {
        name: name.into(),
        length: 3000,
        asked: 3000,
        margin: 0,
        reads: 118,
        mean_depth: 85.25,
        lowest_depth: 41,
        covered: 3000,
        coverage: 1.0,
        uncovered: Vec::new(),
        unsupported: Vec::new(),
        breaks: Vec::new(),
        unchecked: 0,
        differences: Vec::new(),
        identity: 1.0,
        consensus: b"ACGTACGTAC".to_vec(),
        pass,
        reasons: Vec::new(),
    }
}

fn report(targets: Vec<TargetReport>) -> Report {
    let pass = targets.iter().all(|t| t.pass);
    Report {
        options: Options::default(),
        reads: 120,
        mapped: 118,
        targets,
        pass,
    }
}

fn diff(kind: Kind, pos: usize) -> Diff {
    Diff {
        kind,
        pos,
        reference: "A".into(),
        alt: "G".into(),
        depth: 45,
        alt_reads: 41,
    }
}

#[test]
fn a_passing_report_says_so_and_shows_the_evidence() {
    let t = text(&report(vec![target("pUC19", true)]));
    assert!(
        t.starts_with("Sequence verification: PASS\nReads: 120, of which 118 map (98.3 %)\n"),
        "{t}"
    );
    assert!(
        t.contains(
            "Rule: at least 100 % of the positions under 5 or more usable reads, the reads bearing out the sequence there, at most 0 differences\n"
        ),
        "{t}"
    );
    assert!(
        t.contains("pUC19: 3000 bases\n  Alignments used: 118; depth: mean 85.2, lowest 41\n"),
        "{t}"
    );
    assert!(
        t.contains("  Positions with 5 or more usable reads: 3000 of 3000 (100.0 %)\n"),
        "{t}"
    );
    assert!(
        t.contains("  Differences from the expected sequence: none\n"),
        "{t}"
    );
    assert!(
        t.contains(
            "  Identity of the consensus to the expected sequence: 100.000 %\n  Verdict: PASS\n"
        ),
        "{t}"
    );
    assert!(!t.contains("because"));
}

#[test]
fn a_failing_report_lists_the_runs_the_differences_and_the_reasons() {
    let mut f = target("p", false);
    f.covered = 2900;
    f.coverage = 2900.0 / 3000.0;
    f.uncovered = vec![(1, 40), (500, 500), (2990, 3000)];
    f.differences = vec![diff(Kind::Snp, 1203), diff(Kind::Deletion, 2000)];
    f.identity = 0.999;
    f.reasons = vec!["2 differences from the expected sequence, at most 0 allowed".into()];
    let o = Options {
        circular: true,
        ..Options::default()
    };
    let mut r = report(vec![f]);
    r.options = o;
    let t = text(&r);
    assert!(t.starts_with("Sequence verification: FAIL\n"), "{t}");
    assert!(t.contains(", the sequence is a circle\n"), "{t}");
    assert!(
        t.contains("  Positions with fewer: 1-40, 500, 2990-3000\n"),
        "{t}"
    );
    assert!(t.contains("  Differences from the expected sequence: 2\n    substitution at 1203: A -> G (41 of 45 reads)\n    deletion at 2000:"), "{t}");
    assert!(t.contains("  Verdict: FAIL\n    because 2 differences from the expected sequence, at most 0 allowed\n"), "{t}");
}

#[test]
fn long_lists_are_cut_after_twenty() {
    let mut f = target("p", false);
    f.uncovered = (0..25).map(|i| (i * 10 + 1, i * 10 + 3)).collect();
    f.differences = (0..23).map(|i| diff(Kind::Snp, i + 1)).collect();
    let t = text(&report(vec![f]));
    assert!(t.contains(", and 5 more runs\n"), "{t}");
    assert!(t.contains("    and 3 more\n"), "{t}");
    assert_eq!(t.matches("substitution at").count(), 20);
}

#[test]
fn several_sequences_are_told_in_turn_with_a_blank_line_between() {
    let t = text(&report(vec![target("a", true), target("b", false)]));
    assert!(t.contains("Sequence verification: FAIL"));
    let at_a = t.find("a: 3000 bases").unwrap();
    let at_b = t.find("b: 3000 bases").unwrap();
    assert!(at_a < at_b && t[at_a..at_b].ends_with("\n\n"), "{t}");
}

#[test]
fn the_table_has_a_row_for_each_sequence() {
    let mut f = target("b", false);
    f.differences = vec![
        diff(Kind::Snp, 5),
        diff(Kind::Insertion, 9),
        diff(Kind::Snp, 11),
    ];
    f.identity = 0.99933;
    let t = tsv(&report(vec![target("a", true), f]));
    let rows: Vec<Vec<&str>> = t.lines().map(|l| l.split('\t').collect()).collect();
    assert_eq!(rows[0][0], "target");
    assert_eq!(rows[0].len(), 16);
    assert_eq!(
        rows[1],
        [
            "a", "3000", "118", "85.2", "41", "3000", "3000", "1.0000", "0", "0", "0", "0", "0",
            "0", "1.00000", "PASS"
        ]
    );
    assert_eq!(rows[2][8..11], ["2", "1", "0"]);
    assert_eq!((rows[2][14], rows[2][15]), ("0.99933", "FAIL"));
    assert_eq!(rows.len(), 3);
}

#[test]
fn the_json_is_one_object_with_the_rule_and_a_list_of_sequences_and_is_escaped() {
    let mut f = target("a \"quoted\"\\name\n", false);
    f.uncovered = vec![(1, 2)];
    f.differences = vec![diff(Kind::Insertion, 7)];
    f.reasons = vec!["it \"failed\"".into()];
    let j = json(&report(vec![f]));
    assert!(j.starts_with("{\"verdict\":\"FAIL\",\"reads\":120,\"mapped\":118,\"rule\":{\"min_depth\":5,\"min_coverage\":1,\"max_differences\":0,\"circular\":false},\"targets\":[{"), "{j}");
    assert!(
        j.contains("\"name\":\"a \\\"quoted\\\"\\\\name\\n\""),
        "{j}"
    );
    assert!(j.contains("\"uncovered\":[[1,2]]"), "{j}");
    assert!(j.contains("\"differences\":[{\"kind\":\"insertion\",\"pos\":7,\"ref\":\"A\",\"alt\":\"G\",\"depth\":45,\"alt_reads\":41}]"), "{j}");
    assert!(j.contains("\"reasons\":[\"it \\\"failed\\\"\"]"), "{j}");
    assert!(j.ends_with("}]}\n"));
    // braces and brackets balance
    let count = |c: char| j.matches(c).count();
    assert_eq!((count('{'), count('[')), (count('}'), count(']')));
    assert!(json_text("\u{1}").contains("\\u0001"));
}

#[test]
fn the_consensus_is_fasta_in_lines_of_sixty() {
    let mut t = target("x", true);
    t.consensus = (0..130).map(|i| b"ACGT"[i % 4]).collect();
    let f = consensus_fasta(&report(vec![t]));
    let lines: Vec<&str> = f.lines().collect();
    assert_eq!(lines[0], ">x consensus");
    assert_eq!(
        lines[1..].iter().map(|l| l.len()).collect::<Vec<_>>(),
        [60, 60, 10]
    );
}

#[test]
fn the_margin_that_is_not_asked_for_is_said_in_the_text_and_the_asked_count_is_in_the_table_and_the_json(
) {
    let mut t = target("lin", true);
    t.asked = 2940;
    t.covered = 2940;
    t.margin = 30;
    let r = report(vec![t]);
    assert!(text(&r).contains("  Positions with 5 or more usable reads: 2940 of 2940 (100.0 %), the first and last 30 not asked for\n"), "{}", text(&r));
    assert!(tsv(&r).lines().nth(1).unwrap().contains("\t2940\t2940\t"));
    assert!(
        json(&r).contains("\"asked\":2940,\"covered\":2940"),
        "{}",
        json(&r)
    );
}

#[test]
fn what_the_reads_do_not_bear_out_is_said_in_every_form() {
    let mut t = target("p", false);
    t.unsupported = vec![(5, 9)];
    t.breaks = vec![(100, 100), (200, 249)];
    t.unchecked = 3;
    let mut r = report(vec![t]);
    r.options.min_coverage = 0.996;
    r.mapped = 5;
    let out = text(&r);
    assert!(out.contains("at least 99.6 % of the positions"), "{out}");
    assert!(out.contains("Note: most reads map to none"), "{out}");
    assert!(
        out.contains("  Positions that the reads do not bear out: 5-9\n"),
        "{out}"
    );
    assert!(
        out.contains("  Reads break off at: 100, 200-249\n"),
        "{out}"
    );
    assert!(out.contains("  Not checked: 3 positions"), "{out}");
    assert!(
        tsv(&r).lines().nth(1).unwrap().contains("\t5\t51\t3\t"),
        "{}",
        tsv(&r)
    );
    assert!(
        json(&r)
            .contains("\"unsupported\":[[5,9]],\"breaks\":[[100,100],[200,249]],\"unchecked\":3"),
        "{}",
        json(&r)
    );
}

#[test]
fn the_note_on_reads_that_map_nowhere_is_given_only_when_they_are_most() {
    let noted = |mapped| {
        let mut r = report(vec![target("p", true)]);
        (r.reads, r.mapped) = (10, mapped);
        text(&r).contains("Note: most reads map to none")
    };
    assert!(noted(4) && !noted(5) && !noted(6));
}
