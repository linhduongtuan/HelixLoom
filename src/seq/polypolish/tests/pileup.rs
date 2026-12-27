use super::sim::{genome, many, named, other, rec, row, slice};
use crate::seq::polypolish::pileup::Change;
use crate::seq::polypolish::{apply, Pileup, Report, Rules};
use crate::seq::variants::sam::{Record, REVERSE, SECONDARY};

/// The changes to the one contig `chr`, the report, and the debug table.
fn polish(draft: &[u8], records: Vec<Record>, rules: Rules) -> (Vec<Change>, Report, String) {
    let mut p = Pileup::new(&named(draft), rules).unwrap();
    p.add(records.into_iter().map(Ok)).unwrap();
    let mut debug = Vec::new();
    let (mut changes, report) = p.decide(Some(&mut debug)).unwrap();
    (changes.remove(0), report, String::from_utf8(debug).unwrap())
}

fn truth_and_draft() -> (Vec<u8>, Vec<u8>) {
    let truth = genome(200, 7);
    let mut draft = truth.clone();
    draft[100] = other(truth[100]);
    (truth, draft)
}

#[test]
fn reads_that_agree_against_the_draft_change_a_base() {
    let (truth, draft) = truth_and_draft();
    let records = many("r", 20, 60, "60M", &truth[60..120]);
    let (changes, report, _) = polish(&draft, records, Rules::default());
    assert_eq!(
        changes,
        vec![Change {
            pos: 100,
            new: vec![truth[100]]
        }]
    );
    assert_eq!(apply(&draft, &changes), truth);
    assert_eq!(
        (report.substitutions, report.insertions, report.deletions),
        (1, 0, 0)
    );
    assert_eq!((report.reads, report.alignments), (20, 20));
}

#[test]
fn two_reads_of_one_name_next_to_each_other_are_two_reads() {
    // an interleaved file whose mates share the first word of their names: each primary line begins a read
    let mut draft = genome(300, 11);
    let copy = draft[20..80].to_vec();
    draft[200..260].copy_from_slice(&copy);
    let records = vec![
        rec("x", 0, 20, "60M", &draft[20..80]),
        rec("x", SECONDARY, 200, "60M", &[]),
        rec("x", 0, 100, "50M", &draft[100..150]),
    ];
    let (_, report, debug) = polish(&draft, records, Rules::default());
    assert_eq!((report.reads, report.alignments), (2, 3));
    // the first read has two places and gives each half a read of depth; the second is alone
    assert_eq!(row(&debug, 30)[3], "0.5");
    assert_eq!(row(&debug, 110)[3], "1.0");
}

#[test]
fn too_few_reads_leave_the_base_alone() {
    let (truth, draft) = truth_and_draft();
    let records = many("r", 4, 60, "60M", &truth[60..120]);
    let (changes, report, _) = polish(&draft, records, Rules::default());
    assert!(changes.is_empty());
    assert!(report.low_depth >= 60);
}

#[test]
fn a_vote_split_in_half_changes_nothing() {
    let (truth, draft) = truth_and_draft();
    let mut records = many("t", 10, 60, "60M", &truth[60..120]);
    records.extend(many("d", 10, 60, "60M", &draft[60..120]));
    let (changes, report, _) = polish(&draft, records, Rules::default());
    assert!(changes.is_empty());
    assert_eq!(report.multiple, 1);
}

#[test]
fn a_third_of_the_votes_is_too_close_to_call() {
    let (truth, draft) = truth_and_draft();
    let mut records = many("t", 6, 60, "60M", &truth[60..120]);
    records.extend(many("d", 14, 60, "60M", &draft[60..120]));
    let (changes, report, _) = polish(&draft, records, Rules::default());
    assert!(changes.is_empty());
    assert_eq!(report.too_close, 1);
}

#[test]
fn an_inserted_base_changes_the_base_before_it() {
    let truth = genome(200, 8);
    let mut draft = truth.clone();
    draft.remove(100);
    // the read is truth[60..120]: 40 bases, the one the draft lacks, and 19 more
    let records = many("r", 20, 60, "40M1I19M", &truth[60..120]);
    let (changes, report, _) = polish(&draft, records, Rules::default());
    assert_eq!(
        changes,
        vec![Change {
            pos: 99,
            new: vec![draft[99], truth[100]]
        }]
    );
    assert_eq!(apply(&draft, &changes), truth);
    assert_eq!(report.insertions, 1);
}

#[test]
fn a_base_the_reads_lack_is_taken_away() {
    let truth = genome(200, 9);
    let mut draft = truth.clone();
    draft.insert(100, b'A');
    let records = many("r", 20, 60, "40M1D19M", &truth[60..119]);
    let (changes, report, _) = polish(&draft, records, Rules::default());
    assert_eq!(
        changes,
        vec![Change {
            pos: 100,
            new: vec![]
        }]
    );
    assert_eq!(apply(&draft, &changes), truth);
    assert_eq!(report.deletions, 1);
}

#[test]
fn the_end_of_an_alignment_gives_no_vote_and_its_start_does() {
    let draft = b"ACGTTGCAAGCTTGACGATC".to_vec();
    let records = vec![rec("r", 0, 0, "20M", &draft)];
    let (_, _, debug) = polish(&draft, records, Rules::default());
    assert_eq!(row(&debug, 0)[3], "1.0");
    assert_eq!(row(&debug, 17)[3], "1.0");
    // the last base is a C and the one before a T: that one base and one more
    assert_eq!(row(&debug, 18)[3], "0.0");
    assert_eq!(row(&debug, 19)[3], "0.0");
}

/// A draft of a 60-base repeat (`R`) twice between unique stretches, and reads that are the repeat.
fn repeat() -> (Vec<u8>, Vec<u8>) {
    let u = genome(180, 21);
    let r = genome(60, 22);
    let mut draft = u[..40].to_vec();
    draft.extend(&r);
    draft.extend(&u[40..80]);
    draft.extend(&r);
    draft.extend(&u[80..120]);
    (draft, r)
}

fn repeat_reads(r: &[u8], n: usize) -> Vec<Record> {
    let mut records = Vec::new();
    for i in 0..n {
        let name = format!("r{i}");
        records.push(rec(&name, 0, 40, "60M", r));
        records.push(rec(&name, SECONDARY, 140, "60M", &[]));
    }
    records
}

#[test]
fn a_read_with_two_alignments_gives_half_the_depth_and_a_whole_vote_to_each() {
    let (draft, r) = repeat();
    let (_, report, debug) = polish(&draft, repeat_reads(&r, 10), Rules::default());
    for pos in [50, 150] {
        let f = row(&debug, pos);
        assert_eq!(f[3], "5.0", "depth at {pos}");
        assert_eq!(
            f[6],
            format!("{}x10", draft[pos] as char),
            "pileup at {pos}"
        );
    }
    assert_eq!((report.reads, report.alignments), (10, 20));
}

#[test]
fn careful_leaves_out_every_read_with_more_than_one_alignment() {
    let (draft, r) = repeat();
    let careful = Rules {
        careful: true,
        ..Rules::default()
    };
    let (_, report, debug) = polish(&draft, repeat_reads(&r, 10), careful);
    assert_eq!(row(&debug, 50)[3], "0.0");
    assert_eq!(report.careful_left_out, 20);
    assert_eq!(report.reads, 0);
}

#[test]
fn a_repeat_with_an_error_in_one_copy_is_put_right_by_reads_of_the_other() {
    let (mut draft, r) = repeat();
    let truth = draft.clone();
    draft[170] = other(draft[170]);
    // each read has a place on both copies, at the second one with one mismatch
    let (changes, report, _) = polish(&draft, repeat_reads(&r, 30), Rules::default());
    assert_eq!(apply(&draft, &changes), truth);
    assert_eq!(report.substitutions, 1);
}

#[test]
fn the_bases_of_a_secondary_line_come_from_the_primary_and_are_turned_round() {
    let u = genome(100, 31);
    let read = u[10..50].to_vec();
    // the draft holds the read's reverse complement from base 100
    let mut draft = u.clone();
    draft.extend(slice(&u, 10, 40, true));
    let mut records = Vec::new();
    for i in 0..8 {
        let name = format!("r{i}");
        records.push(rec(&name, 0, 10, "40M", &read));
        records.push(rec(&name, SECONDARY | REVERSE, 100, "40M", &[]));
    }
    let (changes, report, _) = polish(&draft, records, Rules::default());
    assert!(changes.is_empty());
    assert_eq!(report.not_end_to_end + report.too_many_errors, 0);
    assert_eq!(report.alignments, 16);
}

#[test]
fn a_read_with_no_bases_on_any_line_is_refused_and_sorting_is_the_advice() {
    let draft = genome(100, 5);
    let mut p = Pileup::new(&named(&draft), Rules::default()).unwrap();
    let e = p
        .add(vec![Ok(rec("r", SECONDARY, 10, "40M", &[]))].into_iter())
        .unwrap_err();
    assert!(
        e.contains("read r ") && e.contains("samtools sort -n"),
        "{e}"
    );
}

#[test]
fn two_mates_of_one_name_are_two_reads() {
    let draft = genome(100, 5);
    let mut p = Pileup::new(&named(&draft), Rules::default()).unwrap();
    let first = rec("m", 0x40, 10, "40M", &draft[10..50]);
    let second = rec("m", 0x80 | REVERSE, 20, "40M", &[]);
    assert!(p.add(vec![Ok(first), Ok(second)].into_iter()).is_err());
}

#[test]
fn an_alignment_to_a_contig_that_is_not_in_the_draft_is_an_error_that_names_it() {
    let draft = genome(100, 5);
    let mut p = Pileup::new(&named(&draft), Rules::default()).unwrap();
    let mut r = rec("r", 0, 10, "40M", &draft[10..50]);
    r.target = Some("plasmid".into());
    let e = p.add(vec![Ok(r)].into_iter()).unwrap_err();
    assert!(e.contains("plasmid"), "{e}");
}

#[test]
fn lines_the_filter_failed_unmapped_lines_and_unusable_alignments_are_counted_and_left_out() {
    let draft = genome(200, 5);
    let mut failed = rec("f", 0, 10, "40M", &draft[10..50]);
    failed.tags.push("ZP:Z:fail".into());
    let mut unmapped = rec("u", 4, 0, "*", &draft[10..50]);
    unmapped.target = None;
    let clipped = rec("c", 0, 10, "5S35M", &draft[10..50]);
    let mut wrong = draft[10..50].to_vec();
    for b in wrong.iter_mut().take(12) {
        *b = other(*b);
    }
    let many_errors = rec("e", 0, 10, "40M", &wrong);
    let good = rec("g", 0, 10, "40M", &draft[10..50]);
    let (_, report, debug) = polish(
        &draft,
        vec![failed, unmapped, clipped, many_errors, good],
        Rules::default(),
    );
    assert_eq!(report.lines, 5);
    assert_eq!(
        (
            report.filtered,
            report.unmapped,
            report.not_end_to_end,
            report.too_many_errors,
            report.reads
        ),
        (1, 1, 1, 1, 1)
    );
    assert_eq!(row(&debug, 20)[3], "1.0");
}

#[test]
fn the_debug_table_has_a_header_and_a_row_for_each_base_with_the_pileup_in_order() {
    let (truth, draft) = truth_and_draft();
    let records = many("r", 20, 60, "60M", &truth[60..120]);
    let (_, _, debug) = polish(&draft, records, Rules::default());
    let mut lines = debug.lines();
    assert_eq!(
        lines.next().unwrap(),
        "name\tpos\tbase\tdepth\tinvalid\tvalid\tpileup\tstatus\tnew_base"
    );
    assert_eq!(lines.count(), 200);
    let f = row(&debug, 100);
    let alt = truth[100] as char;
    assert_eq!(
        f,
        [
            "chr".to_string(),
            "100".into(),
            (draft[100] as char).to_string(),
            "20.0".into(),
            "4".into(),
            "10".into(),
            format!("{alt}x20"),
            "changed".into(),
            alt.to_string()
        ]
    );
    // a base with no reads has an empty pileup
    assert_eq!(row(&debug, 0)[6], "");
    assert_eq!(row(&debug, 0)[7], "low_depth");
}

#[test]
fn changes_are_made_in_the_case_of_the_base_they_replace_and_a_deletion_leaves_nothing() {
    let changes = [
        Change {
            pos: 2,
            new: b"T".to_vec(),
        },
        Change {
            pos: 4,
            new: vec![],
        },
        Change {
            pos: 6,
            new: b"GA".to_vec(),
        },
    ];
    assert_eq!(apply(b"acgtacgtac", &changes), b"acttcgatac");
    assert_eq!(apply(b"ACGTACGTAC", &changes[..1]), b"ACTTACGTAC");
}

#[test]
fn two_contigs_with_one_name_are_refused() {
    let both = vec![
        ("a one".to_string(), b"ACGT".to_vec()),
        ("a two".to_string(), b"ACGT".to_vec()),
    ];
    assert!(Pileup::new(&both, Rules::default()).is_err());
}
