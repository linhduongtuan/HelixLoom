//! The files of reads and targets: what is a name, what is a base, and what is refused.

use crate::seq::polish::seqs::{load, parse};
use crate::seq::polish::tests::sim::{gzip, Folder};

#[test]
fn fasta_is_read_by_the_first_word_of_the_header_with_capitals_and_lines_joined() {
    let got = parse(">a first read\nacgt\nAC\n>d\nGG\n").unwrap();
    assert_eq!(got.seqs.len(), 2);
    assert_eq!(
        (got.seqs[0].name.as_str(), &got.seqs[0].bases[..]),
        ("a", &b"ACGTAC"[..])
    );
    assert_eq!(got.seqs[0].qual, None);
    assert_eq!(
        (got.seqs[1].name.as_str(), &got.seqs[1].bases[..]),
        ("d", &b"GG"[..])
    );
    assert_eq!(got.empty, 0);
}

#[test]
fn fastq_gives_phred_scores_and_the_first_word_of_the_header() {
    let got = parse("@r1 runid=3\nACGT\n+\nI5!#\n").unwrap();
    assert_eq!(got.seqs[0].name, "r1");
    assert_eq!(got.seqs[0].qual, Some(vec![40, 20, 0, 2]));
}

#[test]
fn a_byte_order_mark_blank_lines_before_and_windows_line_ends_are_no_trouble() {
    let got = parse("\u{feff}\n\n>a\r\nAC\r\nGT\r\n").unwrap();
    assert_eq!(got.seqs[0].bases, b"ACGT");
    let got = parse("@a\r\nACGT\r\n+\r\nIIII\r\n").unwrap();
    assert_eq!(got.seqs[0].bases, b"ACGT");
}

#[test]
fn a_file_packed_with_gzip_is_read_as_it_is() {
    let folder = Folder::new("seqs-gz");
    let path = folder.put("t.fa.gz", gzip(">a\nACGT\n"));
    assert_eq!(load(&path).unwrap().seqs[0].bases, b"ACGT");
    let missing = folder.path("none.fa");
    assert!(load(&missing).unwrap_err().contains("Could not read"));
}

#[test]
fn nothing_there_or_not_a_sequence_file_is_refused_in_words() {
    assert!(parse("").unwrap_err().contains("empty"));
    assert!(parse("  \n\n").unwrap_err().contains("empty"));
    assert!(parse("ACGT\n")
        .unwrap_err()
        .contains("neither FASTA nor FASTQ"));
    assert!(parse(">only a header\n").unwrap_err().contains("no base"));
}

#[test]
fn two_sequences_with_one_name_are_refused_and_the_name_is_said() {
    assert!(parse(">x\nAC\n>y\nGG\n>x one more\nTT\n")
        .unwrap_err()
        .contains("called x"));
    assert!(parse("@x\nA\n+\nI\n@x\nC\n+\nI\n")
        .unwrap_err()
        .contains("called x"));
}

#[test]
fn a_character_that_is_not_a_letter_is_refused_with_its_line() {
    let e = parse(">a\nACGT\nAC1T\n").unwrap_err();
    assert!(e.contains("Line 3") && e.contains("'1'"), "{e}");
    assert!(parse(">a\nAC GT\n").unwrap_err().contains("not a letter"));
    assert!(parse("@a\nAC-T\n+\nIIII\n")
        .unwrap_err()
        .contains("not a letter"));
    assert!(parse(">\nACGT\n").unwrap_err().contains("no name"));
}

#[test]
fn a_fastq_cut_short_or_with_unequal_lengths_is_refused() {
    assert!(parse("@a\nACGT\n+\nIIII\n@b\nAC\n")
        .unwrap_err()
        .contains("cut short"));
    assert!(parse("@a\nACGT\n+\nIII\n")
        .unwrap_err()
        .contains("differ in length"));
    assert!(parse("@a\nACGT\n+\nII I\n").is_err());
}

#[test]
fn records_with_no_base_are_left_out_and_counted() {
    let got = parse(">a\n>b\nAC\n>c\n").unwrap();
    assert_eq!(got.seqs.len(), 1);
    assert_eq!(got.seqs[0].name, "b");
    assert_eq!(got.empty, 2);
}

#[test]
fn letters_that_are_not_acgt_are_kept_as_they_are() {
    assert_eq!(parse(">a\nACNRT\n").unwrap().seqs[0].bases, b"ACNRT");
}
