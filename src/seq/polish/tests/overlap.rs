//! PAF, SAM and MHAP: what each gives, and what each is refused for.

use crate::seq::polish::overlap::{parse, spans, Name, Overlap};

fn text(s: &str) -> Name {
    Name::Text(s.to_string())
}

/// A CIGAR that runs over the 80 bases of the read and the 85 of the target that `paf` says.
const CG: &str = "cg:Z:40M5D40M";

fn paf(rest: &str) -> String {
    format!("r1\t100\t10\t90\t+\tctg\t1000\t200\t285\t70\t85\t60\t{rest}\n")
}

#[test]
fn a_paf_line_with_its_cigar_gives_the_places_the_strand_and_the_runs() {
    let got =
        parse("r1\t100\t10\t90\t+\tctg\t1000\t200\t283\t70\t83\t60\ttp:A:P\tcg:Z:30M2I20M5D28M\n")
            .unwrap();
    assert_eq!(got.len(), 1);
    let o = &got[0];
    assert_eq!(
        (o.query.clone(), o.target.clone()),
        (text("r1"), text("ctg"))
    );
    assert!(!o.rev && !o.secondary);
    assert_eq!(
        (o.q_len, o.q, o.t_len, o.t),
        (100, (10, 90), Some(1000), (200, 283))
    );
    assert_eq!(
        o.cigar,
        Some(vec![('M', 30), ('I', 2), ('M', 20), ('D', 5), ('M', 28)])
    );
    assert_eq!(o.q_begin(), 10);
}

#[test]
fn a_paf_line_without_a_cigar_has_none_and_a_secondary_one_says_so() {
    let got = parse(&paf("tp:A:S\tcm:i:12")).unwrap();
    assert_eq!(got[0].cigar, None);
    assert!(got[0].secondary);
}

#[test]
fn on_the_other_strand_the_aligned_part_begins_at_the_far_end() {
    let line = "r1\t100\t10\t90\t-\tctg\t1000\t200\t280\t70\t80\t60\tcg:Z:80M\n";
    let o = &parse(line).unwrap()[0];
    assert!(o.rev);
    assert_eq!(o.q_begin(), 10, "100 - 90");
    let line = "r1\t100\t0\t60\t-\tctg\t1000\t200\t260\t70\t60\t60\tcg:Z:60M\n";
    assert_eq!(parse(line).unwrap()[0].q_begin(), 40);
}

#[test]
fn a_paf_line_that_cannot_be_is_refused_with_its_line_number() {
    let bad = |line: &str| parse(&format!("{}{line}\n", paf(CG))).unwrap_err();
    // end past the read
    assert!(bad("r2\t100\t10\t120\t+\tctg\t1000\t0\t110\t5\t110\t60").contains("Line 2"));
    // end before start
    assert!(bad("r2\t100\t50\t40\t+\tctg\t1000\t0\t10\t5\t10\t60").contains("Line 2"));
    // end past the target
    assert!(bad("r2\t100\t0\t50\t+\tctg\t1000\t990\t1040\t5\t50\t60").contains("Line 2"));
    // not a number
    assert!(bad("r2\tx\t0\t50\t+\tctg\t1000\t0\t50\t5\t50\t60").contains("Line 2"));
    // a CIGAR that runs over more than the columns say
    let e = bad("r2\t100\t0\t50\t+\tctg\t1000\t0\t50\t5\t50\t60\tcg:Z:60M");
    assert!(e.contains("Line 2") && e.contains("CIGAR"), "{e}");
    // a CIGAR that is not one
    assert!(bad("r2\t100\t0\t50\t+\tctg\t1000\t0\t50\t5\t50\t60\tcg:Z:50Q").contains("Line 2"));
}

#[test]
fn a_cigar_that_stops_short_of_the_columns_is_believed_from_its_start_on_either_strand() {
    // the columns say 80 bases of the read and 85 of the target; the CIGAR runs over 65 and 70 (15 short of the end, as the mapper's does)
    let short = |strand: char| {
        format!("r1\t100\t10\t90\t{strand}\tctg\t1000\t200\t285\t70\t85\t60\tcg:Z:25M5D40M\n")
    };
    let fwd = &parse(&short('+')).unwrap()[0];
    assert_eq!((fwd.q, fwd.t, fwd.q_begin()), ((10, 75), (200, 270), 10));
    // turned over, the start as it lies is 100 - 90 = 10 from the near end; the end that is cut is the far one as written
    let rev = &parse(&short('-')).unwrap()[0];
    assert_eq!((rev.q, rev.t, rev.q_begin()), ((25, 90), (200, 270), 10));
}

#[test]
fn what_is_in_no_format_or_in_no_line_is_refused() {
    assert!(parse("").unwrap_err().contains("no overlaps"));
    assert!(parse("\n\n").unwrap_err().contains("no overlaps"));
    assert!(parse("hello there\n")
        .unwrap_err()
        .contains("PAF, SAM or MHAP"));
    assert!(parse("a\tb\tc\n").unwrap_err().contains("PAF, SAM or MHAP"));
}

#[test]
fn blank_lines_and_windows_line_ends_are_no_trouble() {
    let two = format!("\r\n{}\n{}\r\n", paf(CG).trim_end(), paf(CG).trim_end());
    assert_eq!(parse(&two).unwrap().len(), 2);
}

#[test]
fn spans_count_what_a_cigar_runs_over_on_the_read_and_on_the_target() {
    let cigar = vec![('M', 10), ('I', 2), ('D', 3), ('=', 4), ('X', 1), ('N', 5)];
    assert_eq!(spans(&cigar), (17, 23));
}

fn sam_text() -> String {
    let n = |k: usize| "N".repeat(k);
    format!(
        "@HD\tVN:1.6\n@SQ\tSN:ctg\tLN:1000\n\
         fwd\t0\tctg\t101\t60\t5S50M2I30M3S\t*\t0\t0\t{}\t*\n\
         rev\t16\tctg\t201\t60\t4H10S40M\t*\t0\t0\t{}\t*\n\
         lost\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\t*\n\
         second\t256\tctg\t301\t3\t20M\t*\t0\t0\t{}\t*\n",
        n(90),
        n(50),
        n(20)
    )
}

fn sam() -> Vec<Overlap> {
    parse(&sam_text()).unwrap()
}

#[test]
fn a_sam_line_gives_the_read_length_with_its_clips_the_part_aligned_and_the_places_on_the_target() {
    let all = sam();
    // the unmapped read is not an overlap
    assert_eq!(all.len(), 3);
    let o = &all[0];
    assert_eq!(o.query, text("fwd"));
    assert_eq!(o.target, text("ctg"));
    assert!(!o.rev);
    // 5 + 50 + 2 + 30 + 3 = 90 bases on the read, of which 5 to 87 are aligned
    assert_eq!((o.q_len, o.q), (90, (5, 87)));
    // the position counts from 1; 50 + 30 target bases
    assert_eq!((o.t, o.t_len), ((100, 180), Some(1000)));
    // the clips are not part of the CIGAR that is kept
    assert_eq!(o.cigar, Some(vec![('M', 50), ('I', 2), ('M', 30)]));
}

#[test]
fn a_sam_line_on_the_reverse_strand_has_its_part_counted_from_the_other_end_and_hard_clips_count_to_the_length(
) {
    let o = &sam()[1];
    assert!(o.rev);
    // 4H + 10S + 40M: 54 bases, aligned 14..54 as it lies, so 0..40 as written
    assert_eq!((o.q_len, o.q), (54, (0, 40)));
    assert_eq!(o.q_begin(), 14);
    assert_eq!(o.t, (200, 240));
}

#[test]
fn a_secondary_sam_line_says_so() {
    assert!(sam()[2].secondary);
    assert!(!sam()[0].secondary);
}

#[test]
fn a_sam_line_that_cannot_be_is_refused() {
    assert!(parse("@SQ\tSN:ctg\tLN:10\nr\t0\tctg\t1\t60\t4M\t*\t0\t0\tACGT\n").is_err());
    assert!(parse("@SQ\tSN:ctg\tLN:10\nr\t0\tother\t1\t60\t4M\t*\t0\t0\tACGT\t*\n").is_err());
    assert!(parse("@SQ\tSN:ctg\tLN:10\nr\t0\tctg\t1\t60\t4Q\t*\t0\t0\tACGT\t*\n").is_err());
}

#[test]
fn a_sam_with_no_header_has_no_target_length() {
    let o = &parse("r\t0\tctg\t11\t60\t4M\t*\t0\t0\tACGT\t*\n").unwrap()[0];
    assert_eq!(o.t_len, None);
    assert_eq!(o.t, (10, 14));
}

#[test]
fn an_mhap_line_gives_numbers_for_names_and_a_strand_from_the_two_flags() {
    let same = parse("1 2 0.12 30 0 10 90 100 0 200 280 1000\n").unwrap();
    let o = &same[0];
    assert_eq!(
        (o.query.clone(), o.target.clone()),
        (Name::Number(1), Name::Number(2))
    );
    assert!(!o.rev);
    assert_eq!(
        (o.q_len, o.q, o.t_len, o.t, o.cigar.clone()),
        (100, (10, 90), Some(1000), (200, 280), None)
    );
    // with tabs, which a SAM line has too: the sixth column is no CIGAR
    let other = parse("1\t2\t0.12\t30\t0\t10\t90\t100\t1\t200\t280\t1000\n").unwrap();
    assert!(other[0].rev);
    let both = parse("1 2 0.12 30 1 10 90 100 1 200 280 1000\n").unwrap();
    assert!(!both[0].rev);
}

#[test]
fn an_mhap_name_that_is_not_a_number_is_a_name() {
    let o = &parse("readA ctgB 0.1 30 0 0 50 100 0 0 50 100\n").unwrap()[0];
    assert_eq!(
        (o.query.clone(), o.target.clone()),
        (text("readA"), text("ctgB"))
    );
}

#[test]
fn an_mhap_line_that_cannot_be_is_refused() {
    assert!(parse("1 2 0.12 30 0 90 10 100 0 200 280 1000\n").is_err());
    assert!(parse("1 2 0.12 30 0 10 190 100 0 200 280 1000\n").is_err());
    assert!(parse("1 2 0.12 30 0 10 90 100 2 200 280 1000\n").is_err());
    assert!(parse("1 2 0.12 30 0 10 90 100 0 200 280 x\n").is_err());
}
