use super::super::read::{self, Filters};
use super::super::stats;
use super::*;

fn asm(text: &str) -> Assembly {
    read::parse(text, &Filters::default()).unwrap()
}

fn out(a: &Assembly, format: Format) -> String {
    write(a, format, Layout::default()).unwrap()
}

const TWO: &str = ">s1 first\nACGTACGTNNNNNacgt\n>s2\nGGCC\n";
/// Gaps at both ends, and next to each other nothing.
const ENDS: &str = ">t\nNNACGTNNNACNNNN\n>u\nNACGTN\n";

#[test]
fn fasta_comes_back_as_it_went_in() {
    assert_eq!(out(&asm(TWO), Format::Fasta), TWO);
    let wrapped = write(
        &asm(TWO),
        Format::Fasta,
        Layout {
            line: 4,
            sequences: true,
        },
    )
    .unwrap();
    assert_eq!(wrapped, ">s1 first\nACGT\nACGT\nNNNN\nNacg\nt\n>s2\nGGCC\n");
}

#[test]
fn fastq_has_the_lowest_quality_where_there_is_none() {
    assert_eq!(
        out(&asm(">s\nACNGT\n"), Format::Fastq),
        "@s\nACNGT\n+\n!!!!!\n"
    );
    let a = asm("@r c\nACNNGT\n+\nABCDEF\n");
    assert_eq!(out(&a, Format::Fastq), "@r c\nACNNGT\n+\nAB!!EF\n");
}

#[test]
fn the_qualities_turn_with_the_bases() {
    let a = asm("S\tx\tAACG\tQL:Z:ABCD\nS\ty\tTT\nL\tx\t-\ty\t+\t1M\nP\tp\tx-,y+\t*\n");
    assert_eq!(out(&a, Format::Fastq), "@p\nCGTTT\n+\nDCBA!\n");
}

#[test]
fn gfa_from_fasta_has_segments_jumps_and_paths() {
    assert_eq!(
        out(&asm(TWO), Format::Gfa),
        "H\tVN:Z:1.2\nS\ts1.1\tACGTACGT\nS\ts1.3\tacgt\nS\ts2.1\tGGCC\n\
         J\ts1.1\t+\ts1.3\t+\t5\nP\ts1\ts1.1+;s1.3+\t*\tCM:Z:first\nP\ts2\ts2.1+\t*\n"
    );
    assert_eq!(
        out(&asm(TWO), Format::Gfa2),
        "H\tVN:Z:2.0\nS\ts1.1\t8\tACGTACGT\nS\ts1.3\t4\tacgt\nS\ts2.1\t4\tGGCC\n\
         G\tgap1\ts1.1+\ts1.3+\t5\t*\nO\ts1\ts1.1+ gap1+ s1.3+\tCM:Z:first\nO\ts2\ts2.1+\n"
    );
}

#[test]
fn through_either_gfa_the_sequences_and_numbers_stay() {
    for text in [TWO, ENDS] {
        let a = asm(text);
        for format in [Format::Gfa, Format::Gfa2] {
            let b = asm(&out(&a, format));
            assert_eq!(out(&b, Format::Fasta), text, "{format:?}");
            assert_eq!(
                stats::summary(&b, None, false),
                stats::summary(&a, None, false),
                "{format:?}"
            );
        }
    }
}

#[test]
fn a_graph_keeps_its_links_overlaps_and_tags() {
    let gfa = "H\tVN:Z:1.2\nS\tx\tACGTAC\tdp:f:3\nS\ty\tACGGGG\nS\tz\t*\tLN:i:5\n\
               L\tx\t+\ty\t+\t2M\tRC:i:9\nJ\ty\t+\tz\t+\t7\nP\tp\tx+,y+\t2M\n";
    assert_eq!(out(&asm(gfa), Format::Gfa), gfa);
    // z has no bases: FASTA cannot hold it
    let a = asm(gfa);
    assert!(write(&a, Format::Fasta, Layout::default())
        .unwrap_err()
        .contains("'z' has no bases"));
    let two = out(&a, Format::Gfa2);
    assert!(
        two.contains("E\t*\tx+\ty+\t4\t6$\t0\t2\t2M\tRC:i:9\n"),
        "{two}"
    );
    let b = asm(&two);
    assert_eq!(
        (b.links[0].from, b.links[0].to, b.links[0].cigar.as_str()),
        (0, 1, "2M")
    );
}

#[test]
fn a_link_read_backwards_has_its_stretch_at_the_other_end() {
    let a = asm("S\tx\tACGTAC\nS\ty\tCCCCGT\nL\tx\t-\ty\t-\t2M\n");
    let two = out(&a, Format::Gfa2);
    assert!(two.contains("E\t*\tx-\ty-\t0\t2\t4\t6$\t2M\n"), "{two}");
    let back = asm(&two);
    assert_eq!((back.links[0].from_rev, back.links[0].to_rev), (true, true));
}

#[test]
fn a_piece_of_a_segment_is_written_as_a_segment_of_its_own() {
    let mut a = asm(">s\nAAACCCGGG\n");
    super::super::edit::instructions(&mut a, "MASK s 3 6 2").unwrap();
    let gfa = out(&a, Format::Gfa);
    assert!(gfa.contains("S\ts.1:0-3\tAAA\n"), "{gfa}");
    assert!(gfa.contains("S\ts.1:6-9\tGGG\n"), "{gfa}");
    // the whole of it is not written beside its parts
    assert!(!gfa.contains("S\ts.1\t"), "{gfa}");
    assert_eq!(out(&asm(&gfa), Format::Fasta), ">s\nAAANNGGG\n");
}

#[test]
fn gfa_without_bases_says_the_length() {
    let bare = write(
        &asm(">s\nACGT\n"),
        Format::Gfa,
        Layout {
            line: 0,
            sequences: false,
        },
    )
    .unwrap();
    assert!(bare.contains("S\ts.1\t*\tLN:i:4\n"), "{bare}");
}

#[test]
fn a_path_of_gaps_alone_cannot_be_gfa() {
    assert!(write(&asm(">n\nNNN\n"), Format::Gfa, Layout::default())
        .unwrap_err()
        .contains("no segment"));
}

#[test]
fn two_segments_side_by_side_get_a_link() {
    let mut a = asm(">s\nAAACCC\n");
    super::super::edit::instructions(&mut a, "CLEAVE s.1 3 l r").unwrap();
    assert!(out(&a, Format::Gfa).contains("L\tl\t+\tr\t+\t0M\n"));
}

#[test]
fn a_format_is_known_by_its_names() {
    assert_eq!(Format::named("fa"), Some(Format::Fasta));
    assert_eq!(Format::named("fq"), Some(Format::Fastq));
    assert_eq!(Format::named("gfa1"), Some(Format::Gfa));
    assert_eq!(Format::named("gfa2"), Some(Format::Gfa2));
    assert_eq!(Format::named("bam"), None);
}

/// Reads `text`, writes it as `format` and reads that again; the FASTA before and after.
fn through(text: &str, format: Format) -> (String, String) {
    let a = asm(text);
    let there = asm(&out(&a, format));
    (out(&a, Format::Fasta), out(&there, Format::Fasta))
}

#[test]
fn the_overlaps_of_a_path_survive_either_gfa() {
    for links in ["L\ta\t+\tb\t+\t*\n", "", "L\ta\t+\tb\t+\t1M\n"] {
        let text = format!("S\ta\tACGTACGT\nS\tb\tACGTAAAA\n{links}P\tp\ta+,b+\t4M\n");
        for format in [Format::Gfa, Format::Gfa2] {
            let (before, after) = through(&text, format);
            assert_eq!(before, ">p\nACGTACGTAAAA\n", "{links}");
            assert_eq!(after, before, "{links} {format:?}");
        }
    }
}

#[test]
fn jumps_keep_their_places_beside_other_jumps_of_the_same_ends() {
    // the J line of 50 is left in the graph; the path takes the one of 10
    let one = "S\ta\tACGT\nS\tb\tGGCC\nJ\ta\t+\tb\t+\t10\nJ\ta\t+\tb\t+\t50\nP\tp\ta+;b+\t*\n";
    // two joins of the same ends in one path take one each
    let two = "S\ta\tACGT\nS\tb\tGGCC\nJ\ta\t+\tb\t+\t3\nJ\tb\t+\ta\t+\t1\nJ\ta\t+\tb\t+\t5\nP\tp\ta+;b+;a+;b+\t*\n";
    assert_eq!(
        out(&asm(two), Format::Fasta),
        ">p\nACGTNNNGGCCNACGTNNNNNGGCC\n"
    );
    // a gap at the start of a path and a jump of the segment to itself inside it
    let ends = "S\ts\tACGT\nJ\ts\t+\ts\t+\t2\nJ\ts\t+\ts\t+\t6\nP\tp\ts+;s+\t*\n";
    for text in [one, two, ends] {
        for format in [Format::Gfa, Format::Gfa2] {
            let (before, after) = through(text, format);
            assert_eq!(after, before, "{text} {format:?}");
        }
    }
}

#[test]
fn an_overlap_with_an_insertion_covers_more_of_one_segment_than_of_the_other() {
    let text = "S\ta\tAAAACCCCGGGG\nS\tb\tCCCCTGGGGTTT\nL\ta\t+\tb\t+\t4M1I3M\n";
    let two = out(&asm(text), Format::Gfa2);
    // 7 bases of a, 8 of b
    assert!(
        two.contains("E\t*\ta+\tb+\t5\t12$\t0\t8\t4M1I3M\n"),
        "{two}"
    );
    assert_eq!(asm(&two).links, asm(text).links);
}

#[test]
fn gfa2_keeps_qualities_and_the_tags_of_links() {
    let (before, _) = through("@r\nACGT\n+\nABCD\n", Format::Gfa2);
    assert_eq!(before, ">r\nACGT\n");
    let there = asm(&out(&asm("@r\nACGT\n+\nABCD\n"), Format::Gfa2));
    assert_eq!(out(&there, Format::Fastq), "@r\nACGT\n+\nABCD\n");
    let linked = asm("S\ta\tACGT\nS\tb\tGGCC\nL\ta\t+\tb\t+\t0M\tRC:i:7\n");
    assert_eq!(asm(&out(&linked, Format::Gfa2)).links[0].tags, ["RC:i:7"]);
}

#[test]
fn the_names_gfa2_makes_up_are_not_those_of_the_file() {
    let text = "S\tgap1\tAAAA\nS\te1\tGGCC\nS\tc\tTTTT\nL\te1\t+\tc\t+\t*\nJ\te1\t+\tc\t+\t10\nP\tq\tgap1+\t*\nP\tp\te1+;c+\t*\nP\to\te1+,c+\t2M\n";
    let (before, after) = through(text, Format::Gfa2);
    assert!(before.starts_with(">q\nAAAA\n>p\nGGCCNNNNNNNNNNTTTT\n>o\nGGCCTT\n"));
    assert_eq!(after, before);
}

fn both_gfas(a: &Assembly) -> Vec<Assembly> {
    [Format::Gfa, Format::Gfa2]
        .into_iter()
        .map(|f| asm(&out(a, f)))
        .collect()
}

#[test]
fn a_path_without_overlap_stays_so_beside_a_link_that_has_one() {
    let a = asm("S\ta\tACGTACGT\nS\tb\tACGTAAAA\nL\ta\t+\tb\t+\t4M\nP\tp\ta+,b+\t0M\n");
    let whole = ">p\nACGTACGTACGTAAAA\n";
    assert_eq!(out(&a, Format::Fasta), whole);
    assert!(out(&a, Format::Gfa).contains("P\tp\ta+,b+\t0M"));
    for back in both_gfas(&a) {
        assert_eq!(out(&back, Format::Fasta), whole);
    }
}

#[test]
fn a_gap_at_the_end_of_a_path_stays_with_it_whatever_the_order() {
    let mut a = asm(
        "S\ta\tACGT\nS\tb\tGGCC\nL\ta\t+\tb\t+\t0M\nJ\ta\t+\ta\t+\t5\nP\tz\ta+\t*\nP\ty\ta+,b+\t*\n",
    );
    assert_eq!(out(&a, Format::Fasta), ">z\nNNNNNACGT\n>y\nACGTGGCC\n");
    super::super::edit::sort(&mut a, &super::super::edit::Order::Ascending);
    let sorted = ">y\nACGTGGCC\n>z\nNNNNNACGT\n";
    assert_eq!(out(&a, Format::Fasta), sorted);
    for back in both_gfas(&a) {
        assert_eq!(out(&back, Format::Fasta), sorted);
    }
}

#[test]
fn names_with_the_separators_of_a_path_line_come_back() {
    let text = ">a;size=3\nACGT\n>x,y\nACGTNNACGT\n";
    let a = asm(text);
    for back in both_gfas(&a) {
        assert_eq!(out(&back, Format::Fasta), text);
    }
}

#[test]
fn what_is_linked_to_a_segment_written_in_parts_goes_to_the_part_with_that_end() {
    let mut a =
        asm("S\tx\tAAACCCGGG\nS\ty\tTTTT\nL\tx\t+\ty\t+\t0M\nL\ty\t+\tx\t+\t0M\nP\tp\tx+,y+\t*\n");
    super::super::edit::instructions(&mut a, "MASK p 3 6 2").unwrap();
    let wanted = ">p\nAAANNGGGTTTT\n";
    assert_eq!(out(&a, Format::Fasta), wanted);
    let gfa = out(&a, Format::Gfa);
    assert!(!gfa.contains("S\tx\t"), "{gfa}");
    assert!(gfa.contains("L\tx:6-9\t+\ty\t+\t0M"), "{gfa}");
    assert!(gfa.contains("L\ty\t+\tx:0-3\t+\t0M"), "{gfa}");
    for back in both_gfas(&a) {
        assert_eq!(out(&back, Format::Fasta), wanted);
    }
}

#[test]
fn two_gaps_with_nothing_between_are_written_as_one_of_their_sum() {
    let mut a = asm(">b\nGGGGNNTTTT\n");
    super::super::edit::instructions(&mut a, "MASK b 2 4").unwrap();
    let wanted = ">b\nGGNNNNTTTT\n";
    assert_eq!(out(&a, Format::Fasta), wanted);
    for back in both_gfas(&a) {
        assert_eq!(out(&back, Format::Fasta), wanted);
    }
}

#[test]
fn a_link_to_a_part_shorter_than_its_overlap_is_left_out() {
    let mut a = asm("S\tx\tAAACCCGGG\nS\ty\tTTTTAAAC\nL\ty\t+\tx\t+\t4M\nP\tp\tx+\t*\n");
    super::super::edit::instructions(&mut a, "MASK p 3 6 2").unwrap();
    let gfa = out(&a, Format::Gfa);
    assert!(!gfa.contains("L\ty\t"), "{gfa}");
    // one that fits the part is moved to it
    let mut a = asm("S\tx\tAAACCCGGG\nS\ty\tTTTTAAA\nL\ty\t+\tx\t+\t3M\nP\tp\tx+\t*\n");
    super::super::edit::instructions(&mut a, "MASK p 3 6 2").unwrap();
    let gfa = out(&a, Format::Gfa);
    assert!(gfa.contains("L\ty\t+\tx:0-3\t+\t3M"), "{gfa}");
}

#[test]
fn a_name_that_would_end_early_in_a_path_line_is_refused_for_gfa_1_only() {
    let a = asm(">a-,b\nACGT\n");
    let said = write(&a, Format::Gfa, Layout::default()).unwrap_err();
    assert!(said.contains("GFA 2"), "{said}");
    assert_eq!(
        out(&asm(&out(&a, Format::Gfa2)), Format::Fasta),
        ">a-,b\nACGT\n"
    );
}

#[test]
fn a_gap_from_a_segment_to_itself_that_no_path_takes_stays_no_path_s() {
    let a = asm("H\tVN:Z:2.0\nS\ta\t4\tACGT\nG\tg1\ta+\ta+\t5\t*\nO\tz\ta+\n");
    assert_eq!(out(&a, Format::Fasta), ">z\nACGT\n");
    let back = asm(&out(&a, Format::Gfa));
    assert_eq!(out(&back, Format::Fasta), ">z\nACGT\n");
    assert_eq!(back.jumps.len(), 1);
}

#[test]
fn a_gap_inside_a_path_from_a_segment_to_itself_is_not_another_s_end_gap() {
    for joint in ["s+ g1+ s+", "s+ g1+ s-"] {
        let text =
            format!("H\tVN:Z:2.0\nS\ts\t4\tACGT\nG\tg1\ts+\ts+\t3\t*\nO\tp\ts+\nO\tq\t{joint}\n");
        let a = asm(&text);
        let before = out(&a, Format::Fasta);
        for format in [Format::Gfa, Format::Gfa2] {
            let back = asm(&out(&a, format));
            assert_eq!(out(&back, Format::Fasta), before, "{joint} {format:?}");
        }
    }
}

#[test]
fn a_path_may_be_named_with_a_star_without_taking_a_gap_that_is_no_path_s() {
    let a = asm("S\ta\tACGT\nJ\ta\t+\ta\t+\t5\tnp:i:1\nP\t*\ta+\t*\n");
    assert_eq!(out(&a, Format::Fasta), ">*\nACGT\n");
    assert_eq!(a.jumps.len(), 1);
}

#[test]
fn a_part_never_takes_a_name_that_something_has() {
    let mut a = asm("S\tx\tAAACCCGGG\nS\tx:0-3\tTTT\nP\tp\tx+\t*\nP\tq\tx:0-3+\t*\n");
    super::super::edit::instructions(&mut a, "MASK p 3 6 2").unwrap();
    let before = out(&a, Format::Fasta);
    assert_eq!(before, ">p\nAAANNGGG\n>q\nTTT\n");
    for format in [Format::Gfa, Format::Gfa2] {
        let back = asm(&out(&a, format));
        assert_eq!(out(&back, Format::Fasta), before, "{format:?}");
    }
}

#[test]
fn a_tab_in_a_comment_becomes_a_blank_in_a_graph() {
    let a = asm(">r a\tb\nACGT\n");
    for format in [Format::Gfa, Format::Gfa2] {
        let back = asm(&out(&a, format));
        assert_eq!(out(&back, Format::Fasta), ">r a b\nACGT\n", "{format:?}");
    }
}

#[test]
fn a_path_whose_name_ends_in_a_blank_keeps_its_gaps() {
    let a = asm("S\tA\tACGT\nJ\tA\t+\tA\t+\t5\nP\tP1 \tA+;A+\t*\n");
    let before = out(&a, Format::Fasta);
    assert_eq!(before, ">P1 \nACGTNNNNNACGT\n");
    assert_eq!(out(&asm(&out(&a, Format::Gfa)), Format::Fasta), before);
}

#[test]
fn a_link_from_the_far_end_of_a_masked_segment_goes_to_the_part_that_has_it() {
    let mut a = asm("S\tx\tAAACCCGGG\nS\ty\tGGGTTTT\nL\tx\t+\ty\t+\t3M\nP\tp\tx+\t*\n");
    super::super::edit::instructions(&mut a, "MASK p 3 6 2").unwrap();
    let gfa = out(&a, Format::Gfa);
    assert!(gfa.contains("L\tx:6-9\t+\ty\t+\t3M"), "{gfa}");
}
