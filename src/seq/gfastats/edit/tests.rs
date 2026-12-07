use super::super::read::{self, Filters};
use super::super::write::{write, Format, Layout};
use super::*;

fn asm(text: &str) -> Assembly {
    read::parse(text, &Filters::default()).unwrap()
}

const TWO: &str = ">a\nAAAACCCC\n>b\nGGGGNNTTTT\n";

/// The assembly as `name=sequence` for each record that would be written.
fn written(a: &Assembly) -> Vec<String> {
    let fasta = write(a, Format::Fasta, Layout::default()).unwrap();
    let lines: Vec<&str> = fasta.lines().collect();
    lines
        .chunks(2)
        .map(|c| format!("{}={}", &c[0][1..], c[1]))
        .collect()
}

fn after(instruction: &str) -> Vec<String> {
    let mut a = asm(TWO);
    instructions(&mut a, instruction).unwrap();
    written(&a)
}

fn refused(instruction: &str) -> String {
    instructions(&mut asm(TWO), instruction).unwrap_err()
}

#[test]
fn join_uses_up_paths_given_whole_and_keeps_those_given_in_part() {
    assert_eq!(after("JOIN a+ b- 3 g new"), ["new=AAAACCCCNNNAAAANNCCCC"]);
    assert_eq!(
        after("join\ta(1:4)+\tb(1:4)+\t0\tg\tn"),
        ["a=AAAACCCC", "b=GGGGNNTTTT", "n=AAAAGGGG"]
    );
    // a range over the gap, read backwards
    assert_eq!(
        after("JOIN b(3:8)- a(1:1)+ 1 g n"),
        ["a=AAAACCCC", "b=GGGGNNTTTT", "n=AANNCCNA"]
    );
    // a name that the join itself frees may be taken again
    assert_eq!(after("JOIN a+ b+ 0 g a"), ["a=AAAACCCCGGGGNNTTTT"]);
    assert!(refused("JOIN a(1:4)+ b+ 0 g a").contains("already named 'a'"));
    assert!(refused("JOIN a(0:4)+ b+ 0 g n").contains("has no 0:4"));
    assert!(refused("JOIN a(1:9)+ b+ 0 g n").contains("has no 1:9"));
    assert!(refused("JOIN a b+ 0 g n").contains("+ or -"));
}

#[test]
fn split_drops_the_gap_between_two_contigs() {
    assert_eq!(
        after("SPLIT b.1 b.3 left right"),
        ["a=AAAACCCC", "left=GGGG", "right=TTTT"]
    );
    assert!(refused("SPLIT b.3 b.1 l r").contains("right after"));
    assert!(refused("SPLIT b.1 b.3 a r").contains("already named"));
    assert!(refused("SPLIT b.1 b.3 x x").contains("two names"));
}

#[test]
fn excise_makes_the_segment_and_the_gaps_beside_it_one_gap() {
    let mut a = asm(TWO);
    instructions(&mut a, "EXCISE b.1 7 g").unwrap();
    assert_eq!(written(&a)[1], "b=NNNNNNNTTTT");
    // the segment is left, in no path
    assert_eq!(written(&a)[2], "b.1=GGGG");
}

#[test]
fn remove_and_exclude_take_segments_out() {
    let mut a = asm(TWO);
    instructions(&mut a, "REMOVE a.1").unwrap();
    assert_eq!(written(&a), ["b=GGGGNNTTTT"]);
    let mut a = asm(TWO);
    instructions(&mut a, "# a note\nEXCLUDE b\n").unwrap();
    assert_eq!(written(&a), ["a=AAAACCCC"]);
    assert!(a.segment_named("b.1").is_none() && a.segment_named("a.1").is_some());
}

#[test]
fn erase_invert_and_rvcp_change_the_bases() {
    assert_eq!(after("ERASE a.1:0-4")[0], "a=CCCC");
    assert_eq!(after("ERASE a.1:2-6")[0], "a=AACC");
    assert_eq!(after("RVCP b")[1], "b=AAAANNCCCC");
    assert_eq!(after("RVCP a.1")[0], "a=GGGGTTTT");
    assert_eq!(after("INVERT a.1")[0], "a=CCCCAAAA");
    assert!(refused("ERASE a.1:4-9").contains("has no 4-9"));
    assert!(refused("ERASE a.1:4-4").contains("has no 4-4"));
    assert!(refused("ERASE a.1").contains("segment:start-end"));
}

#[test]
fn an_erased_stretch_moves_the_pieces_a_path_takes() {
    let mut a = asm(">s\nAAACCCGGGTTT\n");
    // the path takes CCCGGG of the segment
    instructions(&mut a, "MASK s 0 3 0\nMASK s 6 9 0\n").unwrap();
    assert_eq!(written(&a), ["s=CCCGGG"]);
    instructions(&mut a, "ERASE s.1:4-7").unwrap();
    assert_eq!(written(&a), ["s=CGG"]);
}

#[test]
fn resize_and_mask_change_gaps() {
    assert_eq!(after("RESIZE b.2 5")[1], "b=GGGGNNNNNTTTT");
    assert_eq!(after("MASK a 2 4")[0], "a=AANNCCCC");
    assert_eq!(after("MASK a 2 4 5")[0], "a=AANNNNNCCCC");
    assert_eq!(after("MASK b 2 8")[1], "b=GGNNNNNNTT");
    assert!(refused("RESIZE nothing 5").contains("no gap"));
    assert!(refused("MASK a 6 9").contains("has no 6-9"));
}

#[test]
fn cleave_cuts_a_segment_in_two_and_can_join_the_halves() {
    let mut a = asm(TWO);
    instructions(&mut a, "CLEAVE a.1 3 left right edge").unwrap();
    assert_eq!(written(&a)[0], "a=AAAACCCC");
    assert_eq!(a.links.len(), 1);
    assert!(a.segment_named("a.1").is_none());
    let gfa = write(&a, Format::Gfa, Layout::default()).unwrap();
    assert!(gfa.contains("P\ta\tleft+,right+\t*"), "{gfa}");
    // on a path that reads it backwards the halves come the other way round
    let mut a = asm(TWO);
    instructions(&mut a, "RVCP a\nCLEAVE a.1 3 left right").unwrap();
    assert_eq!(written(&a)[0], "a=GGGGTTTT");
    assert!(a.links.is_empty());
    assert!(refused("CLEAVE a.1 8 x y").contains("cannot be cut"));
    assert!(refused("CLEAVE a.1 0 x y").contains("cannot be cut"));
    assert!(refused("CLEAVE a.1 2 x x").contains("two new names"));
    assert!(refused("CLEAVE a.1 2 b.1 y").contains("two new names"));
}

#[test]
fn cleave_moves_each_link_to_the_half_that_has_its_end() {
    let mut a = asm("S\ta\tAC\nS\tm\tGGTT\nS\tz\tCA\nL\ta\t+\tm\t+\t0M\nL\tm\t+\tz\t+\t0M\n");
    instructions(&mut a, "CLEAVE m 2 m1 m2").unwrap();
    let joined: Vec<(&str, &str)> = a
        .links
        .iter()
        .map(|l| {
            (
                a.segments[l.from].name.as_str(),
                a.segments[l.to].name.as_str(),
            )
        })
        .collect();
    assert_eq!(joined, [("a", "m1"), ("m2", "z")]);
}

#[test]
fn rename_and_comment() {
    assert_eq!(
        after("RENAME a z\nCOMMENT z said of it")[0],
        "z said of it=AAAACCCC"
    );
    assert!(refused("RENAME a b").contains("already named 'b'"));
}

#[test]
fn a_bad_instruction_says_which_one() {
    assert_eq!(
        refused("RENAME a z\nFOO bar"),
        "instruction 2: 'FOO' is not an instruction"
    );
    assert!(refused("RENAME nothing z").contains("no path is named"));
    assert!(refused("REMOVE nothing").contains("no segment is named"));
}

#[test]
fn an_agp_file_makes_the_paths_anew() {
    let mut a = asm(">c1\nAAAAT\n>c2\nCCGG\n");
    let agp = "# made by hand\nscf\t1\t3\t1\tN\t3\tscaffold\tyes\tna\n\
               scf\t4\t7\t2\tW\tc1\t1\t4\t+\nscf\t8\t9\t3\tN\t2\tscaffold\tyes\tna\n\
               scf\t10\t11\t4\tW\tc2\t1\t2\t-\nsolo\t1\t4\t1\tW\tc2.1\t1\t4\t+\n";
    let warnings = from_agp(&mut a, agp).unwrap();
    assert_eq!(warnings, ["the gaps at the ends of 'scf' were left off"]);
    assert_eq!(written(&a), ["scf=AAAANNGG", "solo=CCGG"]);
    assert!(from_agp(&mut asm(TWO), "s\t1\t4\t1\tW\tzz\t1\t4\t+\n")
        .unwrap_err()
        .contains("nothing is named 'zz'"));
    assert!(from_agp(&mut asm(TWO), "s\t1\t4\t1\tW\ta\t1\t9\t+\n")
        .unwrap_err()
        .contains("has no 1-9"));
    assert!(from_agp(&mut asm(TWO), "s\t1\t4\n")
        .unwrap_err()
        .contains("AGP line 1"));
}

#[test]
fn paths_are_found_along_the_jumps_from_where_a_chain_starts() {
    let mut a =
        asm("S\tb\tCC\nS\ta\tAA\nS\tc\tGG\nS\tlone\tTT\nJ\ta\t+\tb\t+\t3\nJ\tb\t+\tc\t-\t1\n");
    discover_paths(&mut a);
    assert_eq!(written(&a), ["a_path=AANNNCCNCC", "lone_path=TT"]);
    assert!(a.jumps.is_empty());
    // a ring of jumps is one path
    let mut a = asm("S\ta\tAA\nS\tb\tCC\nJ\ta\t+\tb\t+\t1\nJ\tb\t+\ta\t+\t1\n");
    discover_paths(&mut a);
    assert_eq!(a.paths.len(), 1);
    assert_eq!(a.jumps.len(), 1);
}

#[test]
fn segments_that_a_path_already_holds_get_no_other() {
    let mut a = asm(TWO);
    discover_paths(&mut a);
    assert_eq!(a.paths.len(), 2);
}

#[test]
fn ends_that_share_enough_bases_are_linked_once_on_either_strand() {
    let g = crate::seq::minimap::sim::genome(600, 7);
    let text = |s: &[u8]| String::from_utf8_lossy(s).into_owned();
    let segments = |second: &[u8]| {
        asm(&format!(
            "S\tx\t{}\nS\ty\t{}\n",
            text(&g[..300]),
            text(second)
        ))
    };
    let mut a = segments(&g[250..500]);
    assert_eq!(discover_overlaps(&mut a, 40), 1);
    assert_eq!(
        (a.links[0].from, a.links[0].to, a.links[0].to_rev),
        (0, 1, false)
    );
    assert_eq!(a.links[0].cigar, "50M");
    // a second look finds nothing more
    assert_eq!(discover_overlaps(&mut a, 40), 0);
    let mut a = segments(&crate::seq::dna::revcom(&g[250..500]));
    assert_eq!(discover_overlaps(&mut a, 50), 1);
    assert!(!a.links[0].from_rev && a.links[0].to_rev);
    // two starts that match: one read backwards runs into the other
    let mut a = segments(&crate::seq::dna::revcom(&g[..40]));
    assert_eq!(discover_overlaps(&mut a, 40), 1);
    assert_eq!(a.links[0].cigar, "40M");
    let mut a = segments(&g[250..500]);
    assert_eq!(discover_overlaps(&mut a, 51), 0);
}

#[test]
fn terminal_gaps_come_off() {
    let mut a = asm(">t\nNNACNGTNN\n>u\nNNN\n");
    remove_terminal_gaps(&mut a);
    assert_eq!(written(&a), ["t=ACNGT"]);
}

#[test]
fn paths_are_sorted_by_name_length_or_list() {
    let order = |o: &Order| {
        let mut a = asm(">b\nAAA\n>c\nA\n>a\nAA\n");
        sort(&mut a, o);
        a.paths.iter().map(|p| p.name.clone()).collect::<String>()
    };
    assert_eq!(order(&Order::Ascending), "abc");
    assert_eq!(order(&Order::Descending), "cba");
    assert_eq!(order(&Order::Largest), "bac");
    assert_eq!(order(&Order::Smallest), "cab");
    assert_eq!(order(&Order::Listed(vec!["a".into(), "c".into()])), "acb");
}

/// Two segments that overlap by four bases, in a path: AAAAAACCGTGGGGGG.
const OVERLAPPING: &str =
    "S\ta\tAAAAAACCGT\nS\tb\tCCGTGGGGGG\nL\ta\t+\tb\t+\t4M\nP\tp\ta+,b+\t4M\n";

fn overlapping(instruction: &str) -> Assembly {
    let mut a = asm(OVERLAPPING);
    instructions(&mut a, instruction).unwrap();
    a
}

#[test]
fn erase_and_cleave_leave_the_overlap_right() {
    // the shared bases are gone from b, then from a: the path still has them once
    assert_eq!(written(&overlapping("ERASE b:0-4")), ["p=AAAAAACCGTGGGGGG"]);
    assert_eq!(
        written(&overlapping("ERASE a:6-10")),
        ["p=AAAAAACCGTGGGGGG"]
    );
    assert_eq!(written(&overlapping("ERASE b:4-6")), ["p=AAAAAACCGTGGGG"]);
    for cut in [1, 2, 4, 6] {
        let said = written(&overlapping(&format!("CLEAVE b {cut} b1 b2")));
        assert_eq!(said, ["p=AAAAAACCGTGGGGGG"], "{cut}");
    }
    // a middle segment erased whole: it goes with its links, and its neighbours keep all their bases
    let mut a = asm("S\ta\tAAAAAACCGT\nS\tm\tCCGTGGTTT\nS\tc\tTTTAAAAA\nL\ta\t+\tm\t+\t4M\nL\tm\t+\tc\t+\t3M\nP\tp\ta+,m+,c+\t4M,3M\n");
    instructions(&mut a, "ERASE m:0-9").unwrap();
    assert_eq!(written(&a), ["p=AAAAAACCGTTTTAAAAA"]);
    assert!(a.links.is_empty());
}

#[test]
fn a_flipped_segment_keeps_its_links_on_the_same_bases() {
    let a = overlapping("RVCP b");
    // the join was a+ b+; the same bases of b are now its other strand
    assert_eq!((a.links[0].from_rev, a.links[0].to_rev), (false, true));
    // and so is the other end, when the segment the link comes from is flipped
    let from = overlapping("RVCP a");
    assert_eq!(
        (from.links[0].from_rev, from.links[0].to_rev),
        (true, false)
    );
    // and the path, which still reads b forwards, no longer overlaps there
    assert_eq!(written(&a), ["p=AAAAAACCGTCCCCCCACGG"]);
    // reversed without complement, the overlap says nothing any more
    assert!(overlapping("INVERT b").links.is_empty());
    // a jump moves with the end of the segment it is at
    let mut a = asm("S\ta\tACGT\nS\tb\tGGCC\nJ\ta\t+\tb\t+\t5\n");
    instructions(&mut a, "INVERT b").unwrap();
    assert!(a.jumps[0].to_rev);
}

#[test]
fn a_flipped_segment_that_a_path_has_in_two_pieces_is_flipped_whole() {
    let mut a = asm(">p\nGATAACCC\n");
    instructions(&mut a, "MASK p 3 5\nRVCP p.1").unwrap();
    assert_eq!(written(&a), ["p=GGGNNATC"]);
}

#[test]
fn what_a_mask_covers_whole_is_gone() {
    let mut a = asm(">p\nGATTACANNCCCC\n");
    instructions(&mut a, "MASK p 0 7").unwrap();
    assert_eq!(written(&a), ["p=NNNNNNNNNCCCC"]);
}

#[test]
fn gaps_no_assembly_can_mean_are_refused() {
    for instruction in [
        "JOIN a+ b+ 18446744073709551615 g n",
        "RESIZE b.2 18446744073709551615",
        "MASK a 0 1 18446744073709551615",
        "EXCISE b.1 18446744073709551615 g",
    ] {
        assert!(refused(instruction).contains("longest"), "{instruction}");
    }
    let mut a = asm(TWO);
    assert!(from_agp(
        &mut a,
        "o\t1\t2\t1\tN\t18446744073709551615\tscaffold\tyes\tunspecified\n"
    )
    .unwrap_err()
    .contains("longest"));
}

#[test]
fn every_segment_gets_a_path_where_two_jumps_leave_one() {
    let mut a = asm("S\tB\tGG\nS\tA\tAA\nS\tC\tCC\nJ\tA\t+\tC\t+\t1\nJ\tA\t+\tB\t+\t1\n");
    discover_paths(&mut a);
    for id in 0..3 {
        assert!(a.paths.iter().any(|p| holds(p, id)), "{id} {:?}", a.paths);
    }
}

#[test]
fn a_path_found_does_not_take_the_name_of_one_there() {
    let mut a = asm("S\ta\tAA\nS\tb\tCC\nP\tb_path\ta+\t*\n");
    discover_paths(&mut a);
    assert_eq!(a.paths.len(), 2);
    assert_ne!(a.paths[0].name, a.paths[1].name);
}

#[test]
fn a_segment_cut_in_two_does_not_keep_its_bases() {
    let mut a = asm(TWO);
    instructions(&mut a, "CLEAVE a.1 3 x y").unwrap();
    assert!(a
        .segments
        .iter()
        .filter(|s| s.gone)
        .all(|s| s.seq.is_empty()));
}

#[test]
fn an_agp_gap_of_unknown_size_is_a_gap_too() {
    let mut a = asm(TWO);
    let agp = "s\t1\t8\t1\tW\ta\t1\t8\t+\n\
               s\t9\t11\t2\tU\t3\tscaffold\tyes\tna\n\
               s\t12\t19\t3\tW\ta\t1\t8\t+\n";
    from_agp(&mut a, agp).unwrap();
    assert_eq!(written(&a)[0], "s=AAAACCCCNNNAAAACCCC");
}

#[test]
fn a_path_found_does_not_take_a_segment_that_another_path_holds() {
    let mut a = asm("S\ta\tAA\nS\tb\tCC\nJ\ta\t+\tb\t+\t3\nP\tp\ta+\t*\n");
    discover_paths(&mut a);
    assert_eq!(written(&a), ["p=AA", "b_path=CC"]);
    assert_eq!(a.jumps.len(), 1);
}

#[test]
fn only_the_jumps_that_became_gaps_are_taken_away() {
    let mut a = asm("S\tA\tAA\nS\tC\tCC\nS\tB\tGG\nJ\tA\t+\tC\t+\t1\nJ\tA\t+\tB\t+\t2\n");
    discover_paths(&mut a);
    let left: Vec<usize> = a.jumps.iter().map(|j| j.len).collect();
    assert_eq!(left, [2]);
}

#[test]
fn soft_masked_bases_overlap_like_the_others() {
    let g = crate::seq::minimap::sim::genome(600, 7);
    let text = |s: &[u8]| String::from_utf8_lossy(s).into_owned();
    let mut a = asm(&format!(
        "S\tx\t{}\nS\ty\t{}\n",
        text(&g[..300]).to_ascii_lowercase(),
        text(&g[250..500])
    ));
    assert_eq!(discover_overlaps(&mut a, 40), 1);
    assert_eq!(a.links[0].cigar, "50M");
}

#[test]
fn an_overlap_linked_from_the_other_strand_is_not_linked_again() {
    let g = crate::seq::minimap::sim::genome(600, 7);
    let text = |s: &[u8]| String::from_utf8_lossy(s).into_owned();
    let mut a = asm(&format!(
        "S\tx\t{}\nS\ty\t{}\nL\ty\t-\tx\t-\t50M\n",
        text(&g[..300]),
        text(&g[250..500])
    ));
    assert_eq!(discover_overlaps(&mut a, 40), 0);
    assert_eq!(a.links.len(), 1);
}

#[test]
fn a_range_that_has_both_sides_of_an_overlap_keeps_the_overlap() {
    let a = overlapping("MASK p 0 1");
    assert_eq!(written(&a), ["p=NAAAAACCGTGGGGGG"]);
    let gfa = write(&a, Format::Gfa, Layout::default()).unwrap();
    assert!(gfa.contains("P\tp\ta:1-10+,b+\t4M\n"), "{gfa}");
}

#[test]
fn a_mask_that_stops_where_a_segment_does_leaves_none_of_it() {
    let mut a = asm(TWO);
    instructions(&mut a, "MASK b 0 4").unwrap();
    assert_eq!(written(&a)[1], "b=NNNNNNTTTT");
    assert!(a.segment_named("b.1").is_none());
}

#[test]
fn a_range_of_a_piece_read_backwards_is_counted_from_its_other_end() {
    assert_eq!(after("RVCP a\nMASK a 0 2")[0], "a=NNGGTTTT");
}

#[test]
fn split_needs_the_first_contig_right_before_the_second() {
    assert!(refused("SPLIT a.1 b.3 l r").contains("right after"));
}

#[test]
fn excise_takes_the_gap_before_the_segment_too() {
    assert_eq!(after("EXCISE b.3 7 g")[1], "b=GGGGNNNNNNN");
}

#[test]
fn a_jump_goes_with_the_segment_it_touches() {
    let mut a = asm("S\ta\tACGT\nS\tb\tGGCC\nJ\ta\t+\tb\t+\t5\n");
    instructions(&mut a, "REMOVE b").unwrap();
    assert!(a.jumps.is_empty());
    let gfa = write(&a, Format::Gfa, Layout::default()).unwrap();
    assert!(!gfa.contains("J\t"), "{gfa}");
}

#[test]
fn exclude_keeps_a_segment_that_another_path_holds() {
    let mut a = asm("S\ta\tAA\nS\tb\tCC\nP\tp\ta+,b+\t*\nP\tq\ta+\t*\n");
    instructions(&mut a, "EXCLUDE p").unwrap();
    assert_eq!(written(&a), ["q=AA"]);
    assert!(a.segment_named("a").is_some() && a.segment_named("b").is_none());
}

#[test]
fn a_piece_that_starts_inside_an_erased_stretch_starts_where_it_was() {
    let mut a = asm(">s\nAAACCCGGGTTT\n");
    // the path takes the segment from its fourth base; the erased stretch reaches over that start
    instructions(&mut a, "MASK s 0 3 0\nERASE s.1:1-5").unwrap();
    assert_eq!(written(&a), ["s=CGGGTTT"]);
}

#[test]
fn erase_takes_the_qualities_of_the_bases_it_takes() {
    let mut a = asm("@r\nACGTAC\n+\nabcdef\n");
    instructions(&mut a, "ERASE r.1:1-3").unwrap();
    assert_eq!(
        write(&a, Format::Fastq, Layout::default()).unwrap(),
        "@r\nATAC\n+\nadef\n"
    );
}

#[test]
fn a_flipped_segment_turns_its_qualities_too() {
    let mut a = asm("@r\nAACG\n+\nabcd\n");
    instructions(&mut a, "RVCP r.1").unwrap();
    assert_eq!(
        write(&a, Format::Fastq, Layout::default()).unwrap(),
        "@r\nCGTT\n+\ndcba\n"
    );
}

#[test]
fn resize_changes_a_jump_that_no_path_has() {
    let mut a = asm("S\ta\tACGT\nS\tb\tGGCC\nJ\ta\t+\tb\t+\t5\n");
    instructions(&mut a, "RESIZE gap1 9").unwrap();
    assert_eq!(a.jumps[0].len, 9);
}

#[test]
fn mask_refuses_a_stretch_of_nothing() {
    assert!(refused("MASK a 4 4").contains("has no 4-4"));
}

#[test]
fn cleave_gives_a_piece_only_the_half_it_lies_in() {
    // the path takes the segment from its fourth base: cut where that piece starts, and before it
    for (at, left) in [(3, "x=AAA"), (2, "x=AA")] {
        let mut a = asm(">s\nAAACCCGGGTTT\n");
        instructions(&mut a, &format!("MASK s 0 3 0\nCLEAVE s.1 {at} x y")).unwrap();
        assert_eq!(written(&a), ["s=CCCGGGTTT", left]);
    }
}

#[test]
fn cleave_moves_a_jump_to_the_half_that_has_its_end() {
    let mut a = asm("S\ta\tAC\nS\tm\tGGTT\nJ\ta\t+\tm\t+\t5\n");
    instructions(&mut a, "CLEAVE m 2 m1 m2").unwrap();
    assert_eq!(a.segments[a.jumps[0].to].name, "m1");
}

/// Two segments that share four bases, and the path over both: AAAAAACCGTGGGGGG.
const SHARED: &str = "S\ta\tAAAAAACCGT\nS\tb\tCCGTGGGGGG\nL\ta\t+\tb\t+\t4M\nP\tp\ta+,b+\t4M\n";
const JOINED: &str = "AAAAAACCGTGGGGGG";

fn other_strand(s: &str) -> String {
    String::from_utf8(crate::seq::dna::revcom(s.as_bytes())).unwrap()
}

/// The sequence of the record `name`.
fn record(a: &Assembly, name: &str) -> String {
    written(a)
        .iter()
        .find_map(|r| r.strip_prefix(&format!("{name}=")).map(str::to_string))
        .unwrap_or_else(|| panic!("no record {name} in {:?}", written(a)))
}

#[test]
fn a_cut_anywhere_in_overlapping_segments_changes_no_base_either_way_round() {
    for segment in ["a", "b"] {
        for at in 1..10 {
            for edge in ["", " edge"] {
                let what = format!("CLEAVE {segment} {at} x y{edge}");
                let mut a = asm(SHARED);
                instructions(&mut a, &what).unwrap();
                assert_eq!(record(&a, "p"), JOINED, "{what}");
                for format in [Format::Gfa, Format::Gfa2] {
                    let back = asm(&write(&a, format, Layout::default()).unwrap());
                    assert_eq!(record(&back, "p"), JOINED, "{what} {format:?}");
                }
                instructions(&mut a, "RVCP p").unwrap();
                assert_eq!(record(&a, "p"), other_strand(JOINED), "{what}, then RVCP");
                for format in [Format::Gfa, Format::Gfa2] {
                    let back = asm(&write(&a, format, Layout::default()).unwrap());
                    assert_eq!(
                        record(&back, "p"),
                        other_strand(JOINED),
                        "{what}, RVCP, {format:?}"
                    );
                }
            }
        }
    }
}

#[test]
fn every_stretch_of_an_overlapping_path_reads_the_same_on_both_strands() {
    for from in 1..=16 {
        for to in from..=16 {
            let part = &JOINED[from - 1..to];
            for (sign, wanted) in [("+", part.to_string()), ("-", other_strand(part))] {
                let what = format!("JOIN p({from}:{to}){sign} p(1:1)+ 0 g n");
                let mut a = asm(SHARED);
                instructions(&mut a, &what).unwrap();
                assert_eq!(record(&a, "n"), format!("{wanted}A"), "{what}");
                instructions(&mut a, "RVCP n").unwrap();
                assert_eq!(
                    record(&a, "n"),
                    other_strand(&format!("{wanted}A")),
                    "{what}, then RVCP"
                );
            }
        }
    }
}

#[test]
fn a_segment_used_twice_is_turned_where_it_stands_each_time() {
    let mut a = asm(">a\nAACG\n");
    instructions(&mut a, "JOIN a+ a- 2 g n\nRVCP a.1").unwrap();
    assert_eq!(written(&a), ["n=CGTTNNAACG"]);
}

#[test]
fn an_edit_leaves_the_segments_without_bases_of_other_names_where_they_are() {
    let mut a = asm("S\ta\tAACG\nS\tb\t*\nP\tp\ta+,b+\t*\n");
    for what in ["RVCP a", "INVERT a", "ERASE a:0-1"] {
        instructions(&mut a, what).unwrap();
        assert_eq!(a.paths[0].items.len(), 2, "{what}");
    }
    let gfa = write(&a, Format::Gfa, Layout::default()).unwrap();
    assert!(gfa.contains("S\tb\t*"), "{gfa}");
    assert!(gfa.contains("a+,b+") || gfa.contains("a+;b+"), "{gfa}");
}

#[test]
fn a_record_with_every_base_erased_is_gone() {
    let mut a = asm(">a\nACGT\n>b\nGGCC\n");
    instructions(&mut a, "ERASE a.1:0-4").unwrap();
    assert_eq!(written(&a), ["b=GGCC"]);
    assert_eq!(a.paths.len(), 1);
    assert!(write(&a, Format::Gfa, Layout::default()).is_ok());
}

#[test]
fn excise_makes_one_gap_of_all_the_gaps_beside_the_segment() {
    let mut a = asm(">b\nGGGGNNTTTT\n");
    instructions(&mut a, "MASK b 2 4\nEXCISE b.3 5 g").unwrap();
    // the segment is left, in no path
    assert_eq!(written(&a), ["b=GGNNNNN", "b.3=TTTT"]);
}

#[test]
fn no_overlap_is_left_between_the_two_that_a_segment_taken_out_stood_between() {
    // overlaps longer than the segment in the middle, as a careless file may say them
    let mut a = asm("S\ta\tACGTACGT\nS\tb\tAC\nS\tc\tACGTTT\nP\tp\ta+,b+,c+\t4M,4M\n");
    instructions(&mut a, "ERASE b:0-2").unwrap();
    assert_eq!(written(&a), ["p=ACGTACGTACGTTT"]);
}

/// What is left of SHARED's path when `s..e` of a segment is erased, or `None` when the cut is into the middle of the overlap: the
/// shared bases are kept while one of the two segments has them.
fn left_of_joined(segment: &str, s: usize, e: usize) -> Option<String> {
    // a is JOINED[0..10], b is JOINED[6..16], and 6..10 is the overlap
    let (offset, shared, at_its_end) = match segment {
        "a" => (0, 6..10, e == 10),
        _ => (6, 0..4, s == 0),
    };
    if s < shared.end && e > shared.start && !at_its_end {
        return None;
    }
    let gone = |i: usize| i >= s && i < e && !shared.contains(&i);
    Some(
        JOINED
            .char_indices()
            .filter(|&(at, _)| !(at >= offset && at < offset + 10 && gone(at - offset)))
            .map(|(_, c)| c)
            .collect(),
    )
}

#[test]
fn an_erased_stretch_of_overlapping_segments_is_gone_or_the_cut_is_refused() {
    for segment in ["a", "b"] {
        for s in 0..10 {
            for e in s + 1..=10 {
                let what = format!("ERASE {segment}:{s}-{e}");
                for turned in [false, true] {
                    let mut a = asm(SHARED);
                    if turned {
                        instructions(&mut a, "RVCP p").unwrap();
                    }
                    let outcome = instructions(&mut a, &what);
                    let Some(forth) = left_of_joined(segment, s, e) else {
                        let said = outcome.unwrap_err();
                        assert!(said.contains("middle of an overlap"), "{what}: {said}");
                        continue;
                    };
                    outcome.unwrap_or_else(|e| panic!("{what}: {e}"));
                    let wanted = if turned { other_strand(&forth) } else { forth };
                    assert_eq!(record(&a, "p"), wanted, "{what}, turned {turned}");
                    for format in [Format::Gfa, Format::Gfa2] {
                        let back = asm(&write(&a, format, Layout::default()).unwrap());
                        assert_eq!(record(&back, "p"), wanted, "{what} {turned} {format:?}");
                    }
                }
            }
        }
    }
}

#[test]
fn a_link_loses_what_is_erased_from_the_end_where_it_lies() {
    for (what, left) in [
        ("ERASE a:8-10", "2M"),
        ("ERASE b:0-1", "3M"),
        ("ERASE a:0-6", "4M"),
    ] {
        let mut a = asm(SHARED);
        instructions(&mut a, what).unwrap();
        assert_eq!(a.links[0].cigar, left, "{what}");
    }
    // a link alone, with no path over it, holds the cut back too
    let mut a = asm("S\ta\tAAAAAACCGT\nS\tb\tCCGTGGGGGG\nL\ta\t+\tb\t+\t4M\n");
    let said = instructions(&mut a, "ERASE a:7-8").unwrap_err();
    assert!(said.contains("middle of an overlap"), "{said}");
}

#[test]
fn a_link_whose_overlap_is_longer_than_the_half_at_its_end_goes() {
    let text =
        "S\ta\tAAAAAACCGT\nS\tb\tCCGTGGGGGG\nL\ta\t+\tb\t+\t4M\nP\tp\ta+,b+\t4M\nP\tq\ta+\t*\n";
    let mut a = asm(text);
    instructions(&mut a, "CLEAVE b 2 x y").unwrap();
    assert!(a.links.is_empty(), "{:?}", a.links);
    for format in [Format::Gfa, Format::Gfa2] {
        let back = asm(&write(&a, format, Layout::default()).unwrap());
        assert_eq!(record(&back, "p"), JOINED, "{format:?}");
        assert_eq!(record(&back, "q"), "AAAAAACCGT", "{format:?}");
    }
    // a half long enough for it keeps it
    let mut a = asm(text);
    instructions(&mut a, "CLEAVE b 6 x y").unwrap();
    assert_eq!(a.links.len(), 1);
    assert_eq!(a.links[0].cigar, "4M");
}

#[test]
fn an_agp_object_of_gaps_only_is_left_out_and_said() {
    let mut a = asm(">a\nACGT\n");
    let agp = "s\t1\t4\t1\tW\ta\t1\t4\t+\no\t1\t5\t1\tN\t5\tscaffold\tyes\tunspecified\n";
    let said = from_agp(&mut a, agp).unwrap();
    assert!(
        said.iter().any(|w| w.contains("'o' holds only gaps")),
        "{said:?}"
    );
    assert_eq!(written(&a), ["s=ACGT"]);
    assert!(write(&a, Format::Gfa, Layout::default()).is_ok());
}

#[test]
fn a_piece_erased_whole_between_overlaps_that_overlap_leaves_what_its_neighbours_share() {
    // x, a and b are the stretches 0..8, 5..10 and 6..14 of one sequence: all of a is in x or in b
    let whole = "TTTTTCAGGTACGT";
    let text = "S\tx\tTTTTTCAG\nS\ta\tCAGGT\nS\tb\tAGGTACGT\nL\tx\t+\ta\t+\t3M\nL\ta\t+\tb\t+\t4M\nP\tp\tx+,a+,b+\t3M,4M\n";
    assert_eq!(record(&asm(text), "p"), whole);
    for turned in [false, true] {
        let mut a = asm(text);
        if turned {
            instructions(&mut a, "RVCP p").unwrap();
        }
        instructions(&mut a, "ERASE a:0-5").unwrap();
        let wanted = if turned {
            other_strand(whole)
        } else {
            whole.to_string()
        };
        assert_eq!(record(&a, "p"), wanted, "turned {turned}");
        for format in [Format::Gfa, Format::Gfa2] {
            let back = asm(&write(&a, format, Layout::default()).unwrap());
            assert_eq!(record(&back, "p"), wanted, "turned {turned} {format:?}");
        }
    }
}

#[test]
fn an_overlap_with_insertions_or_deletions_is_not_cut_into() {
    let text = "S\ta\tACGTACGTACGTACGTACGT\nS\tb\tTACGTGGGGG\nL\ta\t+\tb\t+\t5M2D\n";
    let said = instructions(&mut asm(text), "ERASE a:19-20").unwrap_err();
    assert!(said.contains("insertions or deletions"), "{said}");
    // away from the overlap, or the whole segment, it can be cut
    for what in ["ERASE a:0-1", "ERASE a:0-20", "ERASE b:8-10"] {
        let mut a = asm(text);
        instructions(&mut a, what).unwrap();
        assert!(
            a.links.iter().all(|l| l.cigar == "5M2D"),
            "{what}: {:?}",
            a.links
        );
    }
}

#[test]
fn a_link_from_a_segment_to_itself_loses_what_either_of_its_ends_does() {
    let mut a = asm("S\ta\tACGTACGTAC\nL\ta\t+\ta\t+\t4M\n");
    instructions(&mut a, "ERASE a:8-10").unwrap();
    assert_eq!(a.links[0].cigar, "2M");
}

#[test]
fn split_leaves_each_half_its_whole_segment_where_they_overlapped() {
    let mut a = asm(SHARED);
    instructions(&mut a, "SPLIT a b one two").unwrap();
    assert_eq!(written(&a), ["one=AAAAAACCGT", "two=CCGTGGGGGG"]);
}

#[test]
fn a_whole_segment_between_two_others_is_erased_without_a_base_twice() {
    // a is 0..r0, b is l1..r1 and c is l2..8 of one sequence, each overlapping the next: every such arrangement
    let whole = "ACGGTACT";
    let mut cases = 0;
    for r0 in 1..8 {
        for r1 in r0 + 1..8 {
            for l1 in 1..=r0 {
                for l2 in l1 + 1..=r1 {
                    let (x, y) = (r0 - l1, r1 - l2);
                    let text = format!(
                        "S\ta\t{}\nS\tb\t{}\nS\tc\t{}\nL\ta\t+\tb\t+\t{x}M\nL\tb\t+\tc\t+\t{y}M\nP\tp\ta+,b+,c+\t{x}M,{y}M\n",
                        &whole[..r0],
                        &whole[l1..r1],
                        &whole[l2..]
                    );
                    let what = format!("a 0..{r0}, b {l1}..{r1}, c {l2}..8");
                    assert_eq!(record(&asm(&text), "p"), whole, "{what}");
                    // what only b had is gone
                    let left = format!("{}{}", &whole[..r0], &whole[l2.max(r0)..]);
                    for turned in [false, true] {
                        let mut a = asm(&text);
                        if turned {
                            instructions(&mut a, "RVCP p").unwrap();
                        }
                        instructions(&mut a, &format!("ERASE b:0-{}", r1 - l1)).unwrap();
                        let wanted = if turned {
                            other_strand(&left)
                        } else {
                            left.clone()
                        };
                        assert_eq!(record(&a, "p"), wanted, "{what}, turned {turned}");
                    }
                    cases += 1;
                }
            }
        }
    }
    assert!(cases > 100, "{cases}");
}

#[test]
fn two_pieces_in_a_row_that_go_whole_leave_what_the_outer_two_share() {
    // y ends with x's 20..24 and z begins with x's 23..30
    let x = "AAAAAAAAAACCCCCCCCCCGATTACAGGGTTTTTTTTTT";
    let y = format!("{}{}", "TCTCTCTCTCTCACGT", &x[20..24]);
    let z = format!("{}{}", &x[23..30], "GTGTGTGTGTGTG");
    let mut a = asm(&format!(
        "S\ty\t{y}\nS\tx\t{x}\nS\tz\t{z}\nP\tp\ty+,x+,z+\t*\n"
    ));
    let id = a.segment_named("x").unwrap();
    let at = |from: usize, to: usize| Item::Seg {
        id,
        rev: false,
        from,
        to,
    };
    let (first, last) = (a.paths[0].items[0].clone(), a.paths[0].items[2].clone());
    a.paths[0].items = vec![
        first,
        Item::Overlap(8),
        at(0, 10),
        Item::Overlap(6),
        at(20, 30),
        Item::Overlap(7),
        last,
    ];
    instructions(&mut a, "ERASE x:0-30").unwrap();
    let items = &a.paths[0].items;
    assert_eq!(items.len(), 3, "{items:?}");
    assert_eq!(items[1], Item::Overlap(1));
}

#[test]
fn a_link_from_an_end_to_the_same_end_loses_on_both_sides() {
    // x ends in ACGT, which reads the same on the other strand
    let mut a = asm("S\tx\tTTACGT\nL\tx\t+\tx\t-\t4M\n");
    instructions(&mut a, "ERASE x:5-6").unwrap();
    assert_eq!(a.links[0].cigar, "2M");
}

#[test]
fn a_cut_anywhere_in_either_segment_of_an_overlap_leaves_the_path_as_it_read() {
    for segment in ["a", "b"] {
        for cut in 1..10 {
            for turned in [false, true] {
                let mut a = asm(SHARED);
                if turned {
                    instructions(&mut a, "RVCP p").unwrap();
                }
                let what = format!("CLEAVE {segment} {cut} x y");
                instructions(&mut a, &what).unwrap_or_else(|e| panic!("{what}: {e}"));
                let wanted = if turned {
                    other_strand(JOINED)
                } else {
                    JOINED.to_string()
                };
                assert_eq!(record(&a, "p"), wanted, "{what}, turned {turned}");
            }
        }
    }
}

/// A path over pieces of one segment that no instruction would make, to see what flipping the segment does to each use.
fn path_of_pieces(pieces: &[(&str, bool, usize, usize)]) -> Assembly {
    let mut a = asm("S\tx\tGATAACCC\nS\ty\tTTGT\nP\tp\tx+\t*\n");
    a.paths[0].items = pieces
        .iter()
        .map(|&(name, rev, from, to)| Item::Seg {
            id: a.segment_named(name).unwrap(),
            rev,
            from,
            to,
        })
        .collect();
    a
}

#[test]
fn flipping_a_segment_keeps_its_separate_uses_in_their_places() {
    // backwards and then forwards: two uses, each turned where it stands
    let mut a = path_of_pieces(&[("x", true, 0, 3), ("x", false, 5, 8)]);
    assert_eq!(record(&a, "p"), "ATCCCC");
    instructions(&mut a, "RVCP x").unwrap();
    assert_eq!(record(&a, "p"), "GATGGG");
    // two pieces with another segment between them are two uses too
    let mut a = path_of_pieces(&[("x", false, 0, 3), ("y", false, 0, 4), ("x", false, 5, 8)]);
    assert_eq!(record(&a, "p"), "GATTTGTCCC");
    instructions(&mut a, "RVCP x").unwrap();
    assert_eq!(record(&a, "p"), "ATCTTGTGGG");
}
