use super::super::Link;
use super::*;

fn plain(text: &str) -> Assembly {
    parse(text, &Filters::default()).unwrap()
}

fn refused(text: &str) -> String {
    parse(text, &Filters::default()).unwrap_err()
}

fn names(a: &Assembly) -> Vec<&str> {
    a.segments.iter().map(|s| s.name.as_str()).collect()
}

fn lengths(a: &Assembly) -> Vec<(String, usize)> {
    a.paths
        .iter()
        .map(|p| (p.name.clone(), a.path_len(p)))
        .collect()
}

#[test]
fn a_fasta_record_is_a_path_of_segments_and_gaps_numbered_together() {
    let a = plain(">s1 the first one\nACGTAC\nGTNNn\nxXacgt\n>s2\nGGCC\n");
    assert_eq!(names(&a), ["s1.1", "s1.3", "s2.1"]);
    assert_eq!(a.paths[0].comment, "the first one");
    assert_eq!(
        a.paths[0].items[1],
        Item::Gap {
            name: "s1.2".into(),
            len: 5
        }
    );
    assert_eq!(a.segments[1].seq, b"acgt");
    assert_eq!(lengths(&a), [("s1".to_string(), 17), ("s2".to_string(), 4)]);
}

#[test]
fn two_records_of_one_name_are_refused() {
    assert!(refused(">a\nAC\n>a x\nGT\n").contains("two sequences are named 'a'"));
}

#[test]
fn fastq_keeps_the_qualities_of_each_segment() {
    let a = plain("@r c\nACNNGT\n+\nABCDEF\n");
    assert_eq!(
        (a.segments[0].qual.as_slice(), a.segments[1].qual.as_slice()),
        (&b"AB"[..], &b"EF"[..])
    );
    assert!(refused("@r\nACGT\n+\nII\n").contains("as many qualities"));
    assert!(refused("@r\nACGT\n").contains("cut short"));
    assert!(refused("@r\nACGT\n+\nIIII\nr2\n").contains("starts with @"));
}

#[test]
fn what_is_no_assembly_is_refused() {
    assert!(refused("  \n").contains("empty"));
    assert!(refused("name,length\n").contains("line 1 is not a line"));
    assert!(refused("S\ta\tAC\nL\ta\t+\tb\t+\t0M\n").contains("no segment is named 'b'"));
    assert!(refused("S\ta\tAC\nS\ta\tGT\n").contains("two segments are named 'a'"));
    assert!(refused("S\ta\tAC\nL\ta\t*\ta\t+\t0M\n").contains("orientation"));
    assert!(refused("S\ta\tAC\nS\tb\tAC\nP\tp\ta+;b+\t*\n").contains("no J line joins them"));
    assert!(refused("S\ta\tAC\nP\tp\ta\t*\n").contains("not a name with + or -"));
    assert!(refused("S\ta\tAC\tQL:Z:I\n").contains("as many qualities"));
}

#[test]
fn gfa1_lines_may_come_in_any_order() {
    let a = plain(
        "H\tVN:Z:1.2\nP\tp\tx+,y+;z-\t*\tCM:Z:two words\nL\tx\t+\ty\t+\t2M\nJ\ty\t+\tz\t-\t7\nS\tx\tACGTAC\tdp:f:3\nS\ty\tACGGGG\nS\tz\t*\tLN:i:5\n",
    );
    assert_eq!(a.segments[0].tags, ["dp:f:3"]);
    assert_eq!((a.segments[2].len, a.segments[2].seq.len()), (5, 0));
    assert_eq!(a.paths[0].comment, "two words");
    // 6 + 6 - 2 shared, a gap of 7, and 5
    assert_eq!(lengths(&a), [("p".to_string(), 22)]);
    assert_eq!(a.paths[0].items[1], Item::Overlap(2));
    assert!(a.jumps.is_empty(), "the jump became the path's gap");
    assert_eq!(a.links.len(), 1);
}

#[test]
fn a_jump_of_unknown_length_is_a_hundred_bases() {
    let a = plain("S\ta\tAC\nS\tb\tGT\nJ\ta\t+\tb\t+\t*\n");
    assert_eq!(a.jumps[0].len, 100);
    assert_eq!(a.jumps[0].name, "gap1");
}

#[test]
fn a_jump_read_on_the_other_strand_joins_the_same_two() {
    let a = plain("S\ta\tAC\nS\tb\tGT\nJ\ta\t+\tb\t+\t3\nP\tp\tb-;a-\t*\n");
    assert_eq!(lengths(&a), [("p".to_string(), 7)]);
    assert!(a.jumps.is_empty());
}

#[test]
fn gfa2_overlaps_are_links_and_what_lies_inside_another_is_not() {
    let two = "S\tx\t6\tACGTAC\nS\ty\t6\tACGGGG\n";
    let dovetail = plain(&format!("{two}E\te1\tx+\ty+\t4\t6$\t0\t2\t2M\n"));
    assert_eq!(
        dovetail.links[0],
        Link {
            from: 0,
            to: 1,
            cigar: "2M".into(),
            ..Link::default()
        }
    );
    // y read backwards: the overlap is at the end of y as it is written
    let turned = plain(&format!("{two}E\t*\tx+\ty-\t4\t6$\t4\t6$\t*\n"));
    assert_eq!(
        (turned.links[0].to_rev, turned.links[0].cigar.as_str()),
        (true, "2M")
    );
    // named the other way round: it still goes from x to y
    let other = plain(&format!("{two}E\t*\ty+\tx+\t0\t2\t4\t6$\t2M\n"));
    assert_eq!((other.links[0].from, other.links[0].to), (0, 1));
    let inside = plain(&format!("{two}E\t*\tx+\ty+\t1\t3\t0\t2\t2M\n"));
    assert!(inside.links.is_empty());
}

#[test]
fn a_gfa2_group_is_a_path_with_the_gaps_it_names() {
    let a = plain(
        "H\tVN:Z:2.0\nS\ta\t4\tACGT\nS\tb\t4\tGGGG\nS\tc\t4\tTTTT\nE\te\ta+\tb+\t2\t4$\t0\t2\t2M\nG\tg\tb+\tc+\t3\t*\nO\tp\ta+ b+ g+ c+\tCM:Z:said\n",
    );
    // 4 + 4 - 2, 3 and 4
    assert_eq!(lengths(&a), [("p".to_string(), 13)]);
    assert_eq!(a.paths[0].comment, "said");
    assert!(a.jumps.is_empty());
}

#[test]
fn a_path_through_a_segment_left_out_goes_with_it() {
    let mut f = Filters::default();
    regions("b\n", &mut f.exclude).unwrap();
    let a = parse(
        "S\ta\tAC\nS\tb\tGT\nS\tc\t*\nL\ta\t+\tb\t+\t0M\nJ\ta\t+\tc\t+\t2\nP\tp\ta+,b+\t*\nP\tq\ta+;c+\t*\n",
        &f,
    )
    .unwrap();
    assert_eq!(names(&a), ["a", "c"]);
    assert!(a.links.is_empty());
    assert_eq!(lengths(&a), [("q".to_string(), 4)]);
}

fn filtered(include: Option<&str>, exclude: &str, compress: Option<usize>, text: &str) -> Assembly {
    let mut f = Filters {
        compress,
        ..Filters::default()
    };
    if let Some(list) = include {
        let mut r = Regions::new();
        regions(list, &mut r).unwrap();
        f.include = Some(r);
    }
    regions(exclude, &mut f.exclude).unwrap();
    parse(text, &f).unwrap()
}

#[test]
fn the_lists_keep_and_cut_names_and_regions() {
    let text = ">s1\nAACCGGTTAC\n>s2\nGGCC\n";
    let kept = |include: Option<&str>, exclude: &str| -> Vec<(String, Vec<u8>)> {
        let a = filtered(include, exclude, None, text);
        a.paths
            .iter()
            .map(|p| {
                let id = match p.items[0] {
                    Item::Seg { id, .. } => id,
                    _ => unreachable!(),
                };
                (p.name.clone(), a.segments[id].seq.clone())
            })
            .collect()
    };
    let one = |name: &str, seq: &str| (name.to_string(), seq.as_bytes().to_vec());
    assert_eq!(kept(Some("s2\n"), ""), [one("s2", "GGCC")]);
    assert_eq!(
        kept(Some("s1 6 8\ns1 0 2\ns1 1 3\n"), ""),
        [one("s1", "AACTT")]
    );
    assert_eq!(kept(None, "s2\ns1 2 8\n"), [one("s1", "AAAC")]);
    // in the first and not in the second
    assert_eq!(kept(Some("s1 0 8\n"), "s1 2 4\n"), [one("s1", "AAGGTT")]);
    assert_eq!(kept(None, "s1 0 99\ns2 0 2\n"), [one("s2", "CC")]);
}

#[test]
fn a_list_line_that_is_not_one_is_refused() {
    let mut r = Regions::new();
    for bad in ["a 5 5", "a 1", "a x 2"] {
        assert!(regions(bad, &mut r).is_err(), "{bad}");
    }
}

#[test]
fn runs_longer_than_the_length_given_become_one_base() {
    let a = filtered(None, "", Some(2), "@r\nAAAAACCGTTT\n+\nABCDEFGHIJK\n");
    assert_eq!(a.segments[0].seq, b"ACCGT");
    assert_eq!(a.segments[0].qual, b"AFGHI");
}

#[test]
fn gaps_are_not_compressed() {
    let f = Filters {
        compress: Some(2),
        ..Filters::default()
    };
    let a = parse(">s\nACCCGTNNNNNNNNNNACGT\n", &f).unwrap();
    assert_eq!(lengths(&a), [("s".to_string(), 18)]);
}

#[test]
fn a_group_of_edges_holds_the_segments_they_join() {
    let text = "S\ta\t8\tACGTACGT\nS\tb\t8\tACGTAAAA\nS\tc\t4\tGGGG\nE\te1\ta+\tb+\t4\t8$\t0\t4\t4M\nE\te2\tb+\tc+\t8$\t8$\t0\t0\t0M\n";
    for group in [
        "O\tp\te1+ e2+\n",
        "O\tp\ta+ e1+ e2+ c+\n",
        "O\tp\te1+ b+ e2+\n",
    ] {
        let a = plain(&format!("{text}{group}"));
        assert_eq!(lengths(&a), [("p".to_string(), 16)], "{group}");
    }
    // read the other way
    let a = plain(&format!("{text}O\tp\tc- e2- e1-\n"));
    assert_eq!(lengths(&a), [("p".to_string(), 16)]);
    assert!(refused(&format!("{text}O\tp\tc+ e1+\n")).contains("does not go on"));
}

#[test]
fn an_overlap_read_backwards_counts_the_bases_of_the_other_segment() {
    // 6 bases of a, 4 of b
    let text = "S\ta\tAAAACCCCGG\nS\tb\tCCGGTTTTTT\nL\ta\t+\tb\t+\t4M2D\n";
    assert_eq!(
        lengths(&plain(&format!("{text}P\tp\ta+,b+\t*\n"))),
        [("p".to_string(), 16)]
    );
    assert_eq!(
        lengths(&plain(&format!("{text}P\tp\tb-,a-\t*\n"))),
        [("p".to_string(), 14)]
    );
}

#[test]
fn lengths_no_file_can_mean_are_refused() {
    for text in [
        "S\ta\t*\tLN:i:18446744073709551615\n",
        "S\ta\t99999999999999999999999\t*\n",
        "S\ta\tAC\nS\tb\tGT\nJ\ta\t+\tb\t+\t9223372036854775807\n",
        "S\ta\tAC\nS\tb\tGT\nG\tg\ta+\tb+\t9223372036854775807\t*\n",
    ] {
        assert!(refused(text).contains("line"), "{text}");
    }
}

#[test]
fn records_for_other_programs_are_passed_over() {
    let a = plain("S\tutg1\tACGT\nA\tutg1\t0\t+\tread1\t0\t4\n");
    assert_eq!(names(&a), ["utg1"]);
    assert!(refused("S\tx\tAC\nAB\tmore\n").contains("not a line of"));
}

#[test]
fn a_group_goes_with_a_segment_left_out_that_it_names_by_an_edge_or_a_gap() {
    let text = "H\tVN:Z:2.0\nS\ta\t4\tACGT\nS\tb\t4\tGGGG\nE\te1\ta+\tb+\t4$\t4$\t0\t0\t0M\nG\tg1\ta+\tb+\t5\t*\nO\tp\ta+ e1+ b+\nO\tq\ta+ g1+ b+\nO\tr\ta+\n";
    let a = filtered(None, "b", None, text);
    assert_eq!(lengths(&a), [("r".to_string(), 4)]);
}

#[test]
fn a_group_cannot_follow_an_edge_that_lies_inside_a_segment() {
    let said = refused(
        "H\tVN:Z:2.0\nS\ta\t4\tACGT\nS\tb\t4\tGGGG\nE\te2\ta+\tb+\t1\t3\t0\t4$\t2M\nO\tp\ta+ e2+ b+\n",
    );
    assert!(said.contains("not an overlap of one end"), "{said}");
}

#[test]
fn segments_that_overlap_are_not_made_shorter() {
    let overlapping = "S\ta\tCCAAAAA\nS\tb\tAAAAAGG\nL\ta\t+\tb\t+\t5M\nP\tp\ta+,b+\t*\n";
    let compress = |text: &str| {
        let f = Filters {
            compress: Some(1),
            ..Filters::default()
        };
        parse(text, &f)
    };
    let said = compress(overlapping).unwrap_err();
    assert!(said.contains("cannot be used there"), "{said}");
    // an overlap said by the path alone counts too, and one of nothing does not
    let by_path = "S\ta\tCCAAAAA\nS\tb\tAAAAAGG\nP\tp\ta+,b+\t5M\n";
    assert!(compress(by_path).unwrap_err().contains("has overlaps"));
    let apart = "S\ta\tCCAAAAA\nS\tb\tAAAAAGG\nL\ta\t+\tb\t+\t0M\nP\tp\ta+,b+\t*\n";
    assert_eq!(lengths(&compress(apart).unwrap()), [("p".to_string(), 4)]);
}

#[test]
fn a_fastq_record_without_bases_is_a_record() {
    let a = plain("@e\n\n+\n\n@f\nAC\n+\nII\n\n@g\nGT\n+\nII\n");
    assert_eq!(
        lengths(&a),
        [
            ("e".to_string(), 0),
            ("f".to_string(), 2),
            ("g".to_string(), 2)
        ]
    );
}

#[test]
fn a_stretch_listed_inside_another_takes_nothing_from_it() {
    let a = filtered(Some("s1 0 5\ns1 2 3\n"), "", None, ">s1\nAACCGGTTAC\n");
    assert_eq!(lengths(&a), [("s1".to_string(), 5)]);
}

#[test]
fn comment_lines_of_a_gfa_are_passed_over() {
    let a = plain("# made by hand\nS\ta\tAC\n#\nS\tb\tGT\n");
    assert_eq!(names(&a), ["a", "b"]);
}

#[test]
fn a_distance_below_nothing_is_nothing() {
    let a = plain("S\ta\tACGT\nS\tb\tGGCC\nJ\ta\t+\tb\t+\t-5\nP\tp\ta+;b+\t*\n");
    assert_eq!(lengths(&a), [("p".to_string(), 8)]);
    assert!(refused("S\ta\tACGT\nJ\ta\t+\ta\t+\t-\n").contains("line 2"));
}

#[test]
fn an_edge_said_the_other_way_round_swaps_insertions_and_deletions() {
    let two = "S\ta\t10\tACGTACGTAC\nS\tb\t10\tACGTACGTAC\n";
    // the overlap is at the start of the first and the end of the second: the link goes from the second
    let swapped = plain(&format!("{two}E\t*\ta+\tb+\t0\t5\t6\t10$\t4M1D\n"));
    assert_eq!(
        (swapped.links[0].from, swapped.links[0].cigar.as_str()),
        (1, "4M1I")
    );
    let other = plain(&format!("{two}E\t*\ta+\tb+\t0\t4\t5\t10$\t4M1I\n"));
    assert_eq!(other.links[0].cigar, "4M1D");
    let straight = plain(&format!("{two}E\t*\tb+\ta+\t6\t10$\t0\t5\t4M1D\n"));
    assert_eq!(
        (straight.links[0].from, straight.links[0].cigar.as_str()),
        (1, "4M1D")
    );
}

#[test]
fn the_overlaps_of_a_path_line_count_the_bases_of_the_segment_that_follows() {
    let a = plain(
        "S\ta\tAAAACCCCGGGG\nS\tb\tCCCCTGGGGTTT\nL\ta\t+\tb\t+\t4M1I3M\nP\tp\ta+,b+\t4M1I3M\n",
    );
    assert_eq!(a.paths[0].items[1], Item::Overlap(8));
}

#[test]
fn two_paths_of_one_name_are_refused() {
    let said = refused("S\ta\tACGT\nP\tp\ta+\t*\nP\tp\ta+\t*\n");
    assert!(said.contains("two paths are named 'p'"), "{said}");
}

#[test]
fn a_group_that_starts_with_an_edge_read_backwards_starts_at_its_other_end() {
    let text = "S\ta\t8\tTTTTTCAG\nS\tb\t7\tCAGGGGG\nE\te1\ta+\tb+\t5\t8$\t0\t3\t3M\nO\tp\te1+\nO\tq\te1-\n";
    let a = plain(text);
    let bases = |p: usize| {
        let items = &a.paths[p].items;
        let first = match items[0] {
            Item::Seg { id, rev, .. } => (a.segments[id].name.clone(), rev),
            _ => panic!("{items:?}"),
        };
        (first, a.path_len(&a.paths[p]))
    };
    assert_eq!(bases(0), (("a".to_string(), false), 12));
    assert_eq!(bases(1), (("b".to_string(), true), 12));
}

#[test]
fn a_path_does_not_take_a_jump_that_says_it_is_another_s() {
    // q takes the only jump nothing is said of; r, after it, takes it again rather than p's
    let a = plain("S\ta\tAC\nS\tb\tGT\nJ\ta\t+\tb\t+\t7\tpn:Z:p\nJ\ta\t+\tb\t+\t3\nP\tq\ta+;b+\t*\nP\tr\ta+;b+\t*\n");
    assert_eq!(lengths(&a), [("q".to_string(), 7), ("r".to_string(), 7)]);
    let said = refused("S\ta\tAC\nJ\ta\t+\ta\t+\t7\tnp:i:1\nP\tq\ta+;a+\t*\n");
    assert!(said.contains("no J line joins them"), "{said}");
}

#[test]
fn a_link_alone_with_an_overlap_keeps_its_segments_from_being_made_shorter() {
    let f = Filters {
        compress: Some(1),
        ..Filters::default()
    };
    let said = parse("S\ta\tCCAAAAA\nS\tb\tAAAAAGG\nL\ta\t+\tb\t+\t5M\n", &f).unwrap_err();
    assert!(said.contains("cannot be used there"), "{said}");
}
