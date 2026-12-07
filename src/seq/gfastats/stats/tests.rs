use super::super::read::{self, Filters};
use super::*;

fn asm(text: &str) -> Assembly {
    read::parse(text, &Filters::default()).unwrap()
}

const TWO: &str = ">s1\nACGTACGTNNNNNacgt\n>s2\nGGCC\n";

fn value(t: &Table, label: &str) -> String {
    t.iter()
        .find(|(l, _)| l == label)
        .unwrap_or_else(|| panic!("no '{label}' in {t:?}"))
        .1
        .clone()
}

#[test]
fn the_summary_of_two_scaffolds_is_what_is_counted_by_hand() {
    let t = summary(&asm(TWO), None, false);
    let said: Vec<String> = t.iter().map(|(l, v)| format!("{l}={v}")).collect();
    assert_eq!(
        said,
        [
            "# scaffolds=2",
            "Total scaffold length=21",
            "Average scaffold length=10.50",
            "Scaffold N50=17",
            "Scaffold auN=14.52",
            "Scaffold L50=1",
            "Largest scaffold=17",
            "Smallest scaffold=4",
            "# contigs=3",
            "Total contig length=16",
            "Average contig length=5.33",
            "Contig N50=8",
            "Contig auN=6.00",
            "Contig L50=1",
            "Largest contig=8",
            "Smallest contig=4",
            "# gaps in scaffolds=1",
            "Total gap length in scaffolds=5",
            "Average gap length in scaffolds=5.00",
            "Gap N50 in scaffolds=5",
            "Gap auN in scaffolds=5.00",
            "Gap L50 in scaffolds=1",
            "Largest gap in scaffolds=5",
            "Smallest gap in scaffolds=5",
            "Base composition (A:C:G:T)=3:5:5:3",
            "GC content %=62.50",
            "# soft-masked bases=4",
            "# segments=3",
            "Total segment length=16",
            "Average segment length=5.33",
            "# gaps=1",
            "# paths=2",
        ]
    );
}

#[test]
fn a_genome_size_adds_ng50_and_its_kin_after_the_l50() {
    let t = summary(&asm(TWO), Some(30), false);
    assert_eq!(t[0], ("Expected genome size".to_string(), "30".to_string()));
    let at = t.iter().position(|(l, _)| l == "Scaffold L50").unwrap();
    let next: Vec<String> = t[at + 1..at + 4]
        .iter()
        .map(|(l, v)| format!("{l}={v}"))
        .collect();
    assert_eq!(
        next,
        ["Scaffold NG50=17", "Scaffold auNG=10.17", "Scaffold LG50=1"]
    );
    // half of a genome of 100 is never reached
    let t = summary(&asm(TWO), Some(100), false);
    assert_eq!(value(&t, "Scaffold NG50"), "0");
    assert_eq!(value(&t, "Scaffold LG50"), "0");
}

#[test]
fn n50_is_the_length_at_which_half_is_first_reached() {
    let l = Lengths::new(vec![2, 3, 5]);
    // 5 of 10 is half exactly
    assert_eq!(l.nx(50, 10), Some((5, 1)));
    assert_eq!(l.nx(51, 10), Some((3, 2)));
    assert_eq!(l.nx(100, 10), Some((2, 3)));
    assert_eq!(l.nx(50, 21), None);
}

#[test]
fn nothing_at_all_gives_zeros_and_no_share_of_gc() {
    let t = summary(&asm("H\tVN:Z:1.2\n"), None, false);
    assert_eq!(value(&t, "# scaffolds"), "0");
    assert_eq!(value(&t, "Average scaffold length"), "0.00");
    assert_eq!(value(&t, "Scaffold auN"), "nan");
    assert_eq!(value(&t, "GC content %"), "0.00");
    assert_eq!(value(&t, "Average segment length"), "nan");
}

#[test]
fn the_nstar_table_has_ten_steps_of_each() {
    let t = nstar(&asm(TWO), None);
    assert_eq!(t.len(), 60);
    assert_eq!(value(&t, "Scaffold N80"), "17");
    assert_eq!(value(&t, "Scaffold N90"), "4");
    assert_eq!(value(&t, "Scaffold L90"), "2");
    assert_eq!(value(&t, "Gap L100"), "1");
    let t = nstar(&asm(TWO), Some(30));
    assert_eq!(t.len(), 100);
    assert_eq!(value(&t, "Scaffold NG10"), "17");
    assert_eq!(value(&t, "Contig LG40"), "2");
}

#[test]
fn coordinates_in_agp_and_bed() {
    let a = asm(TWO);
    assert_eq!(
        coordinates(&a, Of::Agp),
        "s1\t1\t8\t1\tW\ts1.1\t1\t8\t+\n\
         s1\t9\t13\t2\tN\t5\tscaffold\tyes\tunspecified\n\
         s1\t14\t17\t3\tW\ts1.3\t1\t4\t+\n\
         s2\t1\t4\t1\tW\ts2.1\t1\t4\t+\n"
    );
    assert_eq!(coordinates(&a, Of::Scaffolds), "s1\t0\t17\ns2\t0\t4\n");
    assert_eq!(
        coordinates(&a, Of::Contigs),
        "s1\t0\t8\ns1\t13\t17\ns2\t0\t4\n"
    );
    assert_eq!(coordinates(&a, Of::Gaps), "s1\t8\t13\n");
    assert_eq!(sizes(&a, Of::Scaffolds), "s1\t17\ns2\t4\n");
    assert_eq!(sizes(&a, Of::Contigs), "s1.1\t8\ns1.3\t4\ns2.1\t4\n");
    assert_eq!(sizes(&a, Of::Gaps), "s1.2\t5\n");
}

#[test]
fn what_overlaps_is_counted_once_and_left_out_of_the_second_component() {
    let two = "S\tx\tACGTAC\nS\ty\tACGGGG\nL\tx\t+\ty\t+\t2M\n";
    let a = asm(&format!("{two}P\tp\tx+,y+\t*\n"));
    assert_eq!(
        coordinates(&a, Of::Agp),
        "p\t1\t6\t1\tW\tx\t1\t6\t+\np\t7\t10\t2\tW\ty\t3\t6\t+\n"
    );
    // read the other way, the shared bases are at the end of x as it is written
    let a = asm(&format!("{two}P\tp\ty-,x-\t*\n"));
    assert_eq!(
        coordinates(&a, Of::Agp),
        "p\t1\t6\t1\tW\ty\t1\t6\t-\np\t7\t10\t2\tW\tx\t1\t4\t-\n"
    );
}

#[test]
fn the_reports_have_a_row_to_each_path_and_segment() {
    let a = asm("S\tx\tAAAcg\nS\ty\tTT\nJ\tx\t-\ty\t+\t3\nP\tp\tx-;y+\t*\tCM:Z:hi\n");
    let paths = path_report(&a);
    let row: Vec<&str> = paths.lines().nth(1).unwrap().split('\t').collect();
    // x read backwards is cgTTT
    assert_eq!(
        row,
        ["1", "p", "hi", "10", "7", "2", "0", "1", "1", "5", "2", "N"]
    );
    let segments = segment_report(&a, false);
    assert_eq!(
        segments.lines().nth(1).unwrap(),
        "1\tx\t\t5\t3\t1\t1\t0\t40.00\t2\tN"
    );
    assert_eq!(segments.lines().count(), 3);
    assert!(segment_report(&a, true)
        .lines()
        .nth(1)
        .unwrap()
        .ends_with("\tN\tAAAcg\t"));
}

fn graph_of(links: &[(&str, char, &str, char)], extra: &str) -> Assembly {
    let mut text = String::from(
        "S\ta\tAAAA\nS\tb\tCCCC\nS\tc\tGGGG\nS\td\tTTTT\nS\te\tACAC\nS\tf\t*\tLN:i:10\n",
    );
    for (a, x, b, y) in links {
        text.push_str(&format!("L\t{a}\t{x}\t{b}\t{y}\t0M\n"));
    }
    text.push_str(extra);
    asm(&text)
}

#[test]
fn the_graph_numbers_of_a_bubble_a_loop_and_a_lone_segment() {
    let a = graph_of(
        &[
            ("a", '+', "b", '+'),
            ("a", '+', "c", '+'),
            ("b", '+', "d", '+'),
            ("c", '+', "d", '+'),
            ("e", '+', "e", '+'),
        ],
        "P\tp\te+\t*\n",
    );
    let t = summary(&a, None, true);
    for (label, said) in [
        ("# edges", "5"),
        ("Average degree", "0.83"),
        ("# connected components", "2"),
        ("Largest connected component length", "16"),
        ("# dead ends", "4"),
        ("# disconnected components", "1"),
        ("Total length disconnected components", "10"),
        ("# separated components", "3"),
        ("# bubbles", "1"),
        ("Bubble 1", "b,c"),
        ("# circular segments", "1"),
        ("# circular paths", "1"),
    ] {
        assert_eq!(value(&t, label), said, "{label}");
    }
}

#[test]
fn a_branch_beside_a_straight_link_is_a_bubble_and_a_chain_is_not() {
    let chain = [("a", '+', "b", '+'), ("b", '+', "c", '+')];
    assert!(graph(&graph_of(&chain, "")).bubbles.is_empty());
    let insertion = [chain[0], chain[1], ("a", '+', "c", '+')];
    assert_eq!(graph(&graph_of(&insertion, "")).bubbles, [vec![1]]);
    // the branch read backwards is the same branch
    let turned = [
        ("a", '+', "b", '-'),
        ("b", '-', "c", '+'),
        ("c", '-', "a", '-'),
    ];
    assert_eq!(graph(&graph_of(&turned, "")).bubbles, [vec![1]]);
}

#[test]
fn a_path_whose_end_is_linked_to_its_start_is_a_circle() {
    let two = "S\ta\tACGT\nS\tb\tGGCC\nL\ta\t+\tb\t+\t0M\nL\tb\t+\ta\t+\t0M\nP\tp\ta+,b+\t*\n";
    assert_eq!(
        value(&summary(&asm(two), None, false), "# circular paths"),
        "1"
    );
    // linked to itself, but the path ends on the other strand
    let turned = "S\ta\tACGT\nS\tb\tGGCC\nL\ta\t+\ta\t+\t0M\nL\ta\t+\tb\t+\t0M\nL\tb\t+\ta\t-\t0M\nP\tp\ta+,b+,a-\t*\n";
    assert_eq!(
        value(&summary(&asm(turned), None, false), "# circular paths"),
        "0"
    );
}

#[test]
fn a_lowercase_n_or_x_is_not_a_soft_masked_base() {
    let a = asm("S\ts\tACacnxGT\n");
    assert_eq!(value(&summary(&a, None, false), "# soft-masked bases"), "2");
}

#[test]
fn a_hairpin_to_the_other_strand_is_not_a_circular_segment() {
    let a = asm("S\ts\tACGT\nL\ts\t+\ts\t-\t0M\n");
    assert_eq!(value(&summary(&a, None, false), "# circular segments"), "0");
    assert!(segment_report(&a, false)
        .lines()
        .nth(1)
        .unwrap()
        .ends_with("\tN"));
}

#[test]
fn branches_that_come_back_to_the_end_they_left_are_no_bubble() {
    let loops = [
        ("a", '+', "b", '+'),
        ("a", '+', "b", '-'),
        ("a", '+', "c", '+'),
        ("a", '+', "c", '-'),
    ];
    assert!(graph(&graph_of(&loops, "")).bubbles.is_empty());
}

#[test]
fn two_segments_with_one_link_are_a_connected_component() {
    let g = graph(&graph_of(&[("a", '+', "b", '+')], ""));
    assert_eq!((g.connected, g.largest_connected), (1, 8));
    assert_eq!((g.isolated, g.isolated_length), (4, 22));
}

#[test]
fn a_jump_that_no_path_takes_is_still_a_gap() {
    let t = summary(&asm("S\ta\tAA\nS\tb\tCC\nJ\ta\t+\tb\t+\t5\n"), None, false);
    assert_eq!(value(&t, "# gaps in scaffolds"), "0");
    assert_eq!(value(&t, "# gaps"), "1");
}

#[test]
fn a_gap_of_no_length_has_no_line_of_its_own() {
    let a = asm("S\ta\tAA\nS\tb\tCC\nJ\ta\t+\tb\t+\t0\nP\tp\ta+;b+\t*\n");
    assert_eq!(
        coordinates(&a, Of::Agp),
        "p\t1\t2\t1\tW\ta\t1\t2\t+\np\t3\t4\t2\tW\tb\t1\t2\t+\n"
    );
    assert_eq!(coordinates(&a, Of::Gaps), "");
}
