use super::*;
use crate::seq::minimap::sim::genome;
use crate::seq::verify::runs_of;

/// A read that lies on the target `t` from `pos` with this CIGAR, every base of quality 30: the bases of the expected sequence where the
/// CIGAR takes them, and unrelated ones where it puts bases in or clips.
fn record(expected: &[u8], pos: usize, cigar: &[(char, usize)]) -> Record {
    let unrelated = genome(2000, 900);
    let (mut seq, mut at) = (Vec::new(), pos);
    for &(op, n) in cigar {
        match op {
            'M' => seq.extend_from_slice(&expected[at..at + n]),
            'I' | 'S' => seq.extend_from_slice(&unrelated[..n]),
            _ => {}
        }
        if uses_target(op) {
            at += n;
        }
    }
    Record {
        name: "r".into(),
        flag: 0,
        target: Some("t".into()),
        pos,
        mapq: 60,
        cigar: cigar.to_vec(),
        qual: vec![30; seq.len()],
        seq,
        tags: Vec::new(),
    }
}

fn expected() -> Vec<u8> {
    genome(3000, 41)
}

fn found(r: Record) -> Evidence {
    gather(&[r], "t", &expected(), 1, 0)
}

/// The runs of positions, from 1 with both ends in, that have a count.
fn marked(counts: &[u32]) -> Vec<(usize, usize)> {
    runs_of(counts.iter().map(|&c| c > 0))
}

#[test]
fn a_position_in_two_spans_of_one_read_counts_once() {
    let mut into = vec![0; 10];
    add(&mut into, vec![(3, 8), (0, 5)]);
    assert_eq!(into, [1, 1, 1, 1, 1, 1, 1, 1, 0, 0]);
}

#[test]
fn an_insertion_or_a_deletion_of_ten_bases_or_more_is_marked_near_it() {
    let g = expected();
    let long = |op, n| marked(&found(record(&g, 100, &[('M', 500), (op, n), ('M', 500)])).long);
    // bases 600 (from 1) is the one the insertion follows; 25 on each side
    assert_eq!(long('I', 12), [(575, 625)]);
    // the deleted bases are 601 to 612
    assert_eq!(long('D', 12), [(576, 637)]);
    assert!(long('I', 9).is_empty() && long('D', 9).is_empty());
}

#[test]
fn bases_put_in_and_taken_out_next_to_each_other_cancel() {
    let g = expected();
    let put = found(record(&g, 100, &[('M', 500), ('I', 1), ('M', 500)]));
    assert_eq!(marked(&put.inserted), [(598, 602)]);
    let both = found(record(
        &g,
        100,
        &[('M', 500), ('D', 1), ('I', 1), ('M', 500)],
    ));
    assert!(marked(&both.inserted).is_empty());
}

#[test]
fn a_read_spans_the_positions_25_or_more_inside_its_alignment() {
    let g = expected();
    let e = found(record(&g, 100, &[('M', 1000)]));
    assert_eq!(marked(&e.spanning), [(126, 1075)]);
}

#[test]
fn a_clip_is_a_break_when_it_is_of_good_quality_and_away_from_the_ends() {
    let g = expected();
    let broken = |pos, cigar: &[(char, usize)]| marked(&found(record(&g, pos, cigar)).broken);
    let after = [('M', 1000), ('S', 150)];
    let before = [('S', 150), ('M', 1000)];
    assert_eq!(broken(100, &after), [(1076, 1126)]);
    assert_eq!(broken(500, &before), [(476, 526)]);
    // within 100 bases of an end of the target a read going on says nothing
    assert!(broken(1950, &after).is_empty());
    assert!(broken(50, &before).is_empty());
    // nor does a tail of poor quality
    let mut poor = record(&g, 100, &after);
    poor.qual[1000..].fill(5);
    assert!(marked(&found(poor).broken).is_empty());
}

#[test]
fn a_read_below_the_least_mapping_quality_is_no_evidence() {
    let g = expected();
    let mut r = record(&g, 100, &[('M', 1000)]);
    r.mapq = 10;
    let spanned =
        |least| !marked(&gather(std::slice::from_ref(&r), "t", &g, 1, least).spanning).is_empty();
    assert!(spanned(10) && !spanned(11));
}

#[test]
fn the_longest_gap_does_not_count_the_one_where_the_compared_stretch_was_cut_off() {
    let columns = |a: &str, b: &str| Alignment {
        a: a.bytes().collect(),
        b: b.bytes().collect(),
        score: 0.0,
        matches: 0,
        columns: a.len(),
    };
    // after a junction the far end is the end of the alignment, before it the start
    let end = columns("AC--GTAC------", "ACTTGTACGGGGGG");
    assert_eq!(longest_gap(&end, true), 2);
    assert_eq!(longest_gap(&end, false), 6);
    let start = columns("------ACGT--AC", "GGGGGGACGTTTAC");
    assert_eq!(longest_gap(&start, false), 2);
    assert_eq!(longest_gap(&start, true), 6);
}
