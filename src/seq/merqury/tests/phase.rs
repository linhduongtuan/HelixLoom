//! Phase blocks on hap-mers laid out by hand.

use super::super::phase::{blocks, marks, Block, Mark, Scan};
use super::super::trio::gaps;
use super::*;

// ---- phase blocks -----------------------------------------------------------------------------------------------------------

/// Hap-mers of 21 bases: `(sequence, start, parent)`, the parent `A` (mother) or `B`; `|` is a gap of 10 bases.
fn lines(list: &[(usize, usize, char)]) -> Vec<Mark> {
    list.iter()
        .map(|&(seq, start, what)| Mark {
            seq,
            start,
            end: start + if what == '|' { 10 } else { 21 },
            hap: "AB".find(what),
        })
        .collect()
}

/// A run of hap-mers 30 bases apart on sequence 0.
fn row(text: &str) -> Vec<Mark> {
    let list: Vec<_> = text
        .chars()
        .enumerate()
        .map(|(i, c)| (0, 30 * i, c))
        .collect();
    lines(&list)
}

fn block(seq: usize, start: usize, end: usize, hap: usize, switches: u64, markers: u64) -> Block {
    Block {
        seq,
        start,
        end,
        hap,
        switches,
        markers,
    }
}

fn rules(num_switch: u64, short_range: u64) -> Rules {
    Rules {
        num_switch,
        short_range,
        break_at_gaps: false,
    }
}

#[test]
fn a_short_stretch_of_the_other_parent_is_counted_and_a_long_one_is_a_new_block() {
    let found = |text: &str, r: &Rules| blocks(&row(text), r).0;
    let r = rules(3, 20_000);
    assert_eq!(found("AABA", &r), [block(0, 0, 111, 0, 1, 4)]);
    assert_eq!(found("AABBA", &r), [block(0, 0, 141, 0, 2, 5)]);
    // three of the other parent: the block ends at its last hap-mer, and the new one begins at the first of the three
    assert_eq!(
        found("AAABBBB", &r),
        [block(0, 0, 81, 0, 0, 3), block(0, 90, 201, 1, 0, 4)]
    );
    // a block of one hap-mer is not written
    assert_eq!(found("ABBBB", &r), [block(0, 30, 141, 1, 0, 4)]);
    assert!(found("A", &r).is_empty() && blocks(&[], &r).0.is_empty());
    // the stretch is too long when it spans more than short_range bases, not when it spans as many
    assert_eq!(found("AABBA", &rules(100, 51)), found("AABBA", &r));
    assert_eq!(
        found("AABBA", &rules(100, 50)),
        [block(0, 0, 51, 0, 0, 2), block(0, 60, 141, 1, 0, 3)]
    );
    // the first hap-mer of the other parent alone is never a block, however short the limits
    assert_eq!(found("AABA", &rules(1, 0)), [block(0, 0, 111, 0, 1, 4)]);
    let said: Vec<_> = blocks(&row("AABAABBB"), &r)
        .1
        .iter()
        .map(|s| (s.1, s.2))
        .collect();
    assert_eq!(
        said,
        [
            ("Same", 0),
            ("Same", 0),
            ("Short", 0),
            ("SwitchBack", 0),
            ("Same", 0),
            ("Short", 0),
            ("Short", 0),
            ("Long", 1)
        ]
    );
}

#[test]
fn the_ends_of_sequences_and_of_the_file_are_as_the_java_has_them() {
    let r = rules(3, 20_000);
    // at the end of the file the pending hap-mers stay in the block, not counted as switches, and the block ends with them
    assert_eq!(blocks(&row("AAABB"), &r).0, [block(0, 0, 141, 0, 0, 5)]);
    // at the end of a sequence they are a block of their own, which takes the parent of the next line and the switches of the block
    let mut two = row("AABAABB");
    two.extend(lines(&[(1, 0, 'A'), (1, 30, 'A')]));
    assert_eq!(
        blocks(&two, &r).0,
        [
            block(0, 0, 141, 0, 1, 5),
            block(0, 150, 201, 0, 1, 2),
            block(1, 0, 51, 0, 0, 2),
        ]
    );
    // one pending hap-mer is dropped
    let mut one = row("AAB");
    one.extend(lines(&[(1, 0, 'B'), (1, 30, 'B')]));
    assert_eq!(
        blocks(&one, &r).0,
        [block(0, 0, 51, 0, 0, 2), block(1, 0, 51, 1, 0, 2)]
    );
}

#[test]
fn gaps_end_blocks_only_when_asked_to() {
    let r = rules(3, 20_000);
    assert_eq!(
        blocks(&row("AA|BB"), &r).0,
        // the block ends where the gap begins, the next begins where it ends
        [block(0, 0, 60, 0, 0, 2), block(0, 70, 141, 1, 0, 2)]
    );
    // a hap-mer of the other parent pending at a gap stays with the block, and is not carried past the gap
    assert_eq!(
        blocks(&row("AAB|AAA"), &r).0,
        [block(0, 0, 90, 0, 0, 3), block(0, 100, 201, 0, 0, 3)]
    );
    let seq = b"NNACGTACGTNNNACGTACGTNN".to_vec();
    let assembly = Assembly {
        name: "a".into(),
        seqs: vec![("s".into(), seq), ("empty".into(), b"NNN".to_vec())],
        kmers: Counts::default(),
    };
    let scans = [
        Scan {
            kmers: 12,
            hits: vec![(2, 0), (13, 1)],
        },
        Scan {
            kmers: 0,
            hits: vec![],
        },
    ];
    let shape = |marks: Vec<Mark>| {
        marks
            .iter()
            .map(|m| (m.seq, m.start, m.end, m.hap))
            .collect::<Vec<_>>()
    };
    assert_eq!(
        shape(marks(&assembly, &scans, 4, false)),
        [(0, 2, 6, Some(0)), (0, 13, 17, Some(1))]
    );
    // the gap before the first hap-mer is left out
    assert_eq!(
        shape(marks(&assembly, &scans, 4, true)),
        [
            (0, 2, 6, Some(0)),
            (0, 10, 13, None),
            (0, 13, 17, Some(1)),
            (0, 21, 23, None)
        ]
    );
    assert_eq!(gaps(b"nnACNGTNN"), [(0, 2), (4, 5), (7, 9)]);
    assert!(gaps(b"ACGT").is_empty());
}
