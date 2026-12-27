//! One rule at a time, on pieces, depths and events made by hand, with a case on each side of where the rule turns.

use super::*;
use crate::seq::severus::depth::Depth;
use crate::seq::severus::input::{Data, Inserted, Piece, Row};

/// The contigs of `HEADER`.
fn targets() -> Vec<(String, usize)> {
    ["c1", "c2", "c3"]
        .map(|c| (c.to_string(), 100_000))
        .to_vec()
}

/// A believed piece of read `read`: `len` bases of it from base `from`, aligned forward from `start` of the contig.
fn piece(read: u64, contig: u32, start: u32, from: u32, len: u32) -> Piece {
    Piece {
        sample: 0,
        read,
        contig,
        start,
        end: start + len,
        reach: start + len,
        from,
        to: from + len,
        clip5: from,
        read_len: from + len,
        reverse: false,
        record: from,
        mapq: 60,
        hp: 0,
        mm: 0,
        pass: true,
    }
}

/// `n` reads, numbered from `first`: 5000 bases that end at `left` of c1, `gap` that align nowhere, and 5000 from `right`.
fn joined(first: u64, n: u64, left: u32, right: (u32, u32), gap: u32) -> Vec<Piece> {
    let (contig, start) = right;
    let read = |r| {
        [
            piece(r, 0, left - 5000, 0, 5000),
            piece(r, contig, start, 5000 + gap, 5000),
        ]
    };
    (first..first + n).flat_map(read).collect()
}

fn found(pieces: &[Piece]) -> Vec<Event> {
    junctions::find(pieces, &targets(), &Options::default())
}

/// A record of c1 that is a whole read of 10 000 bases without a mismatch or a haplotype.
fn row(sample: u16, start: u32, end: u32) -> Row {
    Row {
        sample,
        read: 0,
        contig: 0,
        start,
        end,
        read_len: 10_000,
        aligned: 10_000,
        mm: 0,
        mapq: 60,
        hp: 0,
        split: false,
    }
}

/// The depth of two samples with reads of c1: sample, start, end, how many.
fn depth_of(of: &[(u16, u32, u32, usize)]) -> Depth {
    let mut data = Data::default();
    for &(sample, start, end, n) in of {
        data.rows.extend(vec![row(sample, start, end); n]);
    }
    depth::label(&mut data, 2, &Options::default())
}

fn at(pos: u32, dir: i8) -> Place {
    Place {
        contig: 0,
        pos,
        dir,
    }
}

/// One entry for each `(sample, haplotype of both ends, number of reads)`, the reads numbered from `first`.
fn entries(first: u64, of: &[(u16, u8, u64)]) -> Vec<Entry> {
    let mut next = first;
    let entry = |&(sample, hp, n): &(u16, u8, u64)| {
        next += n;
        Entry {
            sample,
            hp: [hp, hp],
            reads: (next - n..next).collect(),
            merged: false,
        }
    };
    of.iter().map(entry).collect()
}

/// A junction of c1 that has passed so far, with four reads of the first sample; each end is a place and the side kept.
fn junction(a: (u32, i8), b: (u32, i8)) -> Event {
    Event {
        ends: [at(a.0, a.1), at(b.0, b.1)],
        entries: entries(0, &[(0, 0, 4)]),
        filter: PASS,
        qual: 60.0,
        ..Event::default()
    }
}

/// An insertion into c1 that has passed so far, with three reads of the first sample.
fn inserted(pos: u32, seq: Vec<u8>) -> Event {
    let side = Side {
        ends: 3,
        pass: 3,
        ..Side::default()
    };
    Event {
        ends: [at(pos, -1), at(pos, 1)],
        insertion: Some(Insertion {
            len: seq.len() as u32,
            seq,
            found_at: None,
        }),
        entries: entries(100, &[(0, 0, 3)]),
        filter: PASS,
        qual: 60.0,
        side: [side, side],
        ..Event::default()
    }
}

/// A believed insertion of read `read` into c1.
fn bases_at(read: u64, pos: u32, seq: &[u8]) -> Inserted {
    Inserted {
        sample: 0,
        read,
        contig: 0,
        pos,
        len: seq.len() as u32,
        seq: seq.to_vec(),
        mapq: 60,
        hp: 0,
        mm: 0,
        pass: true,
    }
}

fn clustered(of: &[Inserted], o: &Options) -> Vec<Event> {
    insertions::find(of, Vec::new(), &targets(), o)
}

/// The first `same` bases of `seq` and then others, in small letters so that no six-mer with one of them is one of `seq`.
fn partly(seq: &[u8], same: usize) -> Vec<u8> {
    let other = sim::genome(seq.len() - same, 4).to_ascii_lowercase();
    [&seq[..same], &other[..]].concat()
}

#[test]
fn a_piece_mapped_with_min_mapq_is_believed_and_one_below_it_is_not() {
    let mut data = Data {
        pieces: joined(0, 2, 30_000, (0, 33_000), 0),
        ..Data::default()
    };
    for (p, mapq) in data.pieces.iter_mut().zip([10, 10, 9, 9]) {
        p.mapq = mapq;
    }
    depth::label(&mut data, 1, &Options::default());
    let pass: Vec<bool> = data.pieces.iter().map(|p| p.pass).collect();
    assert_eq!(pass, [true, true, false, false]);
}

#[test]
fn a_read_less_than_half_aligned_is_believed_only_with_min_aligned_length() {
    // reads of 20 000 bases with 10 000 and 9999 of them aligned
    let mut data = Data::default();
    for (read, second) in [(0, 5000), (1, 4999)] {
        let pieces = [
            piece(read, 0, 25_000, 0, 5000),
            piece(read, 0, 33_000, 5000, second),
        ];
        data.pieces.extend(pieces.map(|p| Piece {
            read_len: 20_000,
            ..p
        }));
    }
    let mut believed = |min_aligned_length| {
        let o = Options {
            min_aligned_length,
            ..Options::default()
        };
        depth::label(&mut data, 1, &o);
        data.pieces.iter().map(|p| p.pass).collect::<Vec<_>>()
    };
    assert_eq!(believed(None), [true, true, false, false]);
    assert_eq!(believed(Some(7000)), [true; 4]);
}

#[test]
fn the_depth_leaves_out_records_mapped_with_min_mapq_or_less() {
    // not the boundary of what is believed: Severus counts the coverage above --min-mapq only
    let counted = |mapq| {
        let mut data = Data {
            rows: vec![Row {
                mapq,
                ..row(0, 24_000, 39_000)
            }],
            ..Data::default()
        };
        let depth = depth::label(&mut data, 1, &Options::default());
        depth.counts(0, 0, 30_000).hp[0]
    };
    assert_eq!((counted(10), counted(11)), (0, 1));
}

#[test]
fn pieces_with_max_unmapped_seq_bases_between_them_are_not_joined() {
    let events = |gap| found(&joined(0, 2, 30_000, (0, 33_000), gap)).len();
    assert_eq!((events(999), events(1000)), (1, 0));
}

#[test]
fn a_breakpoint_of_one_read_makes_no_event() {
    let events = |n| found(&joined(0, n, 30_000, (0, 33_000), 0)).len();
    assert_eq!((events(1), events(2)), (0, 1));
}

#[test]
fn a_junction_needs_two_believed_reads_of_one_sample() {
    let filtered = |sample_of_second| {
        let mut pieces = joined(0, 2, 30_000, (0, 33_000), 0);
        pieces[2..]
            .iter_mut()
            .for_each(|p| p.sample = sample_of_second);
        found(&pieces)[0].filter
    };
    assert_eq!((filtered(0), filtered(1)), (PASS, "FAIL"));
}

#[test]
fn overlapping_deletions_are_one_only_when_their_lengths_differ_by_less_than_50() {
    let filtered = |right| {
        let mut pieces = joined(0, 3, 30_000, (0, 33_000), 0);
        pieces.extend(joined(3, 3, 30_080, (0, right), 0));
        found(&pieces).iter().map(|e| e.filter).collect::<Vec<_>>()
    };
    // 3049 and 3050 bases against 3000
    assert_eq!(filtered(33_129), [PASS, "FAIL_IMPREC_DEL"]);
    assert_eq!(filtered(33_130), [PASS, PASS]);
}

#[test]
fn a_breakpoint_where_over_0_67_of_the_junctions_have_no_partner_is_dropped() {
    let events = |alone| {
        let mut pieces = joined(0, 3, 30_000, (0, 33_000), 0);
        // their other end is too near the end of its contig to be a breakpoint
        pieces.extend(joined(3, alone, 30_000, (1, 2000), 0));
        found(&pieces).len()
    };
    // 6 of 9 junctions are under 0.67 of them, 7 of 10 over it
    assert_eq!((events(6), events(7)), (1, 0));
}

#[test]
fn a_breakpoint_with_over_seven_partners_is_dropped_if_a_junction_there_has_none() {
    let events = |partners: u32, alone| {
        let mut pieces = joined(0, alone, 30_000, (1, 2000), 0);
        for i in 0..partners {
            let first = alone + 2 * u64::from(i);
            pieces.extend(joined(first, 2, 30_000, (0, 40_000 + 2000 * i), 0));
        }
        found(&pieces).len()
    };
    assert_eq!((events(7, 1), events(8, 1), events(8, 0)), (7, 0, 8));
}

/// The haplotype and the number of reads of each entry that the filters leave of a junction with these reads.
fn haplotypes(of: &[(u8, u64)]) -> Vec<(u8, usize)> {
    let of: Vec<_> = of.iter().map(|&(hp, n)| (0, hp, n)).collect();
    let mut events = [Event {
        entries: entries(0, &of),
        ..junction((30_000, 1), (33_000, -1))
    }];
    let o = Options::default();
    filter::apply(&mut events, &Depth::default(), 1, None, None, &o);
    let left = events[0].entries.iter().filter(|e| !e.merged);
    left.map(|e| (e.hp[0], e.reads.len())).collect()
}

#[test]
fn reads_without_a_haplotype_join_one_of_over_two_reads_and_else_it_joins_them() {
    assert_eq!(haplotypes(&[(0, 2), (1, 3)]), [(1, 5)]);
    assert_eq!(haplotypes(&[(0, 2), (1, 2)]), [(0, 4)]);
}

#[test]
fn a_haplotype_under_0_66_of_the_other_joins_it() {
    // 0.66 of 10 reads is 6.6
    assert_eq!(haplotypes(&[(1, 10), (2, 6)]), [(1, 16)]);
    assert_eq!(haplotypes(&[(1, 10), (2, 7)]), [(1, 10), (2, 7)]);
}

#[test]
fn of_two_close_insertions_that_share_0_7_of_their_six_mers_one_is_dropped() {
    let seq = sim::genome(105, 5);
    assert_eq!(insertions::kmers(&seq).len(), 100);
    let filtered = |same| {
        let other = inserted(30_100, partly(&seq, same));
        let mut events = [inserted(30_000, seq.clone()), other];
        let o = Options::default();
        filter::apply(&mut events, &Depth::default(), 1, None, None, &o);
        events.map(|e| e.filter)
    };
    // 70 and 69 six-mers of 100
    assert_eq!(filtered(75), ["FAIL_MERGED", PASS]);
    assert_eq!(filtered(74), [PASS, PASS]);
}

#[test]
fn a_share_of_exactly_vaf_thr_is_enough() {
    let filtered = |reference| {
        let mut events = [Event {
            entries: entries(0, &[(0, 0, 3)]),
            ..junction((30_000, 1), (33_000, -1))
        }];
        let depth = depth_of(&[(0, 24_000, 39_000, reference)]);
        let o = Options::default();
        filter::apply(&mut events, &depth, 1, None, None, &o);
        events[0].filter
    };
    // 3 reads of 60 are 0.05
    assert_eq!((filtered(57), filtered(58)), (PASS, "FAIL_LOWVAF"));
}

#[test]
fn a_call_with_exactly_tin_ratio_in_the_control_is_somatic() {
    let somatic = |reference| {
        let mut events = [Event {
            entries: entries(0, &[(0, 0, 5), (1, 0, 1)]),
            ..junction((30_000, 1), (33_000, -1))
        }];
        let depth = depth_of(&[(1, 24_000, 39_000, reference)]);
        let o = Options::default();
        filter::apply(&mut events, &depth, 2, Some(1), None, &o);
        events[0].somatic
    };
    // 1 read of 100 is 0.01
    assert_eq!((somatic(99), somatic(98)), (true, false));
}

#[test]
fn a_deletion_of_up_to_10000_bases_needs_no_drop_of_the_depth() {
    let kind = |length: u32| {
        let mut events = [
            junction((30_000, 1), (30_000 + length, -1)),
            // a breakpoint inside
            junction((34_000, 1), (34_200, -1)),
        ];
        types::assign(&mut events, &Depth::default(), &targets());
        events[0].kind
    };
    assert_eq!((kind(10_000), kind(10_001)), (Kind::Del, Kind::Bnd));
}

#[test]
fn a_duplication_with_breakpoints_inside_needs_a_read_of_both_copies_or_more_depth() {
    let kind = |dup, more| {
        let mut events = [
            Event {
                dup,
                ..junction((30_000, -1), (50_000, 1))
            },
            junction((34_000, 1), (34_200, -1)),
        ];
        let depth = depth_of(&[(0, 24_000, 56_000, 10), (0, 31_000, 49_000, more)]);
        types::assign(&mut events, &depth, &targets());
        events[0].kind
    };
    // the depth between the ends must be over that beside them by more than half of the four reads
    assert_eq!(
        (kind(false, 2), kind(false, 3), kind(true, 0)),
        (Kind::Bnd, Kind::Dup, Kind::Dup)
    );
}

#[test]
fn the_two_junctions_of_an_inversion_span_lengths_over_0_95_of_each_other() {
    // `one` is from the start of the `--` junction to the end of the `++` one; the other way round it is 1000
    let kinds = |one: u32| {
        let mut events = [
            junction((30_000, 1), (30_010 + one, 1)),
            junction((30_010, -1), (31_000, -1)),
        ];
        types::assign(&mut events, &Depth::default(), &targets());
        events.map(|e| e.kind)
    };
    assert_eq!(kinds(951), [Kind::Inv, Kind::Inv]);
    assert_eq!(kinds(950), [Kind::Bnd, Kind::Bnd]);
}

#[test]
fn an_insertion_needs_two_believed_reads_of_one_sample_whatever_min_support() {
    let o = Options {
        min_support: 1,
        ..Options::default()
    };
    let seq = sim::genome(100, 9);
    let events = |second: Option<u16>| {
        let mut of = vec![bases_at(0, 30_000, &seq)];
        of.extend(second.map(|sample| Inserted {
            sample,
            ..bases_at(1, 30_000, &seq)
        }));
        clustered(&of, &o).len()
    };
    assert_eq!((events(None), events(Some(1)), events(Some(0))), (0, 0, 1));
}

#[test]
fn an_insertion_shorter_than_min_sv_size_is_not_called() {
    let events = |len| {
        let seq = sim::genome(len, 9);
        let of: Vec<_> = (0..3).map(|r| bases_at(r, 30_000, &seq)).collect();
        clustered(&of, &Options::default()).len()
    };
    assert_eq!((events(49), events(50)), (0, 1));
}

#[test]
fn insertions_scattered_over_more_than_their_length_times_reads_and_one_are_not_called() {
    let seq = sim::genome(50, 9);
    let events = |last| {
        let of = [30_000, 30_100, last].map(|pos| bases_at(u64::from(pos), pos, &seq));
        clustered(&of, &Options::default()).len()
    };
    // 50 bases and 3 reads: up to 200 apart
    assert_eq!((events(30_200), events(30_201)), (1, 0));
}

#[test]
fn an_insertion_supports_a_duplication_of_up_to_1_2_times_its_length() {
    let taken = |length: u32| {
        let mut duplications = [Event {
            dup: true,
            ..junction((30_000, -1), (30_000 + length, 1))
        }];
        let mut within = [inserted(30_500, sim::genome(1000, 9))];
        insertions::match_long(&mut duplications, &mut within, &Options::default());
        (within[0].filter, duplications[0].support())
    };
    assert_eq!(taken(1200), ("FAIL_LONG", 7));
    assert_eq!(taken(1201), (PASS, 4));
}

#[test]
fn a_read_whose_inserted_bases_are_unlike_the_typical_ones_is_left_out() {
    let seq = sim::genome(105, 5);
    assert_eq!(insertions::kmers(&seq).len(), 100);
    let support = |same| {
        let mut of: Vec<_> = (0..3).map(|r| bases_at(r, 30_000, &seq)).collect();
        of.push(bases_at(3, 30_000, &partly(&seq, same)));
        clustered(&of, &Options::default())[0].support()
    };
    // alike is more than 0.7 of the 100 six-mers less a slack of at least 50: 21 six-mers are, 19 are not
    assert_eq!((support(26), support(24)), (4, 3));
}
