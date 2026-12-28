use super::*;
use crate::seq::gapclose::tests::{close, identity, long_reads, named, pairs, world};
use crate::seq::gapclose::{close_gaps, Options};

/// A base other than `b`.
fn other(b: u8) -> u8 {
    match b {
        b'A' => b'C',
        b'C' => b'G',
        b'G' => b'T',
        _ => b'A',
    }
}

/// The segments tile the scaffold, and each is what it says: bases of the input where it says so, `N` where a gap was left.
fn tiled(c: &Closed, input: &[u8]) {
    let (bases, segments) = (&c.scaffolds[0].1, &c.segments[0]);
    let mut at = 0;
    for s in segments {
        assert_eq!(s.from, at, "{segments:?}");
        at = s.to;
        match (s.kind, s.input) {
            (Kind::Input, Some((a, b))) => assert_eq!(&bases[s.from..s.to], &input[a..b]),
            (Kind::Gap, None) => assert!(bases[s.from..s.to].iter().all(|&b| b == b'N')),
            (Kind::Filled, None) => assert!(s.to > s.from),
            other => panic!("{other:?}"),
        }
    }
    assert_eq!(at, bases.len());
    // and the file says it too
    assert_eq!(c.details.lines().count(), segments.len() + 1);
    let last: Vec<&str> = c.details.lines().last().unwrap_or("").split('\t').collect();
    assert_eq!(last[1], bases.len().to_string(), "{}", c.details);
}

fn kinds(c: &Closed) -> Vec<Kind> {
    c.segments[0].iter().map(|s| s.kind).collect()
}

/// The bases of the filled stretches.
fn fills(c: &Closed) -> Vec<Vec<u8>> {
    c.segments[0]
        .iter()
        .filter(|s| s.kind == Kind::Filled)
        .map(|s| c.scaffolds[0].1[s.from..s.to].to_vec())
        .collect()
}

/// The places in the input that the scaftigs have.
fn inputs(c: &Closed) -> Vec<Option<(usize, usize)>> {
    c.segments[0]
        .iter()
        .filter(|s| s.kind == Kind::Input)
        .map(|s| s.input)
        .collect()
}

fn change(pos: usize, new: &[u8]) -> Change {
    Change {
        pos,
        new: new.to_vec(),
    }
}

fn segment(from: usize, to: usize, kind: Kind) -> Segment {
    Segment {
        from,
        to,
        kind,
        input: (kind == Kind::Input).then_some((from, to)),
    }
}

// The truth of the world below: scaftigs of 4,000, 5,000 and 4,500 bases, and between them 800 and 1,500 that the scaffold writes as 100 N.
const FIRST_GAP: std::ops::Range<usize> = 4000..4800;
const SECOND_GAP: std::ops::Range<usize> = 9800..11_300;

#[test]
fn short_reads_make_the_filled_bases_better_and_leave_everything_else() {
    let w = world(31, &[4000, 5000, 4500], &[800, 1500], &[100, 100]);
    // about 3 % errors in the long reads
    let long = long_reads(&w.truth, 60, 9000, 12_000, 0.01, 0.5, 41);
    let before = close(&w, &long, &Options::default());
    assert_eq!(before.summary.closed, 2, "{:?}", before.summary);
    let (after, notes) = polish(before.clone(), &pairs(&w.truth, 60, 51), 1).unwrap();
    assert!(notes.is_empty(), "{notes:?}");
    tiled(&after, &w.scaffold);
    // the scaftigs are what they were, in the same places of the input
    assert_eq!(inputs(&before), inputs(&after));
    // what the fills were before, and now
    let (old, new) = (fills(&before), fills(&after));
    for (i, gap) in [FIRST_GAP, SECOND_GAP].into_iter().enumerate() {
        let truth = &w.truth[gap];
        let (was, is) = (identity(&old[i], truth), identity(&new[i], truth));
        assert!(
            was < 0.99,
            "the fill was already {was}: the test shows nothing"
        );
        assert!(is > was && is >= 0.995, "{was} then {is}");
    }
    // what was said
    let p = after.summary.polished.unwrap();
    assert!(p.changed() > 0 && p.rounds == 1, "{p:?}");
    let length: usize = new.iter().map(Vec::len).sum();
    assert_eq!(after.summary.filled, length);
    // insertions and deletions were put right (so `tiled` above did check the segments after them)
    assert!(p.insertions + p.deletions > 0, "{p:?}");
}

#[test]
fn a_base_of_a_scaftig_is_not_changed_though_the_short_reads_vote_for_it() {
    let w = world(32, &[4000, 5000, 4500], &[800, 1500], &[100, 100]);
    // an error in the input: a base that the reads, which are of the truth, say is wrong
    let mut scaffold = w.scaffold.clone();
    scaffold[2000] = other(scaffold[2000]);
    let long = long_reads(&w.truth, 60, 9000, 12_000, 0.01, 0.5, 42);
    let before = close_gaps(&named(&scaffold), &long, &Options::default()).unwrap();
    let short = pairs(&w.truth, 60, 52);
    let (proposed, _) = votes(&before.scaffolds, &short).unwrap();
    assert!(
        proposed[0].iter().any(|c| c.pos == 2000),
        "the reads do not vote for the base: the test shows nothing"
    );
    let (after, _) = polish(before.clone(), &short, 1).unwrap();
    assert_eq!(after.scaffolds[0].1[2000], scaffold[2000]);
    tiled(&after, &scaffold);
}

#[test]
fn a_gap_that_was_left_stays_n_and_the_segments_after_it_still_fit() {
    let w = world(33, &[4000, 5000, 4500], &[800, 1500], &[100, 100]);
    // no read comes near the second gap
    let long = long_reads(&w.truth[..9000], 40, 7000, 8500, 0.01, 0.5, 43);
    let before = close(&w, &long, &Options::default());
    assert_eq!(
        (before.summary.closed, before.summary.no_read),
        (1, 1),
        "{:?}",
        before.summary
    );
    let (after, _) = polish(before.clone(), &pairs(&w.truth, 60, 53), 2).unwrap();
    assert_eq!(
        kinds(&after),
        [
            Kind::Input,
            Kind::Filled,
            Kind::Input,
            Kind::Gap,
            Kind::Input
        ]
    );
    tiled(&after, &w.scaffold);
    assert_eq!(inputs(&before), inputs(&after));
}

#[test]
fn reads_that_are_not_in_pairs_polish_as_well() {
    let w = world(34, &[4000, 5000, 4500], &[800, 1500], &[100, 100]);
    let long = long_reads(&w.truth, 60, 9000, 12_000, 0.01, 0.5, 44);
    let before = close(&w, &long, &Options::default());
    let p = pairs(&w.truth, 60, 54);
    // the two files of a run name the mates alike (the first word of the header): given as reads in no pair, they must still be taken
    let alike = |reads: Vec<Read>| -> Vec<Read> {
        reads
            .into_iter()
            .map(|r| Read {
                name: r.name.trim_end_matches("/1").trim_end_matches("/2").into(),
                ..r
            })
            .collect()
    };
    let alone = ShortReads {
        unpaired: [alike(p.first), alike(p.second)].concat(),
        ..ShortReads::default()
    };
    assert_eq!(
        alone.unpaired[0].name,
        alone.unpaired[alone.unpaired.len() / 2].name
    );
    let (after, _) = polish(before.clone(), &alone, 1).unwrap();
    tiled(&after, &w.scaffold);
    let (old, new) = (fills(&before), fills(&after));
    let truth = &w.truth[FIRST_GAP];
    assert!(identity(&new[0], truth) > identity(&old[0], truth));
}

#[test]
fn another_round_goes_on_where_the_last_left_off() {
    let w = world(35, &[4000, 5000, 4500], &[800, 1500], &[100, 100]);
    // about 6 % errors: more than a short read can take in one pass
    let long = long_reads(&w.truth, 60, 9000, 12_000, 0.02, 0.5, 45);
    let before = close(&w, &long, &Options::default());
    let short = pairs(&w.truth, 60, 55);
    let truth = &w.truth[FIRST_GAP];
    let mut was = identity(&fills(&before)[0], truth);
    let mut now = before;
    for round in 1..=3 {
        let (next, _) = polish(now.clone(), &short, 1).unwrap();
        let is = identity(&fills(&next)[0], truth);
        assert!(is >= was, "round {round}: {was} then {is}");
        (was, now) = (is, next);
        tiled(&now, &w.scaffold);
    }
    assert!(was >= 0.99, "{was}");
    // the rounds in one call do what the calls one by one do
    let again = close(&w, &long, &Options::default());
    let (together, _) = polish(again, &short, 3).unwrap();
    assert_eq!(fills(&together), fills(&now));
}

#[test]
fn a_round_that_changes_nothing_ends_the_rounds() {
    let w = world(36, &[4000, 5000], &[800], &[100]);
    let long = long_reads(&w.truth, 40, 8000, 9000, 0.0, 0.5, 46);
    let before = close(&w, &long, &Options::default());
    assert_eq!(before.scaffolds[0].1, w.truth);
    let (after, _) = polish(before.clone(), &pairs(&w.truth, 60, 56), 5).unwrap();
    assert_eq!(after.scaffolds, before.scaffolds);
    assert_eq!(
        after.summary.polished,
        Some(Polished {
            rounds: 1,
            ..Polished::default()
        })
    );
}

#[test]
fn with_no_filled_base_there_is_nothing_to_polish() {
    let w = world(37, &[4000, 5000], &[800], &[100]);
    let before = close(&w, &[], &Options::default());
    assert_eq!(before.summary.closed, 0);
    let (after, _) = polish(before.clone(), &pairs(&w.truth, 20, 57), 3).unwrap();
    assert_eq!(after.scaffolds, before.scaffolds);
    assert_eq!(after.details, before.details);
    assert_eq!(after.summary.polished, Some(Polished::default()));
}

#[test]
fn reads_that_cannot_be_used_are_refused_with_the_reason() {
    let w = world(38, &[4000, 5000], &[800], &[100]);
    let before = close(
        &w,
        &long_reads(&w.truth, 30, 6000, 8000, 0.0, 0.5, 47),
        &Options::default(),
    );
    let p = pairs(&w.truth, 10, 58);
    let one_file = ShortReads {
        first: p.first.clone(),
        ..ShortReads::default()
    };
    for (reads, rounds, says) in [
        (one_file, 1, "both files of mates"),
        (ShortReads::default(), 1, "no short reads"),
        (p, 0, "at least 1"),
    ] {
        let e = polish(before.clone(), &reads, rounds).unwrap_err();
        assert!(e.contains(says), "{e}");
    }
}

#[test]
fn a_file_of_mates_that_is_not_of_the_first_says_so() {
    let w = world(39, &[4000, 5000, 4500], &[800, 1500], &[100, 100]);
    let before = close(
        &w,
        &long_reads(&w.truth, 60, 9000, 12_000, 0.01, 0.5, 48),
        &Options::default(),
    );
    let mut p = pairs(&w.truth, 30, 59);
    p.second.truncate(20);
    let (_, notes) = polish(before, &p, 1).unwrap();
    assert!(notes.iter().any(|n| n.starts_with("warning")), "{notes:?}");
}

/// The measurements of `docs/GAPCLOSE.md`: `cargo test ngs_sweep -- --ignored --nocapture`. Made-up genomes of random bases, so nothing
/// here says how real reads and real repeats do.
#[test]
#[ignore = "measures and prints a table (cargo test ngs_sweep -- --ignored --nocapture)"]
fn ngs_sweep() {
    println!("long-read errors, short-read depth, rounds: identity of the filled bases before and after, changes, scaffold length change");
    for (rate, label) in [(0.01, "3 %"), (0.02, "6 %"), (0.03, "9 %")] {
        let w = world(61, &[4000, 5000, 4500], &[800, 1500], &[100, 100]);
        let long = long_reads(&w.truth, 60, 9000, 12_000, rate, 0.5, 71);
        let before = close(&w, &long, &Options::default());
        let mean = |c: &Closed| {
            let f = fills(c);
            (identity(&f[0], &w.truth[FIRST_GAP]) + identity(&f[1], &w.truth[SECOND_GAP])) / 2.0
        };
        for depth in [15, 60] {
            let short = pairs(&w.truth, depth, 81);
            for rounds in [1, 2, 3] {
                let (after, _) = polish(before.clone(), &short, rounds).unwrap();
                let p = after.summary.polished.unwrap();
                println!(
                    "{label} {depth}x {rounds} round(s) (run {}): {:.3} -> {:.3}, {} changes, {:+} bases",
                    p.rounds,
                    mean(&before),
                    mean(&after),
                    p.changed(),
                    after.scaffolds[0].1.len() as isize - before.scaffolds[0].1.len() as isize
                );
            }
        }
    }
}

#[test]
fn only_the_changes_on_a_filled_stretch_are_kept() {
    let segments = [
        segment(0, 10, Kind::Input),
        segment(10, 20, Kind::Filled),
        segment(20, 30, Kind::Gap),
        segment(30, 40, Kind::Filled),
    ];
    let all = vec![
        change(9, b"A"),
        change(10, b"A"),
        change(19, b"A"),
        change(20, b"A"),
        change(29, b"A"),
        change(30, b"A"),
        change(39, b"A"),
    ];
    let kept: Vec<usize> = restricted(all, &segments).iter().map(|c| c.pos).collect();
    assert_eq!(kept, [10, 19, 30, 39]);
    assert!(restricted(vec![change(3, b"A")], &[]).is_empty());
}

#[test]
fn the_edges_move_by_the_changes_before_them() {
    let segments = [
        segment(0, 10, Kind::Input),
        segment(10, 30, Kind::Filled),
        segment(30, 40, Kind::Input),
    ];
    // a base taken out, one put right, one made three
    let changes = [change(12, b""), change(15, b"G"), change(20, b"ACG")];
    let moved = remap(&segments, &changes);
    assert_eq!(
        moved,
        [
            Segment {
                from: 0,
                to: 10,
                kind: Kind::Input,
                input: Some((0, 10))
            },
            Segment {
                from: 10,
                to: 31,
                kind: Kind::Filled,
                input: None
            },
            Segment {
                from: 31,
                to: 41,
                kind: Kind::Input,
                input: Some((30, 40))
            },
        ]
    );
    // no change: the same
    assert_eq!(remap(&segments, &[]), segments);
}

#[test]
fn a_change_at_the_last_base_of_a_stretch_stays_inside_it() {
    let segments = [segment(0, 10, Kind::Filled), segment(10, 20, Kind::Input)];
    let moved = remap(&segments, &[change(9, b"TT")]);
    assert_eq!((moved[0].from, moved[0].to), (0, 11));
    assert_eq!((moved[1].from, moved[1].to), (11, 21));
}

#[test]
fn a_filled_stretch_with_nothing_left_is_dropped() {
    let segments = [
        segment(0, 5, Kind::Input),
        segment(5, 7, Kind::Filled),
        segment(7, 12, Kind::Input),
    ];
    let moved = remap(&segments, &[change(5, b""), change(6, b"")]);
    assert_eq!(
        moved.iter().map(|s| (s.from, s.to)).collect::<Vec<_>>(),
        [(0, 5), (5, 10)]
    );
}
