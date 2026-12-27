//! Whether the search can miss a hit that passes, or report one that does not, checked against a search that has no seeds: the adapter,
//! on either strand, with every one or two edits (a base changed, a base missing, a base added) at the places where an alignment is
//! most easily lost (the two ends, the middle, next to each other), and with three to six at random, in the middle of a read and at
//! both of its ends. The search has to agree with the best alignment of the adapter anywhere in the whole read (the aligner of
//! `local.rs`, which `tests/local.rs` checks against a plain Smith-Waterman) on whether that alignment passes, and every hit it reports
//! must say what the read and the adapter hold.

use super::super::index::{built_in, seeding_is_complete, Index, SMRTBELL};
use super::super::local;
use super::super::search::{search, Hit};
use super::super::Options;
use crate::seq::dna::revcom;
use crate::seq::minimap::sim::{genome, Rng};
use std::collections::HashSet;

#[derive(Clone, Copy, Debug)]
enum Edit {
    Change(usize, u8),
    Drop(usize),
    Add(usize, u8),
}

impl Edit {
    fn at(self) -> usize {
        match self {
            Edit::Change(at, _) | Edit::Drop(at) | Edit::Add(at, _) => at,
        }
    }
}

/// The adapter with the edits made (each at a place of the adapter as it was; none at the same place as another).
fn edited(adapter: &[u8], edits: &[Edit]) -> Vec<u8> {
    let mut out = Vec::new();
    for at in 0..=adapter.len() {
        for e in edits {
            if let Edit::Add(place, base) = *e {
                if place == at {
                    out.push(base);
                }
            }
        }
        let Some(&base) = adapter.get(at) else { break };
        let kept = edits.iter().find_map(|e| match *e {
            Edit::Change(place, to) if place == at => Some(Some(to)),
            Edit::Drop(place) if place == at => Some(None),
            _ => None,
        });
        out.extend(kept.unwrap_or(Some(base)));
    }
    out
}

/// Every edit at the places given.
fn edits_at(places: &[usize], adapter: &[u8]) -> Vec<Edit> {
    let mut all = Vec::new();
    for &at in places {
        for base in *b"ACGT" {
            if at < adapter.len() && base != adapter[at] {
                all.push(Edit::Change(at, base));
            }
            all.push(Edit::Add(at, base));
        }
        if at < adapter.len() {
            all.push(Edit::Drop(at));
        }
    }
    all
}

/// Each piece of 44 or 45 bases of the adapter as it is, with one base changed, with one base missing, and with one base added: all
/// that a hit of 44 columns or more and 97 percent or more can be (one column at most is not a match).
fn passing_pieces(adapter: &[u8], o: &Options) -> HashSet<Vec<u8>> {
    let mut all = HashSet::new();
    for length in [44, 45] {
        for start in 0..=adapter.len() - length {
            let piece = &adapter[start..start + length];
            assert!(o.passes(length, length));
            all.insert(piece.to_vec());
            let changed = (0..length).flat_map(|at| {
                b"ACGT"
                    .iter()
                    .filter(move |&&b| b != piece[at])
                    .map(move |&b| Edit::Change(at, b))
            });
            let added = (0..=length).flat_map(|at| b"ACGT".map(|b| Edit::Add(at, b)));
            for edit in (0..length).map(Edit::Drop).chain(changed).chain(added) {
                let columns = length + usize::from(matches!(edit, Edit::Add(..)));
                assert!(o.passes(columns, columns - 1));
                all.insert(edited(piece, &[edit]));
            }
        }
    }
    all
}

struct Bench {
    index: Index,
    options: Options,
    /// The pieces that pass at the defaults, which only a bench at the defaults has.
    pieces: Option<HashSet<Vec<u8>>>,
    cases: usize,
    /// How many reads hold a piece that passes though the best alignment of the read does not pass.
    hidden: usize,
    wrong: Vec<String>,
}

impl Bench {
    fn new(options: Options) -> Bench {
        let pieces = (options == Options::default()).then(|| {
            let mut pieces = passing_pieces(SMRTBELL, &options);
            pieces.extend(passing_pieces(&revcom(SMRTBELL), &options));
            pieces
        });
        Bench {
            index: Index::new(&built_in()),
            options,
            pieces,
            cases: 0,
            hidden: 0,
            wrong: Vec::new(),
        }
    }

    /// The best alignment of the adapter on either strand anywhere in the whole read: the brute force that the seeds are to agree with.
    fn best(&self, read: &[u8]) -> Option<local::Local> {
        let found = self
            .index
            .targets
            .iter()
            .filter_map(|t| local::align(&t.seq, read));
        found.max_by_key(|l| l.score)
    }

    fn look(&mut self, read: &[u8], what: &str) {
        self.cases += 1;
        let found = search(&self.index, read, &self.options);
        let best = self.best(read);
        let o = &self.options;
        let whole = best
            .as_ref()
            .is_some_and(|l| o.passes(l.columns, l.matches));
        let note = |why: &str| format!("{what}: {why}, read {}", String::from_utf8_lossy(read));
        if found.is_empty() == whole {
            let said = format!(
                "search {} hits, the best alignment of the read passes: {whole}",
                found.len()
            );
            self.wrong.push(note(&said));
        }
        // a piece that passes is in the read, though the best alignment is not it: an error two or three bases from an end of the
        // adapter costs more than the bases beyond it earn, so the alignment stops short of it, at under 44 columns and no mismatch
        let held = self
            .pieces
            .as_ref()
            .is_some_and(|set| (43..=46).any(|n| read.windows(n).any(|w| set.contains(w))));
        if held && !whole {
            self.hidden += 1;
            if !best.is_some_and(|l| l.columns < 44 && l.columns == l.matches) {
                let said = "a piece that passes is in the read, and the best alignment is not a short exact one";
                self.wrong.push(note(said));
            }
        }
        for h in &found {
            if let Some(why) = self.inconsistent(read, h) {
                self.wrong.push(note(&format!("{why}: {h:?}")));
            }
        }
    }

    /// What is wrong with the numbers of a hit, if anything: they must agree with each other and with the read and the adapter.
    fn inconsistent(&self, read: &[u8], h: &Hit) -> Option<String> {
        let (s0, s1) = h.subject;
        let reverse = s0 > s1;
        let alen = s0.abs_diff(s1) + 1;
        let qlen = h.query.1.wrapping_sub(h.query.0);
        if reverse != self.index.targets[h.target].reverse {
            return Some("the strand".into());
        }
        if h.query.0 >= h.query.1 || h.query.1 > read.len() || s0.min(s1) < 1 || s0.max(s1) > 45 {
            return Some("coordinates out of range".into());
        }
        // the columns are the pairs, the bases of the read with no partner and the bases of the adapter with none
        if h.columns + h.matches + h.mismatches != qlen + alen {
            return Some("columns are not what the two ends say".into());
        }
        if !self.options.passes(h.columns, h.matches) {
            return Some("does not pass".into());
        }
        if h.gap_opens == 0 && qlen == alen {
            let adapter = if reverse {
                revcom(&SMRTBELL[s1 - 1..s0])
            } else {
                SMRTBELL[s0 - 1..s1].to_vec()
            };
            let pairs = read[h.query.0..h.query.1].iter().zip(&adapter);
            let same = pairs.filter(|(a, b)| a.eq_ignore_ascii_case(b)).count();
            if same != h.matches || h.columns != qlen {
                return Some(format!("a gapless hit holds {same} matches in the read"));
            }
        }
        None
    }

    fn reads_with(&mut self, edits: &[Edit], what: &str) {
        for strand in [SMRTBELL.to_vec(), revcom(SMRTBELL)] {
            let piece = edited(&strand, edits);
            for (left, right) in [(0, 0), (0, 40), (40, 0), (40, 40)] {
                let read = [genome(left, 31), piece.clone(), genome(right, 32)].concat();
                self.look(&read, what);
            }
        }
    }

    fn report(&self) {
        let (cases, hidden) = (self.cases, self.hidden);
        eprintln!(
            "{cases} cases, {hidden} with a piece that passes and a best alignment that does not"
        );
        let shown: Vec<&str> = self.wrong.iter().take(8).map(String::as_str).collect();
        assert!(
            self.wrong.is_empty(),
            "{} of {cases} cases went wrong, for example\n{}",
            self.wrong.len(),
            shown.join("\n")
        );
    }
}

/// The places of the adapter where an edit is most likely to cost the hit its length or its seed.
const WORST: [usize; 13] = [0, 1, 2, 3, 10, 21, 22, 23, 33, 41, 42, 43, 44];

fn every_one_or_two_edits_at(places: &[usize], options: Options) -> Bench {
    let mut bench = Bench::new(options);
    let all = edits_at(places, SMRTBELL);
    bench.reads_with(&[], "no edit");
    for (i, &a) in all.iter().enumerate() {
        bench.reads_with(&[a], &format!("{a:?}"));
        for &b in &all[i + 1..] {
            if a.at() != b.at() {
                bench.reads_with(&[a, b], &format!("{a:?} and {b:?}"));
            }
        }
    }
    bench
}

#[test]
fn one_or_two_edits_at_the_worst_places_are_found_exactly_when_the_best_alignment_passes() {
    let bench = every_one_or_two_edits_at(&WORST, Options::default());
    bench.report();
    // the reads that hold a piece that passes and are not found are there, and they are the documented ones
    assert!(bench.hidden > 0);
}

#[test]
#[ignore = "every place of the adapter: about 520,000 reads, half a minute"]
fn one_or_two_edits_at_every_place_are_found_exactly_when_the_best_alignment_passes() {
    let places: Vec<usize> = (0..=45).collect();
    every_one_or_two_edits_at(&places, Options::default()).report();
}

#[test]
fn at_95_percent_two_changes_or_gaps_are_found_too() {
    // 44 columns and 95 percent: the seeds are still sure to find a hit that passes, and the stretch has to hold two gaps
    let options = Options {
        min_identity: 95.0,
        ..Options::default()
    };
    assert!(seeding_is_complete(44, 95.0, 45));
    every_one_or_two_edits_at(&WORST, options).report();
}

#[test]
fn three_to_six_edits_at_random_are_found_exactly_when_the_best_alignment_passes() {
    let mut bench = Bench::new(Options::default());
    let mut r = Rng::new(99);
    for case in 0..3000 {
        let count = 3 + r.below(4);
        let mut places: Vec<usize> = Vec::new();
        while places.len() < count {
            // the ends are put in more often than their share
            let at = if r.chance(0.4) {
                [0, 1, 2, 42, 43, 44][r.below(6)]
            } else {
                r.below(45)
            };
            if !places.contains(&at) {
                places.push(at);
            }
        }
        let edits: Vec<Edit> = places
            .iter()
            .map(|&at| match r.below(3) {
                0 => {
                    let other = (usize::from(SMRTBELL[at] == b'A') + r.below(3)) % 4;
                    Edit::Change(at, b"ACGT"[other])
                }
                1 => Edit::Drop(at),
                _ => Edit::Add(at, b"ACGT"[r.below(4)]),
            })
            .collect();
        bench.reads_with(&edits, &format!("random case {case}: {edits:?}"));
    }
    bench.report();
}

#[test]
fn two_copies_near_each_other_are_two_hits_where_they_are() {
    let index = Index::new(&built_in());
    let o = Options::default();
    let mut dropped = SMRTBELL.to_vec();
    dropped.remove(22);
    let mut changed = SMRTBELL.to_vec();
    changed[22] = if changed[22] == b'A' { b'C' } else { b'A' };
    let mut added = SMRTBELL.to_vec();
    added.insert(22, b'G');
    let copies = [
        SMRTBELL.to_vec(),
        revcom(SMRTBELL),
        changed,
        revcom(&dropped),
        added,
    ];
    let mut cases = 0;
    for a in &copies {
        for b in &copies {
            for between in [0, 1, 2, 3, 4, 5, 8, 20, 45, 46, 100] {
                let gap = genome(between, 40 + between as u32);
                let read = [genome(30, 41), a.clone(), gap, b.clone(), genome(30, 42)].concat();
                let found = search(&index, &read, &o);
                let (first, second) = (30, 30 + a.len() + between);
                let places: Vec<(usize, usize)> = found.iter().map(|h| h.query).collect();
                assert_eq!(
                    places,
                    [(first, first + a.len()), (second, second + b.len())],
                    "{} then {between} other bases, then {}",
                    String::from_utf8_lossy(a),
                    String::from_utf8_lossy(b)
                );
                cases += 1;
            }
        }
    }
    assert_eq!(cases, 275);
}

#[test]
fn the_single_edits_that_are_no_hit_at_the_defaults_are_those_within_a_few_bases_of_an_end() {
    // the same alignment as is told in `docs/HIFIADAPT.md`: a change at the second base from either end (45 columns, 97.8 percent) is cut
    // to 43 columns, and so are bases missing or added near the ends; worked out here and, apart from this program, by a plain
    // Smith-Waterman of 25 lines in another language
    let index = Index::new(&built_in());
    let o = Options::default();
    let flank = genome(30, 61);
    let no_hit = |edit: Edit| {
        let read = [flank.clone(), edited(SMRTBELL, &[edit]), flank.clone()].concat();
        search(&index, &read, &o).is_empty()
    };
    let changed: Vec<usize> = (0..45)
        .filter(|&at| {
            edits_at(&[at], SMRTBELL)
                .iter()
                .any(|&e| matches!(e, Edit::Change(..)) && no_hit(e))
        })
        .collect();
    assert_eq!(changed, [1, 43]);
    let all_changes = |at: usize| {
        edits_at(&[at], SMRTBELL)
            .into_iter()
            .filter(|e| matches!(e, Edit::Change(..)))
    };
    assert!([1, 43].iter().all(|&at| all_changes(at).all(no_hit)));
    assert_eq!(
        (0..45)
            .filter(|&at| no_hit(Edit::Drop(at)))
            .collect::<Vec<_>>(),
        [1, 2, 3, 41, 42, 43]
    );
    let added: Vec<(usize, u8)> = (0..=45)
        .flat_map(|at| b"ACGT".map(|b| (at, b)))
        .filter(|&(at, b)| no_hit(Edit::Add(at, b)))
        .collect();
    let expected: Vec<(usize, u8)> = [
        (2, "ACG"),
        (3, "ACGT"),
        (4, "T"),
        (41, "A"),
        (42, "ACGT"),
        (43, "CGT"),
    ]
    .iter()
    .flat_map(|&(at, bases)| bases.bytes().map(move |b| (at, b)))
    .collect();
    assert_eq!(added, expected);
}
