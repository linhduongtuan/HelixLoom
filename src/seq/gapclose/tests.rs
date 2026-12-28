use super::*;
use crate::seq::align::{align, Scoring};
use crate::seq::dna::revcom;
use crate::seq::minimap::sim::{genome, read as sim_read, Rng};

/// A genome that is cut into scaftigs with the bases of each gap taken out (and, in the scaffold, N put in their place: as many as
/// `declared` says, which need not be as many as were taken).
pub(super) struct World {
    pub(super) truth: Vec<u8>,
    pub(super) scaffold: Vec<u8>,
}

pub(super) fn world(
    seed: u32,
    scaftigs: &[usize],
    truth_gaps: &[usize],
    declared: &[usize],
) -> World {
    let total: usize = scaftigs.iter().sum::<usize>() + truth_gaps.iter().sum::<usize>();
    let truth = genome(total, seed);
    let (mut scaffold, mut at) = (Vec::new(), 0);
    for (i, &len) in scaftigs.iter().enumerate() {
        scaffold.extend_from_slice(&truth[at..at + len]);
        at += len;
        if let Some(&gap) = truth_gaps.get(i) {
            scaffold.extend(std::iter::repeat_n(b'N', declared[i]));
            at += gap;
        }
    }
    World { truth, scaffold }
}

pub(super) fn named(seq: &[u8]) -> Vec<(String, Vec<u8>)> {
    vec![("scaf1".to_string(), seq.to_vec())]
}

pub(super) fn read(name: &str, seq: &[u8]) -> Read {
    Read {
        name: name.into(),
        seq: seq.to_vec(),
        qual: Vec::new(),
    }
}

/// `n` reads of `min..=max` bases from random places of the truth, each strand with the chance `reverse`, with `rate` of each kind of error.
pub(super) fn long_reads(
    truth: &[u8],
    n: usize,
    min: usize,
    max: usize,
    rate: f64,
    reverse: f64,
    seed: u32,
) -> Vec<Read> {
    let mut r = Rng::new(seed);
    (0..n)
        .map(|i| {
            let len = (min + r.below(max - min + 1)).min(truth.len());
            let start = r.below(truth.len() - len + 1);
            let rev = r.chance(reverse);
            read(
                &format!("r{i}"),
                &sim_read(truth, start, len, rev, rate, &mut r),
            )
        })
        .collect()
}

/// The identity of `a` to `b` by a whole alignment.
pub(super) fn identity(a: &[u8], b: &[u8]) -> f64 {
    let al = align(a, b, &Scoring::default(), false).unwrap();
    al.matches as f64 / al.columns as f64
}

pub(super) fn close(w: &World, reads: &[Read], o: &Options) -> Closed {
    close_gaps(&named(&w.scaffold), reads, o).unwrap()
}

/// `coverage`-fold pairs of short reads of 100 bases from fragments of 300 of `truth` (half of them the other way round), without errors.
pub(super) fn pairs(truth: &[u8], coverage: usize, seed: u32) -> ngs::ShortReads {
    let mut rng = Rng::new(seed);
    let (mut first, mut second) = (Vec::new(), Vec::new());
    for i in 0..coverage * truth.len() / 200 {
        let start = rng.below(truth.len() - 300 + 1);
        let fragment = &truth[start..start + 300];
        let (head, tail) = (fragment[..100].to_vec(), revcom(&fragment[200..]));
        let (a, b) = if rng.below(2) == 0 {
            (head, tail)
        } else {
            (tail, head)
        };
        first.push(read(&format!("f{i}/1"), &a));
        second.push(read(&format!("f{i}/2"), &b));
    }
    ngs::ShortReads {
        first,
        second,
        unpaired: Vec::new(),
    }
}

#[test]
fn reads_without_errors_give_back_the_genome_whatever_the_n_say() {
    // gaps of 800 and 1,500 bases that the scaffold writes as 100 and 50 N
    let w = world(1, &[4000, 5000, 4500], &[800, 1500], &[100, 50]);
    let reads = long_reads(&w.truth, 60, 9000, 12_000, 0.0, 0.5, 11);
    let c = close(&w, &reads, &Options::default());
    assert_eq!(c.scaffolds[0].1, w.truth);
    assert_eq!(
        (
            c.summary.gaps,
            c.summary.closed,
            c.summary.filled,
            c.summary.removed_n
        ),
        (2, 2, 800 + 1500, 150)
    );
    assert_eq!(c.scaffolds[0].0, "scaf1");
}

#[test]
fn the_details_name_each_segment_with_where_it_is_in_the_new_scaffold_and_in_the_old() {
    let w = world(2, &[4000, 5000, 4500], &[800, 1500], &[100, 50]);
    let reads = long_reads(&w.truth, 60, 9000, 12_000, 0.0, 0.5, 12);
    let c = close(&w, &reads, &Options::default());
    let want = "\
>scaf1
1\t4000\tS\t1\t4000
4001\t4800\tF
4801\t9800\tS\t4101\t9100
9801\t11300\tF
11301\t15800\tS\t9151\t13650
";
    assert_eq!(c.details, want);
}

#[test]
fn reads_all_on_the_other_strand_close_the_gaps_as_well() {
    let w = world(3, &[4000, 5000], &[900], &[200]);
    let reads = long_reads(&w.truth, 40, 8000, 10_000, 0.0, 1.0, 13);
    assert_eq!(
        close(&w, &reads, &Options::default()).scaffolds[0].1,
        w.truth
    );
}

#[test]
fn reads_with_errors_fill_the_gap_with_something_close_to_the_truth() {
    let w = world(4, &[4000, 5000, 4500], &[800, 1500], &[100, 100]);
    // about 9 % errors, 40 reads
    let reads = long_reads(&w.truth, 60, 9000, 12_000, 0.03, 0.5, 14);
    let c = close(&w, &reads, &Options::default());
    assert_eq!(c.summary.closed, 2, "{:?}", c.summary);
    let got = &c.scaffolds[0].1;
    let drift = (got.len() as f64 - w.truth.len() as f64).abs() / w.truth.len() as f64;
    assert!(drift < 0.03, "{} against {}", got.len(), w.truth.len());
    // the first fill: the bases of the scaffold from the end of the first scaftig
    let fill = &got[4000..4000 + 800];
    assert!(
        identity(fill, &w.truth[4000..4800]) > 0.75,
        "{}",
        identity(fill, &w.truth[4000..4800])
    );
    // the scaftigs themselves are untouched
    assert_eq!(&got[..4000], &w.truth[..4000]);
}

#[test]
fn a_gap_that_no_read_bridges_stays_as_it_is() {
    let w = world(5, &[4000, 5000], &[800], &[300]);
    // reads of 700 bases cannot reach 300 bases on each side of a gap and cover it
    let reads = long_reads(&w.truth, 80, 600, 700, 0.0, 0.5, 15);
    let c = close(&w, &reads, &Options::default());
    assert_eq!(c.scaffolds[0].1, w.scaffold);
    assert_eq!((c.summary.closed, c.summary.no_read), (0, 1));
    assert_eq!(
        c.details,
        ">scaf1\n1\t4000\tS\t1\t4000\n4001\t4300\tN\n4301\t9300\tS\t4301\t9300\n"
    );
}

/// Reads that are exact stretches of the truth, so that the number that bridge each gap is known.
fn exact(truth: &[u8], ranges: &[(usize, usize)]) -> Vec<Read> {
    ranges
        .iter()
        .enumerate()
        .map(|(i, &(a, b))| read(&format!("e{i}"), &truth[a..b]))
        .collect()
}

#[test]
fn the_fewest_and_the_most_reads_that_bridge_a_gap_decide_whether_it_is_closed() {
    let w = world(6, &[4000, 5000, 4500], &[800, 1500], &[100, 100]);
    // three reads bridge the first gap (truth 4000 to 4800) and one the second (9800 to 11300)
    let reads = exact(
        &w.truth,
        &[(3000, 6000), (3200, 5800), (2900, 6100), (9000, 12_500)],
    );
    let both = close(&w, &reads, &Options::default());
    assert_eq!(both.scaffolds[0].1, w.truth);
    let two = Options {
        min_nread: 2,
        ..Options::default()
    };
    let c = close(&w, &reads, &two);
    assert_eq!((c.summary.closed, c.summary.too_few), (1, 1));
    // the second gap is the one left, as its 100 N
    assert_eq!(c.scaffolds[0].1.len(), w.truth.len() - 1500 + 100);
    let few = Options {
        max_nread: Some(2),
        ..Options::default()
    };
    let c = close(&w, &reads, &few);
    assert_eq!((c.summary.closed, c.summary.too_many), (1, 1));
    assert_eq!(c.scaffolds[0].1.len(), w.truth.len() - 800 + 100);
}

#[test]
fn every_read_that_bridges_counts_not_only_the_candidates_that_are_kept() {
    let w = world(7, &[4000, 5000], &[800], &[100]);
    let ranges: Vec<(usize, usize)> = (0..15).map(|i| (3000 - i * 10, 6000 + i * 10)).collect();
    let reads = exact(&w.truth, &ranges);
    let o = Options {
        max_candidate: 3,
        max_nread: Some(12),
        ..Options::default()
    };
    let c = close(&w, &reads, &o);
    assert_eq!((c.summary.closed, c.summary.too_many), (0, 1));
    let o = Options {
        max_candidate: 3,
        max_nread: Some(15),
        ..Options::default()
    };
    assert_eq!(close(&w, &reads, &o).scaffolds[0].1, w.truth);
}

#[test]
fn scaftigs_that_overlap_become_one_when_a_read_shows_it() {
    // the left scaftig runs 200 bases into the right one, with 50 N between them
    let truth = genome(9000, 8);
    let scaffold = [&truth[..4200], &[b'N'; 50][..], &truth[4000..]].concat();
    let reads = exact(&truth, &[(3000, 5500), (2800, 5600), (3300, 6000)]);
    let c = close_gaps(&named(&scaffold), &reads, &Options::default()).unwrap();
    assert_eq!(c.scaffolds[0].1, truth);
    assert_eq!((c.summary.closed, c.summary.filled), (1, 0));
    // the left scaftig is shown as cut by the overlap, and there is no F line
    assert_eq!(
        c.details,
        ">scaf1\n1\t4000\tS\t1\t4000\n4001\t9000\tS\t4251\t9250\n"
    );
    // with g_check no candidate may shorten the gap, and an overlap shortens it
    let o = Options {
        g_check: true,
        ..Options::default()
    };
    let c = close_gaps(&named(&scaffold), &reads, &o).unwrap();
    assert_eq!((c.summary.closed, c.summary.rejected), (0, 1));
    assert_eq!(c.scaffolds[0].1, scaffold);
}

#[test]
fn a_gap_that_the_reads_show_to_be_shorter_is_closed_unless_g_check_is_on() {
    // 2,000 N declared where 800 bases were
    let w = world(9, &[4000, 5000], &[800], &[2000]);
    let reads = long_reads(&w.truth, 40, 8000, 10_000, 0.0, 0.5, 19);
    let c = close(&w, &reads, &Options::default());
    assert_eq!(c.scaffolds[0].1, w.truth);
    let o = Options {
        g_check: true,
        ..Options::default()
    };
    let c = close(&w, &reads, &o);
    assert_eq!((c.summary.closed, c.summary.rejected), (0, 1));
    assert_eq!(c.scaffolds[0].1, w.scaffold);
}

#[test]
fn of_several_candidates_the_one_that_aligns_best_fills_the_gap() {
    let w = world(10, &[4000, 5000], &[800], &[100]);
    // one read without errors and five with 9 %, all bridging
    let mut reads = vec![read("exact", &w.truth[3000..6200])];
    let mut r = Rng::new(20);
    for i in 0..5 {
        reads.push(read(
            &format!("noisy{i}"),
            &sim_read(&w.truth, 2900 + i * 20, 3300, false, 0.03, &mut r),
        ));
    }
    let c = close(&w, &reads, &Options::default());
    assert_eq!(c.scaffolds[0].1, w.truth);
}

#[test]
fn scaffolds_with_no_gap_or_a_run_of_n_at_an_end_come_back_as_they_were() {
    let truth = genome(6000, 11);
    let plain = truth[..3000].to_vec();
    let ends = [&[b'N'; 20][..], &truth[3000..5000], &[b'N'; 30][..]].concat();
    let reads = long_reads(&truth, 20, 2000, 3000, 0.0, 0.5, 21);
    let scaffolds = vec![
        ("plain".to_string(), plain.clone()),
        ("ends".to_string(), ends.clone()),
    ];
    let c = close_gaps(&scaffolds, &reads, &Options::default()).unwrap();
    assert_eq!(c.scaffolds, scaffolds);
    assert_eq!(
        c.summary,
        Summary {
            scaffolds: 2,
            ..Summary::default()
        }
    );
    assert_eq!(
        c.details,
        ">plain\n1\t3000\tS\t1\t3000\n>ends\n1\t20\tN\n21\t2020\tS\t21\t2020\n2021\t2050\tN\n"
    );
}

#[test]
fn a_run_of_n_shorter_than_the_least_gap_is_an_unknown_base_and_not_a_gap() {
    let truth = genome(6000, 12);
    let mut scaffold = truth.clone();
    scaffold[3000..3004].fill(b'N');
    let reads = long_reads(&truth, 30, 3000, 4000, 0.0, 0.5, 22);
    let o = Options {
        min_gap: 5,
        ..Options::default()
    };
    let c = close_gaps(&named(&scaffold), &reads, &o).unwrap();
    assert_eq!(
        (c.summary.gaps, c.scaffolds[0].1.clone()),
        (0, scaffold.clone())
    );
    // with a least gap of 4 it is a gap, and the reads fill it with the true bases
    let o = Options {
        min_gap: 4,
        ..Options::default()
    };
    let c = close_gaps(&named(&scaffold), &reads, &o).unwrap();
    assert_eq!((c.summary.gaps, c.summary.closed), (1, 1));
    assert_eq!(c.scaffolds[0].1, truth);
}

#[test]
fn the_flank_is_as_long_as_the_scaftig_when_the_scaftig_is_shorter() {
    // scaftigs of 700 and 900 bases, shorter than a flank of 2,000
    let w = world(13, &[700, 900, 1200], &[300, 400], &[50, 50]);
    let reads = long_reads(&w.truth, 80, 2000, 3000, 0.0, 0.5, 23);
    let o = Options {
        min_match: 300,
        ..Options::default()
    };
    let c = close(&w, &reads, &o);
    assert_eq!(c.scaffolds[0].1, w.truth);
}

#[test]
fn scaffolds_are_each_closed_and_keep_their_names_and_order() {
    let (a, b) = (
        world(14, &[4000, 4000], &[600], &[100]),
        world(15, &[3500, 4500], &[900], &[100]),
    );
    let mut reads = long_reads(&a.truth, 30, 7000, 8000, 0.0, 0.5, 24);
    reads.extend(long_reads(&b.truth, 30, 7000, 8000, 0.0, 0.5, 25));
    let scaffolds = vec![
        ("second".to_string(), b.scaffold.clone()),
        ("first".to_string(), a.scaffold.clone()),
    ];
    let c = close_gaps(&scaffolds, &reads, &Options::default()).unwrap();
    assert_eq!(c.scaffolds[0], ("second".to_string(), b.truth.clone()));
    assert_eq!(c.scaffolds[1], ("first".to_string(), a.truth.clone()));
    assert_eq!(
        (c.summary.scaffolds, c.summary.gaps, c.summary.closed),
        (2, 2, 2)
    );
    assert!(c.details.starts_with(">second\n") && c.details.contains("\n>first\n"));
}

#[test]
fn the_candidates_of_a_gap_can_be_corrected_with_each_other() {
    // twelve reads of about 9 % errors bridge the gap: with correction the fill is at least as close to the truth as without it
    let w = world(16, &[3000, 3000], &[600], &[100]);
    let reads = long_reads(&w.truth, 40, 4500, 5500, 0.03, 0.5, 26);
    let plain = close(&w, &reads, &Options::default());
    let o = Options {
        correct: true,
        ..Options::default()
    };
    let better = close(&w, &reads, &o);
    assert_eq!(better.summary.closed, 1, "{:?}", better.summary);
    let fill_of =
        |c: &Closed| c.scaffolds[0].1[3000..3000 + 600.min(c.scaffolds[0].1.len() - 3000)].to_vec();
    let (a, b) = (
        identity(&fill_of(&plain), &w.truth[3000..3600]),
        identity(&fill_of(&better), &w.truth[3000..3600]),
    );
    assert!(b > a, "without {a}, with {b}");
}

/// Two scaftigs of 3,300 bases and a repeat each: one at the end of the first and one at the start of the second, `gap` bases apart.
fn between_repeats(left: &[u8], right: &[u8], gap: usize) -> World {
    let a = [&genome(3300, 91), left].concat();
    let b = [right, &genome(3300, 93)].concat();
    World {
        truth: [&a[..], &genome(gap, 92), &b].concat(),
        scaffold: [&a[..], &vec![b'N'; gap], &b].concat(),
    }
}

#[test]
fn a_read_that_only_has_a_copy_of_a_repeat_that_both_ends_hold_does_not_bridge() {
    let r = genome(700, 90);
    let w = between_repeats(&r, &r, 5000);
    // reads that cross the end of the first scaftig and stop in the gap (one just past the repeat), on either strand, and a read from
    // somewhere else that holds the repeat
    let into = &w.truth[1500..6000];
    let elsewhere = [&genome(3000, 95)[..], &r, &genome(3000, 96)].concat();
    for seq in [
        into.to_vec(),
        revcom(into),
        w.truth[1500..4500].to_vec(),
        elsewhere,
    ] {
        let c = close(&w, &[read("r", &seq)], &Options::default());
        assert_eq!((c.summary.closed, c.summary.no_read), (0, 1));
        assert_eq!(c.scaffolds[0].1, w.scaffold);
    }
    // a read that does go across closes it
    let c = close(
        &w,
        &[read("x", &w.truth[2000..11_000])],
        &Options::default(),
    );
    assert_eq!(c.scaffolds[0].1, w.truth);
}

#[test]
fn a_read_from_elsewhere_with_the_repeats_of_the_two_ends_does_not_bridge() {
    let (r, s) = (genome(700, 97), genome(700, 98));
    let w = between_repeats(&r, &s, 3000);
    let elsewhere = [
        &genome(3000, 100)[..],
        &r,
        &genome(500, 101),
        &s,
        &genome(3000, 102),
    ]
    .concat();
    let c = close(&w, &[read("r", &elsewhere)], &Options::default());
    assert_eq!(c.scaffolds[0].1, w.scaffold);
}

#[test]
fn the_overlap_cut_from_the_scaftig_is_measured_on_the_scaffold_and_not_on_the_read() {
    // 1,500 bases are both at the end of the first scaftig and at the start of the second, and the read lacks every 20th base
    let truth = genome(10_000, 103);
    let scaffold = [&truth[..5500], &[b'N'; 50][..], &truth[4000..]].concat();
    let short: Vec<u8> = truth[2000..8000]
        .iter()
        .enumerate()
        .filter(|(i, _)| i % 20 != 19)
        .map(|(_, &b)| b)
        .collect();
    let c = close_gaps(&named(&scaffold), &[read("r", &short)], &Options::default()).unwrap();
    assert_eq!(c.summary.closed, 1, "{:?}", c.summary);
    let got = c.scaffolds[0].1.len();
    assert!(got.abs_diff(truth.len()) <= 3, "{got}");
}

#[test]
fn what_cannot_be_done_is_refused_by_name() {
    let w = world(17, &[3000, 3000], &[500], &[100]);
    let reads = long_reads(&w.truth, 5, 3000, 4000, 0.0, 0.5, 27);
    let named_twice = vec![
        ("a".to_string(), w.scaffold.clone()),
        ("a".to_string(), w.scaffold.clone()),
    ];
    assert!(close_gaps(&named_twice, &reads, &Options::default())
        .unwrap_err()
        .contains("'a'"));
    assert!(close_gaps(
        &[("e".to_string(), Vec::new())],
        &reads,
        &Options::default()
    )
    .unwrap_err()
    .contains("'e'"));
    let refused = |o: Options, needle: &str| {
        let err = close_gaps(&named(&w.scaffold), &reads, &o).unwrap_err();
        assert!(err.contains(needle), "{needle}: {err}");
    };
    let d = Options::default;
    refused(Options { flank: 10, ..d() }, "flank");
    refused(
        Options {
            min_idy: 1.5,
            ..d()
        },
        "--min_idy",
    );
    refused(
        Options {
            max_candidate: 0,
            ..d()
        },
        "--max_candidate",
    );
    refused(
        Options {
            min_nread: 0,
            ..d()
        },
        "--min_nread",
    );
    refused(
        Options {
            min_nread: 3,
            max_nread: Some(2),
            ..d()
        },
        "--max_nread",
    );
    refused(Options { qs_b: -1.0, ..d() }, "weights");
    refused(
        Options {
            qs_a: f64::NAN,
            ..d()
        },
        "weights",
    );
}

#[test]
fn no_reads_leave_the_scaffolds_alone() {
    let w = world(18, &[3000, 3000], &[500], &[100]);
    let c = close_gaps(&named(&w.scaffold), &[], &Options::default()).unwrap();
    assert_eq!(c.scaffolds[0].1, w.scaffold);
    assert_eq!((c.summary.gaps, c.summary.no_read), (1, 1));
}

#[test]
fn the_defaults_are_the_readmes_for_each_kind_of_read() {
    let ont = Options::for_type(ReadType::Ont);
    assert_eq!(
        (ont.min_idy, ont.min_match, ont.max_candidate, ont.min_nread),
        (0.3, 300, 10, 1)
    );
    assert_eq!(
        (ont.max_nread, ont.flank, ont.qs_a, ont.qs_b),
        (None, 2000, 1.0, 6.0)
    );
    let pb = Options::for_type(ReadType::Pb);
    assert_eq!((pb.min_idy, pb.min_match), (0.2, 200));
    assert_eq!(Options::default(), ont);
    assert!(!ont.g_check && !ont.correct);
}

#[test]
fn the_best_candidates_of_a_gap_are_kept_in_the_order_of_their_score() {
    let side = candidates::Side {
        block: 1,
        matches: 1,
        identity: 1.0,
    };
    let scored = |read: usize, qs: f64| Candidate {
        gap: 0,
        read,
        qs,
        left: side,
        right: side,
        segment: Vec::new(),
        left_end: 0,
        right_start: 0,
        overlap: 0,
    };
    for (keep, want) in [(10, &[1, 2, 3, 0][..]), (2, &[1, 2])] {
        let mut a = Accum::default();
        for (read, qs) in [(0, 1.0), (1, 3.0), (3, 2.0), (2, 2.0)] {
            a.add(scored(read, qs), keep);
        }
        let order: Vec<usize> = a.best.iter().map(|c| c.read).collect();
        // of one score the earlier read is first; every read is counted, kept or not
        assert_eq!((order.as_slice(), a.reads), (want, 4));
    }
}

#[test]
fn the_reads_are_aligned_to_no_more_of_a_scaftig_than_the_flank() {
    let w = world(18, &[4000, 5000], &[800], &[100]);
    let reads = long_reads(&w.truth, 40, 8000, 9000, 0.0, 0.5, 28);
    // a flank of 200 bases cannot hold the 300 matching bases that are asked for
    let o = Options {
        flank: 200,
        ..Options::default()
    };
    let c = close(&w, &reads, &o);
    assert_eq!((c.summary.closed, c.summary.no_read), (0, 1));
    assert_eq!(close(&w, &reads, &Options::default()).summary.closed, 1);
}
