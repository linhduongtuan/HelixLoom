use super::*;
use crate::seq::dna::revcom;
use crate::seq::minimap::sim::genome;
use crate::seq::variants::sim::{covering, plain, plant, reads as simulated};

fn expected(seed: u32, len: usize) -> Vec<Named> {
    vec![("plasmid".to_string(), genome(len, seed))]
}

fn strict() -> Options {
    Options::default()
}

#[test]
fn reads_of_the_expected_sequence_pass_with_full_coverage_and_no_difference() {
    let e = expected(1, 3000);
    let reads = covering(&e[0].1, 60, 800, 0.01, 25, 11);
    let r = verify(&e, &reads, &strict()).unwrap();
    assert!(r.pass, "{:?}", r.targets[0].reasons);
    let t = &r.targets[0];
    assert_eq!((t.length, t.asked, t.margin), (3000, 2940, 30));
    assert_eq!((t.covered, t.coverage), (2940, 1.0));
    assert!(t.differences.is_empty() && t.uncovered.is_empty() && t.reasons.is_empty());
    assert_eq!(t.identity, 1.0);
    // the consensus is the expected sequence, but for the bases at the ends that no alignment reaches, which are N
    let m = t.margin;
    assert!(t.consensus[m..3000 - m] == e[0].1[m..3000 - m]);
    assert_eq!(t.consensus.len(), 3000);
    assert!(
        t.mean_depth > 10.0 && t.lowest_depth >= 5,
        "{} {}",
        t.mean_depth,
        t.lowest_depth
    );
    assert_eq!((r.reads, r.mapped), (76, 76));
}

#[test]
fn a_substitution_in_the_sample_is_a_difference_and_the_sequence_fails() {
    let e = expected(2, 3000);
    let sample = plant(&e[0].1, &[1200], &[], &[]);
    let reads = covering(&sample, 80, 800, 0.01, 25, 12);
    let r = verify(&e, &reads, &strict()).unwrap();
    assert!(!r.pass);
    let t = &r.targets[0];
    assert_eq!(t.differences.len(), 1);
    let d = &t.differences[0];
    assert_eq!((d.kind, d.pos), (Kind::Snp, 1201));
    assert_eq!(d.reference.as_bytes(), &e[0].1[1200..1201]);
    assert_eq!(d.bases(), 1);
    assert!((t.identity - (1.0 - 1.0 / 3000.0)).abs() < 1e-12);
    assert_eq!(t.reasons.len(), 1);
    assert!(
        t.reasons[0].contains("1 differences") && t.reasons[0].contains("at most 0"),
        "{:?}",
        t.reasons
    );
    // one difference is allowed when it is asked
    let lenient = Options {
        max_differences: 1,
        ..strict()
    };
    assert!(verify(&e, &reads, &lenient).unwrap().pass);
}

#[test]
fn a_deletion_and_an_insertion_count_the_bases_that_differ() {
    let e = expected(3, 4000);
    let (del, ins) = (plain(&e[0].1, 800), plain(&e[0].1, 2500));
    let sample = plant(&e[0].1, &[], &[(del, 2)], &[(ins, b"G")]);
    let reads = covering(&sample, 100, 900, 0.01, 25, 13);
    let r = verify(&e, &reads, &strict()).unwrap();
    let t = &r.targets[0];
    let kinds: Vec<Kind> = t.differences.iter().map(|d| d.kind).collect();
    assert!(
        kinds.contains(&Kind::Deletion) && kinds.contains(&Kind::Insertion),
        "{:?}",
        t.differences
    );
    let bases: usize = t.differences.iter().map(Diff::bases).sum();
    assert_eq!(bases, 3);
    assert!((t.identity - (1.0 - 3.0 / 4000.0)).abs() < 1e-12);
    assert!(!r.pass);
}

#[test]
fn positions_with_too_few_reads_are_listed_as_runs_and_fail_unless_few_are_asked() {
    let e = expected(4, 3000);
    // reads only from the first half
    let half = simulated(&e[0].1[..1600], 50, 700, 0.01, 25, 14);
    let r = verify(&e, &half, &strict()).unwrap();
    let t = &r.targets[0];
    assert!(
        !r.pass && t.covered < 1700 && t.covered > 1300,
        "{}",
        t.covered
    );
    // the last run of positions ends at the end of the sequence and the runs are in order, from 1, both ends in
    let last = t.uncovered.last().unwrap();
    assert_eq!(last.1, 3000 - t.margin);
    assert!(t.uncovered.windows(2).all(|w| w[0].1 < w[1].0));
    let below: usize = t.uncovered.iter().map(|&(a, b)| b - a + 1).sum();
    assert_eq!(below, t.asked - t.covered);
    assert!(
        t.reasons[0].contains("fewer than 5 usable reads")
            && t.reasons[0].contains("100.0 % asked"),
        "{:?}",
        t.reasons
    );
    // less than half is enough when that is asked
    let o = Options {
        min_coverage: 0.45,
        ..strict()
    };
    let ok = verify(&e, &half, &o).unwrap();
    assert!(
        ok.pass,
        "{:?} {:?}",
        ok.targets[0].reasons, ok.targets[0].differences
    );
    let o = Options {
        min_coverage: 0.5,
        ..strict()
    };
    assert!(!verify(&e, &half, &o).unwrap().pass);
}

#[test]
fn the_share_covered_is_judged_at_its_exact_limit() {
    let mut t = TargetReport {
        name: "t".into(),
        length: 10,
        asked: 10,
        margin: 0,
        reads: 5,
        mean_depth: 9.0,
        lowest_depth: 0,
        covered: 9,
        coverage: 0.9,
        uncovered: vec![(10, 10)],
        unsupported: Vec::new(),
        breaks: Vec::new(),
        unchecked: 0,
        differences: Vec::new(),
        identity: 1.0,
        consensus: Vec::new(),
        pass: false,
        reasons: Vec::new(),
    };
    judge(
        &mut t,
        &Options {
            min_coverage: 0.9,
            ..strict()
        },
    );
    assert!(t.pass, "{:?}", t.reasons);
    t.reasons.clear();
    judge(
        &mut t,
        &Options {
            min_coverage: 0.91,
            ..strict()
        },
    );
    assert!(!t.pass && t.reasons.len() == 1);
    // no read at all is a reason of its own
    t.reads = 0;
    t.reasons.clear();
    judge(
        &mut t,
        &Options {
            min_coverage: 0.9,
            ..strict()
        },
    );
    assert!(t.reasons.iter().any(|w| w.contains("no read maps")));
}

#[test]
fn reads_that_cross_the_start_of_a_circle_count_when_it_is_said_to_be_one() {
    let e = expected(5, 3000);
    // 48 reads of 800 bases starting every 62 bases round the circle, those from 2200 on crossing the start
    let circle = e[0].1.clone();
    let reads: Vec<Read> = (0..48)
        .map(|i| {
            let start = (i * 62) % 3000;
            let seq: Vec<u8> = (0..800).map(|k| circle[(start + k) % 3000]).collect();
            Read {
                name: format!("r{i}"),
                qual: vec![30; seq.len()],
                seq,
            }
        })
        .collect();
    let o = Options {
        circular: true,
        ..strict()
    };
    let r = verify(&e, &reads, &o).unwrap();
    assert!(r.pass, "{:?}", r.targets[0].reasons);
    let t = &r.targets[0];
    assert_eq!((t.covered, t.length, t.consensus.len()), (3000, 3000, 3000));
    assert!(t.differences.is_empty());
    assert!(t.lowest_depth >= 5);
    // the depth near the start of the circle is the sum of what the two ends of the doubled sequence have
    assert!(
        t.mean_depth > 10.0 && t.mean_depth < 15.0,
        "{}",
        t.mean_depth
    );
}

#[test]
fn a_whole_assembled_circle_that_starts_elsewhere_verifies_as_one_sequence() {
    let e = expected(6, 5000);
    let circle = &e[0].1;
    let contig = [&circle[2000..], &circle[..2000]].concat();
    let found = vec![("contig".to_string(), contig.clone())];
    let o = Options {
        circular: true,
        ..strict()
    };
    let r = verify_sequences(&e, &found, &o).unwrap();
    assert!(r.pass, "{:?}", r.targets[0].reasons);
    assert_eq!(
        (
            r.targets[0].identity,
            r.targets[0].covered,
            r.targets[0].asked
        ),
        (1.0, 5000, 5000)
    );
    // the depth is that of one observation: the least depth is taken as 1 whatever was asked
    let o = Options { min_depth: 20, ..o };
    assert!(verify_sequences(&e, &found, &o).unwrap().pass);
    // one base changed is one difference, at its place on the expected sequence
    let mut changed = contig.clone();
    changed[1000] = crate::seq::variants::sim::other(changed[1000]);
    let r = verify_sequences(&e, &[("contig".to_string(), changed)], &o).unwrap();
    assert!(!r.pass);
    assert_eq!(r.targets[0].differences.len(), 1);
    assert_eq!(r.targets[0].differences[0].pos, 3001);
}

#[test]
fn an_assembled_line_verifies_and_its_clipped_ends_are_not_asked_for() {
    let e = expected(12, 4000);
    let found = vec![("contig".to_string(), e[0].1.clone())];
    let r = verify_sequences(&e, &found, &strict()).unwrap();
    assert!(r.pass, "{:?}", r.targets[0].reasons);
    assert_eq!((r.targets[0].margin, r.targets[0].asked), (30, 3940));
    // a contig that lacks a stretch in the middle leaves it uncovered
    let short = [&e[0].1[..1500], &e[0].1[1800..]].concat();
    let r = verify_sequences(&e, &[("contig".to_string(), short)], &strict()).unwrap();
    assert!(
        !r.pass,
        "{:?} {:?}",
        r.targets[0].differences, r.targets[0].uncovered
    );
}

#[test]
fn an_assembled_sequence_that_is_not_there_fails_for_want_of_a_read() {
    let e = expected(13, 3000);
    let other = vec![("contig".to_string(), genome(3000, 77))];
    let r = verify_sequences(&e, &other, &strict()).unwrap();
    assert!(!r.pass);
    assert_eq!((r.mapped, r.targets[0].reads), (0, 0));
    assert!(r.targets[0]
        .reasons
        .iter()
        .any(|w| w.contains("no read maps")));
}

#[test]
fn folding_a_doubled_pileup_adds_the_two_copies_of_each_position() {
    let mut p = Pileup::new(8);
    p.counts[1][2] = 3;
    p.counts[5][2] = 4;
    p.counts[5][0] = 1;
    p.scores[1][2] = 1.5;
    p.scores[5][2] = 2.0;
    p.cover[1] = 3;
    p.cover[5] = 5;
    p.deleted[2] = 1;
    p.deleted[6] = 2;
    p.inserted.entry(3).or_default().insert(b"AC".to_vec(), 2);
    p.inserted.entry(7).or_default().insert(b"AC".to_vec(), 3);
    p.inserted.entry(7).or_default().insert(b"G".to_vec(), 1);
    p.reads = 9;
    let f = fold(&p, 4);
    assert_eq!(f.length, 4);
    assert_eq!((f.counts[1][2], f.counts[1][0]), (7, 1));
    assert_eq!(f.scores[1][2], 3.5);
    assert_eq!((f.cover[1], f.deleted[2], f.reads), (8, 3, 9));
    assert_eq!(f.inserted[&3][&b"AC".to_vec()], 5);
    assert_eq!(f.inserted[&3][&b"G".to_vec()], 1);
    // a count that would pass 65,535 stops there
    let mut big = Pileup::new(2);
    big.counts[0][0] = 60_000;
    big.counts[1][0] = 60_000;
    assert_eq!(fold(&big, 1).counts[0][0], u16::MAX);
}

#[test]
fn each_expected_sequence_has_its_verdict_and_all_must_pass() {
    let (a, b) = (genome(3000, 7), genome(2500, 8));
    let e = vec![("a".to_string(), a.clone()), ("b".to_string(), b.clone())];
    let b_sample = plant(&b, &[900], &[], &[]);
    let mut reads = covering(&a, 50, 800, 0.01, 25, 17);
    reads.extend(
        covering(&b_sample, 50, 800, 0.01, 25, 18)
            .into_iter()
            .map(|mut r| {
                r.name = format!("b{}", r.name);
                r
            }),
    );
    let r = verify(&e, &reads, &strict()).unwrap();
    assert_eq!(
        (r.targets[0].pass, r.targets[1].pass, r.pass),
        (true, false, false)
    );
    assert_eq!(
        (r.targets[0].name.as_str(), r.targets[1].name.as_str()),
        ("a", "b")
    );
    assert_eq!(r.targets[1].differences.len(), 1);
}

#[test]
fn reads_that_map_nowhere_are_counted_and_do_not_help() {
    let e = expected(9, 3000);
    let mut reads = covering(&e[0].1, 50, 800, 0.01, 25, 19);
    reads.extend(
        simulated(&genome(3000, 99), 10, 800, 0.01, 25, 20)
            .into_iter()
            .map(|mut r| {
                r.name = format!("other{}", r.name);
                r
            }),
    );
    let r = verify(&e, &reads, &strict()).unwrap();
    assert_eq!((r.reads, r.mapped), (76, 66));
    assert!(r.pass);
}

#[test]
fn only_reads_that_map_well_enough_are_used_when_a_quality_is_asked() {
    let e = expected(10, 3000);
    let reads = simulated(&e[0].1, 60, 800, 0.01, 25, 21);
    let used = |q: u8| {
        verify(
            &e,
            &reads,
            &Options {
                min_mapq: q,
                ..strict()
            },
        )
        .unwrap()
        .targets[0]
            .reads
    };
    assert_eq!(used(0), 60);
    assert_eq!(used(61), 0);
    assert!(
        !verify(
            &e,
            &reads,
            &Options {
                min_mapq: 61,
                ..strict()
            }
        )
        .unwrap()
        .pass
    );
}

#[test]
fn what_cannot_be_verified_is_refused_by_name() {
    let e = expected(11, 2000);
    let reads = simulated(&e[0].1, 10, 700, 0.01, 25, 22);
    assert!(verify(&e, &[], &strict()).unwrap_err().contains("no reads"));
    assert!(verify(&[], &reads, &strict())
        .unwrap_err()
        .contains("no expected"));
    assert!(verify(&[("e".into(), Vec::new())], &reads, &strict())
        .unwrap_err()
        .contains("'e'"));
    let twice = vec![e[0].clone(), e[0].clone()];
    assert!(verify(&twice, &reads, &strict())
        .unwrap_err()
        .contains("'plasmid'"));
    for (o, needle) in [
        (
            Options {
                min_depth: 0,
                ..strict()
            },
            "least depth",
        ),
        (
            Options {
                min_coverage: 0.0,
                ..strict()
            },
            "covered",
        ),
        (
            Options {
                min_coverage: 1.5,
                ..strict()
            },
            "covered",
        ),
        (
            Options {
                call_quality: -1.0,
                ..strict()
            },
            "quality",
        ),
        (
            Options {
                call_quality: f64::NAN,
                ..strict()
            },
            "quality",
        ),
        (
            Options {
                circular: true,
                min_mapq: 1,
                ..strict()
            },
            "circle",
        ),
    ] {
        let err = verify(&e, &reads, &o).unwrap_err();
        assert!(err.contains(needle), "{needle}: {err}");
    }
}

#[test]
fn the_runs_under_a_depth_are_found_from_1_with_both_ends_in() {
    assert_eq!(runs_under(&[5, 5, 0, 1, 2, 5, 2, 5], 3), [(3, 5), (7, 7)]);
    assert_eq!(runs_under(&[0, 0, 0], 1), [(1, 3)]);
    assert!(runs_under(&[5, 5], 5).is_empty());
    assert_eq!(runs_under(&[4], 5), [(1, 1)]);
}

#[test]
fn the_defaults_are_the_rule_that_the_report_states() {
    let d = Options::default();
    assert_eq!(
        (d.min_depth, d.min_coverage, d.max_differences),
        (5, 1.0, 0)
    );
    assert_eq!(
        (d.circular, d.min_mapq, d.call_quality),
        (false, 0, Params::default().min_quality)
    );
}

/// `n` copies of the whole `sample`, all of quality `q`, so that every position has `n` reads.
fn copies(sample: &[u8], n: usize, q: u8) -> Vec<Read> {
    (0..n)
        .map(|i| Read {
            name: format!("copy{i}"),
            qual: vec![q; sample.len()],
            seq: sample.to_vec(),
        })
        .collect()
}

/// Reads of `length` bases that start every `step` bases round a circle, every other one on the other strand.
fn round(sample: &[u8], length: usize, step: usize) -> Vec<Read> {
    (0..sample.len())
        .step_by(step)
        .enumerate()
        .map(|(i, start)| {
            let seq: Vec<u8> = (start..start + length)
                .map(|k| sample[k % sample.len()])
                .collect();
            Read {
                name: format!("round{i}"),
                qual: vec![30; length],
                seq: if i % 2 == 1 { revcom(&seq) } else { seq },
            }
        })
        .collect()
}

fn circular() -> Options {
    Options {
        circular: true,
        ..strict()
    }
}

#[test]
fn a_long_insertion_that_noisy_reads_write_in_many_ways_fails_the_sample() {
    let e = expected(21, 3000);
    for (length, seed) in [(60, 31), (100, 32), (300, 33)] {
        let added = genome(length, seed);
        let sample = plant(&e[0].1, &[], &[], &[(1500, &added)]);
        let reads = covering(&sample, 120, 900, 0.01, 25, seed);
        let r = verify(&e, &reads, &strict()).unwrap();
        assert!(!r.pass, "{length}: {:?}", r.targets[0]);
    }
}

#[test]
fn a_difference_that_too_few_reads_show_to_be_called_still_fails() {
    let e = expected(22, 3000);
    let r = &e[0].1;
    let added = genome(100, 5);
    for sample in [
        plant(r, &[], &[(plain(r, 1500), 1)], &[]),
        plant(r, &[], &[(1200, 300)], &[]),
        plant(r, &[], &[], &[(plain(r, 1500), b"G")]),
        plant(r, &[], &[], &[(1500, &added)]),
    ] {
        let found = verify(&e, &copies(&sample, 5, 30), &strict()).unwrap();
        let t = &found.targets[0];
        assert!(t.differences.is_empty(), "{:?}", t.differences);
        assert!(!t.pass && !t.unsupported.is_empty(), "{t:?}");
        assert!(
            t.reasons.iter().any(|w| w.contains("do not bear out")),
            "{:?}",
            t.reasons
        );
    }
    // one read, as a Sanger read of an amplicon, with three substitutions
    let sample = plant(r, &[500, 1500, 2500], &[], &[]);
    let one = Options {
        min_depth: 1,
        ..strict()
    };
    let found = verify(&e, &copies(&sample, 1, 50), &one).unwrap();
    assert_eq!(
        found.targets[0].unsupported,
        [(501, 501), (1501, 1501), (2501, 2501)]
    );
    // eight reads in ten lack 300 bases
    let short = plant(r, &[], &[(1200, 300)], &[]);
    let mut reads = copies(&short, 8, 30);
    reads.extend(copies(r, 2, 30).into_iter().map(|mut read| {
        read.name = format!("whole{}", read.name);
        read
    }));
    assert!(!verify(&e, &reads, &strict()).unwrap().pass);
}

#[test]
fn half_the_reads_with_another_base_are_not_support() {
    let e = expected(23, 3000);
    let changed = plant(&e[0].1, &[1500], &[], &[]);
    let mut reads = copies(&e[0].1, 20, 30);
    reads.extend(copies(&changed, 20, 30).into_iter().map(|mut read| {
        read.name = format!("changed{}", read.name);
        read
    }));
    let t = verify(&e, &reads, &strict()).unwrap().targets.remove(0);
    assert_eq!((t.pass, t.unsupported), (false, vec![(1501, 1501)]));
}

#[test]
fn bases_of_low_quality_cover_nothing() {
    let e = expected(24, 3000);
    let t = verify(&e, &copies(&e[0].1, 20, 10), &strict())
        .unwrap()
        .targets
        .remove(0);
    assert_eq!((t.pass, t.covered), (false, 0));
}

#[test]
fn reads_that_break_off_fail_a_rearranged_sample() {
    let e = expected(25, 5000);
    let g = &e[0].1;
    let element = genome(1000, 501);
    // a tandem duplication of 400 bases, an inserted element with a target site of 9 bases on each side, and a stretch turned round
    // between two inverted repeats of the expected sequence
    let duplicated = [&g[..2400], &g[2000..]].concat();
    let inserted = [&g[..2009], &element[..], &g[2000..]].concat();
    let repeat = genome(30, 901);
    let with_repeats = [
        &g[..2000],
        &repeat[..],
        &g[2030..3000],
        &revcom(&repeat)[..],
        &g[3030..],
    ]
    .concat();
    let turned = [
        &with_repeats[..2030],
        &revcom(&with_repeats[2030..3000])[..],
        &with_repeats[3000..],
    ]
    .concat();
    let ir = vec![("plasmid".to_string(), with_repeats)];
    for (expected, sample) in [(&e, duplicated), (&e, inserted), (&ir, turned)] {
        let t = verify(expected, &round(&sample, 1500, 60), &circular())
            .unwrap()
            .targets
            .remove(0);
        assert!(!t.pass && !t.breaks.is_empty(), "{t:?}");
        assert!(
            t.reasons.iter().any(|w| w.contains("break off")),
            "{:?}",
            t.reasons
        );
    }
    // and the sample that is the expected sequence passes
    let ok = verify(&e, &round(g, 1500, 60), &circular()).unwrap();
    assert!(ok.pass, "{:?}", ok.targets[0].reasons);
}

#[test]
fn a_repeat_copy_that_is_gone_is_seen_by_reads_that_span_the_repeat() {
    let (a, unit, b) = (genome(1000, 65), genome(200, 64), genome(1000, 66));
    let with = |n: usize| [&a[..], &unit.repeat(n), &b[..]].concat();
    let e = vec![("repeat".to_string(), with(8))];
    assert!(
        !verify(&e, &round(&with(7), 3400, 40), &circular())
            .unwrap()
            .pass
    );
    assert!(
        verify(&e, &round(&with(8), 3400, 40), &circular())
            .unwrap()
            .pass
    );
}

#[test]
fn a_short_repeat_copy_that_is_gone_is_not_taken_for_noise_where_the_mapper_cuts_the_reads() {
    // the mapper cuts a read at such a repeat into two pieces that overlap, and neither shows a deletion
    let (a, unit, b) = (genome(1000, 65), genome(20, 64), genome(1000, 66));
    let with = |n: usize| [&a[..], &unit.repeat(n), &b[..]].concat();
    let e = vec![("repeat".to_string(), with(20))];
    let whole = |sample: Vec<u8>| round(&sample, sample.len(), 41);
    for copies_there in [19, 18] {
        let t = verify(&e, &whole(with(copies_there)), &circular())
            .unwrap()
            .targets
            .remove(0);
        assert!(!t.pass, "{copies_there}: {t:?}");
    }
    let ok = verify(&e, &whole(with(20)), &circular()).unwrap();
    assert!(ok.pass, "{:?}", ok.targets[0].reasons);
}

#[test]
fn good_noisy_reads_pass() {
    // 3 and 9 % of errors in all
    for (rate, seed) in [(0.01, 41), (0.03, 42), (0.03, 43)] {
        let e = expected(seed, 3000);
        let reads = covering(&e[0].1, 150, 900, rate, 20, seed + 100);
        let r = verify(&e, &reads, &strict()).unwrap();
        assert!(r.pass, "{rate} {seed}: {:?}", r.targets[0].reasons);
    }
}

#[test]
fn every_read_counts_however_deep_the_sample_is() {
    let e = expected(26, 600);
    let changed = plant(&e[0].1, &[300], &[], &[]);
    let mut reads = copies(&e[0].1, 260, 30);
    reads.extend(copies(&changed, 700, 30).into_iter().map(|mut read| {
        read.name = format!("changed{}", read.name);
        read
    }));
    let t = verify(&e, &reads, &strict()).unwrap().targets.remove(0);
    assert_eq!(t.differences.len(), 1);
    assert_eq!(t.differences[0].depth, 960);
    // and a least depth over 250 can be met
    let o = Options {
        min_depth: 300,
        ..strict()
    };
    assert!(verify(&e, &copies(&e[0].1, 400, 30), &o).unwrap().pass);
}

#[test]
fn a_margin_is_never_more_than_a_quarter_of_the_sequence_at_each_end() {
    let e = expected(27, 3000);
    let o = Options {
        end_margin: usize::MAX / 2 + 1,
        ..strict()
    };
    let t = verify(&e, &copies(&e[0].1, 6, 30), &o)
        .unwrap()
        .targets
        .remove(0);
    assert_eq!((t.margin, t.asked), (749, 3000 - 2 * 749));
}

#[test]
fn a_deletion_over_the_start_of_a_circle_is_one_difference() {
    let e = expected(28, 3000);
    let sample = &e[0].1[3..2997];
    let t = verify(&e, &round(sample, 900, 37), &circular())
        .unwrap()
        .targets
        .remove(0);
    assert_eq!(t.differences.len(), 1, "{:?}", t.differences);
    assert_eq!(t.differences[0].bases(), 6);
    assert_eq!(t.identity, 1.0 - 6.0 / 3000.0);
    assert!(t.unsupported.is_empty() && t.breaks.is_empty(), "{t:?}");
}

#[test]
fn positions_of_the_expected_sequence_that_are_not_known_are_counted_as_not_checked() {
    let g = genome(3000, 29);
    let mut asked = g.clone();
    asked[1000..1100].fill(b'N');
    let e = vec![("plasmid".to_string(), asked)];
    let r = verify(&e, &copies(&g, 10, 30), &strict()).unwrap();
    assert_eq!(r.targets[0].unchecked, 100);
    assert!(r.pass, "{:?}", r.targets[0].reasons);
}

#[test]
fn assembled_sequences_that_differ_among_themselves_or_from_the_expected_one_fail() {
    let e = expected(30, 5000);
    let g = e[0].1.clone();
    let contig = |seqs: &[&[u8]]| -> Vec<Named> {
        seqs.iter()
            .enumerate()
            .map(|(i, s)| (format!("c{i}"), s.to_vec()))
            .collect()
    };
    let mutant = plant(&g, &[1500], &[], &[]);
    let longer = plant(&g, &[], &[], &[(plain(&g, 1500), b"G")]);
    let duplicated = [&g[..2700], &g[2000..]].concat();
    let unrelated = genome(5000, 77);
    for o in [strict(), circular()] {
        assert!(verify_sequences(&e, &contig(&[&g]), &o).unwrap().pass);
        assert!(verify_sequences(&e, &contig(&[&g, &g]), &o).unwrap().pass);
        for found in [
            contig(&[&g, &mutant]),
            contig(&[&g, &longer]),
            contig(&[&duplicated]),
            contig(&[&g, &unrelated]),
        ] {
            let r = verify_sequences(&e, &found, &o).unwrap();
            assert!(!r.pass, "{:?}", r.targets[0]);
        }
        let r = verify_sequences(&e, &contig(&[&g, &unrelated]), &o).unwrap();
        assert!(
            r.targets[0]
                .reasons
                .iter()
                .any(|w| w.contains("1 of the 2 assembled sequences")),
            "{:?}",
            r.targets[0].reasons
        );
    }
}

/// The same reads under other names, to be put beside them.
fn also(prefix: &str, reads: Vec<Read>) -> Vec<Read> {
    reads
        .into_iter()
        .map(|mut r| {
            r.name = format!("{prefix}{}", r.name);
            r
        })
        .collect()
}

#[test]
fn a_called_difference_accounts_for_the_positions_next_to_it_and_more_of_them_for_an_indel() {
    let at = |kind, reference: &str| {
        let d = Diff {
            kind,
            pos: 101,
            reference: reference.into(),
            alt: "A".into(),
            depth: 5,
            alt_reads: 5,
        };
        let reach = |r| runs_of(excused(std::slice::from_ref(&d), 300, false, r).into_iter());
        (reach(0), reach(evidence::NEAR))
    };
    // a substitution never accounts for reads that break off further out
    assert_eq!(at(Kind::Snp, "C"), (vec![(99, 103)], vec![(99, 103)]));
    assert_eq!(at(Kind::Deletion, "AC"), (vec![(76, 127)], vec![(51, 152)]));
}

#[test]
fn half_the_reads_that_lack_a_base_are_not_support_for_it() {
    let e = expected(31, 3000);
    // a base unlike both its neighbours, so that the alignment has one place to take it out
    let g = &e[0].1;
    let at = (1500..)
        .find(|&i| g[i - 1] != g[i] && g[i] != g[i + 1])
        .unwrap();
    let mut reads = copies(&e[0].1, 5, 30);
    reads.extend(also(
        "del",
        copies(&plant(&e[0].1, &[], &[(at, 1)], &[]), 5, 30),
    ));
    let t = verify(&e, &reads, &strict()).unwrap().targets.remove(0);
    assert!(t.differences.is_empty(), "{:?}", t.differences);
    assert_eq!((t.pass, t.unsupported), (false, vec![(at + 1, at + 1)]));
}

#[test]
fn a_third_of_the_reads_are_not_support_even_when_no_other_base_has_as_many() {
    let e = expected(32, 3000);
    let was = e[0].1[1500];
    let mut reads = copies(&e[0].1, 3, 30);
    for (k, &base) in b"ACGT".iter().filter(|&&b| b != was).enumerate() {
        let mut sample = e[0].1.clone();
        sample[1500] = base;
        reads.extend(also(&format!("alt{k}"), copies(&sample, 2, 30)));
    }
    let t = verify(&e, &reads, &strict()).unwrap().targets.remove(0);
    assert!(t.differences.is_empty(), "{:?}", t.differences);
    assert_eq!((t.pass, t.unsupported), (false, vec![(1501, 1501)]));
}

#[test]
fn a_long_insertion_in_more_than_a_third_of_the_reads_fails_the_sample() {
    let e = expected(33, 3000);
    let added = genome(40, 801);
    let sample = plant(&e[0].1, &[], &[], &[(1500, &added)]);
    let mut reads = copies(&e[0].1, 6, 30);
    reads.extend(also("ins", copies(&sample, 4, 30)));
    let t = verify(&e, &reads, &strict()).unwrap().targets.remove(0);
    assert!(t.differences.is_empty(), "{:?}", t.differences);
    assert!(!t.pass && !t.unsupported.is_empty(), "{t:?}");
}

#[test]
fn reads_that_break_off_at_a_called_difference_are_not_held_against_it_again() {
    let e = expected(34, 5000);
    let at = plain(&e[0].1, 2500);
    let sample = plant(&e[0].1, &[], &[(at, 12)], &[]);
    // five reads that follow the plasmid up to the deletion and then go off into something else
    let chimera = [&sample[at - 600..at], &genome(200, 999)[..]].concat();
    let mut found = round(&sample, 900, 90);
    found.extend(also("chimera", copies(&chimera, 5, 30)));
    let o = Options {
        max_differences: 1,
        ..circular()
    };
    let t = verify(&e, &found, &o).unwrap().targets.remove(0);
    assert_eq!(t.differences.len(), 1, "{:?}", t.differences);
    assert!(t.pass && t.breaks.is_empty(), "{t:?}");
}

#[test]
fn one_assembled_sequence_in_ten_that_breaks_off_fails_the_check() {
    let e = expected(35, 5000);
    let g = e[0].1.clone();
    let chimera = [&g[..2500], &genome(1000, 555)[..]].concat();
    let mut found: Vec<Named> = (0..9).map(|i| (format!("good{i}"), g.clone())).collect();
    found.push(("chimera".into(), chimera));
    let t = verify_sequences(&e, &found, &strict())
        .unwrap()
        .targets
        .remove(0);
    assert!(!t.pass && !t.breaks.is_empty(), "{t:?}");
}

#[test]
fn a_whole_circle_is_one_alignment_for_each_time_it_is_given_wherever_it_starts() {
    let e = expected(36, 5000);
    for start in [1, 2000, 4999] {
        let turned = [&e[0].1[start..], &e[0].1[..start]].concat();
        let r = verify_sequences(&e, &[("c".to_string(), turned)], &circular()).unwrap();
        assert_eq!((r.pass, r.targets[0].reads), (true, 2), "{start}");
    }
}
