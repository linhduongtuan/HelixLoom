use super::*;
use crate::seq::dna::revcom;
use crate::seq::minimap::sim::{genome, Rng};
use score::Weights;

fn fq(header: &str, seq: &[u8], phred: &[u8]) -> String {
    let qual: String = phred.iter().map(|&q| char::from(q + 33)).collect();
    format!("@{header}\n{}\n+\n{qual}\n", String::from_utf8_lossy(seq))
}

/// A read of `len` random bases, all of Phred score `q`.
fn uniform(header: &str, len: usize, q: u8, seed: u32) -> String {
    fq(header, &genome(len, seed), &vec![q; len])
}

fn run(text: &str, reference: Option<&KmerSet>, o: &Options) -> (String, Summary) {
    let mut out = Vec::new();
    let input = Input::Bytes(text.as_bytes().to_vec());
    let summary = filter(&input, reference, o, &mut out, None).unwrap();
    (String::from_utf8(out).unwrap(), summary)
}

fn ids(text: &str) -> Vec<String> {
    Input::Bytes(text.as_bytes().to_vec())
        .records()
        .unwrap()
        .map(|r| r.unwrap().id().to_string())
        .collect()
}

fn assembly(seq: &[u8]) -> KmerSet {
    let record = Record {
        header: "asm".into(),
        seq: seq.to_vec(),
        qual: None,
    };
    KmerSet::from_assembly([Ok(record)].into_iter()).unwrap()
}

#[test]
fn nothing_asked_keeps_every_read_whole_and_in_order() {
    let text = [
        uniform("a first read", 700, 12, 1),
        uniform("b", 300, 25, 2),
        fq("c", b"acgtnACGTN", &[0, 1, 2, 3, 4, 5, 6, 7, 8, 93]),
    ]
    .concat();
    let (out, s) = run(&text, None, &Options::default());
    assert_eq!(out, text);
    assert_eq!((s.reads, s.kept, s.bases, s.kept_bases), (3, 3, 1010, 1010));
}

#[test]
fn reads_outside_the_length_limits_are_dropped_and_the_limits_themselves_are_kept() {
    let text = [100, 500, 1000, 2000, 3000]
        .iter()
        .enumerate()
        .map(|(i, &l)| uniform(&format!("r{l}"), l, 20, i as u32 + 10))
        .collect::<String>();
    let o = Options {
        min_length: Some(500),
        max_length: Some(2000),
        ..Options::default()
    };
    let (out, s) = run(&text, None, &o);
    assert_eq!(ids(&out), ["r500", "r1000", "r2000"]);
    assert_eq!((s.too_short, s.too_long, s.kept), (1, 1, 3));
}

#[test]
fn a_mean_quality_under_the_threshold_drops_a_read_and_one_at_it_is_kept() {
    let text = [
        uniform("q10", 1000, 10, 20),
        uniform("q20", 1000, 20, 21),
        uniform("q30", 1000, 30, 22),
    ]
    .concat();
    let keeps = |q: f64| {
        let o = Options {
            min_mean_q: Some(q),
            ..Options::default()
        };
        ids(&run(&text, None, &o).0)
    };
    assert_eq!(keeps(95.0), ["q20", "q30"]);
    assert_eq!(keeps(99.5), ["q30"]);
    // the scale is of identity: Q10 is 90, and a read at the threshold stays
    assert_eq!(keeps(90.0), ["q10", "q20", "q30"]);
    assert_eq!(keeps(90.000_001), ["q20", "q30"]);
}

#[test]
fn a_bad_stretch_fails_the_window_threshold_though_the_mean_passes_and_a_wide_window_hides_it() {
    // 750 bases of Q30 and 250 of Q0 in the middle of them
    let seq = genome(1000, 30);
    let phred: Vec<u8> = (0..1000)
        .map(|i| if (375..625).contains(&i) { 0 } else { 30 })
        .collect();
    let text = fq("bad", &seq, &phred);
    let with = |window_size: usize, min_mean_q, min_window_q| {
        let o = Options {
            window_size,
            min_mean_q,
            min_window_q,
            ..Options::default()
        };
        let (out, s) = run(&text, None, &o);
        (ids(&out).len(), s.low_mean, s.low_window)
    };
    // the mean is about 75 and the window quality 0
    assert_eq!(with(250, Some(70.0), None), (1, 0, 0));
    assert_eq!(with(250, Some(70.0), Some(10.0)), (0, 0, 1));
    // a window as long as the bad stretch, and one base longer, which no longer lies inside it
    assert_eq!(with(250, None, Some(0.1)), (0, 0, 1));
    assert_eq!(with(251, None, Some(0.1)), (1, 0, 0));
    assert_eq!(with(100, None, Some(10.0)), (0, 0, 1));
    // a window as long as the read is the mean
    assert_eq!(with(1000, None, Some(70.0)), (1, 0, 0));
    assert_eq!(with(1000, None, Some(80.0)), (0, 0, 1));
}

#[test]
fn the_best_reads_are_kept_up_to_the_target_and_written_in_the_order_of_the_input() {
    let text = [
        uniform("r1", 1000, 5, 40),
        uniform("r2", 1000, 20, 41),
        uniform("r3", 1000, 10, 42),
        uniform("r4", 1000, 15, 43),
    ]
    .concat();
    let o = Options {
        target_bases: Some(2000),
        ..Options::default()
    };
    let (out, s) = run(&text, None, &o);
    assert_eq!(ids(&out), ["r2", "r4"]);
    assert_eq!((s.kept, s.kept_bases, s.cut), (2, 2000, 2));
    // a target as large as the reads, or larger, keeps all; one under a read's length keeps none of them
    let big = Options {
        target_bases: Some(4000),
        ..Options::default()
    };
    assert_eq!(ids(&run(&text, None, &big).0).len(), 4);
    let small = Options {
        target_bases: Some(999),
        ..Options::default()
    };
    assert!(run(&text, None, &small).0.is_empty());
}

#[test]
fn a_read_that_does_not_fit_stops_the_keeping_there_though_a_worse_one_would_fit() {
    // ranked by quality alone: r1, r2, r3; 1000 fit, 1000 + 3000 do not, and the 500 of r3 would have
    let text = [
        uniform("r1", 1000, 30, 50),
        uniform("r2", 3000, 20, 51),
        uniform("r3", 500, 10, 52),
    ]
    .concat();
    let o = Options {
        target_bases: Some(1600),
        weights: Weights {
            length: 0.0,
            mean_q: 1.0,
            window_q: 1.0,
        },
        ..Options::default()
    };
    let (out, s) = run(&text, None, &o);
    assert_eq!(ids(&out), ["r1"]);
    assert_eq!(s.cut, 2);
}

#[test]
fn keep_percent_throws_out_the_worst_so_long_as_no_more_than_the_rest_goes() {
    // ten reads of 1000 bases of different quality and five of 100 bases that the length limit drops
    let mut text: String = (0..10)
        .map(|i| uniform(&format!("long{i}"), 1000, 5 + 2 * i as u8, 60 + i))
        .collect();
    text += &(0..5)
        .map(|i| uniform(&format!("short{i}"), 100, 40, 80 + i))
        .collect::<String>();
    let o = |p| Options {
        keep_percent: Some(p),
        min_length: Some(500),
        ..Options::default()
    };
    // 30 % of 10,000 is 3,000 kept and 7,000 thrown out: the three best, which are the last three
    assert_eq!(
        ids(&run(&text, None, &o(30.0)).0),
        ["long7", "long8", "long9"]
    );
    assert_eq!(ids(&run(&text, None, &o(100.0)).0).len(), 10);
    assert_eq!(run(&text, None, &o(50.0)).1.kept, 5);
    // a share smaller than the best read keeps that read: no more than 95 % is thrown out, and 9,000 are
    assert_eq!(ids(&run(&text, None, &o(5.0)).0), ["long9"]);
    // thrown out only so long as it is no more than the rest: 99 % lets 100 of the bases go and so none of the reads
    assert_eq!(run(&text, None, &o(99.0)).1.kept, 10);
}

#[test]
fn keep_percent_is_of_the_bases_that_pass_the_thresholds_and_is_not_rounded_up() {
    // ten reads of 2000 bases and ten of 1000 that the length limit drops: the share is of the 20,000, not of the 30,000
    let mut text: String = (0..10)
        .map(|i| uniform(&format!("long{i}"), 2000, 5 + 2 * i as u8, 300 + i))
        .collect();
    text += &(0..10)
        .map(|i| uniform(&format!("short{i}"), 1000, 40, 320 + i))
        .collect::<String>();
    let kept = |p: f64| {
        let o = Options {
            keep_percent: Some(p),
            min_length: Some(1500),
            ..Options::default()
        };
        run(&text, None, &o).1.kept
    };
    // 25 %: 15,000 may go, which is seven reads
    assert_eq!(kept(25.0), 3);
    // 20 % of 10 reads of 1000: 80.005 % keeps leaves 1,999.5 to throw out, so one read of 1,000 goes and not two
    let thousand: String = (0..10)
        .map(|i| uniform(&format!("r{i}"), 1000, 5 + 2 * i as u8, 340 + i))
        .collect();
    let of = |p: f64| {
        let o = Options {
            keep_percent: Some(p),
            ..Options::default()
        };
        run(&thousand, None, &o).1.kept
    };
    assert_eq!(of(80.005), 9);
    assert_eq!(of(80.0), 8);
    // a single read is kept, whatever the percentage
    let one = uniform("only", 1000, 20, 350);
    let single = Options {
        keep_percent: Some(90.0),
        ..Options::default()
    };
    assert_eq!(ids(&run(&one, None, &single).0), ["only"]);
}

#[test]
fn a_percentage_with_a_decimal_does_not_lose_a_base_to_the_arithmetic() {
    // 1000 reads of 100 bases: 33.3 % kept is 333 reads (100000 * 66.7 / 100 comes out a hair under 66,700 in floating point)
    let text: String = (0..1000)
        .map(|i| uniform(&format!("r{i}"), 100, 5 + (i % 25) as u8, 400 + i))
        .collect();
    let o = Options {
        keep_percent: Some(33.3),
        ..Options::default()
    };
    assert_eq!(run(&text, None, &o).1.kept, 333);
}

#[test]
fn when_a_target_and_a_percentage_are_both_given_the_smaller_amount_holds() {
    let text: String = (0..10)
        .map(|i| uniform(&format!("r{i}"), 1000, 5 + 2 * i as u8, 90 + i))
        .collect();
    let both = |t, p| {
        let o = Options {
            target_bases: Some(t),
            keep_percent: Some(p),
            ..Options::default()
        };
        run(&text, None, &o).1.kept
    };
    assert_eq!(both(2000, 50.0), 2);
    assert_eq!(both(8000, 50.0), 5);
    assert_eq!(both(8000, 90.0), 8);
}

#[test]
fn reads_that_score_the_same_are_kept_by_their_place_in_the_input() {
    let g = genome(1000, 100);
    let text: String = (0..4)
        .map(|i| fq(&format!("r{i}"), &g, &[20; 1000]))
        .collect();
    let o = Options {
        target_bases: Some(2000),
        ..Options::default()
    };
    assert_eq!(ids(&run(&text, None, &o).0), ["r0", "r1"]);
}

#[test]
fn the_weights_decide_between_a_long_read_and_a_good_one() {
    // a long read of middling quality, a short one of high quality, and one that is the worst (and so scores nothing)
    let text = [
        uniform("long", 20_000, 10, 110),
        uniform("good", 1000, 30, 111),
        uniform("worst", 500, 5, 112),
    ]
    .concat();
    let kept = |weights: Weights| {
        let o = Options {
            target_bases: Some(20_000),
            weights,
            ..Options::default()
        };
        ids(&run(&text, None, &o).0)
    };
    let w = |length, mean_q| Weights {
        length,
        mean_q,
        window_q: 1.0,
    };
    assert_eq!(kept(w(1.0, 1.0)), ["long"]);
    assert_eq!(kept(w(10.0, 1.0)), ["long"]);
    assert_eq!(kept(w(1.0, 10.0)), ["good"]);
}

#[test]
fn the_window_weight_marks_down_a_read_with_a_bad_stretch() {
    // two reads of 2000 bases with almost the same mean quality, one of them with a stretch of 500 bases of Q0; a third that is the worst
    let seq = genome(2000, 120);
    let patchy: Vec<u8> = (0..2000).map(|i| if i < 500 { 0 } else { 30 }).collect();
    let text = [
        uniform("even", 2000, 6, 121),
        fq("patchy", &seq, &patchy),
        uniform("worst", 2000, 1, 122),
    ]
    .concat();
    let kept = |window_q| {
        let o = Options {
            target_bases: Some(2000),
            weights: Weights {
                length: 1.0,
                mean_q: 1.0,
                window_q,
            },
            ..Options::default()
        };
        ids(&run(&text, None, &o).0)
    };
    assert_eq!(kept(0.0), ["patchy"]);
    assert_eq!(kept(1.0), ["even"]);
}

#[test]
fn fasta_reads_with_no_reference_are_refused_and_with_one_come_out_as_fasta() {
    let g = genome(1000, 130);
    let text = format!(
        ">r1 a read\n{}\n>r2\n{}\n",
        String::from_utf8_lossy(&g[..600]),
        String::from_utf8_lossy(&genome(300, 131))
    );
    let mut out = Vec::new();
    let err = filter(
        &Input::Bytes(text.clone().into_bytes()),
        None,
        &Options::default(),
        &mut out,
        None,
    )
    .unwrap_err();
    assert!(
        err.contains("'r1'") && err.contains("FASTA") && err.contains("reference"),
        "{err}"
    );
    let set = assembly(&g);
    let o = Options {
        min_mean_q: Some(50.0),
        ..Options::default()
    };
    let (out, s) = run(&text, Some(&set), &o);
    assert_eq!(
        out,
        format!(">r1 a read\n{}\n", String::from_utf8_lossy(&g[..600]))
    );
    assert_eq!((s.kept, s.low_mean), (1, 1));
}

#[test]
fn a_reference_judges_by_its_16_mers_and_not_by_the_phred_scores_on_either_strand() {
    let asm = genome(3000, 140);
    let set = assembly(&asm);
    // the Phred scores say Q0 for the first and Q40 for the second, the reference says the opposite
    let text = [
        fq("covered", &asm[100..1100], &[0; 1000]),
        fq("junk", &genome(1000, 141), &[40; 1000]),
        fq("rc", &revcom(&asm[1500..2500]), &[0; 1000]),
    ]
    .concat();
    let o = Options {
        min_mean_q: Some(99.0),
        ..Options::default()
    };
    let (out, s) = run(&text, Some(&set), &o);
    assert_eq!(ids(&out), ["covered", "rc"]);
    assert_eq!(s.low_mean, 1);
}

#[test]
fn trim_cuts_the_ends_the_reference_does_not_support_and_names_the_piece_by_its_range() {
    let asm = genome(2000, 150);
    let set = assembly(&asm);
    let seq = [&genome(30, 151)[..], &asm[100..600], &genome(40, 152)].concat();
    let text = fq("r1 runid=7", &seq, &vec![10; seq.len()]);
    let o = Options {
        trim: true,
        ..Options::default()
    };
    let (out, s) = run(&text, Some(&set), &o);
    assert_eq!(out, fq("r1_31-530 runid=7", &asm[100..600], &[10; 500]));
    assert_eq!((s.reads, s.kept, s.kept_bases), (1, 1, 500));
}

#[test]
fn split_cuts_a_read_where_a_long_enough_stretch_is_not_supported() {
    let asm = genome(3000, 160);
    let set = assembly(&asm);
    let seq = [&asm[..300], &genome(60, 161)[..], &asm[1000..1300]].concat();
    let text = fq("r", &seq, &vec![10; 660]);
    let split = |n: u64| {
        let o = Options {
            split: Some(n),
            ..Options::default()
        };
        run(&text, Some(&set), &o)
    };
    let (out, s) = split(50);
    assert_eq!(ids(&out), ["r_1-300", "r_361-660"]);
    assert_eq!((s.reads, s.kept, s.kept_bases), (1, 2, 600));
    let pieces: Vec<Record> = Input::Bytes(out.into_bytes())
        .records()
        .unwrap()
        .map(Result::unwrap)
        .collect();
    assert_eq!(pieces[0].seq, &asm[..300]);
    assert_eq!(pieces[1].seq, &asm[1000..1300]);
    // a stretch shorter than the split stays in, and the read keeps its own name
    let (out, _) = split(61);
    assert_eq!(out, text);
}

#[test]
fn the_thresholds_judge_the_pieces_so_a_read_with_a_hole_in_it_is_not_lost_with_the_hole() {
    // 500 supported, 300 not, 500 supported: the window of 250 finds nothing but the hole in the whole read
    let asm = genome(3000, 170);
    let set = assembly(&asm);
    let seq = [&asm[..500], &genome(300, 171)[..], &asm[1000..1500]].concat();
    let text = fq("r", &seq, &vec![10; seq.len()]);
    let with = |split: Option<u64>| {
        let o = Options {
            min_window_q: Some(50.0),
            split,
            ..Options::default()
        };
        run(&text, Some(&set), &o).1
    };
    let whole = with(None);
    assert_eq!((whole.kept, whole.low_window), (0, 1));
    let cut = with(Some(100));
    assert_eq!((cut.kept, cut.low_window), (2, 0));
    // a piece too short is dropped by itself
    let o = Options {
        split: Some(100),
        min_length: Some(501),
        ..Options::default()
    };
    assert_eq!(run(&text, Some(&set), &o).1.too_short, 2);
}

#[test]
fn a_read_that_nothing_supports_is_trimmed_away_and_an_empty_read_is_counted() {
    let set = assembly(&genome(1000, 180));
    let text = [
        uniform("nothing", 500, 20, 181),
        "@empty\n\n+\n\n".to_string(),
        uniform("also", 400, 20, 182),
    ]
    .concat();
    let o = Options {
        trim: true,
        ..Options::default()
    };
    let (out, s) = run(&text, Some(&set), &o);
    assert!(out.is_empty());
    assert_eq!((s.reads, s.empty, s.kept), (3, 3, 0));
    let (out, s) = run(&text, None, &Options::default());
    assert_eq!((ids(&out).len(), s.empty), (2, 1));
}

#[test]
fn options_that_cannot_be_are_refused_by_name() {
    let refused = |o: Options, with_reference: bool, needle: &str| {
        let err = o.check(with_reference).unwrap_err();
        assert!(err.contains(needle), "{needle}: {err}");
    };
    let d = Options::default;
    assert!(d().check(false).is_ok() && d().check(true).is_ok());
    refused(
        Options {
            min_mean_q: Some(101.0),
            ..d()
        },
        false,
        "--min_mean_q",
    );
    refused(
        Options {
            min_window_q: Some(-1.0),
            ..d()
        },
        false,
        "--min_window_q",
    );
    refused(
        Options {
            keep_percent: Some(0.0),
            ..d()
        },
        false,
        "--keep_percent",
    );
    refused(
        Options {
            keep_percent: Some(100.5),
            ..d()
        },
        false,
        "--keep_percent",
    );
    refused(
        Options {
            keep_percent: Some(f64::NAN),
            ..d()
        },
        false,
        "--keep_percent",
    );
    refused(
        Options {
            target_bases: Some(0),
            ..d()
        },
        false,
        "--target_bases",
    );
    refused(
        Options {
            window_size: 0,
            ..d()
        },
        false,
        "--window_size",
    );
    refused(
        Options {
            split: Some(0),
            ..d()
        },
        true,
        "--split",
    );
    refused(
        Options {
            min_length: Some(10),
            max_length: Some(9),
            ..d()
        },
        false,
        "--max_length",
    );
    refused(
        Options {
            weights: Weights {
                length: -1.0,
                ..Weights::default()
            },
            ..d()
        },
        false,
        "weights",
    );
    refused(
        Options {
            weights: Weights {
                window_q: f64::NAN,
                ..Weights::default()
            },
            ..d()
        },
        false,
        "weights",
    );
    refused(
        Options {
            weights: Weights {
                length: 0.0,
                mean_q: 0.0,
                window_q: 1.0,
            },
            ..d()
        },
        false,
        "cannot both be 0",
    );
    refused(Options { trim: true, ..d() }, false, "need a reference");
    refused(
        Options {
            split: Some(5),
            ..d()
        },
        false,
        "need a reference",
    );
    assert!(Options {
        trim: true,
        split: Some(5),
        ..d()
    }
    .check(true)
    .is_ok());
}

#[test]
fn the_verbose_lines_tell_each_piece_and_what_became_of_it() {
    let text = [
        uniform("a", 600, 30, 190),
        uniform("b long", 100, 30, 191),
        uniform("c", 600, 10, 192),
    ]
    .concat();
    let o = Options {
        min_length: Some(300),
        target_bases: Some(600),
        ..Options::default()
    };
    let (mut out, mut said) = (Vec::new(), Vec::new());
    filter(
        &Input::Bytes(text.into_bytes()),
        None,
        &o,
        &mut out,
        Some(&mut said),
    )
    .unwrap();
    let said = String::from_utf8(said).unwrap();
    let lines: Vec<Vec<&str>> = said.lines().map(|l| l.split('\t').collect()).collect();
    assert_eq!(lines.len(), 3);
    assert_eq!(&lines[0][..3], ["a", "1-600", "600"]);
    assert_eq!(lines[0][6], "kept");
    assert_eq!(
        (lines[1][0], lines[1][5], lines[1][6]),
        ("b", "-", "too short")
    );
    assert_eq!(lines[2][6], "not among the best");
    // the quality of a read of Q30 is 99.9, and a score is a number
    assert_eq!(lines[0][3], "99.90");
    assert!(lines[0][5].parse::<f64>().is_ok());
}

#[test]
fn what_is_cut_never_scores_over_what_is_kept_and_the_target_holds() {
    let mut rng = Rng::new(7);
    let mut text = String::new();
    for i in 0..1500u32 {
        let len = 500 + rng.below(15_000);
        let q = 4 + rng.below(25) as u8;
        text += &uniform(&format!("r{i}"), len, q, 1000 + i);
    }
    let target = 6_000_000u64;
    let o = Options {
        target_bases: Some(target),
        min_length: Some(1000),
        ..Options::default()
    };
    let (mut out, mut said) = (Vec::new(), Vec::new());
    let s = filter(
        &Input::Bytes(text.into_bytes()),
        None,
        &o,
        &mut out,
        Some(&mut said),
    )
    .unwrap();
    assert!(
        s.kept_bases <= target && s.cut > 0 && s.too_short > 0,
        "{s:?}"
    );
    let said = String::from_utf8(said).unwrap();
    let rows: Vec<(f64, usize, bool)> = said
        .lines()
        .map(|l| l.split('\t').collect::<Vec<_>>())
        .filter(|f| f[6] == "kept" || f[6] == "not among the best")
        .map(|f| (f[5].parse().unwrap(), f[2].parse().unwrap(), f[6] == "kept"))
        .collect();
    let worst_kept = rows
        .iter()
        .filter(|r| r.2)
        .map(|r| r.0)
        .fold(f64::INFINITY, f64::min);
    let best_cut = rows
        .iter()
        .filter(|r| !r.2)
        .map(|r| r.0)
        .fold(f64::NEG_INFINITY, f64::max);
    assert!(worst_kept >= best_cut, "{worst_kept} {best_cut}");
    // the best of those cut would not have fitted
    let next = rows
        .iter()
        .filter(|r| !r.2 && r.0 == best_cut)
        .map(|r| r.1)
        .min()
        .unwrap();
    assert!(s.kept_bases + next as u64 > target);
}

#[test]
fn a_fault_in_the_reads_is_passed_on_and_nothing_is_kept_as_good() {
    let mut out = Vec::new();
    let text = [uniform("a", 100, 20, 200), "@b\nACGT\n+\nII\n".to_string()].concat();
    let err = filter(
        &Input::Bytes(text.into_bytes()),
        None,
        &Options::default(),
        &mut out,
        None,
    )
    .unwrap_err();
    assert!(
        err.contains("record 2") && err.contains("differ in length"),
        "{err}"
    );
    // nothing was written: the faults come in the first pass
    assert!(out.is_empty());
}

#[test]
fn a_write_that_fails_is_an_error() {
    struct Full;
    impl Write for Full {
        fn write(&mut self, _: &[u8]) -> std::io::Result<usize> {
            Err(std::io::Error::other("disk full"))
        }
        fn flush(&mut self) -> std::io::Result<()> {
            Ok(())
        }
    }
    let input = Input::Bytes(uniform("a", 100, 20, 210).into_bytes());
    let err = filter(&input, None, &Options::default(), &mut Full, None).unwrap_err();
    assert!(
        err.contains("Could not write") && err.contains("disk full"),
        "{err}"
    );
}

#[test]
fn the_defaults_ask_nothing_of_a_read() {
    let d = Options::default();
    assert_eq!(
        (d.target_bases, d.keep_percent, d.min_length, d.max_length),
        (None, None, None, None)
    );
    assert_eq!((d.min_mean_q, d.min_window_q, d.split), (None, None, None));
    assert_eq!((d.window_size, d.trim), (250, false));
    assert_eq!(
        d.weights,
        Weights {
            length: 1.0,
            mean_q: 1.0,
            window_q: 1.0
        }
    );
}

#[test]
fn a_piece_that_fails_two_thresholds_is_counted_once_by_the_first() {
    let text = uniform("short and poor", 200, 5, 500) + &uniform("long", 2000, 30, 501);
    let o = Options {
        min_length: Some(500),
        min_mean_q: Some(95.0),
        ..Options::default()
    };
    let (_, s) = run(&text, None, &o);
    assert_eq!((s.too_short, s.low_mean, s.kept), (1, 0, 1));
}

#[test]
fn the_mean_quality_scaling_is_among_the_pieces_that_passed_the_thresholds_only() {
    // x is long and of middling quality, y shorter and better, z far worse than either but too short to count. If z were among those
    // scaled, x would score well and win; without it x is the worst of the two and scores nothing
    let text = [
        uniform("x", 10_000, 10, 510),
        uniform("y", 3000, 20, 511),
        uniform("z", 200, 1, 512),
    ]
    .concat();
    let o = Options {
        min_length: Some(1000),
        target_bases: Some(10_000),
        ..Options::default()
    };
    assert_eq!(ids(&run(&text, None, &o).0), ["y"]);
}

#[test]
fn pieces_that_score_the_same_go_by_mean_quality_then_length_then_place() {
    // a stretch of 300 bases of Q0 gives a window quality of 0, so a score of 0, to every read but d
    let tail = |q: u8, len: usize, zeros: usize| -> Vec<u8> {
        (0..len).map(|i| if i < zeros { 0 } else { q }).collect()
    };
    let read = |name: &str, phred: Vec<u8>, seed: u32| fq(name, &genome(phred.len(), seed), &phred);
    // c comes first in the input but has the worst mean, b the next, a the best
    let text = [
        read("c", tail(10, 2000, 500), 520),
        read("b", tail(15, 2000, 300), 521),
        read("a", tail(30, 2000, 300), 522),
        read("d", tail(30, 1000, 0), 523),
    ]
    .concat();
    let o = Options {
        target_bases: Some(3000),
        ..Options::default()
    };
    assert_eq!(ids(&run(&text, None, &o).0), ["a", "d"]);
    // the same mean (74.925, a quarter of the bases at Q0): the longer first, though it comes later
    let text = [
        read("p", tail(30, 1000, 250), 530),
        read("q", tail(30, 2000, 500), 531),
        read("d", tail(30, 1000, 0), 532),
    ]
    .concat();
    assert_eq!(ids(&run(&text, None, &o).0), ["q", "d"]);
}

#[test]
fn the_verbose_columns_are_the_mean_then_the_window_quality() {
    // 500 bases of Q0 and 500 of Q30: a mean of 49.95 and a window quality of 0
    let phred: Vec<u8> = (0..1000).map(|i| if i < 500 { 0 } else { 30 }).collect();
    let text = fq("r", &genome(1000, 540), &phred);
    let (mut out, mut said) = (Vec::new(), Vec::new());
    filter(
        &Input::Bytes(text.into_bytes()),
        None,
        &Options::default(),
        &mut out,
        Some(&mut said),
    )
    .unwrap();
    let said = String::from_utf8(said).unwrap();
    let fields: Vec<&str> = said.trim_end().split('\t').collect();
    assert_eq!((fields[3], fields[4]), ("49.95", "0.00"));
}

#[test]
fn a_piece_is_named_after_the_id_whatever_the_header_looks_like() {
    assert_eq!(name_of("r1 run=7 x", 30, 530, false), "r1_31-530 run=7 x");
    assert_eq!(name_of("r1", 0, 5, false), "r1_1-5");
    assert_eq!(name_of("r1 run=7", 0, 5, true), "r1 run=7");
    // white space before the id stays, and the id is the word that follows (as --verbose shows it)
    assert_eq!(name_of("  r1 x", 2, 9, false), "  r1_3-9 x");
    assert_eq!(name_of("", 2, 9, false), "_3-9");
    assert_eq!(name_of("é r", 0, 3, false), "é_1-3 r");
    let record = Record {
        header: "  r1 x".into(),
        seq: Vec::new(),
        qual: None,
    };
    assert_eq!(record.id(), "r1");
}

#[test]
fn how_many_to_keep_follows_the_target_and_the_percentage() {
    let keep = |lengths: &[u64], target: Option<u64>, percent: Option<f64>| {
        let o = Options {
            target_bases: target,
            keep_percent: percent,
            ..Options::default()
        };
        keep_count(lengths, &o)
    };
    let l = [400, 300, 200, 100];
    assert_eq!(keep(&l, None, None), 4);
    // a target: the best so long as they fit, ending at the first that does not
    assert_eq!(keep(&l, Some(1000), None), 4);
    assert_eq!(keep(&l, Some(999), None), 3);
    assert_eq!(keep(&l, Some(700), None), 2);
    assert_eq!(keep(&l, Some(699), None), 1);
    assert_eq!(keep(&l, Some(399), None), 0);
    // the first that does not fit ends it: a smaller one after it is not taken in its place
    assert_eq!(keep(&[500, 600, 50], Some(700), None), 1);
    assert_eq!(keep(&[500, 100, 100], Some(550), None), 1);
    assert_eq!(keep(&[600, 100], Some(550), None), 0);
    // a percentage: the worst go so long as it is no more than the rest of it
    assert_eq!(keep(&l, None, Some(100.0)), 4);
    assert_eq!(keep(&l, None, Some(95.0)), 4);
    assert_eq!(keep(&l, None, Some(90.0)), 3);
    assert_eq!(keep(&l, None, Some(89.0)), 3);
    assert_eq!(keep(&l, None, Some(70.0)), 2);
    assert_eq!(keep(&l, None, Some(50.0)), 2);
    assert_eq!(keep(&l, None, Some(1.0)), 1);
    // 2,625 bases less 2.4 % may go: 2,562, which comes out as 2,561 in floating point; so does 321 of 375 less 14.4 %: all of the last piece
    assert_eq!(keep(&[63, 2562], None, Some(2.4)), 1);
    assert_eq!(keep(&[54, 321], None, Some(14.4)), 1);
    // both: the fewer
    assert_eq!(keep(&l, Some(700), Some(90.0)), 2);
    assert_eq!(keep(&l, Some(1000), Some(50.0)), 2);
    // no pieces; sums that would overflow
    assert_eq!(keep(&[], Some(5), Some(50.0)), 0);
    assert_eq!(keep(&[u64::MAX, u64::MAX], Some(u64::MAX), None), 1);
    assert_eq!(keep(&[u64::MAX, u64::MAX], None, Some(50.0)), 1);
}

#[test]
fn a_file_that_changed_between_the_passes_is_found_and_not_sliced_wrongly() {
    let long = Input::Bytes(uniform("r", 1000, 20, 550).into_bytes());
    let short = Input::Bytes(uniform("r", 500, 20, 550).into_bytes());
    let o = Options::default();
    let (mut pieces, summary) = scan(&long, None, &o).unwrap();
    select(&mut pieces, &o);
    let mut out = Vec::new();
    let err = write_out(&short, &pieces, summary.clone(), &mut out, None).unwrap_err();
    assert_eq!(err, CHANGED);
    assert!(out.is_empty());
    // more reads, or fewer, than the first pass saw
    let two =
        Input::Bytes((uniform("r", 1000, 20, 550) + &uniform("s", 1000, 20, 551)).into_bytes());
    assert_eq!(
        write_out(&two, &pieces, summary.clone(), &mut out, None).unwrap_err(),
        CHANGED
    );
    let none = Input::Bytes(Vec::new());
    assert_eq!(
        write_out(&none, &pieces, summary, &mut out, None).unwrap_err(),
        CHANGED
    );
}

#[test]
fn a_verbose_writer_that_fails_does_not_stop_the_filtering() {
    struct Broken;
    impl Write for Broken {
        fn write(&mut self, _: &[u8]) -> std::io::Result<usize> {
            Err(std::io::Error::from(std::io::ErrorKind::BrokenPipe))
        }
        fn flush(&mut self) -> std::io::Result<()> {
            Ok(())
        }
    }
    let text = uniform("a", 500, 20, 560) + &uniform("b", 600, 20, 561);
    let (mut out, mut said) = (Vec::new(), Broken);
    let input = Input::Bytes(text.clone().into_bytes());
    let s = filter(&input, None, &Options::default(), &mut out, Some(&mut said)).unwrap();
    assert_eq!((String::from_utf8(out).unwrap(), s.kept), (text, 2));
}

#[test]
fn the_ends_of_the_ranges_are_allowed() {
    let d = Options::default;
    for q in [0.0, 100.0] {
        let o = Options {
            min_mean_q: Some(q),
            min_window_q: Some(q),
            ..d()
        };
        assert!(o.check(false).is_ok(), "{q}");
    }
    for o in [
        Options {
            keep_percent: Some(100.0),
            ..d()
        },
        Options {
            keep_percent: Some(f64::MIN_POSITIVE),
            ..d()
        },
        Options {
            target_bases: Some(1),
            ..d()
        },
        Options {
            window_size: 1,
            ..d()
        },
        Options {
            min_length: Some(10),
            max_length: Some(10),
            ..d()
        },
        Options {
            weights: Weights {
                length: 0.0,
                mean_q: 1e-300,
                window_q: 0.0,
            },
            ..d()
        },
    ] {
        assert!(o.check(false).is_ok(), "{o:?}");
    }
    assert!(Options {
        split: Some(1),
        ..d()
    }
    .check(true)
    .is_ok());
}

#[test]
fn a_window_quality_at_the_threshold_is_kept_and_one_under_it_is_not() {
    // every base of Q30 is 99.9, so the window quality of this read, whatever the window, is 99.9 exactly
    let text = uniform("q30", 1000, 30, 700);
    let low = |q: f64| {
        let o = Options {
            min_window_q: Some(q),
            ..Options::default()
        };
        run(&text, None, &o).1.low_window
    };
    assert_eq!(low(99.9), 0);
    assert_eq!(low(99.900_001), 1);
}

/// The same keeping as `keep_count`, from the words of the README and plain loops, with exact whole-number sums: the percentage is given
/// in tenths (`-p 33.3` is 333).
fn plain_keep(lengths: &[u64], target: Option<u64>, tenths: Option<u64>) -> usize {
    let n = lengths.len();
    let mut keep = n;
    if let Some(t) = target {
        let (mut sum, mut k) = (0u128, 0);
        for &l in lengths {
            sum += u128::from(l);
            if sum > u128::from(t) {
                break;
            }
            k += 1;
        }
        keep = keep.min(k);
    }
    if let Some(p) = tenths {
        let total: u128 = lengths.iter().map(|&l| u128::from(l)).sum();
        let allowed = total * u128::from(1000 - p) / 1000;
        let (mut thrown, mut k) = (0u128, n);
        while k > 0 && thrown + u128::from(lengths[k - 1]) <= allowed {
            thrown += u128::from(lengths[k - 1]);
            k -= 1;
        }
        keep = keep.min(k);
    }
    keep
}

#[test]
fn how_many_to_keep_agrees_with_plain_loops_on_many_cases() {
    let mut rng = Rng::new(31);
    for case in 0..3000 {
        let n = rng.below(12);
        let lengths: Vec<u64> = (0..n).map(|_| 1 + rng.below(5000) as u64).collect();
        let total: u64 = lengths.iter().sum();
        let target = rng
            .chance(0.6)
            .then(|| rng.below(total as usize + 100) as u64 + 1);
        let tenths = rng.chance(0.6).then(|| 1 + rng.below(1000) as u64);
        let o = Options {
            target_bases: target,
            keep_percent: tenths.map(|t| t as f64 / 10.0),
            ..Options::default()
        };
        assert_eq!(
            keep_count(&lengths, &o),
            plain_keep(&lengths, target, tenths),
            "case {case}: {lengths:?} {target:?} {tenths:?}"
        );
    }
}
