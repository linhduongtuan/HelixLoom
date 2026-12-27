//! The path of states, the minimum block lengths, and the text of the answer files.

use crate::seq::flagger::call::{call, min_blocks, viterbi, Block, Called};
use crate::seq::flagger::cov::Series;
use crate::seq::flagger::model::{Model, END};
use crate::seq::flagger::output::{bed, emission_tsv, loglik_tsv, summary, transition_tsv};
use crate::seq::flagger::{preset_window_len, Options, COL, DUP, ERR, HAP, LABELS};

const E: u8 = ERR as u8;
const D: u8 = DUP as u8;
const H: u8 = HAP as u8;
const C: u8 = COL as u8;

fn worked() -> Model {
    let mut trans = [[0.0; 4]; 4];
    for (i, row) in trans.iter_mut().enumerate() {
        for (j, p) in row.iter_mut().enumerate() {
            *p = if i == j { 0.9 } else { 0.1 / 3.0 } * (1.0 - END);
        }
    }
    Model {
        hap_mean: 20.0,
        dispersion: 1.5,
        err_mean: 2.0,
        err_var: 4.0,
        col_weights: vec![0.5, 0.5],
        trans,
    }
}

fn names() -> [String; 4] {
    LABELS.map(String::from)
}

fn spans(lens: &[usize]) -> Vec<(usize, usize)> {
    let mut at = 0;
    lens.iter()
        .map(|&l| {
            at += l;
            (at - l, at)
        })
        .collect()
}

#[test]
fn the_most_probable_path_is_the_one_worked_out_by_hand() {
    let path = viterbi(
        &worked(),
        &[
            20.0, 20.0, 20.0, 10.0, 10.0, 10.0, 10.0, 50.0, 50.0, 0.0, 0.0,
        ],
    );
    assert_eq!(path, [H, H, H, D, D, D, D, C, C, E, E]);
    assert_eq!(viterbi(&worked(), &[20.0]), [H]);
    assert_eq!(viterbi(&worked(), &[0.0]), [E]);
    assert_eq!(viterbi(&worked(), &[50.0]), [C]);
    assert!(viterbi(&worked(), &[]).is_empty());
}

#[test]
fn of_two_equal_paths_the_one_of_the_lower_states_is_taken() {
    // Err at the mean and the variance that Dup has, and the same way out of every state: a window at 10 is as likely from one as the other
    let mut tied = worked();
    tied.err_mean = tied.hap_mean / 2.0;
    tied.err_var = tied.dispersion * tied.err_mean;
    assert_eq!(viterbi(&tied, &[10.0]), [E]);
    assert_eq!(viterbi(&tied, &[10.0, 10.0, 10.0]), [E, E, E]);
}

#[test]
fn one_odd_window_in_a_long_stretch_does_not_make_a_block() {
    // the path pays two changes of state to follow one window at 10; the window does not make up for it
    let mut means = vec![20.0; 30];
    means[15] = 10.0;
    assert!(viterbi(&worked(), &means).iter().all(|&s| s == H));
}

#[test]
fn a_short_block_becomes_hap_and_a_block_as_long_as_the_minimum_stays() {
    // windows of 100 bases
    let labels = [H, E, E, H, D, D, D, H, C, H];
    let w = spans(&[100; 10]);
    // Err blocks under 250 (200 is one), Dup under 300 (300 is not), Col under 100 (the one of 100 stays)
    assert_eq!(
        min_blocks(&labels, &w, [250, 300, 100]),
        [H, H, H, H, D, D, D, H, C, H]
    );
    // no minimum, no change
    assert_eq!(min_blocks(&labels, &w, [0, 0, 0]), labels);
    // a minimum of 301 takes the Dup block (300 bases) too
    assert_eq!(min_blocks(&labels, &w, [0, 301, 0])[4..7], [H, H, H]);
    // two kinds side by side are two blocks: Err of 200 goes, Dup of 200 stays
    let labels = [E, E, D, D, H];
    assert_eq!(
        min_blocks(&labels, &spans(&[100; 5]), [300, 0, 0]),
        [H, H, D, D, H]
    );
    // the length is in bases and the last window can be longer
    let labels = [H, C, C];
    assert_eq!(
        min_blocks(&labels, &spans(&[100, 100, 150]), [0, 0, 250]),
        labels
    );
    assert_eq!(
        min_blocks(&labels, &spans(&[100, 100, 149]), [0, 0, 250]),
        [H, H, H]
    );
    assert!(min_blocks(&[], &[], [1, 1, 1]).is_empty());
}

#[test]
fn blocks_join_windows_of_one_label_and_end_at_the_end_of_the_contig() {
    let called = Called {
        name: "ctg1".into(),
        size: 35,
        window_len: 10,
        labels: vec![H, H, D],
    };
    assert_eq!(
        called.blocks(),
        [
            Block {
                start: 0,
                end: 20,
                label: HAP
            },
            Block {
                start: 20,
                end: 35,
                label: DUP
            }
        ]
    );
    let none = Called {
        name: "e".into(),
        size: 5,
        window_len: 10,
        labels: vec![E],
    };
    assert_eq!(
        none.blocks(),
        [Block {
            start: 0,
            end: 5,
            label: ERR
        }]
    );
}

#[test]
fn the_calls_of_a_series_use_the_model_and_the_minimum_block_lengths() {
    let means: Vec<f64> = [vec![20.0; 6], vec![50.0; 2], vec![20.0; 6]].concat();
    let s = Series {
        name: "c".into(),
        size: 14 * 100,
        window_len: 100,
        uncovered: 0,
        means,
    };
    let o = Options {
        window_len: 100,
        ..Options::default()
    };
    let kept = call(std::slice::from_ref(&s), &worked(), &o);
    assert_eq!(kept[0].blocks().len(), 3);
    assert_eq!(
        kept[0].blocks()[1],
        Block {
            start: 600,
            end: 800,
            label: COL
        }
    );
    // a Col block must be 300 bases: the one of 200 is Hap and the three blocks are one
    let o = Options {
        min_block_len: [0, 0, 300],
        ..o
    };
    let cut = call(std::slice::from_ref(&s), &worked(), &o);
    assert_eq!(
        cut[0].blocks(),
        [Block {
            start: 0,
            end: 1400,
            label: HAP
        }]
    );
    assert_eq!(
        (cut[0].name.as_str(), cut[0].size, cut[0].window_len),
        ("c", 1400, 100)
    );
}

#[test]
fn the_bed_has_a_track_line_a_row_for_each_block_and_the_label_names_that_were_asked_for() {
    let a = Called {
        name: "ctg1".into(),
        size: 35,
        window_len: 10,
        labels: vec![H, H, D],
    };
    let b = Called {
        name: "ctg2".into(),
        size: 10,
        window_len: 10,
        labels: vec![C],
    };
    let text = bed(&[a.clone(), b.clone()], &names(), "hmm_flagger");
    let want = "track name=\"hmm_flagger\" visibility=2 itemRgb=\"On\"\n\
        ctg1\t0\t20\tHap\t0\t.\t0\t20\t0,170,0\n\
        ctg1\t20\t35\tDup\t0\t.\t20\t35\t255,165,0\n\
        ctg2\t0\t10\tCol\t0\t.\t0\t10\t128,0,128\n";
    assert_eq!(text, want);
    let renamed = [
        "Error".to_string(),
        "Duplicated".into(),
        "Haploid".into(),
        "Collapsed".into(),
    ];
    let text = bed(&[a], &renamed, "mine");
    assert!(text.starts_with("track name=\"mine\" "), "{text}");
    assert!(
        text.contains("\tHaploid\t")
            && text.contains("\tDuplicated\t")
            && !text.contains("\tHap\t"),
        "{text}"
    );
}

#[test]
fn the_summary_counts_bases_and_windows_with_their_percentages() {
    let a = Called {
        name: "ctg1".into(),
        size: 35,
        window_len: 10,
        labels: vec![H, H, D],
    };
    let text = summary(&[a], &names());
    let want = "#Type\tLevel\tMeasure\tAnnotation\tName\tSize\tLabels\tErr\tDup\tHap\tCol\tUnk\n\
        PREDICTION\tbase_level\tcount\tannotation\twhole_genome\tALL_SIZES\tALL_LABELS\t0\t15\t20\t0\t0\n\
        PREDICTION\tbase_level\tpercentage\tannotation\twhole_genome\tALL_SIZES\tALL_LABELS\t0.00\t42.86\t57.14\t0.00\t0.00\n\
        PREDICTION\twindow_level\tcount\tannotation\twhole_genome\tALL_SIZES\tALL_LABELS\t0\t1\t2\t0\t0\n\
        PREDICTION\twindow_level\tpercentage\tannotation\twhole_genome\tALL_SIZES\tALL_LABELS\t0.00\t33.33\t66.67\t0.00\t0.00\n";
    assert_eq!(text, want);
    let renamed = ["E".to_string(), "D".into(), "H".into(), "C".into()];
    let a = Called {
        name: "x".into(),
        size: 4,
        window_len: 4,
        labels: vec![C],
    };
    assert!(summary(&[a], &renamed)
        .starts_with("#Type\tLevel\tMeasure\tAnnotation\tName\tSize\tLabels\tE\tD\tH\tC\tUnk\n"));
}

#[test]
fn the_parameter_files_have_the_shape_of_the_documents() {
    let emission = emission_tsv(&worked());
    let want = "#State\tDistribution\tComponents\tParameter\tValues_Region_0\n\
        Err\tGaussian\t1\tMean\t2.0000e+00\n\
        Err\tGaussian\t1\tVar\t4.0000e+00\n\
        Err\tGaussian\t1\tWeight\t1.0000e+00\n\
        Dup\tGaussian\t1\tMean\t1.0000e+01\n\
        Dup\tGaussian\t1\tVar\t1.5000e+01\n\
        Dup\tGaussian\t1\tWeight\t1.0000e+00\n\
        Hap\tGaussian\t1\tMean\t2.0000e+01\n\
        Hap\tGaussian\t1\tVar\t3.0000e+01\n\
        Hap\tGaussian\t1\tWeight\t1.0000e+00\n\
        Col\tGaussian\t2\tMean\t4.0000e+01,6.0000e+01\n\
        Col\tGaussian\t2\tVar\t6.0000e+01,9.0000e+01\n\
        Col\tGaussian\t2\tWeight\t5.0000e-01,5.0000e-01\n";
    assert_eq!(emission, want);
    let transition = transition_tsv(&worked());
    let lines: Vec<&str> = transition.lines().collect();
    assert_eq!(lines[0], "#Region\tState\tErr\tDup\tHap\tCol\tEnd");
    assert_eq!(
        lines[1],
        "0\tErr\t8.9991e-01\t3.3330e-02\t3.3330e-02\t3.3330e-02\t1.0000e-04"
    );
    assert_eq!(
        lines[5],
        "0\tStart\t2.5000e-01\t2.5000e-01\t2.5000e-01\t2.5000e-01\t0.0000e+00"
    );
    assert_eq!(lines.len(), 6);
    assert_eq!(
        loglik_tsv(&[-10.5, -9.25]),
        "#Iteration\tLogLikelihood\n0\t-10.5000\n1\t-9.2500\n"
    );
}

#[test]
fn the_presets_have_the_window_lengths_of_the_documents() {
    assert_eq!(preset_window_len("hifi"), Some(16_000));
    assert_eq!(preset_window_len("ont-r9"), Some(16_000));
    assert_eq!(preset_window_len("ont-r10"), Some(8_000));
    assert_eq!(preset_window_len("clr"), None);
    assert_eq!(Options::default().window_len, 16_000);
}
