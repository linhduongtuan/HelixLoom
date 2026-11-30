use super::*;
use crate::pipeline::asm::{has_tag, AsmStep};
use crate::pipeline::flow::{Kind, Pipeline, Step};
use crate::seq::dna::revcom;
use crate::seq::minimap::sim::{genome, noisy, Rng};

/// Reads of 2,000 to 3,000 bases of the circle `g`, `cover` times it, with `error` of each kind.
fn circle_reads(g: &[u8], cover: usize, error: f64, seed: u32) -> Vec<FastqRead> {
    let mut r = Rng::new(seed);
    (0..g.len() * cover / 2500)
        .map(|i| {
            let (start, len) = (r.below(g.len()), 2000 + r.below(1000));
            let part: Vec<u8> = (start..start + len).map(|k| g[k % g.len()]).collect();
            let part = noisy(&part, error, error, error, &mut r);
            let seq = if i % 2 == 0 { part } else { revcom(&part) };
            FastqRead {
                name: format!("read{i} of a test"),
                qual: vec![15; seq.len()],
                seq,
            }
        })
        .collect()
}

fn contigs(value: &Value) -> &[(String, Vec<u8>)] {
    match value {
        Value::Sequences(rows) => rows,
        other => panic!("not sequences: {}", other.kind().word()),
    }
}

#[test]
fn uncorrected_reads_come_out_as_one_circle_that_says_so() {
    let g = genome(9000, 71);
    let (value, note) = assemble(&circle_reads(&g, 30, 0.03, 1), "auto", false).unwrap();
    let rows = contigs(&value);
    assert_eq!(rows.len(), 1, "{note}");
    let (name, seq) = &rows[0];
    assert!(name.starts_with("contig_1 length="), "{name}");
    assert!(has_tag(name, "circular=true"), "{name}");
    assert!(seq.len().abs_diff(9000) < 150, "{}", seq.len());
    assert!(note.contains("1 contigs, 1 circular"), "{note}");
}

#[test]
fn reads_said_to_be_corrected_are_assembled_as_they_are() {
    let g = genome(9000, 72);
    let (value, _) = assemble(&circle_reads(&g, 25, 0.0, 2), "9k", true).unwrap();
    let rows = contigs(&value);
    assert_eq!((rows.len(), rows[0].1.len()), (1, 9000));
    // a size so small that one read is its forty times over leaves nothing to join
    let err = assemble(&circle_reads(&g, 25, 0.0, 2), "50", true).unwrap_err();
    assert!(err.contains("no contig"), "{err}");
    let twice = [&g[..], &g[..]].concat();
    let holds = |s: &[u8]| twice.windows(s.len()).any(|w| w == s);
    assert!(holds(&rows[0].1) || holds(&revcom(&rows[0].1)));
}

#[test]
fn reads_that_give_nothing_fail_with_the_reason() {
    let lonely = circle_reads(&genome(40_000, 73), 1, 0.0, 3);
    let err = assemble(&lonely[..2], "auto", true).unwrap_err();
    assert!(err.contains("no contig"), "{err}");
    let err = assemble(&lonely[..2], "auto", false).unwrap_err();
    assert!(err.contains("correction left no read"), "{err}");
}

#[test]
fn the_step_is_written_read_and_checked_like_the_others() {
    let text = "helixloom-pipeline 1\ninput: reads\nstep longasm genome-size=60k corrected=yes\nstep circularize\n";
    let p = Pipeline::parse(text).unwrap();
    p.check().unwrap();
    assert_eq!(
        p.steps[0],
        Step::Asm(AsmStep::Longasm {
            genome_size: "60k".into(),
            corrected: "yes".into()
        })
    );
    assert_eq!(p.steps[0].name(), "longasm");
    assert!(
        p.to_text()
            .contains("step longasm genome-size=60k corrected=yes"),
        "{}",
        p.to_text()
    );
    let plain = Pipeline::parse("helixloom-pipeline 1\ninput: reads\nstep longasm\n").unwrap();
    assert!(plain.to_text().contains("genome-size=auto corrected=no"));
    let refused = |settings: &str, needle: &str| {
        let text = format!("helixloom-pipeline 1\ninput: reads\nstep longasm {settings}\n");
        let err = Pipeline::parse(&text).err().unwrap();
        assert!(err.contains(needle), "{settings}: {err}");
    };
    refused("genome-size=huge", "60k");
    refused("corrected=maybe", "no, yes");
    refused("mode=nano-raw", "no setting");
    let err = Pipeline::parse("helixloom-pipeline 1\ninput: sequences\nstep longasm\n")
        .err()
        .unwrap();
    assert!(err.contains("takes reads"), "{err}");
    assert_eq!((plain.input, plain.steps.len()), (Kind::Reads, 1));
}

#[test]
fn a_pipeline_file_with_the_step_runs_the_route_without_flye() {
    let g = genome(9000, 74);
    let reads = circle_reads(&g, 25, 0.0, 4);
    let step = Pipeline::parse("helixloom-pipeline 1\ninput: reads\nstep longasm corrected=yes\n")
        .unwrap()
        .steps
        .remove(0);
    let Step::Asm(step) = step else {
        panic!("not an assembly step")
    };
    let (value, _) = step.work(&Value::Reads(reads), "sample").unwrap();
    assert_eq!(contigs(&value).len(), 1);
}

#[test]
fn a_read_that_goes_round_twice_takes_the_others_in_and_the_concatemer_step_cuts_it_to_one_turn() {
    let g = genome(4000, 75);
    let mut reads = circle_reads(&g, 15, 0.0, 6);
    let twice = [&g[..], &g[..]].concat();
    reads.push(FastqRead {
        name: "dimer".into(),
        qual: vec![15; twice.len()],
        seq: twice,
    });
    let (value, _) = assemble(&reads, "auto", true).unwrap();
    // the known limit: the contig is that one read, about twice the circle, and not said to be one
    let rows = contigs(&value);
    assert_eq!(rows.len(), 1);
    assert_eq!(rows[0].1.len(), 8000);
    assert!(!has_tag(&rows[0].0, "circular=true"));
    let (cut, _) = super::super::contigs::concatemer(rows, 95, 200).unwrap();
    assert_eq!(contigs(&cut)[0].1.len(), 4000);
}
