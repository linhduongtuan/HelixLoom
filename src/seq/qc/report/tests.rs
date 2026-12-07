use super::*;
use crate::seq::fastq::FastqRead;
use crate::seq::minimap::sim::genome;
use crate::seq::qc::{analyze, Adapter, Options};

fn qc() -> Qc {
    let reads: Vec<FastqRead> = (0..40)
        .map(|i| {
            let seq = genome(100 + (i % 5) * 10, 100 + i as u32);
            FastqRead {
                name: format!("r{i}"),
                qual: vec![30; seq.len()],
                seq,
            }
        })
        .collect();
    analyze(&reads, &Options::default())
}

#[test]
fn numbers_are_grouped_in_threes() {
    assert_eq!(thousands(0), "0");
    assert_eq!(thousands(999), "999");
    assert_eq!(thousands(1000), "1,000");
    assert_eq!(thousands(1234567), "1,234,567");
    assert_eq!(thousands(100_000), "100,000");
}

#[test]
fn the_summary_has_the_counts_the_lengths_the_quality_and_each_adapter() {
    let s: std::collections::HashMap<&str, String> =
        summary(&qc(), thousands).into_iter().collect();
    assert_eq!(s["reads"], "40");
    assert_eq!(s["length min"], "100");
    assert_eq!(s["length max"], "140");
    assert_eq!(s["mean quality"], "30.00");
    assert_eq!(s["Q30 bases %"], "100.00");
    assert_eq!(s["duplicate reads"], "0");
    let adapters = summary(&qc(), thousands)
        .iter()
        .filter(|r| r.0 == "adapter reads")
        .count();
    assert_eq!(adapters, 4);
    // reads with no quality leave out the lines about it
    let fasta = analyze(
        &[FastqRead {
            name: "a".into(),
            seq: genome(100, 1),
            qual: Vec::new(),
        }],
        &Options::default(),
    );
    assert!(summary(&fasta, thousands)
        .iter()
        .all(|r| !r.0.contains("quality") && !r.0.starts_with('Q')));
}

#[test]
fn the_text_has_the_summary_and_the_three_tables() {
    let t = text(&qc());
    assert!(
        t.starts_with("Read quality report\n\nreads              40\n"),
        "{t}"
    );
    assert!(t.contains("Length distribution\n"), "{t}");
    assert!(t.contains("Mean quality of a read\n  Q30  40\n"), "{t}");
    assert!(t.contains("By position of the read (from 1)\n"), "{t}");
    assert!(t.contains("quality"), "{t}");
    // the first position row starts at 1
    let row = t
        .lines()
        .skip_while(|l| !l.starts_with("By position"))
        .nth(2)
        .unwrap();
    assert!(row.trim_start().starts_with("1 "), "{row}");
}

#[test]
fn the_table_is_metric_and_value_without_grouping_commas() {
    let t = tsv(&qc());
    let rows: Vec<Vec<&str>> = t.lines().map(|l| l.split('\t').collect()).collect();
    assert_eq!(rows[0], ["metric", "value"]);
    assert!(rows.iter().all(|r| r.len() == 2));
    assert!(rows.iter().any(|r| r == &["bases", "4800"]));
    assert!(!t.contains("1,"));
}

#[test]
fn the_json_has_every_part_and_balances() {
    let j = json(&qc());
    for part in [
        "\"reads\":40",
        "\"bases\":4800",
        "\"length\":{\"min\":100,\"max\":140",
        "\"length_histogram\":[{",
        "\"quality_histogram\":[",
        "\"positions\":[{",
        "\"adapters\":[{\"name\":\"Illumina TruSeq read 1\"",
    ] {
        assert!(j.contains(part), "{part}: {j}");
    }
    let count = |c: char| j.matches(c).count();
    assert_eq!((count('{'), count('[')), (count('}'), count(']')));
    assert!(j.ends_with("}\n"));
    assert!(json_text("a\"b\\c\n\u{2}").contains("\\u0002"));
    assert_eq!(json_text("a\"b"), "\"a\\\"b\"");
}

#[test]
fn the_table_has_plain_numbers_and_an_adapter_name_keeps_its_commas() {
    let o = Options {
        adapters: vec![Adapter {
            name: "lib,v2".into(),
            seq: b"ACGTACGT".to_vec(),
        }],
        ..Options::default()
    };
    let reads = vec![FastqRead {
        name: "r".into(),
        seq: genome(2000, 2),
        qual: vec![30; 2000],
    }];
    let t = tsv(&analyze(&reads, &o));
    assert!(t.contains("bases\t2000\n"), "{t}");
    assert!(t.contains("adapter reads\tlib,v2: "), "{t}");
}

#[test]
fn the_share_of_gc_and_that_of_n_are_each_under_their_own_name() {
    let q = analyze(
        &[FastqRead {
            name: "a".into(),
            seq: b"GCNAAAAA".to_vec(),
            qual: Vec::new(),
        }],
        &Options::default(),
    );
    let s: std::collections::HashMap<&str, String> = summary(&q, thousands).into_iter().collect();
    assert_eq!(
        (s["GC content %"].as_str(), s["N content %"].as_str()),
        ("25.00", "12.500")
    );
}
