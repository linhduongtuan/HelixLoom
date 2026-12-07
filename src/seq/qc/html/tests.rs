use super::*;
use crate::seq::fastq::FastqRead;
use crate::seq::minimap::sim::genome;
use crate::seq::qc::{analyze, Options};

fn qc(quality: bool) -> Qc {
    let reads: Vec<FastqRead> = (0..30)
        .map(|i| {
            let seq = genome(100 + (i % 4) * 25, 200 + i as u32);
            FastqRead {
                name: format!("r{i}"),
                qual: if quality {
                    vec![30; seq.len()]
                } else {
                    Vec::new()
                },
                seq,
            }
        })
        .collect();
    analyze(&reads, &Options::default())
}

#[test]
fn the_page_is_one_document_with_nothing_loaded_and_no_script() {
    let p = page(&qc(true), "My <run>");
    assert!(
        p.starts_with("<!doctype html>\n<html lang=\"en\">"),
        "{}",
        &p[..80]
    );
    assert!(p.trim_end().ends_with("</html>"));
    assert!(p.contains("<title>My &lt;run&gt;</title>") && p.contains("<h1>My &lt;run&gt;</h1>"));
    for forbidden in [
        "<script", "http://", "https://", "src=", "<link", "@import", "url(",
    ] {
        assert!(!p.contains(forbidden), "{forbidden}");
    }
    assert!(p.contains("prefers-color-scheme:dark") && p.contains("name=\"viewport\""));
    assert_eq!(p.matches("<svg").count(), p.matches("</svg>").count());
    assert_eq!(p.matches("<table>").count(), p.matches("</table>").count());
}

#[test]
fn it_has_the_summary_and_each_chart_and_the_adapters_and_the_duplication() {
    let p = page(&qc(true), "T");
    for part in [
        "<h2>Summary</h2>",
        "<h2>Read length</h2>",
        "<h2>Mean quality of a read</h2>",
        "<h2>Quality by position</h2>",
        "<h2>Bases by position</h2>",
        "<h2>Adapters</h2>",
        "<h2>Duplication</h2>",
    ] {
        assert!(p.contains(part), "{part}");
    }
    assert_eq!(p.matches("<svg").count(), 4);
    assert!(p.contains("<th scope=\"row\">reads</th><td class=\"num\">30</td>"));
    assert!(p.contains("Illumina TruSeq read 1"));
    // the adapters have their own table and no rows in the summary
    assert!(!p.contains(">adapter reads<"));
    assert!(p.contains("have exactly the bases of a read before them"));
    assert!(p.contains("role=\"img\"") && p.contains("aria-label="));
}

#[test]
fn reads_with_no_quality_have_no_quality_charts() {
    let p = page(&qc(false), "T");
    assert!(!p.contains("Mean quality of a read") && !p.contains("Quality by position"));
    assert_eq!(p.matches("<svg").count(), 2);
}

#[test]
fn a_bar_chart_has_a_bar_for_each_value_scaled_to_the_axis() {
    let c = bar_chart("t", &[10.0, 5.0, 0.0, 10.0], "reads", "lo", "hi");
    assert_eq!(c.matches("class=\"bar\"").count(), 4);
    // the top is a round number over the highest bar, and the highest bars reach it
    assert!(c.contains(">10</text>"), "{c}");
    // the bars in the order of the values: the highest as tall as the plot, half the value half as tall, nothing for 0
    let heights: Vec<f64> = c
        .split("<rect ")
        .filter(|rect| rect.contains("class=\"bar\""))
        .map(|rect| {
            let from = rect.split("height=\"").nth(1).unwrap();
            from.split('"').next().unwrap().parse().unwrap()
        })
        .collect();
    assert!(heights[0] > 0.0, "{c}");
    assert!((heights[1] - heights[0] / 2.0).abs() < 0.02, "{heights:?}");
    assert_eq!((heights[2], heights[3]), (0.0, heights[0]));
    assert!(c.contains(">lo</text>") && c.contains(">hi</text>") && c.contains(">reads</text>"));
    // no values: no bars and no panic
    assert_eq!(
        bar_chart("t", &[], "x", "a", "b")
            .matches("class=\"bar\"")
            .count(),
        0
    );
}

#[test]
fn a_line_chart_has_a_line_for_each_series_inside_the_plot() {
    let c = line_chart(
        "t",
        &[
            ("a", "a", vec![0.0, 50.0, 100.0]),
            ("b", "c", vec![100.0, 100.0, 100.0]),
        ],
        100.0,
        "%",
        "x",
        "y",
    );
    assert_eq!(c.matches("<polyline").count(), 2);
    assert!(c.contains("class=\"line a\"") && c.contains("class=\"line c\""));
    // a value over the top is held at the top of the plot, and one series point is no division by zero
    let held = line_chart("t", &[("a", "a", vec![500.0])], 100.0, "%", "x", "y");
    assert!(held.contains("<polyline") && !held.contains("NaN") && !held.contains("inf"));
}

#[test]
fn the_axis_tops_are_round_numbers() {
    assert_eq!(nice_top(0.0), 1.0);
    assert_eq!(nice_top(7.0), 10.0);
    assert_eq!(nice_top(10.0), 10.0);
    assert_eq!(nice_top(11.0), 20.0);
    assert_eq!(nice_top(23.0), 25.0);
    assert_eq!(nice_top(41.0), 50.0);
    assert_eq!(nice_top(1234.0), 2000.0);
    assert_eq!(tick(2_500_000.0), "2.5M");
    assert_eq!(tick(25_000.0), "25k");
    assert_eq!(tick(50.0), "50");
    assert_eq!(tick(2.5), "2.5");
    assert_eq!(esc("<a href=\"x\">&"), "&lt;a href=&quot;x&quot;&gt;&amp;");
}
