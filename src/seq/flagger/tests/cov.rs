//! The `.cov` text: what is read, what is written, what is refused, and the windows.

use super::sim::{gzip, Folder};
use crate::seq::flagger::cov::{
    contig_text, read_series, series_from, series_of_runs, window_count, window_span, Run, Series,
};

/// The example of the documents.
const DOCS: &str = ">contig_1 6\n1 1 0\n2 4 1\n5 6 2\n";

fn means(text: &str, window_len: usize) -> Vec<f64> {
    let series = series_from(text.as_bytes(), window_len).unwrap();
    assert_eq!(series.len(), 1, "{series:?}");
    series[0].means.clone()
}

fn refused(text: &str) -> String {
    series_from(text.as_bytes(), 1).unwrap_err()
}

#[test]
fn the_example_of_the_documents_gives_the_means_worked_out_by_hand() {
    // one window to a base
    assert_eq!(means(DOCS, 1), [0.0, 1.0, 1.0, 1.0, 2.0, 2.0]);
    // windows of 2: (0+1)/2, (1+1)/2, (2+2)/2
    assert_eq!(means(DOCS, 2), [0.5, 1.0, 2.0]);
    // windows of 3: (0+1+1)/3, (1+2+2)/3
    let m = means(DOCS, 3);
    assert!(
        (m[0] - 2.0 / 3.0).abs() < 1e-12 && (m[1] - 5.0 / 3.0).abs() < 1e-12,
        "{m:?}"
    );
    // 6 bases in windows of 4: one window, and it takes what is left over: 7 / 6
    let m = means(DOCS, 4);
    assert_eq!(m.len(), 1);
    assert!((m[0] - 7.0 / 6.0).abs() < 1e-12, "{m:?}");
}

#[test]
fn a_contig_shorter_than_the_window_is_one_window_and_the_last_window_takes_the_rest() {
    assert_eq!(
        (window_count(5, 16_000), window_span(5, 16_000, 0)),
        (1, (0, 5))
    );
    assert_eq!(window_count(16_000, 16_000), 1);
    // 35 bases in windows of 10: three windows, the last of 15
    assert_eq!(window_count(35, 10), 3);
    assert_eq!(
        [
            window_span(35, 10, 0),
            window_span(35, 10, 1),
            window_span(35, 10, 2)
        ],
        [(0, 10), (10, 20), (20, 35)]
    );
    let series = series_from(">c 35\n1 10 2\n11 35 4\n".as_bytes(), 10).unwrap();
    // the third window is bases 21 to 35, all at 4
    assert_eq!(series[0].means, [2.0, 4.0, 4.0]);
    assert_eq!(series[0].window_len, 10);
    assert_eq!(series[0].size, 35);
}

#[test]
fn bases_that_no_run_covers_have_no_coverage_and_a_contig_without_runs_is_all_zero() {
    let text = ">a 10\n3 4 5\n9 10 1\n>b 4\n";
    let series = series_from(text.as_bytes(), 5).unwrap();
    // a: windows [0,5) and [5,10): (0+0+5+5+0)/5 = 2, (0+0+0+1+1)/5 = 0.4
    assert_eq!(series[0].means, [2.0, 0.4]);
    assert_eq!(
        (
            series[1].name.as_str(),
            series[1].size,
            series[1].means.clone()
        ),
        ("b", 4, vec![0.0])
    );
}

#[test]
fn tabs_blanks_comments_carriage_returns_and_decimals_are_taken() {
    let text = "\u{feff}# a comment\r\n>c 4 \r\n\r\n1\t2\t1.5\r\n 3  4  0.5 \r\n";
    assert_eq!(means(text, 1), [1.5, 1.5, 0.5, 0.5]);
}

#[test]
fn a_run_of_many_windows_is_cut_at_each_window() {
    let series = series_from(">c 100\n1 100 7\n".as_bytes(), 10).unwrap();
    assert_eq!(series[0].means, [7.0; 10]);
}

#[test]
fn the_writer_gives_the_shape_of_the_documents_and_the_reader_gets_back_what_was_written() {
    let runs = [
        Run {
            start: 0,
            end: 1,
            depth: 0,
        },
        Run {
            start: 1,
            end: 4,
            depth: 1,
        },
        Run {
            start: 4,
            end: 6,
            depth: 2,
        },
    ];
    assert_eq!(
        contig_text("contig_1", 6, &runs),
        ">contig_1 6\n1\t1\t0\n2\t4\t1\n5\t6\t2\n"
    );
    // random coverage: written and read back with one window to a base
    let mut draw = super::sim::Draw::new(5);
    let coverage: Vec<u32> = (0..500)
        .map(|_| (draw.normal().abs() * 3.0) as u32)
        .collect();
    let text = super::sim::cov_text("x", &coverage);
    let back = means(&text, 1);
    let want: Vec<f64> = coverage.iter().map(|&c| f64::from(c)).collect();
    assert_eq!(back, want);
    // equal neighbours are one run
    assert!(text.lines().count() <= 1 + coverage.len());
    assert!(!text.contains("\n\n"));
}

#[test]
fn every_mistake_in_the_file_is_refused_with_its_line() {
    let cases: [(&str, &str); 14] = [
        ("1 2 3\n", "line 1: coverage before any"),
        (">c\n1 1 1\n", "line 1"),
        (">c x\n", "line 1"),
        (">c 0\n", "line 1"),
        (">c 5 extra\n", "line 1"),
        (">c 5\n1 2\n", "line 2"),
        (">c 5\n0 2 1\n", "line 2"),
        (">c 5\n3 2 1\n", "line 2"),
        (">c 5\n1 6 1\n", "line 2"),
        (">c 5\n1 3 1\n3 4 1\n", "line 3"),
        (">c 5\n4 5 1\n1 2 1\n", "line 3"),
        (">c 5\n1 3 -1\n", "line 2"),
        (">c 5\n1 3 nan\n", "line 2"),
        (">c 5\n1 2 1\n>c 6\n", "line 3"),
    ];
    for (text, at) in cases {
        let why = refused(text);
        assert!(why.contains(at), "{text:?} gave {why:?}");
    }
    assert!(refused(">c 5\n1 3 1e999\n").contains("line 2"));
    assert!(refused(">c 5\n1 3 abc\n").contains("line 2"));
    assert!(refused(">a 5\n>a 7\n").contains("twice"));
}

#[test]
fn a_file_with_no_contig_a_blank_file_and_bytes_that_are_not_text_are_refused() {
    for text in ["", "\n\n", "# only a comment\n"] {
        assert!(refused(text).contains("no contigs"), "{text:?}");
    }
    let err = series_from(&b">c 3\n1 3 \xff\xfe\n"[..], 1).unwrap_err();
    assert!(err.contains("line 2"), "{err}");
}

#[test]
fn a_header_that_claims_a_huge_contig_is_refused_before_a_table_is_made_for_it() {
    let err = refused(">c 99999999999999\n1 2 1\n");
    assert!(
        err.contains("windows") && err.contains("--window-len"),
        "{err}"
    );
}

#[test]
fn gzip_files_are_read_by_their_first_bytes_and_a_cut_one_is_refused() {
    let folder = Folder::new("covgz");
    let path = folder.put("a.cov.gz", gzip(DOCS));
    let plain = folder.put("b.cov", DOCS);
    let want = read_series(&plain, 2).unwrap();
    assert_eq!(read_series(&path, 2).unwrap(), want);
    // a gzip file that does not end where it should
    let long = super::sim::cov_text(
        "x",
        &(0..20_000).map(|i| (i * 7 % 13) as u32).collect::<Vec<_>>(),
    );
    let packed = gzip(&long);
    let cut = folder.put("cut.cov.gz", &packed[..packed.len() / 2]);
    let err = read_series(&cut, 10).unwrap_err();
    assert!(err.contains("cut.cov.gz"), "{err}");
    let err = read_series(&folder.path("not-there.cov"), 10).unwrap_err();
    assert!(err.starts_with("Could not read"), "{err}");
}

#[test]
fn series_keep_the_names_in_file_order() {
    let text = ">z 4\n1 4 1\n>a 4\n1 4 2\n";
    let names: Vec<String> = series_from(text.as_bytes(), 2)
        .unwrap()
        .into_iter()
        .map(|s: Series| s.name)
        .collect();
    assert_eq!(names, ["z", "a"]);
}

#[test]
fn bases_that_no_run_covers_are_counted_and_taken_as_zero() {
    // a: runs of 2 and 2 of 10 bases, 6 bases in no run; b has no run; c is covered from end to end
    let series = series_from(">a 10\n3 4 5\n9 10 1\n>b 4\n>c 3\n1 3 1\n".as_bytes(), 5).unwrap();
    let gaps: Vec<usize> = series.iter().map(|s| s.uncovered).collect();
    assert_eq!(gaps, [6, 4, 0]);
    // the runs of alignments cover every base
    let runs = [Run {
        start: 0,
        end: 6,
        depth: 2,
    }];
    assert_eq!(series_of_runs("x", 6, &runs, 3).uncovered, 0);
}
