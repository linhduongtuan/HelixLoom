use crate::seq::polypolish::filter::{judge, Hit, Line, Naming, Options, Orientation};

const FWD: bool = false;
const REV: bool = true;

fn hit(target: u32, reverse: bool, start: usize, len: usize) -> Option<Hit> {
    Some(Hit {
        target,
        reverse,
        start,
        end: start + len,
    })
}

fn line<'a>(read: &'a str, hit: Option<Hit>) -> Line<'a> {
    Line { read, hit }
}

/// `n` pairs of reads of 100 bases with one alignment each, on target 0, fragments of 300 to 300 + n - 1 bases, forward then reverse.
/// Returns the names too, as the lines borrow them.
fn proper_pairs(n: usize) -> (Vec<String>, Vec<Option<Hit>>, Vec<Option<Hit>>) {
    let names: Vec<String> = (0..n).map(|i| format!("p{i}")).collect();
    let first = (0..n).map(|i| hit(0, FWD, 1000 * i, 100)).collect();
    let second = (0..n)
        .map(|i| hit(0, REV, 1000 * i + 200 + i, 100))
        .collect();
    (names, first, second)
}

fn lines<'a>(names: &'a [String], hits: &[Option<Hit>]) -> Vec<Line<'a>> {
    names.iter().zip(hits).map(|(n, h)| line(n, *h)).collect()
}

#[test]
fn reads_with_one_alignment_are_never_taken_away() {
    let (names, first, second) = proper_pairs(50);
    // a mate a long way off: still one alignment each
    let mut far = second.clone();
    far[7] = hit(0, REV, 900_000, 100);
    let j = judge(
        &lines(&names, &first),
        &lines(&names, &far),
        &Options::default(),
    )
    .unwrap();
    assert!(j.first.iter().all(|x| *x) && j.second.iter().all(|x| *x));
    assert_eq!(j.report.failed, 0);
}

#[test]
fn an_alignment_of_a_read_with_several_is_kept_only_where_its_mate_fits() {
    let (mut names, mut first, mut second) = proper_pairs(200);
    // a read of a repeat, with two places 100 000 bases apart, and its mate with one next to the first
    names.push("x".into());
    first.push(hit(0, FWD, 500_000, 100));
    second.push(hit(0, REV, 500_000 + 200, 100));
    names.push("x".into());
    first.push(hit(0, FWD, 600_000, 100));
    second.push(None);
    let j = judge(
        &lines(&names, &first),
        &lines(&names, &second),
        &Options::default(),
    )
    .unwrap();
    // the second of x's alignments is not at a distance from the mate that the pairs have; the mate has one alignment, and it stays
    assert!(j.first[200]);
    assert!(!j.first[201]);
    assert!(j.second.iter().all(|x| *x));
    assert_eq!(j.report.failed, 1);
    assert_eq!(j.report.orientation, Some(Orientation::Fr));
}

#[test]
fn a_mate_that_has_no_alignment_lets_all_alignments_stay() {
    let (mut names, mut first, mut second) = proper_pairs(100);
    names.push("y".into());
    first.push(hit(0, FWD, 10, 100));
    second.push(None);
    names.push("y".into());
    first.push(hit(0, FWD, 700_000, 100));
    second.push(None);
    let j = judge(
        &lines(&names, &first),
        &lines(&names, &second),
        &Options::default(),
    )
    .unwrap();
    assert!(j.first.iter().all(|x| *x));
}

#[test]
fn a_mate_on_another_contig_or_the_wrong_way_round_does_not_fit() {
    let (mut names, mut first, mut second) = proper_pairs(200);
    // z: two places; its mate is reverse at 200 bases on from the first, and forward, the wrong way, near the second
    for (start, mate) in [
        (1_000_000usize, hit(0, REV, 1_000_200, 100)),
        (2_000_000, hit(0, FWD, 2_000_200, 100)),
        (3_000_000, hit(1, REV, 3_000_200, 100)),
    ] {
        names.push("z".into());
        first.push(hit(0, FWD, start, 100));
        second.push(mate);
    }
    let j = judge(
        &lines(&names, &first),
        &lines(&names, &second),
        &Options::default(),
    )
    .unwrap();
    // the mate has three alignments too: the first of z fits the first of the mate, the others fit none
    assert_eq!(&j.first[200..], &[true, false, false]);
    assert_eq!(&j.second[200..], &[true, false, false]);
}

#[test]
fn a_pair_too_far_apart_or_too_close_does_not_fit() {
    let (mut names, mut first, mut second) = proper_pairs(1000);
    // sizes of 100 + 200 + i + ... : the pairs measure 300 to 1299 bases
    for (start, gap) in [(5_000_000usize, 0usize), (6_000_000, 100_000)] {
        names.push("w".into());
        first.push(hit(0, FWD, start, 100));
        second.push(hit(0, REV, start + 200 + gap, 100));
    }
    // w has two alignments in each file, so each is tested against the other file's
    names.push("w".into());
    first.push(hit(0, FWD, 7_000_000, 100));
    second.push(hit(0, REV, 7_000_000 + 5000, 100));
    let j = judge(
        &lines(&names, &first),
        &lines(&names, &second),
        &Options::default(),
    )
    .unwrap();
    let (lo, hi) = j.report.range.unwrap();
    assert!(lo >= 300 && hi <= 1300, "{lo} {hi}");
    // 5 000 000 fits its own mate (300), the others are too far from every mate
    assert_eq!(&j.first[1000..], &[true, false, false]);
}

#[test]
fn the_usual_range_is_from_the_nearest_rank_percentiles_of_the_pairs_with_one_alignment_each() {
    // 1000 pairs with insert sizes 101 to 1100
    let names: Vec<String> = (0..1000).map(|i| format!("p{i}")).collect();
    let first: Vec<_> = (0..1000).map(|i| hit(0, FWD, 10_000 * i, 50)).collect();
    let second: Vec<_> = (0..1000)
        .map(|i| hit(0, REV, 10_000 * i + 51 + i, 50))
        .collect();
    let j = judge(
        &lines(&names, &first),
        &lines(&names, &second),
        &Options::default(),
    )
    .unwrap();
    // size = (start + 51 + i + 50) - start = 101 + i; 0.1 % of 1000 is the 1st, 99.9 % the 999th
    assert_eq!(j.report.range, Some((101, 1099)));
    assert_eq!(j.report.measured, 1000);
    let wide = Options {
        low: 0.0,
        high: 100.0,
        ..Options::default()
    };
    let j = judge(&lines(&names, &first), &lines(&names, &second), &wide).unwrap();
    assert_eq!(j.report.range, Some((101, 1100)));
}

#[test]
fn the_orientation_is_found_from_the_pairs_or_given() {
    let n = 60;
    let names: Vec<String> = (0..n).map(|i| format!("p{i}")).collect();
    // reverse first, forward after: RF
    let first: Vec<_> = (0..n).map(|i| hit(0, REV, 1000 * i, 100)).collect();
    let second: Vec<_> = (0..n).map(|i| hit(0, FWD, 1000 * i + 250, 100)).collect();
    let j = judge(
        &lines(&names, &first),
        &lines(&names, &second),
        &Options::default(),
    )
    .unwrap();
    assert_eq!(j.report.orientation, Some(Orientation::Rf));
    // both on one strand: FF
    let same: Vec<_> = (0..n).map(|i| hit(0, FWD, 1000 * i + 250, 100)).collect();
    let first_f: Vec<_> = (0..n).map(|i| hit(0, FWD, 1000 * i, 100)).collect();
    let j = judge(
        &lines(&names, &first_f),
        &lines(&names, &same),
        &Options::default(),
    )
    .unwrap();
    assert_eq!(j.report.orientation, Some(Orientation::Ff));
    // asked for FR, there are no such pairs: nothing is measured and nothing is taken away
    let fr = Options {
        orientation: Some(Orientation::Fr),
        ..Options::default()
    };
    let j = judge(&lines(&names, &first), &lines(&names, &second), &fr).unwrap();
    assert_eq!((j.report.range, j.report.measured), (None, 0));
    assert!(j.first.iter().all(|x| *x));
}

#[test]
fn with_no_pair_to_measure_everything_stays() {
    let names = vec!["a".to_string(), "a".to_string()];
    let first = vec![hit(0, FWD, 0, 100), hit(0, FWD, 9000, 100)];
    let second = vec![hit(0, REV, 200, 100), hit(0, REV, 9200, 100)];
    let j = judge(
        &lines(&names, &first),
        &lines(&names, &second),
        &Options::default(),
    )
    .unwrap();
    assert_eq!(j.report.range, None);
    assert!(j.first.iter().all(|x| *x) && j.second.iter().all(|x| *x));
}

fn pair_count(first: &[&str], second: &[&str]) -> Result<Naming, String> {
    let a: Vec<Line> = first.iter().map(|n| line(n, hit(0, FWD, 0, 10))).collect();
    let b: Vec<Line> = second
        .iter()
        .map(|n| line(n, hit(0, REV, 50, 10)))
        .collect();
    judge(&a, &b, &Options::default()).map(|j| j.report.naming)
}

#[test]
fn mates_are_found_by_equal_names_by_slash_endings_or_by_dot_endings() {
    assert_eq!(pair_count(&["a", "b"], &["a", "b"]), Ok(Naming::Equal));
    assert_eq!(
        pair_count(&["a/1", "b/1"], &["a/2", "b/2"]),
        Ok(Naming::Slash)
    );
    assert_eq!(
        pair_count(&["a.1", "b.1"], &["a.2", "b.2"]),
        Ok(Naming::Dot)
    );
}

#[test]
fn names_that_end_in_dot_one_and_dot_two_in_both_files_are_equal_names() {
    // as a run-of-reads name that a split SRA file gives: the same name in both files, and not a pair of mates of 'x.1' and 'x.2'
    let j = pair_count(&["SRR1.1", "SRR1.2"], &["SRR1.1", "SRR1.2"]);
    assert_eq!(j, Ok(Naming::Equal));
}

#[test]
fn files_with_no_read_in_common_are_an_error() {
    let e = pair_count(&["a"], &["b"]).unwrap_err();
    assert!(e.contains("pair"), "{e}");
}

#[test]
fn unmapped_lines_stay_and_are_not_alignments() {
    let (mut names, mut first, mut second) = proper_pairs(100);
    // q: one alignment and an unmapped line in the first file: one alignment, so it passes
    names.push("q".into());
    first.push(hit(0, FWD, 900_000, 100));
    second.push(hit(0, REV, 1, 100));
    names.push("q".into());
    first.push(None);
    second.push(None);
    let j = judge(
        &lines(&names, &first),
        &lines(&names, &second),
        &Options::default(),
    )
    .unwrap();
    assert!(j.first.iter().all(|x| *x));
}

#[test]
fn a_share_outside_zero_to_a_hundred_is_an_error() {
    let (names, first, second) = proper_pairs(10);
    for (low, high) in [(-1.0, 99.0), (0.0, 101.0), (60.0, 40.0)] {
        let o = Options {
            low,
            high,
            ..Options::default()
        };
        assert!(judge(&lines(&names, &first), &lines(&names, &second), &o).is_err());
    }
}
