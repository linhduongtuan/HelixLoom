//! Reading PAF, what one overlap is, and the choosing of reads.

use super::*;

// ---- reading PAF ------------------------------------------------------------------------------------------------------------

const LINE: &str = "a\t10000\t6000\t10000\t+\tb\t9000\t0\t4000\t3500\t4100\t255\ttp:A:S";

#[test]
fn an_overlap_is_kept_both_ways_sorted_by_read_and_start_and_short_ones_are_passed_over() {
    let paf = format!(
        "c\t9000\t0\t1999\t+\ta\t10000\t0\t3000\t900\t3000\t255\r\n\n{LINE}\n\
         b\t9000\t0\t3000\t-\ta\t10000\t0\t3000\t99\t3000\t255\n"
    );
    let found = parse(&paf, &Options::default()).unwrap();
    assert_eq!(found.records, 3);
    // `c` is only in a record whose span is under 2,000, and the third record has under 100 matching bases
    let names: Vec<(&str, u32)> = found
        .reads
        .iter()
        .map(|r| (r.name.as_str(), r.length))
        .collect();
    assert_eq!(names, [("a", 10_000), ("b", 9000)]);
    let both = [
        Hit {
            matches: 3500,
            block: 4100,
            ..hit(0, 6000, 10_000, false, 1, 0, 4000)
        },
        Hit {
            matches: 3500,
            block: 4100,
            ..hit(1, 0, 4000, false, 0, 6000, 10_000)
        },
    ];
    assert_eq!(found.hits, both);
    // with -b the file holds both ways already
    let one = parse(
        &paf,
        &Options {
            both_given: true,
            ..Options::default()
        },
    )
    .unwrap();
    assert_eq!(one.hits, both[..1]);
}

#[test]
fn a_bad_line_says_what_is_wrong_and_where() {
    let bad = |line: &str, part: &str| {
        let paf = format!("{LINE}\n{line}\n");
        let why = parse(&paf, &Options::default()).expect_err(line);
        assert!(
            why.contains(part) && why.contains("line 2"),
            "{line}: {why}"
        );
    };
    bad(
        "a\t10000\t0\t5000\t+\tb\t9000\t0\t5000\t10\t10",
        "12 columns",
    );
    bad(
        "a\t10000\t0\t5000\t*\tb\t9000\t0\t5000\t10\t10\t0",
        "strand",
    );
    bad("a\t10000\t-1\t5000\t+\tb\t9000\t0\t5000\t10\t10\t0", "-1");
    bad("a\t10000\t0\t5e3\t+\tb\t9000\t0\t5000\t10\t10\t0", "5e3");
    bad(
        "a\t10000\t0\t10001\t+\tb\t9000\t0\t5000\t10\t10\t0",
        "outside",
    );
    bad(
        "a\t10000\t0\t5000\t+\tb\t9000\t6000\t5000\t10\t10\t0",
        "outside",
    );
    bad(
        "a\t2147483648\t0\t5000\t+\tb\t9000\t0\t5000\t10\t10\t0",
        "2147483648",
    );
    bad(
        "a\t99999999999999999999\t0\t5000\t+\tb\t9000\t0\t5000\t10\t10\t0",
        "99999999999999999999",
    );
    bad("\t10000\t0\t5000\t+\tb\t9000\t0\t5000\t10\t10\t0", "name");
    // the length of a read is one number, also in a record that is otherwise passed over
    bad("a\t10001\t0\t50\t+\tb\t9000\t0\t50\t10\t10\t0", "10001");
}

#[test]
fn an_empty_input_and_bytes_that_are_not_text_are_errors() {
    assert!(parse("", &Options::default())
        .err()
        .unwrap()
        .contains("no overlaps"));
    let why = input::read(
        &mut || Ok(Box::new(&b"a\t\xff\xfe\n"[..])),
        &Options::default(),
    )
    .err()
    .unwrap();
    assert!(why.contains("line 1"), "{why}");
}

#[test]
fn with_r_a_read_well_inside_a_far_longer_one_is_left_out_before_anything_is_kept() {
    // the target (3,000) is under half of the query and lies at 3,000..6,000 of it, more than 2 * 1,000 from both ends
    let inside = "long\t10000\t3000\t6000\t+\tshort\t3000\t0\t3000\t2000\t3000\t0\n";
    // here it begins only 1,500 into the long one, so it is not clearly inside
    let near_end = "long\t10000\t1500\t4500\t+\tother\t3000\t0\t3000\t2000\t3000\t0\n";
    let paf = format!("{inside}{near_end}");
    let o = Options {
        prefilter: true,
        ..Options::default()
    };
    let found = parse(&paf, &o).unwrap();
    let names: Vec<&str> = found.reads.iter().map(|r| r.name.as_str()).collect();
    assert_eq!(names, ["long", "other"]);
    // the same when the shorter one is the query
    let turned = "short\t3000\t0\t3000\t+\tlong\t10000\t3000\t6000\t2000\t3000\t0\n";
    let found = parse(&format!("{turned}{near_end}"), &o).unwrap();
    let names: Vec<&str> = found.reads.iter().map(|r| r.name.as_str()).collect();
    assert_eq!(names, ["long", "other"]);
}

// ---- what one overlap is ----------------------------------------------------------------------------------------------------

fn kind(h: Hit, query: u32, target: u32) -> Kind {
    classify(&h, query, target, 1000, 0.8, 2000)
}

#[test]
fn an_overlap_is_an_arc_a_containment_an_internal_match_or_too_short() {
    let l = 10_000;
    // the end of the query on the start of the target: query+ -> target+, 6,000 of the query before the target begins
    assert_eq!(
        kind(hit(0, 6000, l, false, 1, 0, 4000), l, l),
        Kind::Arc(Arc::new(fw(0), fw(1), 6000, 4000))
    );
    // the start of the query on the end of the target: query- -> target-
    assert_eq!(
        kind(hit(0, 0, 4000, false, 1, 6000, l), l, l),
        Kind::Arc(Arc::new(bw(0), bw(1), 6000, 4000))
    );
    // the other strand: the end of the query on the end of the target: query+ -> target-
    assert_eq!(
        kind(hit(0, 6000, l, true, 1, 6000, l), l, l),
        Kind::Arc(Arc::new(fw(0), bw(1), 6000, 4000))
    );
    // 100 free bases on each side of the query, thousands on the target
    assert_eq!(
        kind(hit(0, 100, 2900, false, 1, 4000, 6800), 3000, l),
        Kind::QueryContained
    );
    assert_eq!(
        kind(hit(0, 4000, 6800, false, 1, 100, 2900), l, 3000),
        Kind::TargetContained
    );
    // 3,000 unmatched bases on both sides of both reads
    assert_eq!(
        kind(hit(0, 3000, 7000, false, 1, 3000, 7000), l, l),
        Kind::Internal
    );
    // overhangs of 900 are allowed one by one, but 5,000 is under 0.8 of 6,800
    assert_eq!(
        kind(hit(0, 900, 5900, false, 1, 900, 5900), l, 6800),
        Kind::Internal
    );
    // 1,500 bases are under the 2,000 an overlap needs
    assert_eq!(kind(hit(0, 8500, l, false, 1, 0, 1500), l, l), Kind::Short);
}

// ---- choosing reads ---------------------------------------------------------------------------------------------------------

#[test]
fn the_longest_stretch_covered_often_enough_is_kept_and_a_read_without_one_is_dropped() {
    let on = |q, qs, qe| hit(q, qs, qe, false, 9, 0, qe - qs);
    let mut hits = vec![
        on(0, 0, 5000),
        on(0, 1000, 6000),
        on(0, 2000, 7000),
        on(0, 8000, 9000),
        on(0, 8000, 9000),
        on(0, 8000, 9000),
        // read 1 is covered twice only
        on(1, 0, 5000),
        on(1, 0, 5000),
    ];
    let found = select::regions(&hits, 10, 3, 0.05, 0);
    assert_eq!(found[0], region(2000, 5000));
    assert!(found[1].dropped);
    // a read that no hit has as its query is neither dropped nor of any length
    assert_eq!(found[2], region(0, 0));
    // with 500 clipped off both ends of every hit the stretch is 2,500..4,500, and the 500 are given back
    let clipped = select::regions(&hits, 10, 3, 0.05, 500);
    assert_eq!(clipped[0], region(2000, 5000));
    // a hit with a read itself, and one with under 5 % of matching bases, do not count
    hits[2].t = 0;
    assert_eq!(
        select::regions(&hits, 10, 3, 0.05, 0)[0],
        region(8000, 9000)
    );
    hits[2].t = 9;
    hits[2].matches = 249;
    assert_eq!(
        select::regions(&hits, 10, 3, 0.05, 0)[0],
        region(8000, 9000)
    );
    // where one hit ends and the next begins the stretch goes on
    let touching = [on(0, 0, 100), on(0, 100, 250)];
    assert_eq!(select::regions(&touching, 1, 1, 0.0, 0)[0], region(0, 250));
}

#[test]
fn hits_are_cut_to_the_kept_part_of_both_reads_on_either_strand() {
    let kept = [region(1000, 9000), region(500, 7000)];
    let cut = |h: Hit| {
        let mut hits = vec![h];
        select::cut(&mut hits, &kept, 2000);
        hits.first().map(|h| (h.qs, h.qe, h.ts, h.te))
    };
    assert_eq!(
        cut(hit(0, 0, 6000, false, 1, 2000, 8000)),
        Some((0, 4000, 2500, 6500))
    );
    assert_eq!(
        cut(hit(0, 0, 6000, true, 1, 2000, 8000)),
        Some((0, 5000, 1500, 6500))
    );
    // under 2,000 bases are left
    assert_eq!(cut(hit(0, 0, 2500, false, 1, 500, 3000)), None);
    // wholly before the kept parts of both reads, on the other strand: nothing is left (miniasm's unsigned numbers wrap here and, as
    // its source reads, keep it as an overlap of the whole of both parts)
    let mut hits = vec![hit(0, 0, 2000, true, 1, 0, 2000)];
    select::cut(&mut hits, &[region(5000, 9000), region(5000, 9000)], 1000);
    assert!(hits.is_empty());
    // a hit of a dropped read goes
    let mut hits = vec![hit(0, 0, 6000, false, 1, 0, 6000)];
    let gone = Region {
        dropped: true,
        ..Region::default()
    };
    select::cut(&mut hits, &[region(0, 9000), gone], 0);
    assert!(hits.is_empty());
}

#[test]
fn the_second_pass_is_measured_inside_the_first_and_contained_and_unused_reads_go() {
    let mut first = vec![region(1000, 9000)];
    select::merge(&mut first, &[region(500, 7000)]);
    assert_eq!(first, [region(1500, 8000)]);

    // read 1 lies inside read 0; read 2 has no hit at all; read 3 overlaps the end of read 0
    let mut hits = vec![
        hit(0, 4000, 6800, false, 1, 100, 2900),
        hit(0, 6000, 10_000, false, 3, 0, 4000),
        hit(1, 100, 2900, false, 0, 4000, 6800),
        hit(3, 0, 4000, false, 0, 6000, 10_000),
    ];
    let mut kept = vec![
        region(0, 10_000),
        region(0, 3000),
        region(0, 5000),
        region(0, 10_000),
    ];
    select::remove_contained(&mut hits, &mut kept, &Options::default());
    let dropped: Vec<bool> = kept.iter().map(|r| r.dropped).collect();
    assert_eq!(dropped, [false, true, true, false]);
    let left: Vec<(u32, u32)> = hits.iter().map(|h| (h.q, h.t)).collect();
    assert_eq!(left, [(0, 3), (3, 0)]);
}
