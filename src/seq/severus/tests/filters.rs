//! What is kept and what is not: the filters, the somatic label, haplotypes, and the events that are joined to others.

use super::*;

#[test]
fn a_call_needs_the_fewest_reads_and_the_lowest_share() {
    assert_eq!(
        filters(&run(&deletion("v", 2))),
        ["c1:30000 DEL_LIKE FAIL_LOWSUPP"]
    );
    let rare = |n| deletion("v", n) + &split("ref", 100, &[("c1", 24_000, 15_000, '+')]);
    assert_eq!(filters(&run(&rare(3))), ["c1:30000 DEL_LIKE FAIL_LOWVAF"]);
    // fewer reads asked for does not take the share away
    let o = Options {
        min_support: 2,
        ..Options::default()
    };
    let calls = run_with(&[&rare(2)], false, None, &o);
    assert_eq!(filters(&calls), ["c1:30000 DEL_LIKE FAIL_LOWVAF"]);
    let calls = run_with(&[&deletion("v", 2)], false, None, &o);
    assert_eq!(filters(&calls), ["c1:30000 DEL PASS"]);
}

#[test]
fn poorly_mapped_reads_fail_a_junction() {
    let weak = deletion("v", 3).replace("\t60\t", "\t20\t");
    assert_eq!(filters(&run(&weak)), ["c1:30000 DEL_LIKE FAIL_MAP_CONS"]);
    // under --min-mapq a read is not believed, but it counts against the place
    let mixed = deletion("v", 3) + &deletion("u", 5).replace("\t60\t", "\t5\t");
    assert_eq!(filters(&run(&mixed)), ["c1:30000 DEL_LIKE FAIL_MAP_CONS"]);
    assert!(run(&deletion("u", 5).replace("\t60\t", "\t5\t"))
        .events
        .is_empty());
}

#[test]
fn secondary_alignments_that_stop_at_a_breakpoint_fail_it() {
    let secondary = |n| whole("x", n, "c1", 25_000, "5000M", "*").replace("\t0\tc1", "\t256\tc1");
    assert_eq!(
        filters(&run(&(deletion("v", 4) + &secondary(1)))),
        ["c1:30000 DEL PASS"]
    );
    assert_eq!(
        filters(&run(&(deletion("v", 4) + &secondary(2)))),
        ["c1:30000 DEL_LIKE FAIL_SEC_CONS"]
    );
}

#[test]
fn a_place_that_joins_more_than_two_contigs_fails() {
    let to = |name, contig, start| {
        split(
            name,
            3,
            &[("c1", 25_000, 5000, '+'), (contig, start, 5000, '+')],
        )
    };
    let two = to("a", "c1", 60_000) + &to("b", "c2", 40_000);
    assert!(filters(&run(&two)).iter().all(|f| f.ends_with(" PASS")));
    let three = two + &to("c", "c3", 40_000);
    let said = filters(&run(&three));
    assert_eq!(said.len(), 3);
    assert!(
        said.iter().all(|f| f.ends_with("FAIL_CONN_CONS")),
        "{said:?}"
    );
}

#[test]
fn breakpoints_close_to_the_end_of_a_contig_are_not_called() {
    let reads = split(
        "v",
        5,
        &[("c1", 3000, 5000, '+'), ("c1", 11_000, 5000, '+')],
    );
    assert!(run(&reads).events.is_empty());
    let o = Options {
        flank: 1000,
        ..Options::default()
    };
    assert_eq!(
        vcf(&run_with(&[&reads], false, None, &o), false)[0][1],
        "8000"
    );
}

#[test]
fn a_read_that_is_mostly_unaligned_is_not_believed() {
    let parts = [
        ("c1", 27_000, 3000, '+'),
        ("c1", 33_000, 3000, '+'),
        ("*", 0, 14_000, '+'),
    ];
    // long reads of the reference set the length that is asked for
    let reads = split("v", 4, &parts) + &split("ref", 4, &[("c2", 20_000, 9000, '+')]);
    assert!(run(&reads).events.is_empty());
    let o = Options {
        min_aligned_length: Some(5000),
        ..Options::default()
    };
    let calls = run_with(&[&reads], false, None, &o);
    assert_eq!(filters(&calls), ["c1:30000 DEL PASS"]);
}

#[test]
fn unusual_reads_where_clean_ones_lie_too_are_not_believed() {
    // the background is 5 mismatches in 1000; the reads of the junction have 100
    let background = split("bg", 200, &[("c2", 20_000, 10_000, '+')]).replace("NM:i:0", "NM:i:50");
    let junction = deletion("v", 4).replace("NM:i:0", "NM:i:500");
    let calls = run(&(background.clone() + &junction));
    assert_eq!(calls.background, 5.0);
    assert_eq!(filters(&calls), ["c1:30000 DEL PASS"]);
    // five clean reads over the first breakpoint make its window a mixed one
    let clean = split("c", 5, &[("c1", 24_000, 8000, '+')]);
    assert!(run(&(background + &junction + &clean)).events.is_empty());
}

#[test]
fn a_somatic_call_is_one_that_the_control_lacks_or_hardly_has() {
    let other = |name, n| {
        split(
            name,
            n,
            &[("c1", 55_000, 5000, '+'), ("c1", 63_000, 5000, '+')],
        )
    };
    let cover = |name, n| split(name, n, &[("c1", 24_000, 15_000, '+')]);
    let tumour = deletion("a", 5) + &other("b", 5);
    // the control has the second deletion, and reads of the reference over the first
    let control = other("n", 5) + &cover("ref", 6);
    let calls = run_with(&[&tumour, &control], true, None, &Options::default());
    let all = vcf(&calls, false);
    assert_eq!(all.len(), 2);
    assert_eq!(all[0].len(), 11);
    assert_eq!(all[0][10], "./.:0:0,0,0:6:0");
    assert!(all[1][10].starts_with("0/1:1.00:"));
    let somatic = output::vcf(&calls, &["tumour".into()], true, true);
    let records: Vec<&str> = somatic.lines().filter(|l| !l.starts_with('#')).collect();
    assert_eq!(records.len(), 1);
    assert!(records[0].starts_with("c1\t30000\tseverus_DEL0\t"));
    assert_eq!(records[0].split('\t').count(), 10);
    // one read among 151 is under --tin-ratio, two among 22 are not
    for (support, cover_reads, somatic) in [(1, 150, 1), (2, 20, 0)] {
        let control = deletion("x", support) + &cover("ref", cover_reads);
        let calls = run_with(
            &[&deletion("a", 5), &control],
            true,
            None,
            &Options::default(),
        );
        assert_eq!(vcf(&calls, true).len(), somatic, "{support} {cover_reads}");
        assert_eq!(vcf(&calls, false).len(), 1);
    }
}

#[test]
fn a_call_that_the_control_cannot_see_is_dropped() {
    let cover = |n| split("ref", n, &[("c1", 24_000, 15_000, '+')]);
    let run = |n, o: &Options| run_with(&[&deletion("a", 5), &cover(n)], true, None, o);
    let o = Options::default();
    assert_eq!(
        filters(&run(3, &o)),
        ["c1:30000 DEL_LIKE FAIL_LOWCOV_NORMAL"]
    );
    assert_eq!(filters(&run(4, &o)), ["c1:30000 DEL PASS"]);
    let o = Options {
        control_cov_thr: 6,
        ..o
    };
    assert_eq!(
        filters(&run(6, &o)),
        ["c1:30000 DEL_LIKE FAIL_LOWCOV_NORMAL"]
    );
}

#[test]
fn a_call_in_the_panel_of_normals_is_not_somatic() {
    let reads = deletion("a", 5)
        + &split(
            "t",
            5,
            &[("c1", 55_000, 5000, '+'), ("c2", 40_000, 5000, '+')],
        );
    let panel = "# a deletion near ours, and a translocation written the other way round\n\
                 c1,30040,c1,33030,0,0,DEL,0.5\n\
                 c2,40010,c1,60020,0,0,BND\n\
                 chrZ,1,chrZ,2,0,0,DEL,0.1\n";
    let calls = run_with(&[&reads], false, Some(panel), &Options::default());
    assert_eq!(vcf(&calls, false).len(), 3);
    assert!(vcf(&calls, true).is_empty());
    let far = "c1,40000,c1,43000,0,0,DEL,0.5\n";
    let calls = run_with(&[&reads], false, Some(far), &Options::default());
    assert_eq!(vcf(&calls, true).len(), 3);
    // the panel does not make somatic what the control has: only the translocation stays
    let control = deletion("n", 5)
        + &split("ref", 5, &[("c1", 55_000, 10_000, '+')])
        + &split("two", 5, &[("c2", 35_000, 10_000, '+')]);
    let calls = run_with(&[&reads, &control], true, Some(far), &Options::default());
    assert_eq!(vcf(&calls, false).len(), 3);
    let somatic: Vec<String> = vcf(&calls, true).iter().map(|r| r[2].clone()).collect();
    assert_eq!(somatic.len(), 2);
    assert!(somatic.iter().all(|id| id.contains("BND")), "{somatic:?}");
}

#[test]
fn a_panel_line_that_cannot_be_read_is_named() {
    let dir = Folder::new("panel");
    let targets = vec![("c1".to_string(), 100_000)];
    for (text, said) in [
        ("c1,1,c1,2\n", "line 1: it has 4 comma-separated values"),
        (
            "\nc1,one,c1,2,0,0,DEL\n",
            "line 2: \"one\" is not a whole number",
        ),
        ("c1,1,c1,99999999999,0,0,DEL\n", "line 1: \"99999999999\""),
    ] {
        let path = dir.put("p.csv", text);
        let error = panel::read(&path, &targets).unwrap_err();
        assert!(error.starts_with(&path) && error.contains(said), "{error}");
    }
}

#[test]
fn haplotype_tags_are_written_and_split_the_share() {
    let reads = whole("v", 4, "c1", 25_000, "5000M3000D5000M", "*")
        .replace("NM:i:0", "NM:i:3000\tHP:i:1")
        + &split(
            "u",
            1,
            &[("c1", 25_000, 5000, '+'), ("c1", 33_000, 5000, '+')],
        )
        + &whole("ref", 4, "c1", 24_000, "15000M", "*").replace("NM:i:0", "NM:i:0\tHP:i:2");
    let v = vcf(&run(&reads), false);
    assert!(v[0][7].ends_with(";HP=1|1"), "{}", v[0][7]);
    // the read without a haplotype joins the haplotype that has four
    assert_eq!(v[0][9], "0/1:0.56:0.00,1.00,0.00:4:5");
}

#[test]
fn overlapping_deletions_of_one_length_are_one() {
    let shifted = split(
        "w",
        3,
        &[("c1", 25_080, 5000, '+'), ("c1", 33_080, 5000, '+')],
    );
    let calls = run(&(deletion("v", 4) + &shifted));
    let v = vcf(&calls, false);
    assert_eq!(v.len(), 1);
    assert_eq!(v[0][1], "30000");
    assert!(v[0][7].starts_with("IMPRECISE;SVTYPE=DEL"));
    assert!(v[0][9].ends_with(":7"));
    assert!(filters(&calls).contains(&"c1:30080 DEL_LIKE FAIL_IMPREC_DEL".to_string()));
}

#[test]
fn a_copy_from_elsewhere_is_one_insertion_and_not_two_breakends() {
    let inserted = sim::genome(1000, 9);
    let reads = insertion("i", 3, 30_000, &inserted)
        + &split(
            "s",
            3,
            &[
                ("c1", 25_000, 5000, '+'),
                ("c2", 50_000, 1000, '+'),
                ("c1", 30_000, 5000, '+'),
            ],
        );
    let calls = run(&reads);
    let v = vcf(&calls, false);
    assert_eq!(v.len(), 1, "{:?}", filters(&calls));
    assert!(v[0][7].contains("SVTYPE=INS;SVLEN=1000;ALIGNED_POS=c2:50001-51000;"));
    assert!(v[0][9].ends_with(":6"));
    let long = filters(&calls);
    assert_eq!(long.iter().filter(|f| f.ends_with("FAIL_LONG")).count(), 2);
}

#[test]
fn reads_that_show_a_duplication_as_an_insertion_support_the_duplication() {
    let copy = sim::genome(1000, 9);
    let reads = insertion("i", 3, 30_000, &copy)
        + &split(
            "d",
            3,
            &[("c1", 26_000, 5000, '+'), ("c1", 30_000, 5000, '+')],
        );
    let calls = run(&reads);
    let v = vcf(&calls, false);
    assert_eq!(v.len(), 1, "{:?}", filters(&calls));
    assert!(v[0][7].contains("SVTYPE=DUP;SVLEN=1000;END=31000"));
    assert!(v[0][9].ends_with(":6"));
    assert!(filters(&calls).contains(&"c1:30000 INS FAIL_LONG".to_string()));
}

#[test]
fn a_long_deletion_with_breakpoints_inside_needs_the_depth_to_drop() {
    let long = split(
        "v",
        4,
        &[("c1", 25_000, 5000, '+'), ("c1", 50_000, 5000, '+')],
    );
    let small = whole("s", 3, "c1", 34_000, "4000M200D4000M", "*");
    // reads of one length over everything: nothing is gone between the ends
    let even = split("ref", 10, &[("c1", 24_000, 32_000, '+')]);
    let said = filters(&run(&(long.clone() + &small + &even)));
    assert!(said.contains(&"c1:30000 BND PASS".to_string()), "{said:?}");
    let sides = split("l", 10, &[("c1", 24_000, 6000, '+')])
        + &split("r", 10, &[("c1", 50_000, 6000, '+')]);
    let said = filters(&run(&(long.clone() + &small + &sides)));
    assert!(said.contains(&"c1:30000 DEL PASS".to_string()), "{said:?}");
    // and with nothing inside, the ends are enough
    let said = filters(&run(&(long + &even)));
    assert_eq!(said, ["c1:30000 DEL PASS"]);
}

#[test]
fn the_order_of_the_records_and_the_format_of_the_file_change_nothing() {
    let reads = deletion("v", 5)
        + &insertion("i", 4, 60_000, &sim::genome(200, 9))
        + &split(
            "t",
            4,
            &[("c1", 75_000, 5000, '+'), ("c2", 40_000, 5000, '+')],
        );
    let backwards: String = reads.lines().rev().map(|l| format!("{l}\n")).collect();
    let dir = Folder::new("order");
    let parsed = sam::parse(&format!("{HEADER}{reads}")).unwrap();
    let paths = [
        dir.put("a.sam", format!("{HEADER}{reads}")),
        dir.put("b.sam", format!("{HEADER}{backwards}")),
        dir.put("c.bam", bam::testing::bam(&parsed.targets, &parsed.records)),
    ];
    let written: Vec<String> = paths
        .iter()
        .map(|p| {
            let calls = call(std::slice::from_ref(p), false, None, &Options::default()).unwrap();
            let all = output::vcf(&calls, &["x".into()], false, true);
            all + &output::table(&calls, &["x".into()], false)
        })
        .collect();
    assert_eq!(written[0].matches("\tPASS\t").count(), 7);
    assert_eq!(written[0], written[1]);
    assert_eq!(written[0], written[2]);
}

#[test]
fn a_record_that_is_there_twice_counts_once() {
    // a file joined to itself, or reads that are in two FASTQ files that were both mapped
    let reads = deletion("v", 6) + &split("ref", 6, &[("c1", 24_000, 15_000, '+')]);
    let once = run(&reads);
    let twice = run(&format!("{reads}{reads}"));
    assert_eq!(vcf(&twice, false), vcf(&once, false));
    assert_eq!(filters(&twice), filters(&once));
    assert_eq!((once.twice, twice.twice), (0, 18));
    // a record beside its own copy is not a duplication of itself
    let plain = whole("a", 8, "c1", 30_000, "10000M", "*");
    assert!(run(&format!("{plain}{plain}")).events.is_empty());
}

#[test]
fn insertions_in_records_without_bases_are_left_out_and_counted() {
    let calls = run(&whole("a", 6, "c1", 25_000, "5000M300I5000M", "*"));
    assert!(calls.events.is_empty());
    assert_eq!(calls.no_bases, 6);
}

/// The lines with `HP:i:` of the haplotype on those that are not supplementary.
fn haplotype(reads: String, of: u8) -> String {
    let tagged = |l: &str| match l.split('\t').nth(1).unwrap().parse::<u16>().unwrap() & 2048 {
        0 => format!("{l}\tHP:i:{of}\n"),
        _ => format!("{l}\n"),
    };
    reads.lines().map(tagged).collect()
}

#[test]
fn the_depth_that_types_a_duplication_is_that_of_the_haplotype_its_reads_are_counted_on() {
    // one read more, sequenced from the other strand, is folded into the entry of the eight: it must not decide the type
    let types = |extra| {
        let junction = |name, n, parts: &[Part]| haplotype(split(name, n, parts), 1);
        let reads = junction(
            "r",
            8,
            &[("c1", 25_000, 6000, '-'), ("c1", 44_000, 6000, '-')],
        ) + &junction(
            "d",
            extra,
            &[("c1", 44_000, 6000, '+'), ("c1", 25_000, 6000, '+')],
        ) + &whole("u", 10, "c1", 28_000, "20000M", "*")
            // another junction inside, so that the depth is asked
            + &haplotype(whole("s", 4, "c1", 36_000, "4000M100D4000M", "*"), 2);
        let all = vcf(&run(&reads), false);
        let long = all
            .iter()
            .filter(|v| v[2].starts_with("severus_BND") || v[4] == "<DUP>");
        long.map(|v| v[4].clone()).collect::<Vec<_>>()
    };
    assert_eq!(types(1), types(0));
}
