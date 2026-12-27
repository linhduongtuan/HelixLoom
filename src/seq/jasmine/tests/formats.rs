//! The records of several callers, genotypes, and lines that are not as they should be.

use super::super::entry::Entry;
use super::*;

#[test]
fn breakend_strands_are_read_from_the_brackets_as_jasmine_reads_them() {
    for (alt, strands) in [
        ("[chr2:5[N", "+-"),
        ("]chr2:5]N", "--"),
        ("N[chr2:5[", "++"),
        ("N]chr2:5]", "-+"),
        ("N.", ""),
    ] {
        let line = record("chr1", 10, "a", alt, "SVTYPE=BND");
        let entry = Entry::parse(&line, &Settings::default()).unwrap();
        assert_eq!(entry.strands(), strands, "{alt}");
        assert_eq!(entry.kind(), "TRA");
    }
}

#[test]
fn breakends_written_from_either_chromosome_are_one_point() {
    let one = record("chr1", 30_000, "a", "N[chr2:5000[", "SVTYPE=BND;STRANDS=++");
    let other = record("chr2", 5010, "b", "N[chr1:30004[", "SVTYPE=BND;STRANDS=++");
    let out = run(&[&[one], &[other]], &Settings::default());
    assert_eq!(out.len(), 1);
    assert_eq!(info(&out[0], "SUPP_VEC"), "11");
    // the ends of the second are turned round before they are averaged with the first's
    assert_eq!(info(&out[0], "AVG_START"), "30002.000000");
    assert_eq!(info(&out[0], "AVG_END"), "5005.000000");
}

/// The records `helixloom severus` writes (a deletion, an insertion without END or STRANDS, the two sides of a translocation and of
/// an inversion-like break on one chromosome, without END), moved by `shift`.
fn severus(shift: i64, seq: &str) -> Vec<String> {
    let at = |pos: i64| pos + shift;
    let breakend = |chrom: &str, pos: i64, id: &str, mate: String, strands: &str| {
        let info = format!("PRECISE;SVTYPE=BND;MATE_ID={id}m;STRANDS={strands};MAPQ=60");
        record(chrom, pos, id, &format!("N]{mate}]"), &info)
    };
    let deletion = format!(
        "PRECISE;SVTYPE=DEL;SVLEN=500;END={};STRANDS=+-;MAPQ=60",
        at(10_500)
    );
    vec![
        record("chr1", at(10_000), "DEL0", "<DEL>", &deletion),
        record(
            "chr1",
            at(20_000),
            "INS0",
            &format!("N{seq}"),
            "PRECISE;SVTYPE=INS;SVLEN=120;MAPQ=60",
        ),
        breakend(
            "chr1",
            at(30_000),
            "BND0_1",
            format!("chr2:{}", at(5000)),
            "++",
        ),
        breakend(
            "chr2",
            at(5000),
            "BND0_2",
            format!("chr1:{}", at(30_000)),
            "++",
        ),
        breakend(
            "chr3",
            at(40_000),
            "BND1_1",
            format!("chr3:{}", at(90_000)),
            "--",
        ),
        breakend(
            "chr3",
            at(90_000),
            "BND1_2",
            format!("chr3:{}", at(40_000)),
            "--",
        ),
    ]
}

#[test]
fn the_records_of_two_samples_called_by_severus_merge_side_by_side() {
    let seq = String::from_utf8(genome(120, 9)).unwrap();
    let out = run(
        &[&severus(0, &seq), &severus(7, &seq)],
        &Settings::default(),
    );
    assert_eq!(out.len(), 6);
    assert!(out.iter().all(|r| info(r, "SUPP_VEC") == "11"), "{out:?}");
    // a deletion's length keeps the sign its caller gave it, and its end agrees with it
    let found = |id: &str| out.iter().find(|r| r[2] == format!("0_{id}")).unwrap();
    assert_eq!(info(found("DEL0"), "SVLEN"), "500");
    assert_eq!(info(found("DEL0"), "END"), "10500");
    assert_eq!(info(found("INS0"), "SVLEN"), "120");
    assert_eq!(info(found("INS0"), "END"), "20000");
    // each side of a break is averaged with its own end first, whichever side of the other sample it was matched with
    for (id, start, end) in [
        ("BND0_1", 30_000, 5000),
        ("BND0_2", 5000, 30_000),
        ("BND1_1", 40_000, 90_000),
        ("BND1_2", 90_000, 40_000),
    ] {
        let record = found(id);
        let halfway = |pos: i64| format!("{pos}.500000");
        assert_eq!(info(record, "AVG_START"), halfway(start + 3), "{id}");
        assert_eq!(info(record, "AVG_END"), halfway(end + 3), "{id}");
    }
}

#[test]
fn a_breakend_matched_with_the_other_side_on_one_chromosome_is_turned_round() {
    let side = |pos: i64, mate: i64, id| {
        let alt = format!("N]chr1:{mate}]");
        record("chr1", pos, id, &alt, "SVTYPE=BND;STRANDS=++")
    };
    let out = run(
        &[&[side(40_000, 90_000, "a")], &[side(90_010, 40_010, "b")]],
        &Settings::default(),
    );
    assert_eq!(out.len(), 1);
    assert_eq!(info(&out[0], "AVG_START"), "40005.000000");
    assert_eq!(info(&out[0], "AVG_END"), "90005.000000");
}

#[test]
fn deletions_and_insertions_of_severus_and_sniffles_like_callers_merge() {
    let seq = String::from_utf8(genome(120, 9)).unwrap();
    let sniffles = [
        record(
            "chr1",
            10_020,
            "Sniffles2.DEL.1",
            "<DEL>",
            "PRECISE;SVTYPE=DEL;SVLEN=-490;END=10510",
        ),
        record(
            "chr1",
            20_010,
            "Sniffles2.INS.1",
            "<INS>",
            "IMPRECISE;SVTYPE=INS;SVLEN=118;END=20010",
        ),
    ];
    let files: [&[String]; 2] = [&severus(0, &seq)[..2], &sniffles];
    // neither writes STRANDS on an insertion, so those merge; Sniffles writes none on a deletion either, but Severus does
    assert_eq!(vectors(&files, &Settings::default()), ["10", "01", "11"]);
    let s = with(|s| {
        s.ignore_strand = true;
        s.min_seq_id = 0.9;
    });
    assert_eq!(vectors(&files, &s), ["11", "11"]);
}

#[test]
fn chromosome_names_are_brought_to_one() {
    let short = record("1", 1000, "b", "<DEL>", "SVTYPE=DEL;SVLEN=-100;END=1100");
    let files: [&[String]; 2] = [&[del(1000, "a", 100)], &[short]];
    assert_eq!(vectors(&files, &Settings::default()), ["10", "01"]);
    let s = with(|s| {
        s.names.insert("chr1".into(), "1".into());
    });
    let out = run(&files, &s);
    assert_eq!((out.len(), out[0][0].as_str()), (1, "1"));
}

/// Three inputs with one sample each: the first two have one deletion, the third another.
fn three_samples() -> [Input; 3] {
    let sample = |record: String, columns: &str, name: &str| {
        let head = HEAD.replace("INFO\n", &format!("INFO\tFORMAT\t{name}\n"));
        let format = "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"q\">\n##ALT";
        Input {
            name: format!("{name}.vcf"),
            text: format!("{}{record}\t{columns}\n", head.replace("##ALT", format)),
        }
    };
    let named = marked(1000, "b", 100, "RNAMES=1,2,3,4,5,6,7,8,9,10");
    [
        sample(
            marked(1000, "a", 100, "RE=4"),
            "GT:GQ:DR:DV\t0/1:9:3:4",
            "s1",
        ),
        sample(named, "GT\t1/1", "s2"),
        sample(del(50_000, "c", 100), "GT\t0/1", "s3"),
    ]
}

#[test]
fn specific_calls_are_marked_and_declared() {
    let vcf = merge(&three_samples(), &with(|s| s.mark_specific = true))
        .unwrap()
        .0;
    let ids: Vec<&str> = vcf
        .lines()
        .filter_map(|l| l.strip_prefix("##INFO=<ID="))
        .collect();
    // IS_SPECIFIC is declared before the lines of the merge
    assert!(ids[1].starts_with("IS_SPECIFIC,") && ids[2].starts_with("SUPP_VEC,"));
    // one record with enough reads makes the set specific
    let out = columns(&vcf);
    assert_eq!(info(&out[0], "IS_SPECIFIC"), "1");
    assert_eq!(info(&out[1], "IS_SPECIFIC"), "0");

    // deletions of 100 bases are too short when more is asked for
    let long = with(|s| {
        s.mark_specific = true;
        s.spec_len = 101;
    });
    let out = columns(&merge(&three_samples(), &long).unwrap().0);
    assert_eq!(info(&out[0], "IS_SPECIFIC"), "0");
}

#[test]
fn genotypes_are_given_a_column_for_every_sample_of_every_input() {
    let files = three_samples();
    let s = with(|s| {
        s.mark_specific = true;
        s.genotypes = true;
    });
    let vcf = merge(&files, &s).unwrap().0;
    let names = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t0_s1\t1_s2\t2_s3";
    assert!(vcf.lines().any(|l| l == names));
    let formats: Vec<&str> = vcf
        .lines()
        .filter_map(|l| l.strip_prefix("##FORMAT=<ID="))
        .map(|l| &l[..2])
        .collect();
    assert_eq!(formats, ["GT", "IS", "OT", "DV", "DR"]);

    let out = columns(&vcf);
    let absent = "./.:NA:NA:NA:NA";
    assert_eq!(
        out[0][8..],
        ["GT:IS:OT:DV:DR", "0/1:0:DEL:4:3", "1/1:1:DEL:10:.", absent]
    );
    assert_eq!(out[1][9..], [absent, absent, "0/1:0:DEL:0:."]);

    let zero = with(|s| {
        s.genotypes = true;
        s.default_zero_genotype = true;
    });
    let out = columns(&merge(&files, &zero).unwrap().0);
    assert_eq!(out[1][9], "0|0:NA:NA:NA:NA");
    assert_eq!(out[1][11], "0/1:.:DEL:0:.");
}

#[test]
fn genotypes_of_inputs_without_samples_add_no_column() {
    let (vcf, said) = merge(
        &inputs(&[&[del(1000, "a", 100)]]),
        &with(|s| s.genotypes = true),
    )
    .unwrap();
    assert_eq!(columns(&vcf)[0].len(), 8);
    assert!(vcf.contains("\tFILTER\tINFO\n"));
    assert!(said
        .iter()
        .any(|l| l.starts_with("No input has a sample column")));
}

#[test]
fn a_line_that_is_no_record_is_named_with_its_file_and_line() {
    let fault = |line: &str| {
        let files = inputs(&[&[del(1, "x", 5)], &[line.to_string()]]);
        merge(&files, &Settings::default()).unwrap_err()
    };
    assert!(
        fault("chr1\t5\ta\tN\t<DEL>").starts_with("1.vcf, line 6: a record has at least 8 columns")
    );
    assert!(fault(&record("chr1", 5, "a", "<DEL>", "END=x")).contains("END is not a whole number"));
    assert!(fault("chr1\t99999999999999999999\ta\tN\t<DEL>\t.\t.\tEND=5").contains("POS is not"));
    assert!(fault(&record("chr1", 5, "a", "<DEL>", "SVTYPE=DEL;SVLEN=1e300")).contains("SVLEN"));
    assert!(fault(&record("chr1", 5, "a", "N[chr2[", "SVTYPE=BND")).contains("chromosome:position"));
    let vector = format!("SVTYPE=DEL;SVLEN=5;SUPP_VEC={}", "1".repeat(200_000));
    assert!(fault(&record("chr1", 5, "a", "<DEL>", &vector)).contains("vector of samples"));
}

#[test]
fn odd_but_readable_records_are_merged_without_failing() {
    // letters of several bytes where the shared ends are cut, no ID, an INFO of a dot, no INFO type
    let odd = [
        "chr1\t10\t.\té\tAé\t.\t.\t.".to_string(),
        "chr1\t10\t.\tGé\tGAé\t.\t.\t.\t\t".to_string(),
        "chr1\t-3\t.\t.\t.\t.\t.\tSVLEN=.".to_string(),
    ];
    let out = run(&[&odd], &with(|s| s.min_seq_id = 0.5));
    assert_eq!(out.len(), 3);
    // the dot is not kept in front of what is added
    assert!(out[0][7].starts_with("END=10;SVLEN=1;"), "{}", out[0][7]);
    let empty = merge(&inputs(&[&[], &[]]), &Settings::default()).unwrap().0;
    assert!(columns(&empty).is_empty() && empty.contains("##INFO=<ID=SUPP,Number=1,Type=Integer"));
}
