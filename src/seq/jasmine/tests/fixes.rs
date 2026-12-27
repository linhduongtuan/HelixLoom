//! One test for each thing that is done otherwise than Jasmine does it, where Jasmine is wrong.

use super::super::similar::edit_similar;
use super::*;

#[test]
fn edit_distance_gives_a_similarity_so_that_equal_insertions_merge() {
    assert!(edit_similar(b"ACGTACGT", b"acgtacgt", 1.0).unwrap());
    // one change in ten letters is a similarity of 0.9
    assert!(edit_similar(b"AAAAAAAAAA", b"AAAACAAAAA", 0.9).unwrap());
    assert!(!edit_similar(b"AAAAAAAAAA", b"AAAACAAAAA", 0.91).unwrap());

    let seq = String::from_utf8(genome(200, 1)).unwrap();
    let other = String::from_utf8(genome(200, 2)).unwrap();
    let s = with(|s| {
        s.use_edit_dist = true;
        s.min_seq_id = 0.9;
    });
    let same: [&[String]; 2] = [&[insertion(1000, "a", &seq)], &[insertion(1000, "b", &seq)]];
    assert_eq!(vectors(&same, &s), ["11"]);
    let unlike: [&[String]; 2] = [
        &[insertion(1000, "a", &seq)],
        &[insertion(1000, "b", &other)],
    ];
    assert_eq!(vectors(&unlike, &s), ["10", "01"]);
}

#[test]
fn clique_merging_judges_each_pair_by_its_own_two_distances() {
    let near = |pos, id| marked(pos, id, 100, "JASMINE_DIST=500");
    let files: [&[String]; 3] = [
        &[near(1000, "a")],
        &[near(1400, "b")],
        // a record of the same group that reaches nothing: Jasmine may take its distance for the pair's
        &[marked(90_000, "c", 100, "JASMINE_DIST=0")],
    ];
    assert_eq!(vectors(&files, &with(|s| s.clique = true)), ["110", "001"]);
}

#[test]
fn an_input_merged_before_takes_as_many_places_as_its_vector_is_long() {
    let earlier = [
        marked(1000, "a", 100, "SUPP_VEC=101;SUPP=2;IDLIST=p,q"),
        marked(90_000, "b", 100, "SUPP_VEC=010;SUPP=1;IDLIST=r"),
    ];
    let new = [del(50_000, "c", 100), del(90_000, "d", 100)];
    let out = run(&[&earlier, &new], &Settings::default());
    let extended: Vec<(&str, &str, &str)> = out
        .iter()
        .map(|r| {
            (
                info(r, "SUPP_VEC"),
                info(r, "SUPP_VEC_EXT"),
                info(r, "SUPP_EXT"),
            )
        })
        .collect();
    assert_eq!(
        extended,
        [
            ("10", "1010", "2"),
            ("01", "0001", "1"),
            ("11", "0101", "2")
        ]
    );
    assert_eq!(info(&out[2], "IDLIST_EXT"), "r,d");
}

#[test]
fn variances_of_large_positions_do_not_overflow() {
    // from 13 records near 250 million on, Jasmine's square of the sum no longer fits in 64 bits
    let records: Vec<[String; 1]> = (0..14)
        .map(|i| [del(250_000_000 + 2 * (i % 2), "a", 100)])
        .collect();
    let files: Vec<&[String]> = records.iter().map(|r| &r[..]).collect();
    let out = run(&files, &Settings::default());
    assert_eq!(out.len(), 1);
    assert_eq!(info(&out[0], "STARTVARIANCE"), "1.000000");
    assert_eq!(info(&out[0], "ENDVARIANCE"), "1.000000");
    assert_eq!(info(&out[0], "AVG_START"), "250000001.000000");
}

#[test]
fn the_average_length_of_an_earlier_merge_counts_without_its_sign() {
    let earlier = marked(1000, "a", 500, "AVG_LEN=-500.000000");
    let files: [&[String]; 2] = [&[earlier], &[del(1000, "b", 500)]];
    assert_eq!(vectors(&files, &Settings::default()), ["11"]);
}

#[test]
fn the_calls_of_a_record_with_supp_and_no_varcalls_are_its_supp() {
    let files: [&[String]; 2] = [&[del(1000, "a", 100)], &[marked(1000, "b", 100, "SUPP=3")]];
    let out = run(&files, &with(|s| s.allow_intrasample = true));
    assert_eq!(info(&out[0], "VARCALLS"), "4");
    assert_eq!(info(&out[0], "SUPP_EXT"), "4");
}

#[test]
fn a_symbolic_variant_with_neither_length_nor_end_is_refused_with_its_line() {
    for kind in ["DEL", "DUP", "INV"] {
        let bare = record(
            "chr1",
            10,
            "a",
            &format!("<{kind}>"),
            &format!("SVTYPE={kind}"),
        );
        let said = merge(&inputs(&[&[del(1, "x", 5), bare]]), &Settings::default()).unwrap_err();
        assert_eq!(
            said,
            format!("0.vcf, line 7: a {kind} with no sequence needs SVLEN or END")
        );
    }
}

#[test]
fn inversions_need_no_overlap_unless_one_is_asked_for() {
    let inversion = |pos: i64, id| {
        let info = format!("SVTYPE=INV;SVLEN=40;END={}", pos + 40);
        record("chr1", pos, id, "<INV>", &info)
    };
    let files: [&[String]; 2] = [&[inversion(1000, "a")], &[inversion(1060, "b")]];
    assert_eq!(vectors(&files, &Settings::default()), ["11"]);
    assert_eq!(
        vectors(&files, &with(|s| s.min_overlap = 0.1)),
        ["10", "01"]
    );

    // 80 of 100 bases are shared
    let files: [&[String]; 2] = [&[del(1000, "a", 100)], &[del(1020, "b", 100)]];
    assert_eq!(vectors(&files, &with(|s| s.min_overlap = 0.8)), ["11"]);
    assert_eq!(
        vectors(&files, &with(|s| s.min_overlap = 0.81)),
        ["10", "01"]
    );
}

#[test]
fn records_at_one_point_are_still_tested_for_their_sequences() {
    let seq = |seed| String::from_utf8(genome(150, seed)).unwrap();
    let files: [&[String]; 2] = [
        &[insertion(1000, "a", &seq(1))],
        &[insertion(1000, "b", &seq(2))],
    ];
    assert_eq!(vectors(&files, &Settings::default()), ["11"]);
    assert_eq!(vectors(&files, &with(|s| s.min_seq_id = 0.5)), ["10", "01"]);
    let lenient = [
        marked_insertion(&seq(1), "a"),
        marked_insertion(&seq(2), "b"),
    ];
    // JASMINE_ID on both records takes the place of --min-seq-id
    let files: [&[String]; 2] = [&lenient[..1], &lenient[1..]];
    assert_eq!(vectors(&files, &with(|s| s.min_seq_id = 0.5)), ["11"]);
}

fn marked_insertion(seq: &str, id: &str) -> String {
    format!("{};JASMINE_ID=0", insertion(1000, id, seq))
}

#[test]
fn a_consensus_made_of_bases_is_the_sequence_of_an_insertion() {
    let with_consensus = |id, consensus: &str| {
        let info = format!("SVTYPE=INS;SVLEN=100;CONSENSUS={consensus}");
        record("chr1", 1000, id, "<INS>", &info)
    };
    let seq = |seed| String::from_utf8(genome(100, seed)).unwrap();
    let s = with(|s| s.min_seq_id = 0.8);
    let unlike: [&[String]; 2] = [
        &[with_consensus("a", &seq(1))],
        &[with_consensus("b", &seq(2))],
    ];
    assert_eq!(vectors(&unlike, &s), ["10", "01"]);
    // one that is no sequence says nothing
    let no_sequence: [&[String]; 2] = [
        &[with_consensus("a", &seq(1))],
        &[with_consensus("b", "none-called")],
    ];
    assert_eq!(vectors(&no_sequence, &s), ["11"]);
}

#[test]
fn a_translocation_in_brackets_keeps_its_other_chromosome_and_end() {
    let tra = |id, alt: &str| record("chr1", 1000, id, alt, "SVTYPE=TRA");
    let files: [&[String]; 3] = [
        &[tra("a", "N[chr2:5000[")],
        &[tra("b", "N[chr3:5000[")],
        &[tra("c", "N[chr2:5010[")],
    ];
    let out = run(&files, &Settings::default());
    let sets: Vec<(&str, &str)> = out
        .iter()
        .map(|r| (info(r, "SUPP_VEC"), info(r, "CHR2")))
        .collect();
    assert_eq!(sets, [("010", "chr3"), ("101", "chr2")]);
    assert_eq!(
        (out[1][4].as_str(), info(&out[1], "END")),
        ("<TRA>", "5000")
    );
    // far apart on the other chromosome, they are two
    let files: [&[String]; 2] = [&[tra("a", "N[chr2:5000[")], &[tra("b", "N[chr2:9000[")]];
    assert_eq!(vectors(&files, &Settings::default()), ["10", "01"]);
}

#[test]
fn brackets_without_a_type_are_a_breakend_and_not_an_insertion() {
    let bare = record("chr1", 1000, "a", "N[chr2:5000[", "DP=3");
    let out = run(&[&[bare]], &Settings::default());
    assert_eq!(out[0][4], "N[chr2:5000[");
    assert_eq!(
        (info(&out[0], "END"), info(&out[0], "SVLEN")),
        ("5000", "0")
    );
}

#[test]
fn an_imprecise_flag_is_seen_wherever_it_stands() {
    let flags = |a: &str, b: &str| {
        let files: [&[String]; 2] = [&[marked(1000, "a", 100, a)], &[marked(1000, "b", 100, b)]];
        let out = run(&files, &Settings::default());
        let said: Vec<&str> = ["PRECISE", "IMPRECISE"]
            .into_iter()
            .filter(|f| out[0][7].split(';').any(|t| t == *f))
            .collect();
        said.join(",")
    };
    assert_eq!(flags("IMPRECISE", "DP=1"), "PRECISE");
    assert_eq!(flags("IMPRECISE", "IMPRECISE"), "IMPRECISE");
}

/// A deletion as `helixloom severus` writes it: a length without a sign, and the strands.
fn unsigned(pos: i64, id: &str, length: i64) -> String {
    let info = format!("SVTYPE=DEL;SVLEN={length};END={};STRANDS=+-", pos + length);
    record("chr1", pos, id, "<DEL>", &info)
}

#[test]
fn lengths_written_with_and_without_a_sign_are_averaged_as_lengths() {
    let (signed, other) = (
        marked(1000, "a", 500, "STRANDS=+-"),
        unsigned(1000, "b", 520),
    );
    let average = |first: &String, second: &String| {
        let files: [&[String]; 2] = [std::slice::from_ref(first), std::slice::from_ref(second)];
        info(&run(&files, &Settings::default())[0], "AVG_LEN").to_string()
    };
    assert_eq!(average(&signed, &other), "-510.000000");
    // the sign of the line that is written
    assert_eq!(average(&other, &signed), "510.000000");
}

#[test]
fn with_types_ignored_the_end_of_a_line_is_still_that_of_its_own_type() {
    let files: [&[String]; 1] = [&[unsigned(1000, "a", 500)]];
    let out = run(&files, &with(|s| s.ignore_type = true));
    assert_eq!(info(&out[0], "SVTYPE"), "???");
    assert_eq!(info(&out[0], "END"), "1500");
}

/// The genotype column written for the one record of one input with one sample.
fn genotype_of(line: String, s: &Settings) -> (Vec<String>, String) {
    let head = HEAD.replace("INFO\n", "INFO\tFORMAT\ts1\n");
    let files = [Input {
        name: "a.vcf".into(),
        text: format!("{head}{line}\tGT\t0/1\n"),
    }];
    let out = columns(&merge(&files, s).unwrap().0).remove(0);
    let column = out[9].clone();
    (out, column)
}

#[test]
fn the_original_type_of_a_genotype_is_the_one_the_file_had() {
    let info_of = "SVTYPE=CNV;SVLEN=300;END=1300;STRANDS=-+";
    let line = record("chr1", 1000, "a", "<CNV>", info_of);
    let s = with(|s| {
        s.normalize_type = true;
        s.genotypes = true;
    });
    let (out, column) = genotype_of(line, &s);
    assert_eq!(info(&out, "SVTYPE"), "DUP");
    assert_eq!(column, "0/1:.:CNV:0:.");
}

#[test]
fn a_type_with_colons_does_not_split_a_genotype_column() {
    let line = record("chr1", 1000, "a", "<INS:ME:ALU>", "SVLEN=300");
    let (_, column) = genotype_of(line, &with(|s| s.genotypes = true));
    assert_eq!(column, "0/1:.:INS_ME_ALU:0:.");
}

#[test]
fn the_average_length_has_the_sign_of_the_length_that_is_written() {
    let signs = |line: String| {
        let out = run(&[&[line]], &Settings::default());
        (
            info(&out[0], "SVLEN").to_string(),
            info(&out[0], "AVG_LEN").to_string(),
        )
    };
    // a deletion spelled out, its length written without a sign
    let del = "chr1\t1000\ta\tACGTACGTAC\tA\t.\t.\tSVTYPE=DEL;SVLEN=9".to_string();
    // a duplication spelled out, with no SVLEN
    let dup = "chr1\t1000\ta\tA\tAACGTACGT\t.\t.\tSVTYPE=DUP".to_string();
    assert_eq!(
        (signs(del), signs(dup)),
        (
            ("-9".into(), "-9.000000".into()),
            ("8".into(), "9.000000".into())
        )
    );
}

#[test]
fn a_deletion_whose_written_length_became_nought_keeps_a_negative_average() {
    let info_of =
        "SVTYPE=DEL;SVLEN=-50;END=1050;SEQ=ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTAC";
    let line = format!("chr1\t1000\ta\tN\tN\t.\t.\t{info_of}");
    let out = run(&[&[line]], &Settings::default());
    // Jasmine's rule makes SVLEN from REF and ALT, which here say nothing
    assert_eq!(info(&out[0], "SVLEN"), "0");
    assert_eq!(info(&out[0], "AVG_LEN"), "-50.000000");
}

#[test]
fn a_breakend_without_a_type_is_not_an_insertion() {
    let line = record("chr1", 1000, "a", "N[chr2:5000[", "DP=3");
    let (_, column) = genotype_of(line, &with(|s| s.genotypes = true));
    assert_eq!(column, "0/1:.:BND:0:.");
}
