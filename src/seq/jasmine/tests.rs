use super::*;
use crate::seq::minimap::sim::{genome, Rng};

const HEAD: &str = "##fileformat=VCFv4.2\n##contig=<ID=chr1>\n##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"t\">\n\
##ALT=<ID=DEL,Description=\"d\">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";

fn record(chrom: &str, pos: i64, id: &str, alt: &str, info: &str) -> String {
    format!("{chrom}\t{pos}\t{id}\tN\t{alt}\t60\tPASS\t{info}")
}

fn del(pos: i64, id: &str, length: i64) -> String {
    let info = format!("SVTYPE=DEL;SVLEN=-{length};END={}", pos + length);
    record("chr1", pos, id, "<DEL>", &info)
}

/// A deletion with further INFO.
fn marked(pos: i64, id: &str, length: i64, more: &str) -> String {
    format!("{};{more}", del(pos, id, length))
}

fn insertion(pos: i64, id: &str, seq: &str) -> String {
    let info = format!("SVTYPE=INS;SVLEN={}", seq.len());
    record("chr1", pos, id, &format!("N{seq}"), &info)
}

fn inputs(files: &[&[String]]) -> Vec<Input> {
    files
        .iter()
        .enumerate()
        .map(|(i, records)| Input {
            name: format!("{i}.vcf"),
            text: format!("{HEAD}{}\n", records.join("\n")),
        })
        .collect()
}

fn run(files: &[&[String]], s: &Settings) -> Vec<Vec<String>> {
    columns(&merge(&inputs(files), s).unwrap().0)
}

fn columns(vcf: &str) -> Vec<Vec<String>> {
    vcf.lines()
        .filter(|l| !l.starts_with('#'))
        .map(|l| l.split('\t').map(str::to_string).collect())
        .collect()
}

fn info<'a>(record: &'a [String], key: &str) -> &'a str {
    record[7]
        .split(';')
        .filter_map(|t| t.split_once('='))
        .find(|(k, _)| *k == key)
        .map_or("(none)", |(_, v)| v)
}

/// SUPP_VEC of every record written.
fn vectors(files: &[&[String]], s: &Settings) -> Vec<String> {
    run(files, s)
        .iter()
        .map(|r| info(r, "SUPP_VEC").to_string())
        .collect()
}

fn with(change: impl FnOnce(&mut Settings)) -> Settings {
    let mut s = Settings::default();
    change(&mut s);
    s
}

#[test]
fn two_inputs_with_one_deletion_give_the_first_line_with_jasmines_keys_in_jasmines_order() {
    let out = run(
        &[&[del(1000, "a", 500)], &[del(1010, "b", 520)]],
        &Settings::default(),
    );
    assert_eq!(out.len(), 1);
    assert_eq!(
        out[0][..7],
        ["chr1", "1000", "0_a", "N", "<DEL>", "60", "PASS"]
    );
    assert_eq!(
        out[0][7],
        "SVTYPE=DEL;SVLEN=-500;END=1500;STARTVARIANCE=25.000000;ENDVARIANCE=225.000000;AVG_LEN=-510.000000;\
AVG_START=1005.000000;AVG_END=1515.000000;SUPP_VEC_EXT=11;IDLIST_EXT=a,b;SUPP_EXT=2;SUPP_VEC=11;SUPP=2;SVMETHOD=JASMINE;IDLIST=a,b"
    );
}

#[test]
fn sets_come_in_the_order_of_their_last_records_under_the_header_of_the_first_input() {
    let first = [del(1000, "a", 100), del(90_000, "b", 100)];
    let second = [del(90_000, "c", 100), del(1000, "d", 100)];
    let (vcf, said) = merge(&inputs(&[&first, &second]), &Settings::default()).unwrap();
    let ids: Vec<String> = columns(&vcf).iter().map(|r| r[2].clone()).collect();
    assert_eq!(ids, ["0_b", "0_a"]);
    assert!(said.contains(&"0.vcf has 2 variants.".to_string()));
    assert!(said.contains(&"Number of sets with multiple variants: 2".to_string()));

    let header: Vec<&str> = vcf.lines().filter(|l| l.starts_with('#')).collect();
    assert_eq!(header.len(), 5 + 16);
    assert!(header[2].starts_with("##INFO=<ID=SVTYPE,"));
    assert_eq!(
        header[3],
        "##INFO=<ID=SUPP_VEC,Number=1,Type=String,Description=\"Vector of supporting samples\">"
    );
    assert!(header[5].starts_with("##INFO=<ID=SUPP,Number=1,Type=Integer,"));
    assert!(header[18].starts_with("##INFO=<ID=IMPRECISE,Number=0,Type=Flag,"));
    assert!(header[19].starts_with("##ALT=") && header[20].starts_with("#CHROM"));
}

#[test]
fn the_least_distance_wins_over_a_smaller_most() {
    let files: [&[String]; 2] = [&[del(1000, "a", 100)], &[del(1050, "b", 100)]];
    let capped = with(|s| s.max_dist = Some(10));
    assert_eq!(vectors(&files, &capped), ["11"]);
    let no_least = with(|s| {
        s.max_dist = Some(10);
        s.min_dist = -1;
    });
    assert_eq!(vectors(&files, &no_least), ["10", "01"]);
}

#[test]
fn a_records_reach_is_its_own_its_inputs_a_share_of_its_length_or_one_for_all() {
    // 400 apart, 50 long: the share of the length gives 25, raised to the least of 100
    let files: [&[String]; 2] = [&[del(1000, "a", 50)], &[del(1400, "b", 50)]];
    let apart = ["10", "01"];
    assert_eq!(vectors(&files, &Settings::default()), apart);
    assert_eq!(vectors(&files, &with(|s| s.nonlinear_dist = true)), ["11"]);
    assert_eq!(vectors(&files, &with(|s| s.max_dist_linear = 0.0)), ["11"]);
    assert_eq!(vectors(&files, &with(|s| s.max_dist_linear = 8.0)), ["11"]);
    let per_input = with(|s| s.sample_dists = vec![400, 400]);
    assert_eq!(vectors(&files, &per_input), ["11"]);

    let own: [&[String]; 2] = [
        &[marked(1000, "a", 50, "JASMINE_DIST=400")],
        &[del(1400, "b", 50)],
    ];
    assert_eq!(vectors(&own, &Settings::default()), apart);
    assert_eq!(vectors(&own, &with(|s| s.non_mutual = true)), ["11"]);
}

#[test]
fn a_set_holds_one_record_of_an_input_unless_those_of_one_input_may_be_merged() {
    let first = [del(1000, "a", 100), del(1004, "b", 100)];
    let second = [del(1001, "c", 100)];
    let files: [&[String]; 2] = [&first, &second];
    assert_eq!(vectors(&files, &Settings::default()), ["10", "11"]);

    let out = run(&files, &with(|s| s.allow_intrasample = true));
    assert_eq!(out.len(), 1);
    assert_eq!(info(&out[0], "SUPP"), "2");
    assert_eq!(info(&out[0], "IDLIST"), "a,c");
    assert_eq!(info(&out[0], "INTRASAMPLE_IDLIST"), "a,b.c");
    assert_eq!(info(&out[0], "VARCALLS"), "3");
    assert_eq!(info(&out[0], "ALLVARS_EXT"), "(a,b),(c)");
    // only the first record of each input counts in the extended values
    assert_eq!(info(&out[0], "SUPP_VEC_EXT"), "11");
    assert_eq!(info(&out[0], "IDLIST_EXT"), "a,c");
}

#[test]
fn the_keys_of_every_option_stand_where_jasmine_puts_them() {
    let bare = record("chr1", 1000, "a", "<DEL>", "SVTYPE=DEL;END=1100");
    let s = with(|s| {
        s.allow_intrasample = true;
        s.ignore_strand = true;
    });
    let out = run(&[&[bare]], &s);
    let keys: Vec<&str> = out[0][7]
        .split(';')
        .filter_map(|t| t.split('=').next())
        .collect();
    assert_eq!(
        keys.join(" "),
        "SVTYPE END SVLEN STARTVARIANCE ENDVARIANCE AVG_LEN AVG_START AVG_END VARCALLS ALLVARS_EXT SUPP_VEC_EXT IDLIST_EXT \
SUPP_EXT STRANDS SUPP_VEC SUPP SVMETHOD IDLIST INTRASAMPLE_IDLIST"
    );
}

#[test]
fn end_and_length_are_made_to_agree_with_the_alleles_unless_breakpoints_are_left() {
    let lines = [
        "chr1\t1000\ta\tACGTACGTAC\tA\t.\t.\tSVTYPE=DEL;SVLEN=-50;END=2000".to_string(),
        "chr1\t5000\tb\tN\t<INS>\t.\t.\tSVTYPE=INS;SVLEN=70;END=5070".to_string(),
        "chr1\t9000\tc\tN\t<INV>\t.\t.\tSVTYPE=INV;SVLEN=300;END=9999".to_string(),
    ];
    let said = |s: &Settings| -> Vec<String> {
        run(&[&lines], s)
            .iter()
            .map(|r| format!("{} {}", info(r, "SVLEN"), info(r, "END")))
            .collect()
    };
    assert_eq!(
        said(&Settings::default()),
        ["-9 1009", "70 5000", "300 9300"]
    );
    let left = with(|s| s.leave_breakpoints = true);
    assert_eq!(said(&left), ["-50 2000", "70 5070", "300 9999"]);
}

#[test]
fn centroid_and_clique_merging_cut_a_chain_that_single_links_join() {
    let files: [&[String]; 4] = [
        &[del(1000, "a", 100)],
        &[del(1095, "b", 100)],
        &[del(1190, "c", 100)],
        &[del(1285, "d", 100)],
    ];
    assert_eq!(vectors(&files, &Settings::default()), ["1111"]);
    let clique = run(&files, &with(|s| s.clique = true));
    assert!(clique.len() == 2 && clique.iter().all(|r| info(r, "SUPP") == "2"));
    assert!(run(&files, &with(|s| s.centroid = true)).len() > 1);
}

#[test]
fn the_hash_of_info_decides_between_two_records_at_one_distance() {
    let tagged = |pos, id, tag| {
        let info = format!("SVTYPE=DEL;SVLEN=-500;TAG={tag}");
        record("chr1", pos, id, "<DEL>", &info)
    };
    let first = [tagged(1000, "a", 0)];
    for (low, high, taken) in [(1, 2, "left"), (2, 1, "right")] {
        let second = [tagged(950, "left", low), tagged(1050, "right", high)];
        let out = run(&[&first, &second], &Settings::default());
        let set = out.iter().find(|r| info(r, "SUPP") == "2").unwrap();
        assert_eq!(info(set, "IDLIST"), format!("a,{taken}"));
    }
}

#[test]
fn records_of_other_types_or_strands_merge_only_when_those_are_ignored() {
    let dup = record("chr1", 1000, "b", "<DUP>", "SVTYPE=DUP;SVLEN=100;END=1100");
    let files: [&[String]; 2] = [&[del(1000, "a", 100)], &[dup]];
    assert_eq!(vectors(&files, &Settings::default()), ["10", "01"]);
    let out = run(&files, &with(|s| s.ignore_type = true));
    assert_eq!((out.len(), info(&out[0], "SVTYPE")), (1, "???"));

    let files: [&[String]; 2] = [
        &[marked(1000, "a", 100, "STRANDS=+-")],
        &[marked(1000, "b", 100, "STRANDS=-+")],
    ];
    assert_eq!(vectors(&files, &Settings::default()), ["10", "01"]);
    let out = run(&files, &with(|s| s.ignore_strand = true));
    assert_eq!((out.len(), info(&out[0], "STRANDS")), (1, "??"));
}

#[test]
fn normalizing_gives_two_names_of_one_type_one_name() {
    let odd = "SVTYPE=DUP:TANDEM;SVLEN=100;END=1100;STRANDS=-+";
    let plain = "SVTYPE=DUP;SVLEN=100;END=1100;STRANDS=-+";
    let files: [&[String]; 2] = [
        &[record("chr1", 1000, "a", "<DUP:TANDEM>", odd)],
        &[record("chr1", 1000, "b", "<DUP>", plain)],
    ];
    assert_eq!(vectors(&files, &Settings::default()), ["10", "01"]);
    let out = run(&files, &with(|s| s.normalize_type = true));
    assert_eq!(out.len(), 1);
    assert_eq!(
        (info(&out[0], "SVTYPE"), out[0][4].as_str()),
        ("DUP", "<DUP>")
    );

    // a type that is none of the five is left as it is
    let unknown = record("chr1", 1000, "a", "<CNV>", "SVTYPE=CNV;SVLEN=100;END=1100");
    let out = run(&[&[unknown]], &with(|s| s.normalize_type = true));
    assert_eq!(
        (info(&out[0], "SVTYPE"), out[0][4].as_str()),
        ("CNV", "<CNV>")
    );
}

#[test]
fn use_end_compares_the_ends_and_not_the_lengths() {
    let files: [&[String]; 2] = [&[del(1000, "a", 600)], &[del(1200, "b", 400)]];
    assert_eq!(vectors(&files, &Settings::default()), ["10", "01"]);
    assert_eq!(vectors(&files, &with(|s| s.use_end = true)), ["11"]);
}

#[test]
fn min_support_and_the_first_sample_leave_sets_out() {
    let files: [&[String]; 3] = [
        &[del(1000, "a", 100)],
        &[del(1000, "b", 100), del(50_000, "c", 100)],
        &[del(50_000, "d", 100), del(90_000, "e", 100)],
    ];
    assert_eq!(vectors(&files, &Settings::default()), ["110", "011", "001"]);
    assert_eq!(
        vectors(&files, &with(|s| s.min_support = 2)),
        ["110", "011"]
    );
    let first = with(|s| s.require_first_sample = true);
    assert_eq!(vectors(&files, &first), ["110"]);
}

#[test]
fn repeated_ids_are_told_apart_and_kept_ids_are_those_of_the_input() {
    let records = [
        del(1000, "x", 100),
        del(50_000, "x", 100),
        del(60_000, "x_duplicate1", 100),
        del(90_000, "x", 100),
    ];
    let (vcf, said) = merge(&inputs(&[&records]), &Settings::default()).unwrap();
    let ids: Vec<String> = columns(&vcf).iter().map(|r| r[2].clone()).collect();
    assert_eq!(
        ids,
        [
            "0_x",
            "0_x_duplicate1",
            "0_x_duplicate1_duplicate1",
            "0_x_duplicate2"
        ]
    );
    assert!(said
        .iter()
        .any(|l| l.starts_with("Warning: 3 records of 0.vcf")));
    let kept = run(&[&records], &with(|s| s.keep_var_ids = true));
    let ids: Vec<&str> = kept.iter().map(|r| r[2].as_str()).collect();
    assert_eq!(ids, ["x", "x", "x_duplicate1", "x"]);
}

#[test]
fn a_second_merge_carries_the_first_one_on_unless_told_not_to() {
    let first = merge(
        &inputs(&[&[del(1000, "a", 100)], &[del(1002, "b", 100)]]),
        &Settings::default(),
    )
    .unwrap()
    .0;
    let mut files = inputs(&[&[], &[del(1004, "c", 100)]]);
    files[0].text = first;
    let out = columns(&merge(&files, &Settings::default()).unwrap().0);
    assert_eq!(out.len(), 1);
    assert_eq!(info(&out[0], "SUPP"), "2");
    assert_eq!(info(&out[0], "SUPP_EXT"), "3");
    assert_eq!(info(&out[0], "SUPP_VEC_EXT"), "111");
    assert_eq!(info(&out[0], "IDLIST_EXT"), "a,b,c");
    assert_eq!(info(&out[0], "IDLIST"), "0_a,c");

    let out = columns(
        &merge(&files, &with(|s| s.ignore_merged_inputs = true))
            .unwrap()
            .0,
    );
    assert_eq!(info(&out[0], "SUPP_VEC_EXT"), "11");
    assert_eq!(info(&out[0], "SUPP_EXT"), "2");
}

/// Five inputs that each have most of 600 variants on three chromosomes, a little moved.
fn samples_of_one_set_of_variants() -> (Vec<Input>, Vec<Vec<bool>>) {
    let mut r = Rng::new(11);
    let has: Vec<Vec<bool>> = (0..600)
        .map(|i| (0..5).map(|k| i % 5 == k || r.chance(0.7)).collect())
        .collect();
    let files = (0..5)
        .map(|k| {
            let records: Vec<String> = (0..600)
                .filter(|&i| has[i][k])
                .map(|i| {
                    let pos = 10_000 + 3000 * (i as i64 / 3) + r.below(20) as i64;
                    let length = 100 + 7 * (i as i64 % 40) + r.below(10) as i64;
                    let info = format!("SVTYPE=DEL;SVLEN=-{length};END={}", pos + length);
                    record(
                        &format!("chr{}", i % 3),
                        pos,
                        &format!("v{i}"),
                        "<DEL>",
                        &info,
                    )
                })
                .collect();
            Input {
                name: format!("{k}.vcf"),
                text: format!("{HEAD}{}\n", records.join("\n")),
            }
        })
        .collect();
    (files, has)
}

#[test]
fn variants_moved_a_little_in_five_inputs_come_together_again_the_same_on_every_run() {
    let (files, has) = samples_of_one_set_of_variants();
    let vcf = merge(&files, &Settings::default()).unwrap().0;
    let out = columns(&vcf);
    assert_eq!(out.len(), 600);
    for record in &out {
        let ids: Vec<&str> = info(record, "IDLIST").split(',').collect();
        let i: usize = ids[0][1..].parse().unwrap();
        assert!(ids.iter().all(|id| *id == ids[0]), "{ids:?}");
        let vector: String = has[i].iter().map(|&h| if h { '1' } else { '0' }).collect();
        assert_eq!(info(record, "SUPP_VEC"), vector);
    }
    assert_eq!(merge(&files, &Settings::default()).unwrap().0, vcf);
}

mod fixes;
mod formats;
