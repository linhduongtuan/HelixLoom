use super::*;
use std::path::{Path, PathBuf};

fn args(a: &[&str]) -> Vec<String> {
    a.iter().map(|s| s.to_string()).collect()
}

fn folder(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!(
        "helixloom-severus-cli-{name}-{}",
        std::process::id()
    ));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

fn put_file(dir: &Path, name: &str, bytes: impl AsRef<[u8]>) -> String {
    let path = dir.join(name);
    std::fs::write(&path, bytes).unwrap();
    path.to_string_lossy().into_owned()
}

fn fault(a: &[&str]) -> String {
    run_inner(&args(a)).unwrap_err()
}

/// Four reads of a 3000-base deletion at c1:30000, and four of the reference.
fn sample(variant: bool) -> String {
    let mut out = String::from("@SQ\tSN:c1\tLN:100000\n");
    for i in 0..4 {
        out.push_str(&format!(
            "ref{i}\t0\tc1\t24001\t60\t15000M\t*\t0\t0\t*\t*\tNM:i:0\n"
        ));
        if variant {
            out.push_str(&format!(
                "var{i}\t0\tc1\t25001\t60\t5000M3000D5000M\t*\t0\t0\t*\t*\tNM:i:3000\n"
            ));
        }
    }
    out
}

#[test]
fn a_run_writes_both_files_of_calls_and_the_table_and_says_what_it_did() {
    let dir = folder("run");
    let tumour = put_file(&dir, "tumour.sam", sample(true));
    let normal = put_file(&dir, "normal.sam", sample(false));
    let path = |name: &str| dir.join(name).to_string_lossy().into_owned();
    let (all, somatic, table) = (path("all.vcf"), path("som.vcf"), path("t.tsv"));
    let (shown, said) = run_inner(&args(&[
        &tumour,
        "--control",
        &normal,
        "-o",
        &all,
        &format!("--somatic={somatic}"),
        "--table",
        &table,
    ]))
    .unwrap();
    assert_eq!(shown, "");
    assert!(
        said[0].starts_with("Read 12 alignments of 2 samples;"),
        "{said:?}"
    );
    assert_eq!(
        said[1],
        "1 calls: 1 DEL, 0 INS, 0 DUP, 0 INV, 0 BND; 1 somatic."
    );
    assert_eq!(said.len(), 2);
    let read = |p: &str| std::fs::read_to_string(p).unwrap();
    let all = read(&all);
    assert!(all.starts_with("##fileformat=VCFv4.2\n"));
    assert!(all.contains("##contig=<ID=c1,length=100000>\n"));
    assert!(all.contains("\tFORMAT\ttumour\tnormal\n"));
    assert!(
        all.ends_with("\t0/1:0.50:0.50,0.00,0.00:4:4\t./.:0:0,0,0:4:0\n"),
        "{all}"
    );
    let somatic = read(&somatic);
    assert!(somatic.contains("\tFORMAT\ttumour\n"));
    assert!(somatic.ends_with("\t0/1:0.50:0.50,0.00,0.00:4:4\n"));
    assert_eq!(
        read(&table),
        "#chrom1\tpos1\tstrand1\tchrom2\tpos2\tstrand2\ttype\tsvlen\tid\tfilter\tset\ttumour:DV\ttumour:DR\ttumour:VAF\tnormal:DV\tnormal:DR\tnormal:VAF\n\
         c1\t30000\t+\tc1\t33000\t-\tDEL\t3000\tseverus_DEL0\tPASS\tsomatic\t4\t4\t0.50\t0\t4\t0.00\n"
    );
    // without -o the calls go to the standard output
    let (shown, said) = run_inner(&args(&[&tumour])).unwrap();
    assert!(shown.contains("severus_DEL0") && !said[1].contains("somatic"));
}

#[test]
fn every_value_of_an_option_is_read() {
    let a = parse(&args(&[
        "--min-support=7",
        "--vaf-thr",
        "0.5",
        "--tin-ratio",
        "0.25",
        "--control-cov-thr",
        "1",
        "--min-sv-size",
        "2",
        "--bp-cluster-size",
        "3",
        "--min-mapq",
        "4",
        "--min-reference-flank",
        "5",
        "--min-aligned-length",
        "6",
        "--max-unmapped-seq",
        "8",
        "--no-ins-seq",
        "--pon",
        "p",
        "t.bam",
        "u.bam",
    ]))
    .unwrap();
    let o = &a.o;
    assert_eq!((o.min_support, o.vaf_thr, o.tin_ratio), (7, 0.5, 0.25));
    assert_eq!(
        (o.control_cov_thr, o.min_sv_size, o.bp_cluster_size),
        (1, 2, 3)
    );
    assert_eq!((o.min_mapq, o.flank, o.max_unmapped_seq), (4, 5, 8));
    assert_eq!(o.min_aligned_length, Some(6));
    assert!(a.no_ins_seq);
    assert_eq!((a.panel.as_deref(), a.tumours.len()), (Some("p"), 2));
}

#[test]
fn what_cannot_be_done_is_refused_with_the_reason() {
    let dir = folder("refused");
    let tumour = put_file(&dir, "t.sam", sample(true));
    let panel = put_file(&dir, "p.csv", "c1,1,c1,2,0,0,DEL\n");
    let out = dir.join("o.vcf").to_string_lossy().into_owned();
    assert_eq!(
        fault(&["--min-support", "3"]),
        "Name the alignments of a sample (SAM or BAM)."
    );
    assert_eq!(
        fault(&["--threads", "4", &tumour]),
        "--threads is not an option (`helixloom severus --help`)."
    );
    assert_eq!(fault(&[&tumour, "-o"]), "-o needs a value.");
    assert_eq!(
        fault(&["--min-support", "0", &tumour]),
        "--min-support is 1 or more."
    );
    assert_eq!(
        fault(&["--min-mapq", "256", &tumour]),
        "--min-mapq is at most 255, not 256."
    );
    assert_eq!(
        fault(&["--vaf-thr", "2", &tumour]),
        "--vaf-thr is a number from 0 to 1, not 2."
    );
    assert_eq!(
        fault(&["--min-sv-size", "-1", &tumour]),
        "--min-sv-size is a whole number, not -1."
    );
    assert!(fault(&["--somatic", &out, &tumour]).starts_with("--somatic needs --control or --pon"));
    assert!(fault(&["--control", "a", "--control", "b", &tumour]).starts_with("Give one control."));
    assert!(fault(&[&tumour, "--control", &tumour]).ends_with("is given twice."));
    for output in ["-o", "--table", "--somatic"] {
        for input in [&tumour, &panel] {
            let said = fault(&[&tumour, "--pon", &panel, output, input]);
            assert!(said.ends_with("it is not written over."), "{said}");
        }
    }
    assert!(fault(&[&tumour, "-o", &out, "--table", &out]).ends_with("is asked for twice."));
    let folder = dir.to_string_lossy().into_owned();
    assert!(fault(&[&tumour, "-o", &folder]).contains("it is not a plain file"));
    assert!(fault(&["missing.bam"]).starts_with("Could not read missing.bam"));
    assert_eq!(std::fs::read_to_string(&tumour).unwrap(), sample(true));
    assert!(!Path::new(&out).exists());
}

#[test]
fn a_sample_is_named_after_its_file_or_by_its_path_when_two_would_be_one() {
    let paths = args(&["a/tumour.sorted.BAM", "b/normal.sam.gz", ".sam"]);
    assert_eq!(sample_names(&paths), ["tumour.sorted", "normal", ".sam"]);
    let paths = args(&["a/x.bam", "b/x.sam"]);
    assert_eq!(sample_names(&paths), paths);
}

#[test]
fn contigs_too_short_to_call_anything_are_pointed_out() {
    let dir = folder("short");
    let small = put_file(&dir, "s.sam", "@SQ\tSN:c1\tLN:19999\n");
    let (_, said) = run_inner(&args(&[&small])).unwrap();
    assert!(
        said[2].contains("shorter than twice --min-reference-flank (10000)"),
        "{said:?}"
    );
}

#[test]
fn no_arguments_and_help_are_not_failures() {
    assert_eq!(run(&[]), 0);
    assert_eq!(run(&args(&["--help"])), 0);
    assert_eq!(run(&args(&["--nothing"])), 1);
}
