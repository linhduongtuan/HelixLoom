use super::*;
use std::path::{Path, PathBuf};

fn args(a: &[&str]) -> Vec<String> {
    a.iter().map(|s| s.to_string()).collect()
}

fn folder(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("helixloom-jasmine-{name}-{}", std::process::id()));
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

/// A file of one deletion of 100 bases.
fn vcf(chrom: &str, pos: u32, id: &str) -> String {
    format!(
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
         {chrom}\t{pos}\t{id}\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;SVLEN=-100;END={}\n",
        pos + 100
    )
}

fn gzipped(text: &str) -> Vec<u8> {
    let mut out = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
    out.write_all(text.as_bytes()).unwrap();
    out.finish().unwrap()
}

#[test]
fn a_run_reads_plain_and_gzipped_files_and_writes_to_the_output_or_a_file() {
    let dir = folder("run");
    let a = put_file(&dir, "a.vcf", vcf("chr1", 1000, "a"));
    let b = put_file(&dir, "b.vcf.gz", gzipped(&vcf("chr1", 1005, "b")));
    let (shown, said) = run_inner(&args(&[&a, &b])).unwrap();
    assert!(shown.contains("\t0_a\t") && shown.contains("SUPP_VEC=11"));
    assert_eq!(said.last().unwrap(), "Merged variants written: 1");

    let out = dir.join("out.vcf");
    let out = out.to_str().unwrap();
    let list = put_file(&dir, "list.txt", format!("{a}\n\n{b}\n"));
    let (nothing, _) = run_inner(&args(&["--file-list", &list, "-o", out])).unwrap();
    assert!(nothing.is_empty());
    assert_eq!(std::fs::read_to_string(out).unwrap(), shown);
    let again = format!("--out={out}");
    run_inner(&args(&["--keep-var-ids", &a, &b, &again])).unwrap();
    assert!(std::fs::read_to_string(out).unwrap().contains("\ta\tN\t"));
    std::fs::remove_dir_all(dir).unwrap();
}

#[test]
fn the_files_of_distances_and_of_names_are_read() {
    let dir = folder("side");
    let a = put_file(&dir, "a.vcf", vcf("chr1", 1000, "a"));
    let b = put_file(&dir, "b.vcf", vcf("NC_1", 1500, "b"));
    let dists = put_file(&dir, "dists.txt", "600\n600\n");
    let names = put_file(&dir, "names.txt", "chr1 NC_1 one\n");
    let supp = |extra: &[&str]| {
        let mut all = args(extra);
        all.extend(args(&[&a, &b]));
        run_inner(&all).unwrap().0.matches("SUPP=2").count()
    };
    assert_eq!(supp(&[]), 0);
    assert_eq!(supp(&["--chr-norm-file", &names]), 0);
    assert_eq!(
        supp(&["--chr-norm-file", &names, "--sample-dists", &dists]),
        1
    );
    // --normalize-chrs comes before the file, which then says nothing
    assert_eq!(
        supp(&[
            "--chr-norm-file",
            &names,
            "--sample-dists",
            &dists,
            "--normalize-chrs"
        ]),
        0
    );
    let (shown, _) = run_inner(&args(&["--normalize-chrs", &a])).unwrap();
    assert!(shown.contains("\n1\t1000\t0_a\t"));

    let bad = put_file(&dir, "bad.txt", "600\nfar\n");
    let said = fault(&["--sample-dists", &bad, &a]);
    assert!(
        said.contains("bad.txt, line 2") && said.contains("not far"),
        "{said}"
    );
    std::fs::remove_dir_all(dir).unwrap();
}

#[test]
fn no_file_that_the_run_reads_is_written_over() {
    let dir = folder("over");
    let a = put_file(&dir, "a.vcf", vcf("chr1", 1000, "a"));
    let b = put_file(&dir, "b.vcf", vcf("chr1", 1000, "b"));
    let list = put_file(&dir, "list.txt", format!("{a}\n{b}\n"));
    let dists = put_file(&dir, "dists.txt", "600\n600\n");
    let around = dir.join(".").join("b.vcf");
    let around = around.to_str().unwrap();
    for given in [
        vec![&a[..], &b, "-o", &a],
        vec![&a, &b, "-o", around],
        vec!["--file-list", &list, "-o", &b],
        vec!["--file-list", &list, "-o", &list],
        vec!["--sample-dists", &dists, &a, "-o", &dists],
    ] {
        let said = fault(&given);
        assert!(
            said.ends_with("it is not written over."),
            "{given:?}: {said}"
        );
    }
    assert_eq!(std::fs::read_to_string(&b).unwrap(), vcf("chr1", 1000, "b"));
    // a place that cannot take a file is found before any input is read
    let said = fault(&["nothing.vcf", "-o", dir.to_str().unwrap()]);
    assert!(said.contains("is not a plain file"), "{said}");
    std::fs::remove_dir_all(dir).unwrap();
}

#[test]
fn a_run_that_fails_writes_nothing() {
    let dir = folder("fails");
    let a = put_file(&dir, "a.vcf", vcf("chr1", 1000, "a"));
    let bad = put_file(&dir, "bad.vcf", "chr1\t5\n");
    let out = dir.join("out.vcf");
    let said = fault(&[&a, &bad, "-o", out.to_str().unwrap()]);
    assert!(said.contains("bad.vcf, line 1:"), "{said}");
    assert!(!out.exists());
    assert!(fault(&[&a, "missing.vcf"]).starts_with("Could not read missing.vcf:"));
    std::fs::remove_dir_all(dir).unwrap();
}

#[test]
fn wrong_options_are_named() {
    assert_eq!(
        fault(&["--threads", "4", "a.vcf"]),
        "--threads is not an option (`helixloom jasmine --help`)."
    );
    assert_eq!(
        fault(&["max_dist=5", "--file-list", "x"]),
        "Name the VCF files or give --file-list, not both."
    );
    assert_eq!(fault(&["a.vcf", "--max-dist"]), "--max-dist needs a value.");
    assert_eq!(
        fault(&["--use-end=1", "a.vcf"]),
        "--use-end takes no value."
    );
    assert_eq!(fault(&["--use-end"]), "Name the VCF files to merge.");
    assert_eq!(
        fault(&["--k-jaccard", "32", "a.vcf"]),
        "--k-jaccard is a whole number from 1 to 31, not 32."
    );
    for wrong in [
        ["--min-seq-id", "1.5"],
        ["--min-overlap", "nan"],
        ["--max-dist-linear", "-1"],
        ["--min-dist", "-2"],
        ["--max-dist", "1k"],
        ["--kd-tree-norm", "0"],
        ["--min-support", "-1"],
        ["--spec-len", "99999999999999999999"],
    ] {
        let said = fault(&[wrong[0], wrong[1], "a.vcf"]);
        assert!(
            said.starts_with(wrong[0]) && said.contains(wrong[1]),
            "{said}"
        );
    }
    let empty = folder("options");
    let list = put_file(&empty, "list.txt", "\n");
    assert!(fault(&["--file-list", &list]).ends_with("names no file."));
    std::fs::remove_dir_all(empty).unwrap();
}

#[test]
fn every_option_is_taken_and_named_in_the_help() {
    let switches = [
        "--nonlinear-dist",
        "--non-mutual-distance",
        "--use-edit-dist",
        "--ignore-strand",
        "--ignore-type",
        "--normalize-type",
        "--use-end",
        "--require-first-sample",
        "--allow-intrasample",
        "--centroid-merging",
        "--clique-merging",
        "--keep-var-ids",
        "--leave-breakpoints",
        "--ignore-merged-inputs",
        "--normalize-chrs",
        "--output-genotypes",
        "--default-zero-genotype",
        "--mark-specific",
    ];
    let valued = [
        "--out",
        "--file-list",
        "--sample-dists",
        "--chr-norm-file",
        "--max-dist",
        "--max-dist-linear",
        "--min-dist",
        "--kd-tree-norm",
        "--min-seq-id",
        "--k-jaccard",
        "--min-overlap",
        "--min-support",
        "--spec-reads",
        "--spec-len",
    ];
    for flag in switches.iter().chain(&valued) {
        assert!(USAGE.contains(flag), "{flag}");
    }
    let mut all = args(&switches);
    for flag in valued.iter().filter(|f| **f != "--file-list") {
        all.extend(args(&[flag, "1"]));
    }
    all.extend(args(&["--", "-odd.vcf"]));
    let a = parse(&all).unwrap();
    assert_eq!(a.files, ["-odd.vcf"]);
    assert!(a.settings.genotypes && a.settings.clique && a.normalize_chrs);
    assert_eq!((a.settings.max_dist, a.settings.k), (Some(1), 1));
}

#[test]
fn nothing_or_help_gives_the_usage() {
    assert_eq!(run(&[]), 0);
    assert_eq!(run(&args(&["a.vcf", "--help"])), 0);
    assert_eq!(run(&args(&["--no-such"])), 1);
}
