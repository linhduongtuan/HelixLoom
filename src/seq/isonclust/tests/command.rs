//! The command line: the files it writes, what it refuses, and that it never writes over what it reads.

use crate::seq::fastq::{parse_fastq, to_fastq};
use crate::seq::isonclust::cli::{parse, run, run_inner};
use crate::seq::isonclust::Options;
use crate::seq::minimap::sim::genome;
use std::io::Write as _;
use std::path::PathBuf;

/// A folder for the files of one test, removed when the test ends.
struct Folder(PathBuf);

impl Folder {
    fn new(name: &str) -> Folder {
        let dir =
            std::env::temp_dir().join(format!("helixloom-isonclust-{name}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        Folder(dir)
    }

    fn path(&self, name: &str) -> String {
        self.0.join(name).to_string_lossy().into_owned()
    }

    fn put(&self, name: &str, bytes: impl AsRef<[u8]>) -> String {
        std::fs::write(self.path(name), bytes).unwrap();
        self.path(name)
    }
}

impl Drop for Folder {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

fn go(args: &[&str]) -> Result<Vec<String>, String> {
    run_inner(&args.iter().map(|a| a.to_string()).collect::<Vec<_>>())
}

fn record(header: &str, bases: &[u8], quality: char) -> String {
    let qualities: String = std::iter::repeat_n(quality, bases.len()).collect();
    format!(
        "@{header}\n{}\n+\n{qualities}\n",
        String::from_utf8_lossy(bases)
    )
}

/// Three reads of one gene and one of another.
fn four_reads() -> String {
    let (a, b) = (genome(500, 40), genome(500, 41));
    record("b1 runid=7", &b, 'I')
        + &record("a1", &a, '5')
        + &record("a2 barcode 3", &a, 'H')
        + &record("a3", &a, '9')
}

#[test]
fn the_clusters_file_lists_every_read_by_its_first_word_and_the_largest_cluster_first() {
    let folder = Folder::new("clusters");
    let mut packed = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
    packed.write_all(four_reads().as_bytes()).unwrap();
    let reads = folder.put("reads.fastq.gz", packed.finish().unwrap());
    let out = folder.path("not/yet/there");
    let said = go(&["--ont", "--fastq", &reads, "--outfolder", &out]).unwrap();
    assert!(
        said[0].starts_with("4 reads in 2 clusters, 1 of them of one read (k 13, w 20)"),
        "{said:?}"
    );
    let table = std::fs::read_to_string(format!("{out}/final_clusters.tsv")).unwrap();
    assert_eq!(table, "0\ta2\n0\ta3\n0\ta1\n1\tb1\n");

    // write_fastq: a file for each cluster of at least N reads, the records as they were
    let split = folder.path("split");
    let clusters = format!("{out}/final_clusters.tsv");
    let args = ["write_fastq", "--clusters", &clusters, "--fastq", &reads];
    let said = go(&[&args[..], &["--outfolder", &split, "--N", "2"]].concat()).unwrap();
    assert!(said[0].starts_with("Wrote 1 of 2 clusters"), "{said:?}");
    assert!(!std::path::Path::new(&format!("{split}/1.fastq")).exists());
    let of_a = parse_fastq(&std::fs::read_to_string(format!("{split}/0.fastq")).unwrap()).unwrap();
    let all = parse_fastq(&four_reads()).unwrap();
    assert_eq!(of_a, [all[2].clone(), all[3].clone(), all[1].clone()]);
    go(&[&args[..], &["--outfolder", &split]].concat()).unwrap();
    let of_b = std::fs::read_to_string(format!("{split}/1.fastq")).unwrap();
    assert_eq!(of_b, to_fastq(&all[..1]));
}

#[test]
fn the_presets_and_k_and_w_are_taken_and_the_thresholds_reach_the_clustering() {
    let folder = Folder::new("options");
    let (a, other) = (genome(900, 5), genome(900, 6));
    let half = [&a[..400], &other[..400]].concat();
    let reads = folder.put(
        "reads.fastq",
        record("rep", &a, 'I') + &record("half", &half, '?'),
    );
    let out = folder.path("out");
    let with = |extra: &[&str]| {
        let base = ["--fastq", reads.as_str(), "--outfolder", out.as_str()];
        go(&[&base[..], extra].concat())
    };
    let used = |extra: &[&str]| with(extra).unwrap()[0].clone();
    assert!(used(&[]).contains("(k 15, w 50)"));
    assert!(used(&["--isoseq"]).contains("(k 15, w 50)"));
    assert!(used(&["--ont"]).contains("(k 13, w 20)"));
    // given by hand replaces the preset's, wherever it stands
    assert!(used(&["--k", "11", "--ont"]).contains("(k 11, w 20)"));
    assert!(used(&["--ont", "--w=30"]).contains("(k 13, w 30)"));
    let clusters = |extra: &[&str]| used(&[&["--ont"], extra].concat())[..21].to_string();
    assert_eq!(clusters(&[]), "2 reads in 1 clusters");
    let apart = clusters(&["--aligned_threshold", "0.9"]);
    assert_eq!(apart, "2 reads in 2 clusters");
    let said = with(&["--ont", "--mapped_threshold", "0.4", "--t", "8"]).unwrap();
    assert!(said[1].starts_with("1 reads joined a cluster by shared minimizers, 0"));
    assert!(said.iter().any(|l| l.starts_with("--t is not used")));
    // when no cluster may be tried by its minimizers, only the alignment is left
    let said = with(&["--ont", "--mapped_threshold", "0.4", "--min_shared", "1000"]).unwrap();
    assert!(said[1].ends_with(" 1 by alignment."), "{said:?}");
}

#[test]
fn every_threshold_option_goes_where_it_says() {
    let line = "--fastq r --outfolder o --mapped_threshold 0.61 --aligned_threshold=0.62 --min_fraction 0.63 --min_shared 64 \
                --min_prob_no_hits 0.65 --k 17 --w 66";
    let args: Vec<String> = line.split_whitespace().map(String::from).collect();
    let expected = Options {
        k: 17,
        w: 66,
        mapped_threshold: 0.61,
        aligned_threshold: 0.62,
        min_prob_no_hits: 0.65,
        min_fraction: 0.63,
        min_shared: 64,
    };
    assert_eq!(parse(&args, false).unwrap().options, expected);
    // the defaults, which are those of the description of isONclust
    let args: Vec<String> = ["--fastq", "r", "--outfolder", "o"]
        .map(String::from)
        .into();
    let defaults = Options {
        k: 15,
        w: 50,
        mapped_threshold: 0.7,
        aligned_threshold: 0.4,
        min_prob_no_hits: 0.1,
        min_fraction: 0.8,
        min_shared: 5,
    };
    assert_eq!(parse(&args, false).unwrap().options, defaults);
}

#[test]
fn bad_arguments_and_bad_input_give_a_message() {
    let folder = Folder::new("bad");
    let good = folder.put("good.fastq", four_reads());
    let out = folder.path("out");
    let error = |args: &[&str]| go(args).unwrap_err();
    let with = |reads: &str| error(&["--fastq", reads, "--outfolder", &out]);
    let fasta = folder.put("reads.fasta", ">a\nACGT\n");
    assert!(with(&fasta).contains("is FASTA"));
    assert!(with(&folder.path("absent.fastq")).contains("Could not read"));
    assert!(with(&folder.put("cut.fastq", "@a\nACGT\n+\n")).contains("cut short"));
    assert!(with(&folder.put("empty.fastq", "")).contains("No FASTQ records"));
    let twice = folder.put("twice.fastq", "@a 1\nAC\n+\nII\n@a 2\nAC\n+\nII\n");
    assert!(with(&twice).contains("two reads are called a"));
    assert!(with(&folder.put("noname.fastq", "@\nAC\n+\nII\n")).contains("has no name"));
    let high = folder.put("high.fastq", "@a\nAC\n+\n\u{e9}\n");
    assert!(with(&high).contains("above '~'"));
    // nothing was written for any of these
    assert!(!std::path::Path::new(&out).exists());

    let base = ["--fastq", good.as_str(), "--outfolder", out.as_str()];
    for (extra, part) in [
        (&["--k", "0"][..], "from 1 to 32"),
        (&["--k", "33", "--w", "40"], "from 1 to 32"),
        (&["--k", "20", "--w", "19"], "at least k"),
        (&["--k", "many"], "whole number"),
        (&["--mapped_threshold", "1.5"], "from 0 to 1"),
        (&["--min_fraction", "nan"], "from 0 to 1"),
        (&["--min_shared", "-1"], "whole number"),
        (&["--ont", "--isoseq"], "not both"),
        (&["--N", "2"], "not an option"),
        (&["--k"], "needs a value"),
        (&["extra"], "not an option"),
    ] {
        let message = error(&[&base[..], extra].concat());
        assert!(message.contains(part), "{extra:?}: {message}");
    }
    assert!(error(&["--fastq", &good]).contains("--outfolder is needed"));
    assert!(error(&["--outfolder", &out]).contains("--fastq is needed"));
    assert!(error(&["write_fastq", "--fastq", &good, "--outfolder", &out]).contains("--clusters"));
    // the folder is a file
    assert!(error(&["--fastq", &good, "--outfolder", &good]).contains("Could not make the folder"));

    let write = |clusters: &str| {
        let table = folder.put("table.tsv", clusters);
        let out = folder.path("split");
        let args = ["write_fastq", "--clusters", &table, "--fastq", &good];
        error(&[&args[..], &["--outfolder", &out]].concat())
    };
    assert!(write("0\ta1\nx\ta2\n").contains("line 2: it is not a cluster number"));
    assert!(write("../0\ta1\n").contains("not a cluster number"));
    assert!(write("0 a1\n").contains("not a cluster number"));
    assert!(write("0\tnobody\n").contains("nobody is not in"));
    assert!(write("0\ta1\n1\ta1\n").contains("a second time"));
    assert!(write("\n").contains("holds no clusters"));

    assert_eq!(run(&[]), 0);
    assert_eq!(run(&["--help".to_string()]), 0);
    assert_eq!(run(&["--nonsense".to_string()]), 1);
}

#[test]
fn a_file_that_the_run_reads_is_never_written_over() {
    let folder = Folder::new("over");
    let reads = folder.put("final_clusters.tsv", four_reads());
    let here = folder.0.to_string_lossy().into_owned();
    let message = go(&["--fastq", &reads, "--outfolder", &here]).unwrap_err();
    assert!(message.contains("not written over"), "{message}");
    assert_eq!(std::fs::read_to_string(&reads).unwrap(), four_reads());

    // write_fastq: neither the reads nor the clusters file under the name of a cluster
    let table = "0\ta1\n1\tb1\n";
    for (reads_name, table_name) in [("1.fastq", "clusters.tsv"), ("reads.fastq", "1.fastq")] {
        let folder = Folder::new(table_name);
        let reads = folder.put(reads_name, four_reads());
        let clusters = folder.put(table_name, table);
        let here = folder.0.to_string_lossy().into_owned();
        let args = ["write_fastq", "--clusters", &clusters, "--fastq", &reads];
        let message = go(&[&args[..], &["--outfolder", &here]].concat()).unwrap_err();
        assert!(message.contains("not written over"), "{message}");
        assert_eq!(std::fs::read_to_string(&reads).unwrap(), four_reads());
        assert_eq!(std::fs::read_to_string(&clusters).unwrap(), table);
        // nor was the other cluster's file written before that was seen
        assert!(!folder.0.join("0.fastq").exists());
    }
}

#[test]
fn a_k_or_w_that_will_not_do_is_refused_before_the_reads_are_read_and_the_folder_is_made() {
    let folder = Folder::new("badkw");
    let out = folder.path("out");
    // the reads are not there: the refusal of k comes first
    let say = |extra: &[&str]| {
        let base = [
            "--fastq",
            "no-such-reads.fastq",
            "--outfolder",
            out.as_str(),
        ];
        go(&[&base[..], extra].concat()).unwrap_err()
    };
    assert!(say(&["--k", "0"]).contains("k must be from 1 to 32"));
    assert!(say(&["--k", "33"]).contains("k must be from 1 to 32"));
    assert!(say(&["--w", "5"]).contains("w (5) must be at least k (15)"));
    assert!(say(&["--ont", "--k", "25"]).contains("w (20) must be at least k (25)"));
    assert!(!std::path::Path::new(&out).exists());
    // and without them the reads are looked for
    assert!(say(&[]).contains("no-such-reads.fastq"));
}
