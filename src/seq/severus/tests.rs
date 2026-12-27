//! The calls of made-up alignments, written so that the answer is known from the places of their pieces.

use super::*;
use crate::seq::minimap::sim;
use crate::seq::variants::{bam, sam};
use std::path::PathBuf;

mod filters;
mod mapper;
mod merge;
mod rules;

/// A folder for the files of one test, removed when the test ends.
struct Folder(PathBuf);

impl Folder {
    fn new(name: &str) -> Folder {
        let dir =
            std::env::temp_dir().join(format!("helixloom-severus-{name}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        Folder(dir)
    }

    fn put(&self, name: &str, bytes: impl AsRef<[u8]>) -> String {
        let path = self.0.join(name);
        std::fs::write(&path, bytes).unwrap();
        path.to_string_lossy().into_owned()
    }
}

impl Drop for Folder {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

const HEADER: &str = "@SQ\tSN:c1\tLN:100000\n@SQ\tSN:c2\tLN:100000\n@SQ\tSN:c3\tLN:100000\n";

fn line(name: &str, flag: u16, contig: &str, pos: usize, cigar: &str, seq: &str) -> String {
    format!(
        "{name}\t{flag}\t{contig}\t{}\t60\t{cigar}\t*\t0\t0\t{seq}\t*\tNM:i:0\n",
        pos + 1
    )
}

/// A stretch of a read: contig (`*` for bases that align nowhere), first base from 0, number of bases, strand.
type Part = (&'static str, usize, usize, char);

/// `n` reads made of the parts in the order they were sequenced, one record to a part, as split reads are written.
fn split(name: &str, n: usize, parts: &[Part]) -> String {
    let length: usize = parts.iter().map(|p| p.2).sum();
    let clip = |n: usize| match n {
        0 => String::new(),
        n => format!("{n}S"),
    };
    let mut out = String::new();
    for read in 0..n {
        let (mut from, mut supplementary) = (0, 0);
        for &(contig, start, len, strand) in parts {
            let (before, after) = (from, length - from - len);
            from += len;
            if contig == "*" {
                continue;
            }
            let (left, right, flag) = match strand {
                '+' => (before, after, 0),
                _ => (after, before, 16),
            };
            let cigar = format!("{}{len}M{}", clip(left), clip(right));
            let name = format!("{name}{read}");
            out.push_str(&line(
                &name,
                flag | supplementary,
                contig,
                start,
                &cigar,
                "*",
            ));
            supplementary = 2048;
        }
    }
    out
}

/// `n` reads aligned in one record with the CIGAR, with the bases when they are given.
fn whole(name: &str, n: usize, contig: &str, pos: usize, cigar: &str, seq: &str) -> String {
    (0..n)
        .map(|i| line(&format!("{name}{i}"), 0, contig, pos, cigar, seq))
        .collect()
}

/// `n` reads with `inserted` in their middle, 5000 bases on each side, at c1:`pos`.
fn insertion(name: &str, n: usize, pos: usize, inserted: &[u8]) -> String {
    let seq = [
        sim::genome(5000, 1),
        inserted.to_vec(),
        sim::genome(5000, 2),
    ]
    .concat();
    let cigar = format!("5000M{}I5000M", inserted.len());
    let seq = String::from_utf8(seq).unwrap();
    whole(name, n, "c1", pos - 5000, &cigar, &seq)
}

/// The deletion of c1 from 30000 to 33000 as `n` split reads of 10000 bases.
fn deletion(name: &str, n: usize) -> String {
    split(
        name,
        n,
        &[("c1", 25_000, 5000, '+'), ("c1", 33_000, 5000, '+')],
    )
}

fn run_with(samples: &[&str], control: bool, panel: Option<&str>, o: &Options) -> Calls {
    // tests run side by side: each call has a folder of its own
    static CALLS: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
    let n = CALLS.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
    let dir = Folder::new(&format!("run{n}"));
    let paths: Vec<String> = samples
        .iter()
        .enumerate()
        .map(|(i, reads)| dir.put(&format!("s{i}.sam"), format!("{HEADER}{reads}")))
        .collect();
    let panel = panel.map(|text| dir.put("panel.csv", text));
    call(&paths, control, panel.as_deref(), o).unwrap()
}

fn run(reads: &str) -> Calls {
    run_with(&[reads], false, None, &Options::default())
}

fn names(calls: &Calls) -> Vec<String> {
    (0..calls.events.first().map_or(1, |e| e.calls.len()))
        .map(|i| format!("s{i}"))
        .collect()
}

/// The records of the VCF of all calls, or of the somatic ones, in columns.
fn vcf(calls: &Calls, somatic: bool) -> Vec<Vec<String>> {
    let text = output::vcf(calls, &names(calls), somatic, true);
    let data = text.lines().filter(|l| !l.starts_with('#'));
    data.map(|l| l.split('\t').map(String::from).collect())
        .collect()
}

/// The filter of every event, with where it starts and its kind of junction, from the table.
fn filters(calls: &Calls) -> Vec<String> {
    let table = output::table(calls, &names(calls), false);
    let rows = table.lines().skip(1).map(|l| {
        let f: Vec<&str> = l.split('\t').collect();
        format!("{}:{} {} {}", f[0], f[1], f[6], f[9])
    });
    rows.collect()
}

#[test]
fn a_deletion_seen_as_two_pieces_or_in_one_cigar_is_called_with_its_ends() {
    let reads = deletion("s", 3)
        + &split(
            "r",
            1,
            &[("c1", 33_000, 5000, '-'), ("c1", 25_000, 5000, '-')],
        )
        + &whole("i", 2, "c1", 26_000, "4000M3000D5000M", "*");
    let v = vcf(&run(&reads), false);
    assert_eq!(v.len(), 1);
    assert_eq!(v[0][..5], ["c1", "30000", "severus_DEL0", "N", "<DEL>"]);
    assert_eq!(
        v[0][5..9],
        [
            "60.0",
            "PASS",
            "PRECISE;SVTYPE=DEL;SVLEN=3000;END=33000;STRANDS=+-;MAPQ=60",
            "GT:VAF:hVAF:DR:DV"
        ]
    );
    // the two reads with the deletion in their CIGAR are not counted as reads of the reference
    assert_eq!(v[0][9], "0/1:1.00:1.00,0.00,0.00:0:6");
}

#[test]
fn a_variant_shorter_than_the_smallest_size_is_not_called() {
    assert!(run(&whole("a", 5, "c1", 25_000, "5000M49D5000M", "*"))
        .events
        .is_empty());
    let v = vcf(
        &run(&whole("a", 5, "c1", 25_000, "5000M50D5000M", "*")),
        false,
    );
    assert_eq!((v.len(), v[0][1].as_str()), (1, "30000"));
    assert!(v[0][7].contains("SVLEN=50;END=30050"));
}

#[test]
fn reads_of_the_reference_give_the_share_of_the_variant() {
    let reads = deletion("v", 6) + &split("ref", 6, &[("c1", 24_000, 15_000, '+')]);
    let v = vcf(&run(&reads), false);
    assert_eq!(v[0][9], "0/1:0.50:0.50,0.00,0.00:6:6");
}

#[test]
fn a_tandem_duplication_is_a_dup_from_its_start_to_its_end() {
    let reads = split(
        "d",
        4,
        &[("c1", 29_000, 6000, '+'), ("c1", 31_000, 6000, '+')],
    );
    let v = vcf(&run(&reads), false);
    assert_eq!(v.len(), 1);
    assert_eq!(v[0][1..5], ["31000", "severus_DUP0", "N", "<DUP>"]);
    assert_eq!(
        v[0][7],
        "PRECISE;SVTYPE=DUP;SVLEN=4000;END=35000;STRANDS=-+;DETAILED_TYPE=tandem_duplication;MAPQ=60"
    );
}

#[test]
fn the_two_junctions_of_an_inversion_make_one_record() {
    let reads = split(
        "f",
        3,
        &[
            ("c1", 25_000, 5000, '+'),
            ("c1", 30_000, 3000, '-'),
            ("c1", 33_000, 5000, '+'),
        ],
    ) + &split(
        "r",
        2,
        &[
            ("c1", 33_000, 5000, '-'),
            ("c1", 30_000, 3000, '+'),
            ("c1", 25_000, 5000, '-'),
        ],
    );
    let calls = run(&reads);
    let v = vcf(&calls, false);
    assert_eq!(v.len(), 1);
    assert_eq!(v[0][1..5], ["30000", "severus_INV0", "N", "<INV>"]);
    assert_eq!(
        v[0][7],
        "PRECISE;SVTYPE=INV;SVLEN=3000;END=33000;STRANDS=++;DETAILED_TYPE=reciprocal_inversion;MAPQ=60"
    );
    assert!(v[0][9].ends_with(":5"));
    assert_eq!(filters(&calls), ["c1:30000 INV PASS", "c1:30000 INV PASS"]);
}

#[test]
fn one_junction_of_an_inversion_alone_is_a_breakend() {
    let reads = split(
        "a",
        3,
        &[("c1", 25_000, 5000, '+'), ("c1", 30_000, 3000, '-')],
    );
    let v = vcf(&run(&reads), false);
    assert_eq!(v.len(), 2);
    assert_eq!(v[0][4], "N]c1:33000]");
    assert!(v[0][7].contains("BND_TYPE=INV_LIKE;STRANDS=++"));
}

#[test]
fn translocations_are_written_with_the_brackets_of_each_pair_of_strands() {
    // kept sides: left and right, from reads of either strand
    let reads = split("a", 2, &[("c1", 25_000, 5000, '+'), ("c2", 40_000, 5000, '+')])
        + &split("b", 2, &[("c2", 40_000, 5000, '-'), ("c1", 25_000, 5000, '-')])
        // left and left
        + &split("c", 3, &[("c1", 45_000, 5000, '+'), ("c2", 55_000, 5000, '-')])
        // right and left
        + &split("d", 3, &[("c2", 20_000, 5000, '+'), ("c1", 65_000, 5000, '+')])
        // right and right
        + &split("e", 3, &[("c1", 75_000, 5000, '-'), ("c2", 70_000, 5000, '+')]);
    let v = vcf(&run(&reads), false);
    let seen: Vec<String> = v
        .iter()
        .map(|r| format!("{} {} {} {}", r[0], r[1], r[2], r[4]))
        .collect();
    assert_eq!(
        seen,
        [
            "c1 30000 severus_BND0_1 N[c2:40001[",
            "c1 50000 severus_BND1_1 N]c2:60000]",
            "c1 65001 severus_BND2_1 ]c2:25000]N",
            "c1 75001 severus_BND3_1 [c2:70001[N",
            "c2 25000 severus_BND2_2 N[c1:65001[",
            "c2 40001 severus_BND0_2 ]c1:30000]N",
            "c2 60000 severus_BND1_2 N]c1:50000]",
            "c2 70001 severus_BND3_2 [c1:75001[N",
        ]
    );
    assert_eq!(
        v[0][7],
        "PRECISE;SVTYPE=BND;MATE_ID=severus_BND0_2;BND_TYPE=INTER_CHR;STRANDS=+-;MAPQ=60"
    );
    assert!(v[5][7].contains("MATE_ID=severus_BND0_1;BND_TYPE=INTER_CHR;STRANDS=-+"));
    assert!(v[0][9].ends_with(":4"));
}

#[test]
fn bases_between_the_two_sides_of_a_junction_are_counted() {
    let reads = split(
        "a",
        3,
        &[
            ("c1", 25_000, 5000, '+'),
            ("*", 0, 120, '+'),
            ("c2", 40_000, 5000, '+'),
        ],
    );
    let v = vcf(&run(&reads), false);
    assert!(v[0][7].contains(";INSLEN=120;"), "{}", v[0][7]);
}

#[test]
fn an_insertion_is_written_with_its_bases_after_an_n() {
    let inserted = sim::genome(300, 9);
    let reads =
        insertion("i", 4, 30_000, &inserted) + &split("ref", 4, &[("c1", 25_000, 10_000, '+')]);
    let calls = run(&reads);
    let v = vcf(&calls, false);
    assert_eq!(v.len(), 1);
    let alt = format!("N{}", String::from_utf8(inserted).unwrap());
    assert_eq!(v[0][1..5], ["30000", "severus_INS0", "N", &alt]);
    assert_eq!(v[0][7], "PRECISE;SVTYPE=INS;SVLEN=300;MAPQ=60");
    assert_eq!(v[0][9], "0/1:0.50:0.50,0.00,0.00:4:4");
    let without = output::vcf(&calls, &names(&calls), false, false);
    assert!(without.contains("\tN\t<INS>\t"));
}

#[test]
fn long_clips_at_an_insertion_count_for_its_cluster_but_not_as_its_reads() {
    let inserted = sim::genome(300, 9);
    let two = insertion("i", 2, 30_000, &inserted);
    assert!(run(&two).events.is_empty());
    // a third read stops at the place with 2000 bases that align nowhere
    let clipped = two + &split("c", 1, &[("c1", 22_000, 8000, '+'), ("*", 0, 2000, '+')]);
    assert_eq!(filters(&run(&clipped)), ["c1:30000 INS FAIL_LOWSUPP"]);
}
