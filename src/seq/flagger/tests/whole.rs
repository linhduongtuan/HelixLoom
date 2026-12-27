//! From a made-up assembly and reads simulated from a made-up truth to the calls: what the program is for.
//!
//! The assembly differs from the truth in three planted ways. A region present once in the assembly and twice in the truth (collapsed:
//! the reads of both copies pile up on it). A region present twice in the assembly and once in the truth (falsely duplicated: the reads
//! split between the copies; the copies differ from the truth by single bases, about one in 80, at places of their own, as copies that
//! are not identical do, so that a read is nearer to one or to the other by chance: two copies that were exactly the same would give every
//! read to the first, since the mapper puts equal chains in the order of the targets). A region that is in the assembly and not in the
//! truth (wrong: no read).

use super::sim::Folder;
use crate::seq::flagger::cli::run_inner;
use crate::seq::minimap::sim::{genome, read, Rng};

const WINDOW: usize = 250;
const READ_LEN: usize = 1000;
const DEPTH: usize = 40;
/// The least share of the inner windows of a region that are called as planted: for the copies of a false duplication, and for the rest.
const DUP_BOUND: f64 = 0.75;
const SURE_BOUND: f64 = 0.9;

fn change(b: u8) -> u8 {
    match b {
        b'A' => b'C',
        b'C' => b'G',
        b'G' => b'T',
        _ => b'A',
    }
}

/// `seq` with a different base at every place where `place % every == offset`.
fn snps(seq: &[u8], every: usize, offset: usize) -> Vec<u8> {
    seq.iter()
        .enumerate()
        .map(|(i, &b)| if i % every == offset { change(b) } else { b })
        .collect()
}

fn fasta(contigs: &[(&str, &[u8])]) -> String {
    contigs
        .iter()
        .map(|(n, s)| format!(">{n}\n{}\n", String::from_utf8_lossy(s)))
        .collect()
}

fn fastq(reads: &[Vec<u8>]) -> String {
    reads
        .iter()
        .enumerate()
        .map(|(i, r)| {
            format!(
                "@read{i}\n{}\n+\n{}\n",
                String::from_utf8_lossy(r),
                "I".repeat(r.len())
            )
        })
        .collect()
}

/// The reads: `DEPTH` times the truth, from either strand, with errors at a few in a thousand bases of each kind.
fn reads_of(truth: &[u8], seed: u32) -> Vec<Vec<u8>> {
    let mut rng = Rng::new(seed);
    let n = truth.len() * DEPTH / READ_LEN;
    (0..n)
        .map(|_| {
            let start = rng.below(truth.len() - READ_LEN);
            let rev = rng.chance(0.5);
            read(truth, start, READ_LEN, rev, 0.003, &mut rng)
        })
        .collect()
}

/// The blocks of the BED of one contig as `(start, end, label)`.
fn blocks(bed: &str, contig: &str) -> Vec<(usize, usize, String)> {
    bed.lines()
        .filter(|l| !l.starts_with("track"))
        .filter_map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            (f[0] == contig).then(|| {
                (
                    f[1].parse().unwrap(),
                    f[2].parse().unwrap(),
                    f[3].to_string(),
                )
            })
        })
        .collect()
}

/// Of the windows lying inside `[start, end)` and at least `margin` from both ends, the share that are called `label`.
fn share(
    blocks: &[(usize, usize, String)],
    start: usize,
    end: usize,
    margin: usize,
    label: &str,
) -> f64 {
    let (mut inside, mut right) = (0, 0);
    for w in (start + margin..end - margin).step_by(WINDOW) {
        let mid = w + WINDOW / 2;
        if let Some(b) = blocks.iter().find(|b| b.0 <= mid && mid < b.1) {
            inside += 1;
            right += usize::from(b.2 == label);
        }
    }
    right as f64 / inside.max(1) as f64
}

/// The files of the made-up case: the assembly, and the reads taken from the truth (which the assembly differs from in the three ways
/// planted).
struct Made {
    assembly: String,
    reads: String,
}

/// Writes the files in `folder`.
fn made(folder: &Folder) -> Made {
    let (u1, c, u2) = (genome(8000, 1), genome(6000, 2), genome(8000, 3));
    let (d, u3, e, u4) = (
        genome(6000, 4),
        genome(8000, 5),
        genome(6000, 6),
        genome(8000, 7),
    );
    let (d1, d2) = (snps(&d, 80, 10), snps(&d, 80, 50));
    let c2 = snps(&c, 100, 37);
    let asm1 = [u1.clone(), c.clone(), u2.clone(), d1, u3.clone()].concat();
    let asm2 = [d2, e, u4.clone()].concat();
    let truth = [u1, c, c2, u2, d, u3, u4].concat();
    Made {
        assembly: folder.put("asm.fa", fasta(&[("asm1", &asm1), ("asm2", &asm2)])),
        reads: folder.put("reads.fq", fastq(&reads_of(&truth, 99))),
    }
}

/// Runs the command on the case with `extra` options, into the folder `out` of `folder`; the lines it said and the BED.
fn flag(folder: &Folder, m: &Made, out: &str, extra: &[&str]) -> (Vec<String>, String) {
    let dir = folder.path(out);
    let window = WINDOW.to_string();
    let mut args = vec![
        "--assembly",
        &m.assembly,
        "--reads",
        &m.reads,
        "--output-dir",
        &dir,
        "--window-len",
        &window,
    ];
    args.extend_from_slice(extra);
    let said = run_inner(&args.into_iter().map(String::from).collect::<Vec<_>>()).unwrap();
    (
        said,
        folder.read(&format!("{out}/final_flagger_prediction.bed")),
    )
}

/// The share of the inner windows of the two copies of `d` that are called `label`: copy 1 on `asm1`, copy 2 on `asm2`.
fn copies(bed: &str, label: &str) -> (f64, f64) {
    let (a1, a2) = (blocks(bed, "asm1"), blocks(bed, "asm2"));
    (
        share(&a1, 22000, 28000, READ_LEN, label),
        share(&a2, 0, 6000, READ_LEN, label),
    )
}

#[test]
fn planted_collapse_false_duplication_and_wrong_region_are_called_and_the_rest_is_haploid() {
    let folder = Folder::new("whole");
    let m = made(&folder);
    let cov = folder.path("made.cov");
    let (said, bed) = flag(&folder, &m, "out", &["--write-cov", &cov]);
    println!("{}\n{bed}", said.join("\n"));
    let (a1, a2) = (blocks(&bed, "asm1"), blocks(&bed, "asm2"));
    let checks = [
        ("asm1 unique 1", &a1, 0, 8000, "Hap"),
        ("asm1 collapsed", &a1, 8000, 14000, "Col"),
        ("asm1 unique 2", &a1, 14000, 22000, "Hap"),
        ("asm1 duplicated copy 1", &a1, 22000, 28000, "Dup"),
        ("asm1 unique 3", &a1, 28000, 36000, "Hap"),
        ("asm2 duplicated copy 2", &a2, 0, 6000, "Dup"),
        ("asm2 wrong region", &a2, 6000, 12000, "Err"),
        ("asm2 unique 4", &a2, 12000, 20000, "Hap"),
    ];
    let shares: Vec<f64> = checks
        .iter()
        .map(|&(_, b, start, end, label)| share(b, start, end, READ_LEN, label))
        .collect();
    for (&(what, _, _, _, label), s) in checks.iter().zip(&shares) {
        println!("{what}: {s:.3} of the inner windows are {label}");
    }
    // Measured: 1.000 for every region but the two copies, which are 0.812 and 0.875 (a copy whose reads are split by the mapper has
    // a coverage that wanders about half, and a window or two goes to Hap). The bounds are under what was measured, not tuned to it.
    for (&(what, _, _, _, label), s) in checks.iter().zip(&shares) {
        let bound = if label == "Dup" {
            DUP_BOUND
        } else {
            SURE_BOUND
        };
        assert!(
            *s >= bound,
            "{what}: only {s:.3} of the inner windows are {label}, under {bound}"
        );
    }
    // the coverage file that the run made gives the same calls when it is read back
    let again = folder.path("again");
    let window = WINDOW.to_string();
    run_inner(
        &[
            "--cov",
            &cov,
            "--output-dir",
            &again,
            "--window-len",
            &window,
        ]
        .map(String::from),
    )
    .unwrap();
    assert_eq!(folder.read("again/final_flagger_prediction.bed"), bed);
}

#[test]
fn counting_secondary_alignments_puts_each_read_on_both_copies_and_the_false_duplication_is_called_haploid(
) {
    let folder = Folder::new("whole-secondary");
    let m = made(&folder);
    let (said, bed) = flag(&folder, &m, "counted", &["--count-secondary"]);
    println!("{}", said.join("\n"));
    let (dup1, dup2) = copies(&bed, "Dup");
    let (hap1, hap2) = copies(&bed, "Hap");
    println!("secondary counted: Dup {dup1:.3} {dup2:.3}, Hap {hap1:.3} {hap2:.3}");
    assert!(
        said.iter()
            .any(|l| l.contains("secondary alignments were counted")),
        "{said:?}"
    );
    // Measured: both copies 0.000 Dup and 1.000 Hap (and without the option, 0.812 and 0.875 Dup: the test above).
    assert!(dup1 < 0.25 && dup2 < 0.25, "{dup1} {dup2}");
}
