//! Tests on made-up alleles and reads simulated from a chosen genotype: the truth is known, and no real allele or read is needed.

use super::align::{align, stats, Op, BAND};
use super::cli;
use super::extract::{candidates, index, low_complexity};
use super::geno::{parse_allele_name, read_weight, Params};
use super::kmer::{revcom, Kmer};
use super::run::{genotype, parse_reference, Outcome, RefSeq};
use super::select::upper_tail;
use crate::seq::minimap::sim::{genome, noisy, Rng};
use crate::seq::variants::reads::Read;
use std::path::PathBuf;

const LEN: usize = 600;

/// `series` alleles of a gene named `gene`: one random sequence, and in each allele a third of its variable sites changed, so that any two
/// alleles differ at some sites and a read of 100 bases usually holds one.
fn family(gene: &str, series: usize, seed: u32) -> Vec<RefSeq> {
    let base = genome(LEN, seed);
    (0..series)
        .map(|s| {
            let mut seq = base.clone();
            for (j, p) in (40..LEN - 40).step_by(60).enumerate() {
                if j % series == s {
                    seq[p] = match seq[p] {
                        b'A' => b'C',
                        b'C' => b'G',
                        b'G' => b'T',
                        _ => b'A',
                    };
                }
            }
            RefSeq {
                name: format!("{gene}*{:03}01", s + 1),
                seq,
                exons: Vec::new(),
            }
        })
        .collect()
}

fn single(allele: &[u8], n: usize, seed: u32) -> Vec<Read> {
    let mut r = Rng::new(seed);
    (0..n)
        .map(|i| {
            let start = r.below(allele.len() - 100 + 1);
            let part = noisy(&allele[start..start + 100], 0.005, 0.0, 0.0, &mut r);
            let seq = if r.chance(0.5) { revcom(&part) } else { part };
            Read {
                name: format!("s{seed}_{i}"),
                seq,
                qual: Vec::new(),
            }
        })
        .collect()
}

/// Pairs from fragments of 300 bases: the first 100 and the last 100, the last on the other strand, the whole fragment on either strand.
fn pairs(allele: &[u8], n: usize, seed: u32) -> (Vec<Read>, Vec<Read>) {
    let mut r = Rng::new(seed);
    let (mut a, mut b) = (Vec::new(), Vec::new());
    for i in 0..n {
        let start = r.below(allele.len() - 300 + 1);
        let frag = allele[start..start + 300].to_vec();
        let frag = if r.chance(0.5) { revcom(&frag) } else { frag };
        let m1 = noisy(&frag[..100], 0.005, 0.0, 0.0, &mut r);
        let m2 = revcom(&noisy(&frag[200..], 0.005, 0.0, 0.0, &mut r));
        let mk = |seq: Vec<u8>, m: u8| Read {
            name: format!("p{seed}_{i}/{m}"),
            seq,
            qual: Vec::new(),
        };
        a.push(mk(m1, 1));
        b.push(mk(m2, 2));
    }
    (a, b)
}

/// The fields of the line of a gene: name, number, then names, abundance and quality of the first allele and of the second, then the rest.
fn line(out: &Outcome, gene: &str) -> Vec<String> {
    let l = out
        .genotype
        .lines()
        .find(|l| l.split('\t').next() == Some(gene))
        .unwrap_or_else(|| panic!("no line for {gene}:\n{}", out.genotype));
    l.split('\t').map(str::to_string).collect()
}

fn alleles_of(refs: &[RefSeq], picks: &[(usize, usize)]) -> Vec<Vec<u8>> {
    picks.iter().map(|&(_, i)| refs[i].seq.clone()).collect()
}

fn run(refs: &[RefSeq], reads: &[Read]) -> Outcome {
    genotype(refs, reads, None, Params::default(), false).unwrap()
}

#[test]
fn the_alignment_of_equal_pieces_is_all_matches() {
    let s = genome(60, 1);
    assert_eq!(stats(&align(&s, &s, BAND)), (60, 0, 0));
}

#[test]
fn a_base_that_differs_is_one_mismatch_and_an_n_matches() {
    let mut p = genome(40, 2);
    let t = p.clone();
    p[20] = if p[20] == b'A' { b'C' } else { b'A' };
    assert_eq!(stats(&align(&t, &p, BAND)), (39, 1, 0));
    p[20] = b'N';
    assert_eq!(stats(&align(&t, &p, BAND)), (40, 0, 0));
}

#[test]
fn a_deleted_base_is_one_gap_in_the_read() {
    let t = genome(50, 3);
    let mut p = t.clone();
    p.remove(25);
    let ops = align(&t, &p, BAND);
    assert_eq!(stats(&ops), (49, 0, 1));
    assert_eq!(ops.iter().filter(|&&o| o == Op::Delete).count(), 1);
}

#[test]
fn an_empty_piece_has_no_alignment() {
    assert!(align(b"", b"ACGT", BAND).is_empty());
    assert!(align(b"ACGT", b"", BAND).is_empty());
}

#[test]
fn a_kmer_with_an_n_is_not_valid_until_it_is_past() {
    let mut k = Kmer::new(4);
    for c in *b"ACGN" {
        k.append(c);
    }
    assert!(!k.valid());
    for c in *b"ACG" {
        k.append(c);
    }
    assert!(!k.valid());
    k.append(b'T');
    assert!(k.valid());
}

#[test]
fn the_canonical_kmer_is_the_same_on_both_strands() {
    let s = b"ACGTTGCAAGCT";
    let (mut f, mut r) = (Kmer::new(12), Kmer::new(12));
    s.iter().for_each(|&c| f.append(c));
    revcom(s).iter().for_each(|&c| r.append(c));
    assert_eq!(f.canonical(), r.canonical());
}

#[test]
fn allele_names_split_into_gene_and_series() {
    let p = |n: &str, u: i32, d: Option<char>, f: u8| parse_allele_name(n, u, d, f);
    assert_eq!(
        p("KIR2DL1*0010101", -1, None, 0),
        ("KIR2DL1".into(), "KIR2DL1*001".into())
    );
    assert_eq!(
        p("HLA-A*01:01:01:01", -1, None, 0),
        ("HLA-A".into(), "HLA-A*01:01:01".into())
    );
    assert_eq!(
        p("HLA-A*01:01:01:01", 2, Some(':'), 0),
        ("HLA-A".into(), "HLA-A*01:01".into())
    );
    assert_eq!(
        p("KIR2DL1*0010101", -1, None, 1),
        ("KIR2DL1".into(), "KIR2DL1*00101".into())
    );
    assert_eq!(p("NoStar", -1, None, 0), ("NoStar".into(), "NoStar".into()));
}

#[test]
fn the_upper_tail_of_the_normal_distribution() {
    assert!((upper_tail(0.0) - 0.5).abs() < 1e-6);
    assert!((upper_tail(1.96) - 0.0249979).abs() < 1e-5);
    assert!((upper_tail(-1.96) - 0.9750021).abs() < 1e-5);
    assert_eq!(upper_tail(30.0), 0.0);
}

#[test]
fn a_read_counts_less_the_less_it_is_like_the_allele() {
    assert_eq!(read_weight(1.0, 0.8, false, false), 1.0);
    assert_eq!(read_weight(0.96, 0.8, false, false), 1.0);
    assert_eq!(read_weight(0.92, 0.8, false, false), 0.5);
    assert_eq!(read_weight(0.87, 0.8, false, false), 0.1);
    assert_eq!(read_weight(0.80, 0.8, false, false), 0.01);
    assert_eq!(read_weight(1.0, 0.8, true, true), 0.05);
    // At -s 0.97 the steps are 0.01 wide, not 0.0075.
    assert_eq!(read_weight(0.985, 0.97, false, false), 0.5);
}

#[test]
fn a_heterozygous_gene_is_called_with_both_alleles() {
    let refs = family("GENEA", 3, 11);
    let truth = alleles_of(&refs, &[(0, 0), (0, 2)]);
    let reads: Vec<Read> = truth
        .iter()
        .enumerate()
        .flat_map(|(i, a)| single(a, 150, 100 + i as u32))
        .collect();
    let l = line(&run(&refs, &reads), "GENEA");
    assert_eq!(l[1], "2", "{l:?}");
    let mut names = [l[2].clone(), l[5].clone()];
    names.sort();
    assert_eq!(names, ["GENEA*001", "GENEA*003"], "{l:?}");
    assert!(
        l[4].parse::<i32>().unwrap() >= 30 && l[7].parse::<i32>().unwrap() >= 30,
        "{l:?}"
    );
}

#[test]
fn a_homozygous_gene_is_called_with_one_allele_and_an_empty_second() {
    let refs = family("GENEA", 3, 12);
    let reads = single(&refs[1].seq, 300, 200);
    let l = line(&run(&refs, &reads), "GENEA");
    assert_eq!(&l[1..3], ["1", "GENEA*002"], "{l:?}");
    assert_eq!(&l[5..8], [".", "0", "-1"], "{l:?}");
    assert_eq!(l[4], "60", "{l:?}");
}

#[test]
fn the_genes_of_a_reference_are_called_each_from_its_own_reads() {
    let mut refs = family("GENEA", 3, 13);
    refs.extend(family("GENEB", 2, 14));
    refs.extend(family("GENEC", 2, 15));
    let mut reads = Vec::new();
    reads.extend(single(&refs[0].seq, 150, 301));
    reads.extend(single(&refs[1].seq, 150, 302));
    reads.extend(single(&refs[4].seq, 300, 303));
    let out = run(&refs, &reads);
    assert_eq!(line(&out, "GENEA")[1], "2");
    let b = line(&out, "GENEB");
    assert_eq!(&b[1..3], ["1", "GENEB*002"], "{b:?}");
    // No read belongs to GENEC.
    assert_eq!(
        line(&out, "GENEC"),
        ["GENEC", "0", ".", "0", "-1", ".", "0", "-1", ""]
    );
}

#[test]
fn a_few_reads_of_a_third_series_are_left_out() {
    let refs = family("GENEA", 3, 16);
    let mut reads = single(&refs[0].seq, 200, 401);
    reads.extend(single(&refs[1].seq, 200, 402));
    reads.extend(single(&refs[2].seq, 4, 403));
    let l = line(&run(&refs, &reads), "GENEA");
    let mut names = [l[2].clone(), l[5].clone()];
    names.sort();
    assert_eq!(names, ["GENEA*001", "GENEA*002"], "{l:?}");
}

#[test]
fn reads_in_pairs_give_the_same_genotype() {
    let refs = family("GENEA", 3, 17);
    let (a1, a2) = pairs(&refs[0].seq, 80, 501);
    let (b1, b2) = pairs(&refs[2].seq, 80, 502);
    let first: Vec<Read> = a1.into_iter().chain(b1).collect();
    let second: Vec<Read> = a2.into_iter().chain(b2).collect();
    let out = genotype(&refs, &first, Some(&second), Params::default(), false).unwrap();
    let l = line(&out, "GENEA");
    let mut names = [l[2].clone(), l[5].clone()];
    names.sort();
    assert_eq!(l[1], "2", "{l:?}");
    assert_eq!(names, ["GENEA*001", "GENEA*003"], "{l:?}");
    assert!(out.aligned.iter().filter(|&&a| a).count() >= 150);
}

#[test]
fn alleles_the_reads_cannot_tell_apart_are_reported_together() {
    // Two alleles that are the same where the reads are from.
    let mut refs = family("GENEA", 2, 18);
    let shared = refs[0].seq[..200].to_vec();
    refs[1].seq[..200].copy_from_slice(&shared);
    let reads = single(&refs[0].seq[..200], 200, 601);
    let l = line(&run(&refs, &reads), "GENEA");
    assert!(
        l[2].contains("GENEA*001") && l[2].contains("GENEA*002"),
        "{l:?}"
    );
}

#[test]
fn identical_alleles_count_as_one_in_the_reference() {
    let mut refs = family("GENEA", 2, 19);
    refs.push(RefSeq {
        name: "GENEA*00102".to_string(),
        seq: refs[0].seq.clone(),
        exons: Vec::new(),
    });
    let set = super::run::reference_set(&refs, 11, 0.8, false);
    assert_eq!(set.seqs.len(), 2);
    assert_eq!(set.seqs[0].weight, 2);
}

#[test]
fn a_reference_without_a_sequence_is_refused() {
    assert!(parse_reference(">only_a_header\n").is_err());
    assert!(parse_reference("").is_err());
}

#[test]
fn the_exons_of_a_header_are_read_only_when_it_is_numbers() {
    let r = parse_reference(">A*01 2 0 99 150 249\nACGT\n>B*01 chr6 29942532 29945884 +\nACGT\n")
        .unwrap();
    assert_eq!(r[0].exons, vec![(0, 99), (150, 249)]);
    assert!(r[1].exons.is_empty());
    assert_eq!(r[1].name, "B*01");
    // As in T1K the first number is skipped and the rest are pairs; a last odd number is left out; a backwards, negative or huge pair is dropped.
    let e = |c: &str| super::seqset::exons_of(c);
    assert_eq!(e("2 0 99 150 249 7"), vec![(0, 99), (150, 249)]);
    assert_eq!(e("3 0 99"), vec![(0, 99)]);
    assert_eq!(e("2 5 3 -4 9 0 2147483647"), Vec::new());
    assert!(e("").is_empty() && e("7").is_empty());
}

#[test]
fn reads_that_do_not_come_from_the_genes_are_not_candidates() {
    let refs = family("GENEA", 2, 20);
    let pairs: Vec<(String, Vec<u8>)> = refs
        .iter()
        .map(|r| (r.name.clone(), r.seq.clone()))
        .collect();
    let mut reads = single(&refs[0].seq, 50, 701);
    reads.extend((0..50).map(|i| Read {
        name: format!("x{i}"),
        seq: genome(100, 9000 + i),
        qual: Vec::new(),
    }));
    let set = index(&pairs, &reads, false, 0.8);
    let keep = candidates(&set, &reads, None);
    assert!(keep[..50].iter().filter(|&&k| k).count() >= 48);
    assert!(keep[50..].iter().all(|&k| !k));
}

#[test]
fn a_pair_is_a_candidate_when_one_mate_is() {
    let refs = family("GENEA", 2, 21);
    let pairs_: Vec<(String, Vec<u8>)> = refs
        .iter()
        .map(|r| (r.name.clone(), r.seq.clone()))
        .collect();
    let (a, _) = pairs(&refs[0].seq, 20, 801);
    let other: Vec<Read> = (0..20)
        .map(|i| Read {
            name: format!("o{i}"),
            seq: genome(100, 8000 + i),
            qual: Vec::new(),
        })
        .collect();
    let set = index(&pairs_, &a, true, 0.8);
    assert!(
        candidates(&set, &other, Some(&a))
            .iter()
            .filter(|&&k| k)
            .count()
            >= 18
    );
    assert!(candidates(&set, &other, Some(&other)).iter().all(|&k| !k));
}

#[test]
fn a_read_of_one_base_is_low_complexity() {
    assert!(low_complexity(&[b'A'; 100]));
    assert!(low_complexity(b"ACGT"));
    assert!(low_complexity(&[b'N'; 20]));
    assert!(!low_complexity(&genome(100, 5)));
}

// -- the command line -------------------------------------------------------------------------------------------------------------------

fn args(a: &[&str]) -> Vec<String> {
    a.iter().map(|s| s.to_string()).collect()
}

fn folder(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("helixloom-t1k-{name}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

fn fasta_of(refs: &[RefSeq]) -> String {
    refs.iter()
        .map(|r| format!(">{}\n{}\n", r.name, String::from_utf8_lossy(&r.seq)))
        .collect()
}

fn fastq_of(reads: &[Read]) -> String {
    reads
        .iter()
        .map(|r| {
            format!(
                "@{}\n{}\n+\n{}\n",
                r.name,
                String::from_utf8_lossy(&r.seq),
                "I".repeat(r.seq.len())
            )
        })
        .collect()
}

#[test]
fn the_command_writes_the_files_of_a_genotype() {
    let dir = folder("run");
    let refs = family("GENEA", 3, 31);
    let reads: Vec<Read> = [0, 2]
        .iter()
        .flat_map(|&i| single(&refs[i].seq, 150, 900 + i as u32))
        .collect();
    std::fs::write(dir.join("ref.fa"), fasta_of(&refs)).unwrap();
    std::fs::write(dir.join("reads.fq"), fastq_of(&reads)).unwrap();
    let d = |f: &str| dir.join(f).display().to_string();
    let code = cli::run(&args(&[
        "-f",
        &d("ref.fa"),
        "-u",
        &d("reads.fq"),
        "-o",
        "out",
        "--od",
        &d("res"),
    ]));
    assert_eq!(code, 0);
    let g = std::fs::read_to_string(dir.join("res/out_genotype.tsv")).unwrap();
    assert!(g.starts_with("GENEA\t2\t"), "{g}");
    let a = std::fs::read_to_string(dir.join("res/out_allele.tsv")).unwrap();
    assert!(
        a.contains("GENEA*00101 ") && a.contains("GENEA*00301 "),
        "{a}"
    );
    let fq = std::fs::read_to_string(dir.join("res/out_candidate.fq")).unwrap();
    assert!(fq.starts_with('@') && fq.contains("\n+\nIIII"), "{fq}");
    assert!(std::fs::read_to_string(dir.join("res/out_aligned.fa"))
        .unwrap()
        .starts_with('>'));
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn the_command_takes_reads_in_pairs() {
    let dir = folder("pairs");
    let refs = family("GENEA", 2, 32);
    let (a1, a2) = pairs(&refs[0].seq, 100, 950);
    std::fs::write(dir.join("ref.fa"), fasta_of(&refs)).unwrap();
    std::fs::write(dir.join("r_1.fq"), fastq_of(&a1)).unwrap();
    std::fs::write(dir.join("r_2.fq"), fastq_of(&a2)).unwrap();
    let d = |f: &str| dir.join(f).display().to_string();
    let code = cli::run(&args(&[
        "-f",
        &d("ref.fa"),
        "-1",
        &d("r_1.fq"),
        "-2",
        &d("r_2.fq"),
        "-o",
        "p",
        "--od",
        &d("res"),
        "--noExtraction",
    ]));
    assert_eq!(code, 0);
    let g = std::fs::read_to_string(dir.join("res/p_genotype.tsv")).unwrap();
    assert!(g.starts_with("GENEA\t1\tGENEA*001\t"), "{g}");
    assert!(dir.join("res/p_aligned_2.fa").exists());
    assert!(!dir.join("res/p_candidate_1.fq").exists());
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn the_command_does_not_write_over_an_input() {
    let dir = folder("overwrite");
    let refs = family("GENEA", 2, 33);
    let reads = single(&refs[0].seq, 20, 960);
    std::fs::write(dir.join("ref.fa"), fasta_of(&refs)).unwrap();
    std::fs::write(dir.join("x_genotype.tsv"), fastq_of(&reads)).unwrap();
    let d = |f: &str| dir.join(f).display().to_string();
    let before = std::fs::read_to_string(dir.join("x_genotype.tsv")).unwrap();
    let code = cli::run(&args(&[
        "-f",
        &d("ref.fa"),
        "-u",
        &d("x_genotype.tsv"),
        "-o",
        "x",
        "--od",
        &d(""),
    ]));
    assert_eq!(code, 1);
    assert_eq!(
        std::fs::read_to_string(dir.join("x_genotype.tsv")).unwrap(),
        before
    );
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn the_options_that_are_not_done_are_refused_and_the_rest_checked() {
    for flag in ["-b", "--barcode", "--stage", "--alleleWhitelist"] {
        let e = cli::run(&args(&["-f", "a", "-u", "b", flag, "x"]));
        assert_eq!(e, 1, "{flag}");
    }
    assert_eq!(cli::run(&args(&["-f", "a"])), 1);
    assert_eq!(
        cli::run(&args(&["-f", "a", "-1", "x", "-2", "y", "-u", "z"])),
        1
    );
    assert_eq!(
        cli::run(&args(&["-f", "a", "-u", "b", "--preset", "nonsense"])),
        1
    );
    assert_eq!(cli::run(&args(&["-f", "a", "-u", "b", "-s", "high"])), 1);
    assert_eq!(cli::run(&args(&["--help"])), 0);
}

#[test]
fn a_difference_in_an_intron_counts_against_an_allele_unless_it_is_relaxed() {
    // Two alleles with exons at 0..199 and 300..599, that differ at one base of the intron between them.
    let mut refs = family("GENEA", 1, 41);
    refs[0].exons = vec![(0, 199), (300, 599)];
    let mut b = refs[0].clone();
    b.name = "GENEA*00201".to_string();
    b.seq[250] = if b.seq[250] == b'A' { b'C' } else { b'A' };
    refs.push(b);
    let mut r = Rng::new(42);
    let reads: Vec<Read> = (0..150)
        .map(|i| {
            let start = 151 + r.below(100);
            Read {
                name: format!("i{i}"),
                seq: refs[0].seq[start..start + 100].to_vec(),
                qual: Vec::new(),
            }
        })
        .collect();
    let strict = genotype(&refs, &reads, None, Params::default(), false).unwrap();
    let l = line(&strict, "GENEA");
    assert_eq!((l[1].as_str(), l[2].as_str()), ("1", "GENEA*001"), "{l:?}");
    let relaxed = genotype(&refs, &reads, None, Params::default(), true).unwrap();
    let l = line(&relaxed, "GENEA");
    assert!(
        l[2].contains("GENEA*001") && l[2].contains("GENEA*002"),
        "{l:?}"
    );
}

#[test]
fn an_n_in_an_allele_is_not_spanned_but_the_rest_of_the_allele_is_read() {
    let mut refs = family("GENEA", 2, 43);
    let truth = refs[1].seq.clone();
    refs[1].seq[300..310].fill(b'N');
    refs[0].seq[300..310].fill(b'N');
    let l = line(&run(&refs, &single(&truth, 300, 1001)), "GENEA");
    assert_eq!(&l[1..3], ["1", "GENEA*002"], "{l:?}");
}

#[test]
fn a_third_allele_with_as_many_reads_as_the_others_is_not_lost() {
    let refs = family("GENEA", 3, 44);
    let mut reads = single(&refs[0].seq, 150, 1101);
    reads.extend(single(&refs[1].seq, 150, 1102));
    reads.extend(single(&refs[2].seq, 150, 1103));
    let l = line(&run(&refs, &reads), "GENEA");
    let all = l[2..].join(" ");
    for n in ["GENEA*001", "GENEA*002", "GENEA*003"] {
        assert!(all.contains(n), "{n} missing: {l:?}");
    }
}

#[test]
fn a_gene_with_less_abundance_than_cov_is_given_no_quality() {
    let refs = family("GENEA", 2, 45);
    let reads = single(&refs[0].seq, 100, 1201);
    let params = Params {
        cov: 1e9,
        ..Params::default()
    };
    let out = genotype(&refs, &reads, None, params, false).unwrap();
    let l = line(&out, "GENEA");
    assert_eq!(
        (l[1].as_str(), l[2].as_str(), l[4].as_str()),
        ("1", "GENEA*001", "0"),
        "{l:?}"
    );
}

#[test]
fn a_read_that_fits_more_alleles_than_n_is_not_used() {
    let mut refs = family("GENEA", 2, 46);
    let shared = refs[0].seq[..200].to_vec();
    refs[1].seq[..200].copy_from_slice(&shared);
    let reads = single(&refs[0].seq[..200], 100, 1301);
    let params = Params {
        max_assign: 1,
        ..Params::default()
    };
    let out = genotype(&refs, &reads, None, params, false).unwrap();
    assert_eq!(line(&out, "GENEA")[1], "0");
}

#[test]
fn a_read_is_stretched_over_its_allele_and_scored_by_the_bases_that_agree() {
    let allele = genome(LEN, 47);
    let mut set = super::seqset::SeqSet::new(11);
    set.add("GENEA*00101", &allele, 1, Vec::new());
    // Exactly the bases 100..200, on either strand: twice the 100 bases that agree.
    for part in [allele[100..200].to_vec(), revcom(&allele[100..200])] {
        let o = set.assign_read(&part, 1);
        assert_eq!(o.len(), 1, "{o:?}");
        assert_eq!(
            (o[0].seq_start, o[0].seq_end, o[0].match_cnt),
            (100, 199, 200)
        );
        assert_eq!(o[0].similarity, 1.0);
        assert_eq!(o[0].strand, if part == allele[100..200] { 1 } else { -1 });
    }
    // One base that differs near the end of the read: 99 agree, and the read is still stretched to its last base.
    let mut part = allele[300..400].to_vec();
    part[95] = if part[95] == b'A' { b'C' } else { b'A' };
    let o = set.assign_read(&part, 1);
    assert_eq!(
        (o[0].seq_start, o[0].seq_end, o[0].match_cnt),
        (300, 399, 198)
    );
    // A read that runs 10 bases past the start of the allele is credited the 10 bases as if they agreed.
    let mut over = genome(10, 99);
    over.extend_from_slice(&allele[..90]);
    let o = set.assign_read(&over, 1);
    assert_eq!(
        (o[0].seq_start, o[0].left_clip, o[0].match_cnt),
        (0, 10, 200),
        "{o:?}"
    );
    // Not a read of this allele.
    assert!(set.assign_read(&genome(100, 98), 1).is_empty());
}

#[test]
fn odd_input_gives_an_answer_or_an_error_and_never_a_panic() {
    let refs = family("GENEA", 2, 51);
    let read = |s: &[u8]| Read {
        name: "r".into(),
        seq: s.to_vec(),
        qual: Vec::new(),
    };
    let odd: Vec<Read> = vec![
        read(b""),
        read(b"A"),
        read(b"ACGT"),
        read(&[b'N'; 100]),
        read(&refs[0].seq[..10]),
        read(&refs[0].seq[..11]),
        read(&refs[0].seq[..12]),
        read(&refs[0].seq),
        read(&[refs[0].seq.clone(), refs[0].seq.clone()].concat()),
        read(b"acgtnacgtRYKM acgt"),
    ];
    // No reads, reads that are too short, and every odd read alone and together.
    let _ = genotype(&refs, &[], None, Params::default(), false);
    for r in &odd {
        let _ = genotype(
            &refs,
            std::slice::from_ref(r),
            None,
            Params::default(),
            false,
        );
    }
    let _ = genotype(&refs, &odd, None, Params::default(), true);
    let _ = genotype(&refs, &odd, Some(&odd), Params::default(), false);
    // Odd alleles: empty, shorter than k, a name with no star, the same name twice, exons that run past the end or backwards.
    let mut weird = refs.clone();
    weird.push(RefSeq {
        name: "SHORT*001".into(),
        seq: b"ACGT".to_vec(),
        exons: Vec::new(),
    });
    weird.push(RefSeq {
        name: "EMPTY*001".into(),
        seq: Vec::new(),
        exons: Vec::new(),
    });
    weird.push(RefSeq {
        name: "NOSTAR".into(),
        seq: genome(300, 52),
        exons: Vec::new(),
    });
    weird.push(refs[0].clone());
    weird.push(RefSeq {
        name: "EX*001".into(),
        seq: genome(300, 53),
        exons: vec![(250, 999), (10, 5)],
    });
    let reads = single(&refs[0].seq, 50, 1401);
    let _ = genotype(&weird, &reads, None, Params::default(), true);
    let _ = genotype(&weird, &odd, Some(&odd), Params::default(), false);
    for p in [
        Params {
            digit_units: 0,
            ..Params::default()
        },
        Params {
            digit_units: 999,
            ..Params::default()
        },
        Params {
            frac: f64::NAN,
            ..Params::default()
        },
        Params {
            ref_sim: 2.0,
            ..Params::default()
        },
        Params {
            ref_sim: -1.0,
            ..Params::default()
        },
        Params {
            cov: -1.0,
            ..Params::default()
        },
    ] {
        let _ = genotype(&refs, &reads, None, p, false);
    }
}

#[test]
fn a_gene_of_four_series_gives_the_same_answer_every_time_and_the_two_main_ones_first() {
    let refs = family("GENEA", 4, 61);
    let mut reads = single(&refs[0].seq, 200, 1501);
    reads.extend(single(&refs[1].seq, 200, 1502));
    reads.extend(single(&refs[2].seq, 40, 1503));
    reads.extend(single(&refs[3].seq, 30, 1504));
    let first = run(&refs, &reads);
    for _ in 0..8 {
        let again = run(&refs, &reads);
        assert_eq!(again.genotype, first.genotype);
        assert_eq!(again.alleles, first.alleles);
    }
    let l = line(&first, "GENEA");
    let mut names = [l[2].clone(), l[5].clone()];
    names.sort();
    assert_eq!(names, ["GENEA*001", "GENEA*002"], "{l:?}");
}

/// A folder with an allele file and a reads file that the command can run on, so that a refusal can only come from what is being tried.
fn ready(name: &str) -> (PathBuf, String, String) {
    let dir = folder(name);
    let refs = family("GENEA", 2, 71);
    std::fs::write(dir.join("ref.fa"), fasta_of(&refs)).unwrap();
    std::fs::write(
        dir.join("reads.fq"),
        fastq_of(&single(&refs[0].seq, 60, 1601)),
    )
    .unwrap();
    let (r, u) = (dir.join("ref.fa"), dir.join("reads.fq"));
    (dir, r.display().to_string(), u.display().to_string())
}

#[test]
fn an_allele_name_without_a_star_is_refused_with_a_word_about_ipd_files() {
    let e = parse_reference(">HLA:HLA00001 A*01:01:01:01 3503 bp\nACGTACGTACGT\n").unwrap_err();
    assert!(
        e.contains("HLA:HLA00001") && e.contains("GENE*ALLELE"),
        "{e}"
    );
    assert!(parse_reference(">A*01:01 5 bp\nACGTACGTACGT\n").is_ok());
}

#[test]
fn options_out_of_range_or_missing_a_value_are_refused_before_any_work() {
    let (dir, r, u) = ready("badoptions");
    let res = dir.join("res").display().to_string();
    for bad in [
        &["-s", "97"][..],
        &["-s", "nan"],
        &["--frac", "nan"],
        &["--frac", "-1"],
        &["--cov", "inf"],
        &["--crossGeneRate", "-0.1"],
        &["--alleleDigitUnits", "0"],
        &["--alleleDigitUnits", "-2"],
        &["--alleleDelimiter", "ab"],
        &["--alleleDelimiter", ""],
        &["-o", "--noExtraction"],
        &["--preset", "--noExtraction"],
    ] {
        let mut a = vec!["-f", r.as_str(), "-u", u.as_str(), "--od", res.as_str()];
        a.extend_from_slice(bad);
        assert_eq!(cli::run(&args(&a)), 1, "{bad:?}");
        assert!(
            !dir.join("res").exists(),
            "{bad:?} made the folder before it refused"
        );
    }
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn the_folders_of_a_prefix_are_made_before_the_work() {
    let (dir, r, u) = ready("folders");
    let od = dir.join("res").display().to_string();
    assert_eq!(
        cli::run(&args(&["-f", &r, "-u", &u, "--od", &od, "-o", "deep/er/s"])),
        0
    );
    assert!(dir.join("res/deep/er/s_genotype.tsv").exists());
    assert!(dir.join("res/deep/er/s_aligned.fa").exists());
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn candidates_of_reads_without_qualities_are_written_as_fasta_with_the_name_to_say_so() {
    let (dir, r, _) = ready("fastacand");
    let refs = family("GENEA", 2, 71);
    let fa: String = single(&refs[0].seq, 30, 1602)
        .iter()
        .map(|x| format!(">{}\n{}\n", x.name, String::from_utf8_lossy(&x.seq)))
        .collect();
    std::fs::write(dir.join("reads.fa"), fa).unwrap();
    let (u, od) = (
        dir.join("reads.fa").display().to_string(),
        dir.join("res").display().to_string(),
    );
    assert_eq!(
        cli::run(&args(&["-f", &r, "-u", &u, "--od", &od, "-o", "s"])),
        0
    );
    assert!(std::fs::read_to_string(dir.join("res/s_candidate.fa"))
        .unwrap()
        .starts_with('>'));
    assert!(!dir.join("res/s_candidate.fq").exists());
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn a_read_that_fits_more_alleles_than_n_is_not_among_the_aligned_reads() {
    let dir = folder("maxassign");
    let mut refs = family("GENEA", 2, 72);
    let shared = refs[0].seq[..200].to_vec();
    refs[1].seq[..200].copy_from_slice(&shared);
    std::fs::write(dir.join("ref.fa"), fasta_of(&refs)).unwrap();
    std::fs::write(dir.join("reads.fq"), fastq_of(&single(&shared, 40, 1603))).unwrap();
    let d = |f: &str| dir.join(f).display().to_string();
    let run_n = |n: &str, prefix: &str| {
        let code = cli::run(&args(&[
            "-f",
            &d("ref.fa"),
            "-u",
            &d("reads.fq"),
            "--od",
            &d("res"),
            "-o",
            prefix,
            "--noExtraction",
            "-n",
            n,
        ]));
        assert_eq!(code, 0);
        std::fs::read_to_string(dir.join(format!("res/{prefix}_aligned.fa"))).unwrap()
    };
    assert!(run_n("1", "one").is_empty());
    assert!(run_n("5", "five").starts_with('>'));
    let _ = std::fs::remove_dir_all(&dir);
}
