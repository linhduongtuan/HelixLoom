//! `eval/spectra-cn.sh`: what the reads say of one assembly, or of two and of both together.

use super::plot::{svgs, Picture};
use super::{g6, hist_rows, qv_fields, Assembly, Files, Hist};
use crate::seq::kmer::{windows, Counts};
use crate::seq::par::par_map;

/// The classes of copy number of `spectra-cn` after the first, which are the k-mers of the reads that the assembly lacks.
const COPIES: [&str; 5] = ["1", "2", "3", "4", ">4"];

/// The k-mers of the reads by how often the assemblies taken together have them (0, 1, 2, 3, 4, more), and of those seen more than the
/// cut-off, how many an assembly has and how many there are.
pub struct Tally {
    pub copies: [Hist; 6],
    pub found: u64,
    pub solid: u64,
}

pub fn tally(reads: &Counts, subject: &[&Counts], cutoff: u32) -> Tally {
    let mut t = Tally {
        copies: Default::default(),
        found: 0,
        solid: 0,
    };
    for (kmer, n) in reads.iter() {
        let copies = subject
            .iter()
            .fold(0u32, |sum, a| sum.saturating_add(a.get(kmer)));
        *t.copies[copies.min(5) as usize].entry(n).or_insert(0) += 1;
        if n > cutoff {
            t.solid += 1;
            t.found += u64::from(copies > 0);
        }
    }
    t
}

/// A line of `completeness.stats`.
pub fn completeness_row(assembly: &str, set: &str, t: &Tally) -> String {
    let percent = match t.solid {
        0 => "na".to_string(),
        all => g6(100.0 * t.found as f64 / all as f64),
    };
    format!("{assembly}\t{set}\t{}\t{}\t{percent}\n", t.found, t.solid)
}

/// A `spectra-cn` histogram (`NAME.hist`) and its pictures (`PICTURE.*.svg`). `lacking` names the k-mers the assembly has not.
pub fn spectra(
    files: &mut Files,
    (name, picture): (&str, &str),
    lacking: &str,
    t: &Tally,
    bars: Vec<(usize, u64)>,
) {
    let labels: Vec<String> = std::iter::once(lacking)
        .chain(COPIES)
        .map(String::from)
        .collect();
    let mut text = String::from("Copies\tkmer_multiplicity\tCount\n");
    for (label, h) in labels.iter().zip(&t.copies) {
        hist_rows(&mut text, label, h);
    }
    files.add(&format!("{name}.hist"), text);
    let shown = Picture {
        labels,
        curves: &t.copies,
        bars,
        marks: Vec::new(),
    };
    for (style, svg) in svgs(&shown) {
        files.add(&format!("{picture}.{style}.svg"), svg);
    }
}

/// The k-mers of the assemblies that no read has: how many distinct ones, and how many places they are in.
fn unsupported(reads: &Counts, subject: &[&Counts]) -> (u64, u64) {
    let (mut distinct, mut places) = (0, 0);
    for (i, assembly) in subject.iter().enumerate() {
        for (kmer, n) in assembly.iter() {
            if reads.get(kmer) == 0 {
                places += u64::from(n);
                distinct += u64::from(subject[..i].iter().all(|before| before.get(kmer) == 0));
            }
        }
    }
    (distinct, places)
}

/// `NAME.spectra-cn.hist` of one assembly or of both, with its `only.hist`: the k-mers no read has, which are drawn at 0.
fn spectra_cn(files: &mut Files, name: &str, reads: &Counts, subject: &[&Counts], t: &Tally) {
    let (distinct, places) = unsupported(reads, subject);
    let again = places - distinct;
    files.add(
        &format!("{name}only.hist"),
        format!("1\t0\t{distinct}\n2\t0\t{again}\n"),
    );
    let stem = format!("{name}spectra-cn");
    spectra(
        files,
        (&stem, &stem),
        "read-only",
        t,
        vec![(1, distinct), (2, again)],
    );
}

/// Of each sequence: its k-mers, how many of them no read has, and the places of those as BED.
fn places(reads: &Counts, assembly: &Assembly) -> Vec<(u64, u64, String)> {
    par_map(&assembly.seqs, |(name, seq)| {
        let (mut total, mut absent, mut bed) = (0, 0, String::new());
        for (at, kmer) in windows(seq, reads.k).into_iter().enumerate() {
            let Some(kmer) = kmer else { continue };
            total += 1;
            if reads.get(kmer) == 0 {
                absent += 1;
                bed += &format!("{name}\t{at}\t{}\n", at + reads.k);
            }
        }
        (total, absent, bed)
    })
}

/// `spectra-asm.hist` and `dist_only.hist`: the k-mers of the reads, and those of the assemblies that no read has, by which assembly
/// has them.
fn spectra_asm(reads: &Counts, assemblies: &[Assembly], files: &mut Files) {
    let labels: Vec<String> = match assemblies {
        [a] => vec!["read-only".into(), a.name.clone()],
        [a, b] => vec![
            "read-only".into(),
            format!("{}-only", a.name),
            format!("{}-only", b.name),
            "shared".into(),
        ],
        _ => return,
    };
    // neither 0, the first only 1, the second only 2, both 3
    let class = |kmer: u64| {
        let has = |(i, a): (usize, &Assembly)| usize::from(a.kmers.get(kmer) > 0) * (i + 1);
        assemblies.iter().enumerate().map(has).sum::<usize>()
    };
    let mut curves = vec![Hist::new(); labels.len()];
    for (kmer, n) in reads.iter() {
        *curves[class(kmer)].entry(n).or_insert(0) += 1;
    }
    let mut dist = vec![0u64; labels.len()];
    for (i, a) in assemblies.iter().enumerate() {
        for (kmer, _) in a.kmers.iter() {
            if reads.get(kmer) == 0 && assemblies[..i].iter().all(|b| b.kmers.get(kmer) == 0) {
                dist[class(kmer)] += 1;
            }
        }
    }
    let mut text = String::from("Assembly\tkmer_multiplicity\tCount\n");
    for (label, h) in labels.iter().zip(&curves) {
        hist_rows(&mut text, label, h);
    }
    files.add("spectra-asm.hist", text);
    let only = labels.iter().zip(&dist).skip(1);
    files.add(
        "dist_only.hist",
        only.map(|(label, n)| format!("{label}\t0\t{n}\n"))
            .collect(),
    );
    let shown = Picture {
        bars: dist.iter().copied().enumerate().skip(1).collect(),
        labels,
        curves: &curves,
        marks: Vec::new(),
    };
    for (style, svg) in svgs(&shown) {
        files.add(&format!("spectra-asm.{style}.svg"), svg);
    }
}

/// Makes what `spectra-cn.sh` writes, but the `.qv` and `.completeness.stats` files, whose lines are given back (the trio part adds
/// to the second).
pub fn evaluate(
    reads: &Counts,
    assemblies: &[Assembly],
    cutoff: u32,
    files: &mut Files,
) -> Result<(String, String), String> {
    let k = reads.k;
    let (mut qv, mut completeness) = (String::new(), String::new());
    let (mut all_absent, mut all_total) = (0, 0);
    for a in assemblies {
        let name = &a.name;
        let (mut absent, mut total) = (0, 0);
        let (mut per_sequence, mut bed) = (String::new(), String::new());
        for ((seq, _), (t, x, lines)) in a.seqs.iter().zip(places(reads, a)) {
            per_sequence += &format!("{seq}\t{x}\t{t}\t{}\n", qv_fields(x, t, k));
            absent += x;
            total += t;
            bed += &lines;
        }
        if total == 0 {
            return Err(format!("{name} has no k-mer of {k} bases without an N."));
        }
        files.add(&format!("{name}.qv"), per_sequence);
        files.beside(&format!("{name}_only.bed"), bed);
        qv += &format!(
            "{name}\t{absent}\t{total}\t{}\n",
            qv_fields(absent, total, k)
        );
        all_absent += absent;
        all_total += total;
        let t = tally(reads, &[&a.kmers], cutoff);
        completeness += &completeness_row(name, "all", &t);
        spectra_cn(files, &format!("{name}."), reads, &[&a.kmers], &t);
    }
    if let [a, b] = assemblies {
        let both = [&a.kmers, &b.kmers];
        let t = tally(reads, &both, cutoff);
        completeness += &completeness_row("both", "all", &t);
        spectra_cn(files, "", reads, &both, &t);
        let fields = qv_fields(all_absent, all_total, k);
        qv += &format!("Both\t{all_absent}\t{all_total}\t{fields}\n");
    }
    spectra_asm(reads, assemblies, files);
    Ok((qv, completeness))
}
