//! The trio part: the hap-mers (`trio/hapmers.sh`), their spectra and completeness (`spectra-hap.sh`), and the sizes of contigs,
//! scaffolds and phase blocks (`block_n_stats.sh`).

use super::eval::{completeness_row, spectra, tally};
use super::phase::{self, Rules};
use super::plot::{svgs, Picture};
use super::{cutoff, first_rise, hist_rows, histogram, Assembly, Files};
use crate::seq::gfastats::stats::Lengths;
use crate::seq::kmer::Counts;

/// The two parents, as merqury names their files when they are `mat.meryl` and `pat.meryl`.
const PARENTS: [&str; 2] = ["mat", "pat"];
pub const HAPMERS: [&str; 2] = ["mat.hapmer", "pat.hapmer"];

#[derive(Clone, Debug, Default, PartialEq)]
pub struct Settings {
    /// Cut-offs for the k-mers that one parent only has (mother, father), and for those of them that the child has.
    pub parent_cutoffs: Option<[u32; 2]>,
    pub hapmer_cutoffs: Option<[u32; 2]>,
    pub rules: Rules,
    /// The haploid size, for NG50.
    pub genome_size: Option<u64>,
}

/// `hapmers.sh`: of each parent, the k-mers that the other has not, that the child has too, with the child's counts, each time without
/// those seen too few times.
pub fn hapmers(
    child: &Counts,
    parents: [Counts; 2],
    s: &Settings,
    files: &mut Files,
    notes: &mut Vec<String>,
) -> Result<[Counts; 2], String> {
    let [mother, father] = &parents;
    let inherited = |i: usize, mine: &Counts, other: &Counts| -> Result<(Counts, u32), String> {
        let whose = ["mother", "father"][i];
        let differ = mine.filtered(|kmer, _| other.get(kmer) == 0);
        let low = cutoff(
            &differ,
            s.parent_cutoffs.map(|c| c[i]),
            &format!("the k-mers only the {whose} has"),
            "--parent-cutoffs",
        )?;
        let only = differ.filtered(|_, n| n > low);
        Ok((child.filtered(|kmer, _| only.get(kmer) > 0), low))
    };
    let both = [inherited(0, mother, father)?, inherited(1, father, mother)?];
    let shared = child.filtered(|kmer, _| mother.get(kmer) > 0 && father.get(kmer) > 0);
    let hapmer = |i: usize| -> Result<(Counts, u32), String> {
        let (set, whose) = (&both[i].0, ["mother", "father"][i]);
        let low = cutoff(
            set,
            s.hapmer_cutoffs.map(|c| c[i]),
            &format!("what the child has of the {whose}'s own k-mers"),
            "--hapmer-cutoffs",
        )?;
        let kept = set.filtered(|_, n| n > low);
        match kept.distinct() {
            0 => Err(format!(
                "No hap-mer of the {whose} is left (cut-off {low}): are these the reads of the parents and of their child?"
            )),
            _ => Ok((kept, low)),
        }
    };
    let ((mat, mat_low), (pat, pat_low)) = (hapmer(0)?, hapmer(1)?);
    // only for the cut-off file and the picture: nothing else uses what both parents have
    let shared_low = first_rise(&histogram(&shared)).unwrap_or(0);
    files.beside(
        "cutoffs.txt",
        format!("mat\t{mat_low}\npat\t{pat_low}\nshared\t{shared_low}\n"),
    );
    let rest = child.filtered(|kmer, _| {
        both.iter().all(|(set, _)| set.get(kmer) == 0) && shared.get(kmer) == 0
    });
    let curves = [&rest, &both[0].0, &both[1].0, &shared].map(histogram);
    let labels = ["child-only", PARENTS[0], PARENTS[1], "shared"];
    let mut text = String::from("k-mer\tkmer_multiplicity\tCount\n");
    for (label, h) in labels.iter().zip(&curves) {
        hist_rows(&mut text, label, h);
    }
    files.beside("inherited_hapmers.hist", text);
    let shown = Picture {
        labels: labels.map(String::from).to_vec(),
        curves: &curves,
        bars: Vec::new(),
        marks: vec![(1, mat_low), (2, pat_low), (3, shared_low)],
    };
    for (style, svg) in svgs(&shown) {
        files.beside(&format!("inherited_hapmers.{style}.svg"), svg);
    }
    notes.push(format!(
        "Hap-mers: {} of the mother (parent cut-off {}, child cut-off {mat_low}), {} of the father (parent cut-off {}, child cut-off {pat_low}).",
        mat.distinct(),
        both[0].1,
        pat.distinct(),
        both[1].1,
    ));
    Ok([mat, pat])
}

/// `spectra-hap.sh`: the copy numbers of each parent's hap-mers in each assembly, and how many of them each has (and both together).
fn spectra_hap(
    assemblies: &[Assembly],
    haps: &[Counts; 2],
    files: &mut Files,
    completeness: &mut String,
) {
    for a in assemblies {
        for (hap, set) in HAPMERS.iter().zip(haps) {
            let t = tally(set, &[&a.kmers], 0);
            *completeness += &completeness_row(&a.name, hap, &t);
            let hist = format!("{}.{hap}.spectra-hap-cn", a.name);
            let picture = format!("{}.{hap}.spectra-cn", a.name);
            spectra(
                files,
                (&hist, &picture),
                &format!("{hap}-only"),
                &t,
                Vec::new(),
            );
        }
    }
    if let [a, b] = assemblies {
        for (hap, set) in HAPMERS.iter().zip(haps) {
            let t = tally(set, &[&a.kmers, &b.kmers], 0);
            *completeness += &completeness_row("both", hap, &t);
        }
    }
}

/// The runs of N of a sequence, as `start..end`.
pub fn gaps(seq: &[u8]) -> Vec<(usize, usize)> {
    let mut out: Vec<(usize, usize)> = Vec::new();
    for (i, _) in seq
        .iter()
        .enumerate()
        .filter(|(_, b)| matches!(b, b'N' | b'n'))
    {
        match out.last_mut() {
            Some(gap) if gap.1 == i => gap.1 = i + 1,
            _ => out.push((i, i + 1)),
        }
    }
    out
}

/// The stretches of a sequence between its gaps.
fn contigs(len: usize, gaps: &[(usize, usize)]) -> Vec<usize> {
    let starts = std::iter::once(0).chain(gaps.iter().map(|g| g.1));
    let ends = gaps.iter().map(|g| g.0).chain([len]);
    starts
        .zip(ends)
        .filter(|(a, b)| b > a)
        .map(|(a, b)| b - a)
        .collect()
}

/// The sizes of contigs (and of scaffolds, when there are gaps), longest first, and the N50 and NG50 of those and of the phase blocks.
fn continuity(
    assembly: &Assembly,
    blocks: Vec<usize>,
    genome_size: Option<u64>,
    files: &mut Files,
    table: &mut String,
) {
    let name = &assembly.name;
    let (mut contig, mut scaffold, mut gapped) = (Vec::new(), Vec::new(), false);
    for (_, seq) in &assembly.seqs {
        let gaps = gaps(seq);
        gapped |= !gaps.is_empty();
        contig.extend(contigs(seq.len(), &gaps));
        scaffold.push(seq.len());
    }
    let mut sizes = |kind: &str, file: &str, mut lengths: Vec<usize>| {
        lengths.sort_unstable_by(|a, b| b.cmp(a));
        let rows = lengths.iter().map(|len| format!("{kind}\t{name}\t{len}\n"));
        files.add(&format!("{name}.{file}.sizes"), rows.collect());
        lengths
    };
    let mut kinds = vec![("block", blocks)];
    kinds.push(("contig", sizes("contig", "contig", contig)));
    if gapped {
        kinds.push(("scaffold", sizes("scaffold", "scaff", scaffold)));
    }
    for (kind, lengths) in kinds {
        let l = Lengths::new(lengths);
        let n50 = |size: u64| {
            l.nx(50, size)
                .filter(|_| size > 0)
                .map_or_else(|| "na".to_string(), |n| n.0.to_string())
        };
        *table += &format!(
            "{name}\t{kind}\t{}\t{}\t{}\t{}\n",
            l.count(),
            l.total(),
            n50(l.total() as u64),
            genome_size.map_or_else(|| "na".to_string(), n50),
        );
    }
}

/// All of the trio part of `merqury.sh`; the hap-mer lines of `completeness.stats` are added to `completeness`.
pub fn run(
    child: &Counts,
    parents: [Counts; 2],
    assemblies: &[Assembly],
    s: &Settings,
    files: &mut Files,
    completeness: &mut String,
    notes: &mut Vec<String>,
) -> Result<(), String> {
    let haps = hapmers(child, parents, s, files, notes)?;
    spectra_hap(assemblies, &haps, files, completeness);
    let mut blob = format!("Assembly\tContig\t{}\t{}\tSize\n", HAPMERS[0], HAPMERS[1]);
    let mut table = String::from("Assembly\tType\tNumber\tTotal\tN50\tNG50\n");
    for a in assemblies {
        let scans = phase::scan(a, &haps);
        for ((seq, _), scan) in a.seqs.iter().zip(&scans) {
            let of = |hap: usize| scan.hits.iter().filter(|h| h.1 == hap).count();
            blob += &format!("{}\t{seq}\t{}\t{}\t{}\n", a.name, of(0), of(1), scan.kmers);
        }
        let blocks = phase::write(a, &scans, child.k, &s.rules, files);
        continuity(a, blocks, s.genome_size, files, &mut table);
    }
    files.add("hapmers.count", blob);
    notes.push(format!("Sizes (also in N50.stats):\n{table}"));
    files.add("N50.stats", table);
    Ok(())
}
