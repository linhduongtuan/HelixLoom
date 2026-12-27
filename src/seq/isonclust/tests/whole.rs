//! Reads simulated from genes made up here, so that it is known which gene each came from: random exons, isoforms that skip one,
//! paralogues (a gene copied with some bases changed), and errors at the rate that the quality of each base says.

use super::*;
use crate::seq::minimap::sim::Rng;

const BASES: &[u8; 4] = b"ACGT";

/// A read of `transcript` with a mean error rate of `rate`: each place gets its own rate around it, which the quality states, and with
/// that probability a substitution, an insertion or a deletion.
fn sequenced(name: String, transcript: &[u8], rate: f64, rng: &mut Rng) -> FastqRead {
    let (mut seq, mut qual) = (Vec::new(), Vec::new());
    for &base in transcript {
        let here = rate * (0.3 + 1.4 * rng.below(1000) as f64 / 1000.0);
        let stated = (-10.0 * here.log10()).round() as u8;
        let kind = if rng.chance(here) { rng.below(3) } else { 3 };
        match kind {
            0 => seq.push(
                *BASES
                    .iter()
                    .filter(|&&b| b != base)
                    .nth(rng.below(3))
                    .unwrap(),
            ),
            1 => seq.extend([base, BASES[rng.below(4)]]),
            2 => {}
            _ => seq.push(base),
        }
        qual.resize(seq.len(), stated);
    }
    FastqRead { name, seq, qual }
}

fn exon(rng: &mut Rng) -> Vec<u8> {
    (0..90 + rng.below(160))
        .map(|_| BASES[rng.below(4)])
        .collect()
}

/// `genes` genes of five exons, then a paralogue of each of the first `paralogues` with one base in `apart` changed; the reads of each
/// gene (`per_gene` of them, of the full transcript or one that skips the second or fourth exon) come in turn.
fn simulate(
    genes: usize,
    paralogues: usize,
    apart: usize,
    per_gene: usize,
    seed: u32,
) -> (Vec<FastqRead>, Vec<usize>) {
    let mut rng = Rng::new(seed);
    let mut exons: Vec<Vec<Vec<u8>>> = (0..genes)
        .map(|_| (0..5).map(|_| exon(&mut rng)).collect())
        .collect();
    for g in 0..paralogues {
        let mut copy = exons[g].clone();
        for base in copy.iter_mut().flatten() {
            if rng.below(apart) == 0 {
                *base = BASES[rng.below(4)];
            }
        }
        exons.push(copy);
    }
    let (mut reads, mut truth) = (Vec::new(), Vec::new());
    for n in 0..per_gene {
        for (gene, exons) in exons.iter().enumerate() {
            let skipped = [None, Some(1), Some(3)][rng.below(3)];
            let transcript: Vec<u8> = exons
                .iter()
                .enumerate()
                .filter(|(e, _)| Some(*e) != skipped)
                .flat_map(|(_, x)| x.iter().copied())
                .collect();
            let rate = 0.05 + 0.07 * rng.below(1000) as f64 / 1000.0;
            reads.push(sequenced(
                format!("g{gene}-{n}"),
                &transcript,
                rate,
                &mut rng,
            ));
            truth.push(gene);
        }
    }
    (reads, truth)
}

/// Homogeneity, completeness and V-measure (Rosenberg and Hirschberg 2007) of the clusters against the genes.
fn v_measure(clusters: &[Vec<usize>], truth: &[usize]) -> (f64, f64, f64) {
    let total = truth.len() as f64;
    let mut joint: HashMap<(usize, usize), f64> = HashMap::new();
    for (c, members) in clusters.iter().enumerate() {
        for &read in members {
            *joint.entry((truth[read], c)).or_default() += 1.0;
        }
    }
    let (mut genes, mut found) = (HashMap::new(), HashMap::new());
    for (&(g, c), &n) in &joint {
        *genes.entry(g).or_insert(0.0) += n;
        *found.entry(c).or_insert(0.0) += n;
    }
    let entropy = |sizes: &HashMap<usize, f64>| -> f64 {
        sizes.values().map(|n| -n / total * (n / total).ln()).sum()
    };
    let given = |of: &HashMap<usize, f64>, key: fn((usize, usize)) -> usize| -> f64 {
        joint
            .iter()
            .map(|(&pair, &n)| -n / total * (n / of[&key(pair)]).ln())
            .sum()
    };
    // of nothing to tell apart, all is told
    let part = |left: f64, of: f64| if of > 0.0 { 1.0 - left / of } else { 1.0 };
    let homogeneity = part(given(&found, |p| p.1), entropy(&genes));
    let completeness = part(given(&genes, |p| p.0), entropy(&found));
    let v = 2.0 * homogeneity * completeness / (homogeneity + completeness);
    (homogeneity, completeness, v)
}

#[test]
fn the_v_measure_is_one_for_the_truth_and_less_for_a_split_or_a_merge() {
    let truth = [0, 0, 1, 1];
    assert_eq!(
        v_measure(&[vec![0, 1], vec![2, 3]], &truth),
        (1.0, 1.0, 1.0)
    );
    let (h, c, _) = v_measure(&[vec![0], vec![1], vec![2, 3]], &truth);
    assert!(h == 1.0 && (c - 2.0 / 3.0).abs() < 1e-12, "{h} {c}");
    let (h, c, v) = v_measure(&[vec![0, 1, 2, 3]], &truth);
    assert!(h.abs() < 1e-12 && c == 1.0 && v.abs() < 1e-12);
}

#[test]
fn reads_of_many_genes_with_isoforms_and_paralogues_are_clustered_by_gene() {
    // 8 genes and a paralogue of two of them that differs at about 3 bases in 20; 25 reads of each, 5 to 12 % wrong
    let (reads, truth) = simulate(8, 2, 5, 25, 21);
    let done = run(&reads, &ont());
    let mut all: Vec<usize> = done.clusters.concat();
    all.sort_unstable();
    assert_eq!(all, (0..reads.len()).collect::<Vec<_>>());
    let (homogeneity, completeness, v) = v_measure(&done.clusters, &truth);
    println!(
        "{} reads, {} clusters: homogeneity {homogeneity:.4}, completeness {completeness:.4}, V {v:.4}; {} by minimizers, {} by \
         alignment",
        reads.len(),
        done.clusters.len(),
        done.by_minimizers,
        done.by_alignment
    );
    assert!(homogeneity > 0.99, "{homogeneity}");
    assert!(completeness > 0.9, "{completeness}");
    // the same again, to the last read
    assert_eq!(run(&reads, &ont()).clusters, done.clusters);
}

#[test]
fn the_iso_seq_preset_clusters_accurate_reads_by_gene() {
    let (genes, truth) = {
        let mut rng = Rng::new(31);
        let genes: Vec<Vec<u8>> = (0..6)
            .map(|_| (0..4).flat_map(|_| exon(&mut rng)).collect())
            .collect();
        let mut reads = Vec::new();
        let mut truth = Vec::new();
        for n in 0..60 {
            let gene = n % 6;
            reads.push(sequenced(format!("r{n}"), &genes[gene], 0.01, &mut rng));
            truth.push(gene);
        }
        (reads, truth)
    };
    let done = run(&genes, &Options::default());
    assert_eq!(v_measure(&done.clusters, &truth), (1.0, 1.0, 1.0));
}
