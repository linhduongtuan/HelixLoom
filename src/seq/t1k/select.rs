//! Which alleles a gene has: the classes taken in order of abundance, the ones that are far below the main allele or whose reads are
//! already explained left out, the ranks of the series chosen, and the quality of each call (`Genotyper::SelectAllelesForGenes`).

use super::geno::Geno;
use std::cmp::Ordering;
use std::collections::{BTreeMap, HashMap, HashSet};

/// The upper tail of the standard normal distribution at `x` (algorithm AS 66).
pub fn upper_tail(x: f64) -> f64 {
    const A: [f64; 3] = [5.758_854_804_58, 2.624_331_216_79, 5.928_857_244_38];
    const B: [f64; 2] = [-29.821_355_780_7, 48.695_993_069_2];
    const C: [f64; 6] = [
        -0.000_000_038_052,
        0.000_398_064_794,
        -0.151_679_116_635,
        4.838_591_280_8,
        0.742_380_924_027,
        3.990_194_170_11,
    ];
    const D: [f64; 5] = [
        1.000_006_153_02,
        1.986_153_813_64,
        5.293_303_249_26,
        -15.150_897_245_1,
        30.789_933_034,
    ];
    let (mut up, mut z) = (true, x);
    if z < 0.0 {
        up = false;
        z = -z;
    }
    if z > 7.0 && (!up || z > 18.66) {
        return if up { 0.0 } else { 1.0 };
    }
    let y = 0.5 * z * z;
    let value = if z <= 1.28 {
        0.5 - z
            * (0.398_942_280_444
                - 0.399_903_485_04 * y / (y + A[0] + B[0] / (y + A[1] + B[1] / (y + A[2]))))
    } else {
        0.398_942_280_385 * (-y).exp()
            / (z + C[0]
                + D[0]
                    / (z + C[1]
                        + D[1]
                            / (z + C[2]
                                + D[2] / (z + C[3] + D[3] / (z + C[4] + D[4] / (z + C[5]))))))
    };
    if up {
        value
    } else {
        1.0 - value
    }
}

impl Geno<'_> {
    fn ec_of(&self, a: usize) -> usize {
        self.info[a].ec.unwrap_or(usize::MAX)
    }

    /// Choose the alleles of every gene, rank them, and give each a quality.
    pub fn select(&mut self) {
        let mut covered = vec![false; self.groups.len()];
        let mut order: Vec<(usize, f64)> = (0..self.ec_alleles.len())
            .map(|e| (e, self.info[self.ec_alleles[e][0]].ec_ab))
            .collect();
        order.sort_by(|a, b| {
            b.1.partial_cmp(&a.1)
                .unwrap_or(Ordering::Equal)
                .then(a.0.cmp(&b.0))
        });
        let mut filtered = Vec::new();
        for (ec, _) in order {
            let first = self.ec_alleles[ec][0];
            if self.info[first].ec_ab <= 1e-6 {
                break;
            }
            let all_covered = self.reads_in_allele[first].iter().all(|&g| covered[g]);
            let (mut genes, mut add) = (Vec::new(), Vec::new());
            for &a in &self.ec_alleles[ec] {
                if self.is_filtered(a, all_covered) {
                    filtered.push(a);
                    continue;
                }
                let g = self.info[a].gene;
                if !genes.contains(&g) {
                    genes.push(g);
                }
                add.push(a);
            }
            let quality = if genes.len() > 1 { 0 } else { 60 };
            if !genes.is_empty() {
                for &g in &self.reads_in_allele[first] {
                    covered[g] = true;
                }
            }
            let mut new_rank: HashMap<usize, i32> = HashMap::new();
            for a in add {
                let (g, m) = (self.info[a].gene, self.info[a].major);
                let same = self.selected[g]
                    .iter()
                    .find(|&&(x, _)| self.info[x].major == m);
                let rank = match same {
                    Some(&(_, r)) => r,
                    None => *new_rank.entry(g).or_insert_with(|| self.allele_types(g)),
                };
                self.info[a].rank = rank;
                self.info[a].quality = quality;
                self.selected[g].push((a, rank));
            }
        }
        // An allele that was left out, of a series that was chosen, stays with its series.
        for a in filtered {
            let (g, m) = (self.info[a].gene, self.info[a].major);
            let same = self.selected[g]
                .iter()
                .find(|&&(x, _)| self.info[x].major == m);
            if let Some(&(_, r)) = same {
                self.selected[g].push((a, r));
            }
        }
        self.refine();
        self.score();
    }

    /// Too little of its gene, or no read of its own left to explain.
    fn is_filtered(&self, a: usize, all_covered: bool) -> bool {
        let i = &self.info[a];
        let (ab, gm, ma) = (
            i.ec_ab,
            self.gene_max_major_ab[i.gene],
            self.major_ab[i.major],
        );
        let frac = self.p.frac;
        let low = ab < frac * gm && (3.0 * ab >= ma || ma < 3.0 * frac * gm);
        let last = self.selected[i.gene]
            .last()
            .map(|&(x, _)| self.info[x].ec_ab);
        let explained = all_covered && (ab < 0.25 * gm || last.is_none_or(|l| ab < 0.5 * l));
        low || explained
    }

    /// A group's count goes down past 0 when an alike class was re-ranked out of the top two, as in T1K, where it is an int.
    fn cover(&self, g: usize, cover: &mut [i32], used: &mut HashSet<usize>, up: bool) {
        for &(a, r) in &self.selected[g] {
            if r <= 1 && used.insert(self.ec_of(a)) {
                for &grp in &self.reads_in_allele[a] {
                    cover[grp] += if up { 1 } else { -1 };
                }
            }
        }
    }

    /// A gene with more than two series: which two to put first is chosen by the reads that only they explain, among the pairs of the
    /// series, until no gene changes.
    fn refine(&mut self) {
        let mut cover = vec![0i32; self.groups.len()];
        let mut used = HashSet::new();
        for g in 0..self.genes.len() {
            self.cover(g, &mut cover, &mut used, true);
        }
        let weights: Vec<HashMap<i32, f64>> = (0..self.genes.len())
            .map(|g| self.miss_weights(g))
            .collect();
        for _ in 0..1000 {
            let mut updated = 0;
            for (g, miss) in weights.iter().enumerate() {
                let types = self.allele_types(g);
                if types <= 2 {
                    continue;
                }
                used.clear();
                self.cover(g, &mut cover, &mut used, false);
                if let Some((j, k)) = self.best_pair(g, types, &cover, miss) {
                    if (j, k) != (0, 1) {
                        updated += 1;
                        self.rerank(g, j, k);
                    }
                }
                used.clear();
                self.cover(g, &mut cover, &mut used, true);
            }
            if updated == 0 {
                break;
            }
        }
    }

    /// For each missing-coverage value of the series of a gene, the most abundance a series with it has.
    fn miss_weights(&self, g: usize) -> HashMap<i32, f64> {
        let mut w: HashMap<i32, f64> = HashMap::new();
        for t in 0..self.allele_types(g) {
            let (miss, ab) = self.series(g, t);
            let slot = w.entry(miss).or_insert(0.0);
            *slot = slot.max(ab);
        }
        w
    }

    /// The least missing coverage (-1 for none) and the abundance of the alleles of rank `t`.
    fn series(&self, g: usize, t: i32) -> (i32, f64) {
        let mut miss: Option<i32> = None;
        let mut ab = 0.0;
        for &(a, r) in &self.selected[g] {
            if r == t {
                miss = Some(miss.map_or(self.info[a].mc, |m| m.min(self.info[a].mc)));
                ab += self.info[a].ab;
            }
        }
        (miss.unwrap_or(-1), ab)
    }

    /// The pair of ranks (one of the first two, and one after it) whose alleles explain most of the reads that nothing else explains.
    fn best_pair(
        &self,
        g: usize,
        types: i32,
        cover: &[i32],
        weights: &HashMap<i32, f64>,
    ) -> Option<(i32, i32)> {
        let mut best: Option<((i32, i32), (f64, f64))> = None;
        for j in 0..2.min(types - 1) {
            let mut used = HashSet::new();
            // Ordered by group, so that the sum below is added in the same order every time.
            let mut from_j: BTreeMap<usize, u8> = BTreeMap::new();
            let mut allele_j = None;
            for &(a, r) in &self.selected[g] {
                if r == j && used.insert(self.ec_of(a)) {
                    for &grp in &self.reads_in_allele[a] {
                        if cover[grp] == 0 {
                            *from_j.entry(grp).or_default() |= 1;
                        }
                    }
                    allele_j = Some(a);
                }
            }
            for k in j + 1..types {
                let mut reads = from_j.clone();
                for &(a, r) in &self.selected[g] {
                    if r == k && used.insert(self.ec_of(a)) {
                        for &grp in &self.reads_in_allele[a] {
                            if cover[grp] == 0 {
                                *reads.entry(grp).or_default() |= 2;
                            }
                        }
                    }
                }
                let ((jm, ja), (km, ka)) = (self.series(g, j), self.series(g, k));
                let mut s: f64 = reads.keys().map(|&grp| self.groups[grp][0].adjust).sum();
                if types > 3 || jm >= 10 || km >= 10 {
                    let wt = |m: i32| {
                        let w = weights.get(&m).copied().unwrap_or(0.0);
                        if types <= 3 && w >= 1.0 {
                            w.log10()
                        } else {
                            w
                        }
                    };
                    let len = self.read_len as f64;
                    let weight = allele_j.map_or(0.0, |a| f64::from(self.set.seqs[a].weight));
                    s = s
                        - f64::from(jm) * wt(jm) * len / 150.0
                        - f64::from(km) * wt(km) * len / 150.0
                        + weight;
                }
                let key = (s, ja * ka);
                if best.is_none_or(|(_, b)| key > b) {
                    best = Some(((j, k), key));
                }
            }
        }
        best.map(|(p, _)| p)
    }

    /// Make ranks `j` and `k` the first two, the others keeping their order after them.
    fn rerank(&mut self, g: usize, j: i32, k: i32) {
        for idx in 0..self.selected[g].len() {
            let (a, x) = self.selected[g][idx];
            let new = if x == j {
                0
            } else if x == k {
                1
            } else if x < j {
                x + 2
            } else if x < k {
                x + 1
            } else {
                x
            };
            self.selected[g][idx].1 = new;
            self.info[a].rank = new;
        }
    }

    /// The quality of each series: how unlikely it is, as a Poisson count, that the abundance is noise from the other series of the
    /// gene and from the other genes (`-log10` of the tail, at most 60, and 0 under `--cov`).
    fn score(&mut self) {
        let gene_ab: Vec<f64> = (0..self.genes.len())
            .map(|g| self.selected[g].iter().map(|&(a, _)| self.info[a].ab).sum())
            .collect();
        for g in 0..self.genes.len() {
            let cross: f64 = (0..self.genes.len())
                .filter(|&j| j != g)
                .map(|j| self.p.cross_gene_rate * self.gene_sim[j][g] * gene_ab[j])
                .sum();
            for r in 0..self.allele_types(g) {
                let ab: f64 = self.selected[g]
                    .iter()
                    .filter(|e| e.1 == r)
                    .map(|&(a, _)| self.info[a].ab)
                    .sum();
                let null = (gene_ab[g] - ab) * 0.01 + cross;
                let mut score = if ab == 0.0 {
                    0.0
                } else {
                    -upper_tail(2.0 * (ab.sqrt() - null.sqrt())).log10()
                };
                score = score.clamp(0.0, 60.0);
                if ab < self.p.cov {
                    score = 0.0;
                }
                for idx in 0..self.selected[g].len() {
                    let (a, rank) = self.selected[g][idx];
                    if rank == r && self.info[a].quality > 0 {
                        self.info[a].quality = score as i32;
                    }
                }
            }
        }
    }
}
