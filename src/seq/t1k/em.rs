//! How much of each allele the reads hold: an expectation-maximisation over the equivalence classes, with T1K's SQUAREM
//! acceleration and its dropping of the classes that are far below the main allele of their gene.

use super::geno::Geno;

const MAX_ITERATIONS: usize = 1000;
const CONVERGED: f64 = 1e-5;

/// The reads as the EM sees them: each read group counts as its heaviest weight and may be from any of its classes.
struct Em {
    count: Vec<f64>,
    classes: Vec<Vec<usize>>,
    len: Vec<f64>,
}

impl Em {
    /// One round: spread each read group over its classes by their abundance, then the new abundance is the reads per base of each
    /// class, scaled to sum to 1. Returns the change; `reads` keeps the reads each class got.
    fn update(&self, inp: &[f64], out: &mut [f64], reads: &mut [f64]) -> f64 {
        reads.fill(0.0);
        for (count, ecs) in self.count.iter().zip(&self.classes) {
            let sum: f64 = ecs.iter().map(|&e| inp[e]).sum();
            let sum = if sum == 0.0 { 1.0 } else { sum };
            for &e in ecs {
                reads[e] += count * inp[e] / sum;
            }
        }
        let norm: f64 = reads.iter().zip(&self.len).map(|(r, l)| r / l).sum();
        let mut diff = 0.0;
        for e in 0..out.len() {
            out[e] = if norm != 0.0 && norm.is_finite() {
                reads[e] / self.len[e] / norm
            } else {
                0.0
            };
            diff += (out[e] - inp[e]).abs();
        }
        diff
    }
}

fn squarem_alpha(t0: &[f64], t1: &[f64], t2: &[f64]) -> f64 {
    let r: f64 = t0.iter().zip(t1).map(|(a, b)| (b - a).powi(2)).sum();
    let v: f64 = (0..t0.len())
        .map(|i| (t2[i] - 2.0 * t1[i] + t0[i]).powi(2))
        .sum();
    if v == 0.0 {
        -1.0
    } else {
        -r.sqrt() / v.sqrt()
    }
}

impl Geno<'_> {
    /// Estimate the abundance of every allele; returns the rounds it took.
    pub fn quantify(&mut self) -> usize {
        let n = self.ec_alleles.len();
        if n == 0 {
            self.set_abundance(None);
            return 0;
        }
        let len: Vec<f64> = self
            .ec_alleles
            .iter()
            .map(|m| m.iter().map(|&a| self.eff_len[a]).min().unwrap_or(1).max(1) as f64)
            .collect();
        let mut classes = Vec::with_capacity(self.groups.len());
        let mut count = Vec::with_capacity(self.groups.len());
        for g in &self.groups {
            let mut ecs: Vec<usize> = Vec::new();
            for e in g {
                if let Some(ec) = self.info[e.allele].ec {
                    if !ecs.contains(&ec) {
                        ecs.push(ec);
                    }
                }
            }
            classes.push(ecs);
            count.push(g.iter().map(|e| e.weight).fold(g[0].weight, f64::max));
        }
        let em = Em {
            count,
            classes,
            len: len.clone(),
        };
        let mut ab0: Vec<f64> = self
            .ec_alleles
            .iter()
            .map(|m| m.iter().map(|&a| f64::from(self.set.seqs[a].weight)).sum())
            .collect();
        let (mut ab1, mut ab2, mut ab3) = (vec![0.0; n], vec![0.0; n], vec![0.0; n]);
        let mut reads = vec![0.0; n];
        let (mut t, mut rounds) = (0, 0);
        while t < MAX_ITERATIONS {
            em.update(&ab0, &mut ab1, &mut reads);
            em.update(&ab1, &mut ab2, &mut reads);
            let alpha = squarem_alpha(&ab0, &ab1, &ab2);
            for e in 0..n {
                ab3[e] = ab0[e] - 2.0 * alpha * (ab1[e] - ab0[e])
                    + alpha * alpha * (ab2[e] - 2.0 * ab1[e] + ab0[e]);
            }
            em.update(&ab3, &mut ab1, &mut reads);
            let diff: f64 = ab1.iter().zip(&ab0).map(|(a, b)| (a - b).abs()).sum();
            ab0.clone_from(&ab1);
            if diff < CONVERGED && t < MAX_ITERATIONS - 2 {
                t = MAX_ITERATIONS - 2;
            }
            if t > 0 && t % 10 == 0 {
                self.set_abundance(Some((&reads, &len)));
                self.mask_low_series();
                for (e, a) in ab0.iter_mut().enumerate() {
                    *a = self.info[self.ec_alleles[e][0]].ec_ab;
                }
            }
            t += 1;
            rounds += 1;
        }
        self.set_abundance(Some((&reads, &len)));
        rounds
    }

    /// Reads per kilobase for each class (and each of its alleles, the class's share); then the abundance of each gene and of each series.
    fn set_abundance(&mut self, reads: Option<(&[f64], &[f64])>) {
        if let Some((reads, len)) = reads {
            for i in &mut self.info {
                i.ab = 0.0;
                i.ec_ab = 0.0;
            }
            for (e, members) in self.ec_alleles.iter().enumerate() {
                let fpk = reads[e] / len[e] * 1000.0;
                for &a in members {
                    self.info[a].ab = fpk / members.len() as f64;
                    self.info[a].ec_ab = fpk;
                }
            }
        }
        self.gene_ab.fill(0.0);
        self.major_ab.fill(0.0);
        self.gene_max_major_ab.fill(0.0);
        for i in &self.info {
            self.gene_ab[i.gene] += i.ab;
            self.major_ab[i.major] += i.ab;
        }
        for i in &self.info {
            let m = self.major_ab[i.major];
            self.gene_max_major_ab[i.gene] = self.gene_max_major_ab[i.gene].max(m);
        }
    }

    /// An allele whose series has less than half of `--frac` of the main series of its gene is given no reads from now on.
    fn mask_low_series(&mut self) {
        let limit = self.p.frac * 0.5;
        for a in 0..self.info.len() {
            let i = &self.info[a];
            if self.major_ab[i.major] < limit * self.gene_max_major_ab[i.gene] {
                self.info[a].ab = 0.0;
                self.info[a].ec_ab = 0.0;
            }
        }
    }

    /// In a class, keep the alleles whose reads cover as much of the allele as the best one's do: an allele that the reads stop short
    /// of is less likely, by the abundance's power.
    pub fn drop_unlikely(&mut self) {
        for e in 0..self.ec_alleles.len() {
            let members = self.ec_alleles[e].clone();
            let mut lo: Vec<i32> = members
                .iter()
                .map(|&a| self.set.seqs[a].cons.len() as i32)
                .collect();
            let mut hi = vec![-1; members.len()];
            for &g in &self.reads_in_allele[members[0]] {
                for en in &self.groups[g] {
                    if let Some(j) = members.iter().position(|&m| m == en.allele) {
                        lo[j] = lo[j].min(en.start);
                        hi[j] = hi[j].max(en.end);
                    }
                }
            }
            let like: Vec<f64> = members
                .iter()
                .enumerate()
                .map(|(j, &a)| {
                    let l = self.set.seqs[a].cons.len() as i32;
                    let covered = (hi[j] - lo[j] + 1).clamp(0, l);
                    (f64::from(covered) / f64::from(l)).powf(self.info[a].ec_ab)
                })
                .collect();
            let best = like.iter().copied().fold(-1.0, f64::max);
            let kept: Vec<usize> = members
                .iter()
                .zip(&like)
                .filter(|&(_, &l)| l / best >= 0.05 || l == best)
                .map(|(&a, _)| a)
                .collect();
            if !kept.is_empty() {
                self.ec_alleles[e] = kept;
            }
        }
    }
}
