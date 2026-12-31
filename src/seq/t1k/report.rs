//! The text of the result: a line for each gene of `*_genotype.tsv`, and the alleles it is shown to be of, for `*_allele.tsv`.

use super::geno::{parse_allele_name, Geno};

impl Geno<'_> {
    /// `gene`, the number of alleles called (0 to 2), the first and second allele series each as `names abundance quality` (`.`, 0, -1
    /// when there is none), then the series after the second, each as `names;abundance;quality`, joined with `|`.
    pub fn genotype_line(&self, g: usize) -> String {
        let types = self.allele_types(g).max(2);
        let mut count = 0;
        let mut quals = [-1, -1];
        let mut used = vec![false; self.majors.len()];
        let (mut out1, mut out2, mut sec) = (String::new(), String::new(), String::new());
        for t in 0..types {
            let sep = if t <= 1 { '\t' } else { ';' };
            if t == 1 && quals[0] == 0 {
                used.fill(false);
            }
            let buf = match t {
                0 => &mut out1,
                1 => &mut out2,
                _ => &mut sec,
            };
            let (mut ab, mut local, mut added) = (0.0, -1, false);
            for &(a, r) in self.selected[g].iter().filter(|e| e.1 == t) {
                let _ = r;
                ab += self.info[a].ab;
                let m = self.info[a].major;
                if used[m] {
                    continue;
                }
                local = self.info[a].quality;
                if t <= 1 {
                    count = t + 1;
                }
                if added {
                    buf.push(',');
                } else if !buf.is_empty() {
                    buf.push('|');
                }
                buf.push_str(&self.majors[m]);
                added = true;
                used[m] = true;
            }
            if local >= 0 {
                buf.push_str(&format!("{sep}{ab:.6}{sep}{local}"));
            } else if t <= 1 {
                buf.push_str(".\t0\t-1");
            }
            if t <= 1 {
                quals[t as usize] = local;
            }
        }
        format!("{}\t{count}\t{out1}\t{out2}\t{sec}", self.genes[g])
    }

    /// Up to two alleles of the gene, by name and quality: the best of each of the two first series; if only one series was found, the
    /// best allele of the first that is not the same in the exons.
    pub fn representatives(&self, g: usize) -> Vec<(String, i32)> {
        let mut rep: [Option<usize>; 2] = [None, None];
        for &(a, tag) in &self.selected[g] {
            if tag > 1 || self.info[a].quality < 1 {
                continue;
            }
            let slot = &mut rep[tag as usize];
            let better = slot.is_none_or(|c| {
                let (ca, aa) = (self.info[c].ec_ab, self.info[a].ec_ab);
                ca < aa || (ca == aa && c > a)
            });
            if better {
                *slot = Some(a);
            }
        }
        if let (None, Some(r0)) = (rep[1], rep[0]) {
            let same_exon = |a: usize, b: usize| {
                let major = |x: usize| {
                    parse_allele_name(
                        &self.set.seqs[x].name,
                        self.p.digit_units,
                        self.p.delimiter,
                        1,
                    )
                    .1
                };
                major(a) == major(b)
            };
            let mut best: Option<usize> = None;
            for &(a, tag) in &self.selected[g] {
                let other = self.info[a].ec != self.info[r0].ec && !same_exon(a, r0);
                let beats = best.is_none_or(|b| {
                    self.info[b].ec_ab < self.info[a].ec_ab
                        || (self.info[b].ec_ab == self.info[a].ec_ab && b > a)
                });
                if tag == 0 && other && beats {
                    best = Some(a);
                }
            }
            rep[1] = best;
        }
        rep.iter()
            .flatten()
            .map(|&a| (self.set.seqs[a].name.clone(), self.info[a].quality))
            .collect()
    }
}
