//! The genotyper's data (`Genotyper.hpp`): the alleles with their genes and allele series, the reads grouped by the alleles they fit
//! (a read group), and the alleles that fit exactly the same read groups (an equivalence class).

use super::pair::Frag;
use super::seqset::SeqSet;
use std::collections::HashMap;

#[derive(Clone, Debug)]
pub struct Params {
    /// An allele with less than this share of the main allele of its gene is dropped (`--frac`).
    pub frac: f64,
    /// A genotype needs at least this abundance for a quality above 0 (`--cov`).
    pub cov: f64,
    /// The share of another gene's abundance that is taken for noise from it (`--crossGeneRate`).
    pub cross_gene_rate: f64,
    /// A read that fits more alleles than this has no assignment; 0 for no limit (`-n`).
    pub max_assign: usize,
    /// The fields (HLA, with a delimiter) or digits (KIR) of an allele name that make its series; -1 to decide from the names.
    pub digit_units: i32,
    pub delimiter: Option<char>,
    /// The similarity below which an alignment is dropped (`-s`); it sets the weight a read gives an allele.
    pub ref_sim: f64,
}

impl Default for Params {
    fn default() -> Params {
        Params {
            frac: 0.15,
            cov: 1.0,
            cross_gene_rate: 0.04,
            max_assign: 2000,
            digit_units: -1,
            delimiter: None,
            ref_sim: 0.8,
        }
    }
}

/// How a read group fits one allele.
#[derive(Clone, Debug)]
pub struct Entry {
    pub allele: usize,
    pub start: i32,
    pub end: i32,
    pub weight: f64,
    pub adjust: f64,
}

#[derive(Clone, Debug)]
pub struct Info {
    pub major: usize,
    pub gene: usize,
    pub rank: i32,
    pub quality: i32,
    pub ab: f64,
    pub ec: Option<usize>,
    pub ec_ab: f64,
    pub mc: i32,
}

pub struct Geno<'a> {
    pub p: Params,
    pub set: &'a SeqSet,
    pub info: Vec<Info>,
    pub genes: Vec<String>,
    pub majors: Vec<String>,
    pub gene_ab: Vec<f64>,
    pub major_ab: Vec<f64>,
    pub gene_max_major_ab: Vec<f64>,
    pub gene_sim: Vec<Vec<f64>>,
    pub eff_len: Vec<usize>,
    pub groups: Vec<Vec<Entry>>,
    pub reads_in_allele: Vec<Vec<usize>>,
    pub ec_alleles: Vec<Vec<usize>>,
    pub selected: Vec<Vec<(usize, i32)>>,
    pub read_len: usize,
    group_of: HashMap<Vec<usize>, usize>,
}

/// The gene and the allele series of an allele name. `fields` is 0 for the series and 1 for the finer split that tells whether two
/// alleles agree in an exon.
pub fn parse_allele_name(
    name: &str,
    units: i32,
    delim: Option<char>,
    fields: u8,
) -> (String, String) {
    let (mut len, mut delimiter) = (units, None);
    if units == -1 {
        if name.contains(':') {
            delimiter = Some(':');
        }
        len = if fields == 0 || delimiter.is_some() {
            3
        } else {
            5
        };
    }
    if delim.is_some() {
        delimiter = delim;
    }
    let star = name.find('*').unwrap_or(name.len());
    let gene = name[..star].to_string();
    let major = match delimiter {
        None => name.chars().take(star + len.max(0) as usize + 1).collect(),
        Some(d) => {
            let mut seen = 0;
            let cut = name
                .char_indices()
                .skip_while(|&(i, _)| i < star)
                .find(|&(_, c)| {
                    seen += i32::from(c == d);
                    seen >= len
                });
            cut.map_or(name, |(i, _)| &name[..i]).to_string()
        }
    };
    (gene, major)
}

/// How much of `a`'s 31-mers (both strands as one) are also `b`'s: the share a gene's reads could have come from the other.
fn kmer_counts(seq: &[u8]) -> HashMap<u64, u32> {
    let k = 31;
    let mut out = HashMap::new();
    if seq.len() < k {
        return out;
    }
    let mut km = super::kmer::Kmer::new(k);
    for (i, &c) in seq.iter().enumerate() {
        km.append(c);
        if i + 1 >= k && km.valid() {
            *out.entry(km.canonical()).or_default() += 1;
        }
    }
    out
}

fn similarity(a: &HashMap<u64, u32>, b: &HashMap<u64, u32>) -> f64 {
    let total: u32 = a.values().sum();
    if total == 0 {
        return 0.0;
    }
    let shared: u32 = a
        .iter()
        .filter(|(k, _)| b.contains_key(k))
        .map(|(_, n)| n)
        .sum();
    f64::from(shared) / f64::from(total)
}

impl<'a> Geno<'a> {
    pub fn new(set: &'a SeqSet, p: Params, read_len: usize) -> Geno<'a> {
        let n = set.seqs.len();
        let (mut genes, mut majors) = (Vec::<String>::new(), Vec::<String>::new());
        let mut info = Vec::with_capacity(n);
        for s in &set.seqs {
            let (g, m) = parse_allele_name(&s.name, p.digit_units, p.delimiter, 0);
            let index = |list: &mut Vec<String>, name: String| {
                list.iter().position(|x| *x == name).unwrap_or_else(|| {
                    list.push(name);
                    list.len() - 1
                })
            };
            let gene = index(&mut genes, g);
            let major = index(&mut majors, m);
            info.push(Info {
                major,
                gene,
                rank: -1,
                quality: -1,
                ab: 0.0,
                ec: None,
                ec_ab: 0.0,
                mc: 0,
            });
        }
        let mut geno = Geno {
            eff_len: set.seqs.iter().map(|s| s.eff_len).collect(),
            gene_ab: vec![0.0; genes.len()],
            major_ab: vec![0.0; majors.len()],
            gene_max_major_ab: vec![0.0; genes.len()],
            gene_sim: Vec::new(),
            groups: Vec::new(),
            reads_in_allele: vec![Vec::new(); n],
            ec_alleles: Vec::new(),
            selected: vec![Vec::new(); genes.len()],
            group_of: HashMap::new(),
            genes,
            majors,
            info,
            p,
            set,
            read_len,
        };
        geno.gene_similarity();
        geno.level_lengths();
        geno
    }

    fn alleles_of_gene(&self, g: usize) -> impl Iterator<Item = usize> + '_ {
        (0..self.info.len()).filter(move |&a| self.info[a].gene == g)
    }

    fn gene_similarity(&mut self) {
        let profiles: Vec<HashMap<u64, u32>> = (0..self.genes.len())
            .map(|g| {
                let smallest = self
                    .alleles_of_gene(g)
                    .map(|a| &self.set.seqs[a].cons)
                    .min();
                smallest.map_or_else(HashMap::new, |c| kmer_counts(c))
            })
            .collect();
        self.gene_sim = (0..profiles.len())
            .map(|i| {
                (0..profiles.len())
                    .map(|j| {
                        if i == j {
                            1.0
                        } else {
                            similarity(&profiles[i], &profiles[j])
                        }
                    })
                    .collect()
            })
            .collect();
    }

    /// An allele much shorter than the usual length of its gene (a partial one) is taken to be as long as the usual one.
    fn level_lengths(&mut self) {
        for g in 0..self.genes.len() {
            let mut lens: Vec<usize> = self.alleles_of_gene(g).map(|a| self.eff_len[a]).collect();
            lens.sort_unstable();
            let (mut mode, mut best) = (0, 0);
            for run in lens.chunk_by(|a, b| a == b) {
                if run.len() > best {
                    (mode, best) = (run[0], run.len());
                }
            }
            let members: Vec<usize> = self.alleles_of_gene(g).collect();
            for a in members {
                if self.eff_len[a] + 500 < mode {
                    self.eff_len[a] = mode;
                }
            }
        }
    }

    /// Put in the alleles a read fits. Returns false when the read keeps none: it fits too many, or lies over an `N` of an allele.
    pub fn add_read(&mut self, frags: &[Frag], has_n: bool) -> bool {
        let too_many = self.p.max_assign > 0 && frags.len() > self.p.max_assign;
        if too_many
            || frags
                .iter()
                .any(|f| self.set.has_separator(f.seq, f.start, f.end))
        {
            return false;
        }
        let best = frags.iter().map(|f| f.similarity).fold(0.0, f64::max);
        let factor = if best < 1.0 { 0.25 } else { 1.0 };
        let mut entries: Vec<Entry> = frags
            .iter()
            .map(|f| {
                let weight = read_weight(f.similarity, self.p.ref_sim, has_n, f.in_intron);
                Entry {
                    allele: f.seq as usize,
                    start: f.start,
                    end: f.end,
                    weight,
                    adjust: factor * weight,
                }
            })
            .collect();
        if entries.is_empty() {
            return false;
        }
        entries.sort_by_key(|e| e.allele);
        let key: Vec<usize> = entries.iter().map(|e| e.allele).collect();
        match self.group_of.get(&key) {
            Some(&g) => {
                for (old, new) in self.groups[g].iter_mut().zip(&entries) {
                    old.start = old.start.min(new.start);
                    old.end = old.end.max(new.end);
                    old.weight += new.weight;
                    old.adjust += new.adjust;
                }
            }
            None => {
                self.group_of.insert(key, self.groups.len());
                self.groups.push(entries);
            }
        }
        true
    }

    /// After the last read: which read groups each allele has, the equivalence classes, and the missing coverage of each allele.
    pub fn finalize(&mut self) {
        for (g, entries) in self.groups.iter().enumerate() {
            for e in entries {
                self.reads_in_allele[e.allele].push(g);
            }
        }
        self.build_classes();
        for a in 0..self.info.len() {
            self.info[a].mc = self.set.missing_coverage(a, 0.01);
        }
    }

    /// Alleles with the same read groups share a class. The order of the classes follows a fingerprint of the groups, as in T1K, since a
    /// tie between two classes is settled by it.
    fn build_classes(&mut self) {
        let read_cnt = self.groups.len() as u32;
        let mut keyed: Vec<(i64, usize)> = self
            .reads_in_allele
            .iter()
            .enumerate()
            .map(|(a, list)| {
                let fp = list.iter().fold(0u32, |b, &g| {
                    b.wrapping_mul(read_cnt).wrapping_add(g as u32) % 1_000_003
                });
                (if list.is_empty() { -1 } else { i64::from(fp) }, a)
            })
            .collect();
        keyed.sort_by(|x, y| y.0.cmp(&x.0).then(x.1.cmp(&y.1)));
        for i in 0..keyed.len() {
            let (b, a) = keyed[i];
            if b == -1 {
                break;
            }
            let twin = (0..i)
                .rev()
                .take_while(|&j| keyed[j].0 == b)
                .find(|&j| self.reads_in_allele[keyed[j].1] == self.reads_in_allele[a]);
            let ec = match twin.and_then(|j| self.info[keyed[j].1].ec) {
                Some(ec) => ec,
                None => {
                    self.ec_alleles.push(Vec::new());
                    self.ec_alleles.len() - 1
                }
            };
            self.ec_alleles[ec].push(a);
            self.info[a].ec = Some(ec);
        }
    }

    /// 0 for a gene with no allele chosen, else one more than the highest rank.
    pub fn allele_types(&self, g: usize) -> i32 {
        self.selected[g]
            .iter()
            .map(|&(_, r)| r + 1)
            .max()
            .unwrap_or(0)
    }
}

/// How much a read counts for an allele: less the less like the allele it is, a tenth with an `N`, a half in an intron.
pub fn read_weight(similarity: f64, ref_sim: f64, has_n: bool, in_intron: bool) -> f64 {
    let segment = ((1.0 - ref_sim) / 4.0).max(0.01);
    let mut w = if similarity < 1.0 - 3.0 * segment {
        0.01
    } else if similarity < 1.0 - 2.0 * segment {
        0.1
    } else if similarity < 1.0 - segment {
        0.5
    } else {
        1.0
    };
    if has_n {
        w /= 10.0;
    }
    if in_intron {
        w /= 2.0;
    }
    w
}
