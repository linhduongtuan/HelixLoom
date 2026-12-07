//! The numbers of an assembly: the summary, the N*/NG* table, a row to a path or a segment, the coordinates, and the graph.

use super::{canonical, Assembly, End, Item, Path};
use std::collections::{BTreeMap, BTreeSet, HashSet};

/// The lengths of a set of things, longest first.
pub struct Lengths(Vec<usize>);

impl Lengths {
    pub fn new(mut all: Vec<usize>) -> Self {
        all.sort_unstable_by(|a, b| b.cmp(a));
        Lengths(all)
    }

    pub fn count(&self) -> usize {
        self.0.len()
    }

    pub fn total(&self) -> usize {
        self.0.iter().sum()
    }

    pub fn largest(&self) -> usize {
        self.0.first().copied().unwrap_or(0)
    }

    pub fn smallest(&self) -> usize {
        self.0.last().copied().unwrap_or(0)
    }

    pub fn mean(&self) -> f64 {
        if self.0.is_empty() {
            0.0
        } else {
            self.total() as f64 / self.count() as f64
        }
    }

    /// N`x` and L`x` of a size (the total, or the expected genome): the length at which the longest things first add up to `x` percent of
    /// it, and how many that took. `None` when they never do.
    pub fn nx(&self, x: u32, size: u64) -> Option<(usize, usize)> {
        let mut sum = 0u128;
        for (i, &len) in self.0.iter().enumerate() {
            sum += len as u128;
            if sum * 100 >= u128::from(size) * u128::from(x) {
                return Some((len, i + 1));
            }
        }
        None
    }

    /// The area under the Nx curve: the sum of the squares over a size.
    pub fn aun(&self, size: u64) -> f64 {
        self.0.iter().map(|&l| (l as f64) * (l as f64)).sum::<f64>() / size as f64
    }
}

#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Bases {
    pub a: u64,
    pub c: u64,
    pub g: u64,
    pub t: u64,
    pub soft: u64,
}

impl Bases {
    pub fn add(&mut self, seq: &[u8]) {
        for &b in seq {
            match b.to_ascii_uppercase() {
                b'A' => self.a += 1,
                b'C' => self.c += 1,
                b'G' => self.g += 1,
                b'T' | b'U' => self.t += 1,
                _ => {}
            }
            if b.is_ascii_lowercase() && !matches!(b, b'n' | b'x') {
                self.soft += 1;
            }
        }
    }

    /// Percent of the A, C, G and T that are C or G; not a number when there are none.
    pub fn gc(&self) -> f64 {
        100.0 * (self.c + self.g) as f64 / (self.a + self.c + self.g + self.t) as f64
    }
}

/// What a path is made of.
pub struct PathStats {
    pub length: usize,
    pub contigs: Vec<usize>,
    pub gaps: Vec<usize>,
    pub bases: Bases,
    pub circular: bool,
}

fn self_linked(a: &Assembly) -> HashSet<usize> {
    a.links
        .iter()
        .filter(|l| l.from == l.to && l.from_rev == l.to_rev)
        .map(|l| l.from)
        .collect()
}

/// The joins that the links make, each named once for both strands.
fn joins(a: &Assembly) -> HashSet<(End, End)> {
    a.links
        .iter()
        .map(|l| canonical((l.from, l.from_rev), (l.to, l.to_rev)))
        .collect()
}

/// A path is a circle when a link leads from the end of its last segment to the start of its first.
fn circular(path: &Path, joins: &HashSet<(End, End)>) -> bool {
    let end = |i: Option<&Item>| match i {
        Some(&Item::Seg { id, rev, .. }) => Some((id, rev)),
        _ => None,
    };
    match (end(path.items.first()), end(path.items.last())) {
        (Some(first), Some(last)) => joins.contains(&canonical(last, first)),
        _ => false,
    }
}

pub fn path_stats(a: &Assembly) -> Vec<PathStats> {
    let joins = joins(a);
    a.paths
        .iter()
        .map(|path| {
            let mut s = PathStats {
                length: a.path_len(path),
                contigs: Vec::new(),
                gaps: Vec::new(),
                bases: Bases::default(),
                circular: circular(path, &joins),
            };
            for item in &path.items {
                match *item {
                    Item::Seg { id, rev, from, to } => {
                        s.contigs.push(to - from);
                        if let Some(part) = a.bases(id, rev, from, to) {
                            s.bases.add(&part);
                        }
                    }
                    Item::Gap { len, .. } => s.gaps.push(len),
                    Item::Overlap(_) => {}
                }
            }
            s
        })
        .collect()
}

/// The graph of segments and the links between their ends.
pub struct Graph {
    /// Segment ends that no link touches.
    pub dead_ends: usize,
    /// Components of segments with a link, and the length of the longest.
    pub connected: usize,
    pub largest_connected: u64,
    /// Segments with no link at all, and their length.
    pub isolated: usize,
    pub isolated_length: u64,
    /// Every component, the lone segments too.
    pub separated: usize,
    /// Each bubble as the segments that are its branches.
    pub bubbles: Vec<Vec<usize>>,
    pub circular_segments: usize,
}

/// A segment and whether its 3' end is meant.
type Side = (usize, bool);

fn root(parent: &mut [usize], mut i: usize) -> usize {
    while parent[i] != i {
        parent[i] = parent[parent[i]];
        i = parent[i];
    }
    i
}

/// The branches between the same two segment ends: two or more of them, or one beside a link that goes straight across.
fn bubbles(a: &Assembly, beside: &BTreeMap<Side, BTreeSet<Side>>) -> Vec<Vec<usize>> {
    let only = |end: Side| match beside.get(&end) {
        Some(n) if n.len() == 1 => n.first().copied().filter(|o| o.0 != end.0),
        _ => None,
    };
    let mut between: BTreeMap<(Side, Side), Vec<usize>> = BTreeMap::new();
    for id in 0..a.segments.len() {
        let (Some(x), Some(y)) = (only((id, false)), only((id, true))) else {
            continue;
        };
        if x != y {
            between.entry((x.min(y), x.max(y))).or_default().push(id);
        }
    }
    between
        .into_iter()
        .filter(|((x, y), branches)| {
            branches.len() > 1 || beside.get(x).is_some_and(|n| n.contains(y))
        })
        .map(|(_, branches)| branches)
        .collect()
}

pub fn graph(a: &Assembly) -> Graph {
    let n = a.segments.len();
    let mut parent: Vec<usize> = (0..n).collect();
    let mut beside: BTreeMap<Side, BTreeSet<Side>> = BTreeMap::new();
    for l in &a.links {
        let (from, to) = ((l.from, !l.from_rev), (l.to, l.to_rev));
        beside.entry(from).or_default().insert(to);
        beside.entry(to).or_default().insert(from);
        let (x, y) = (root(&mut parent, l.from), root(&mut parent, l.to));
        parent[x] = y;
    }
    // for each component: its segments' length, and whether any of them has a link
    let mut parts: BTreeMap<usize, (u64, bool)> = BTreeMap::new();
    let mut dead_ends = 0;
    for (id, s) in a.segments.iter().enumerate().filter(|(_, s)| !s.gone) {
        let ends = [(id, false), (id, true)];
        dead_ends += ends.iter().filter(|e| !beside.contains_key(e)).count();
        let part = parts.entry(root(&mut parent, id)).or_default();
        part.0 += s.len as u64;
        part.1 |= ends.iter().any(|e| beside.contains_key(e));
    }
    let linked = || parts.values().filter(|p| p.1);
    let lone = || parts.values().filter(|p| !p.1);
    Graph {
        dead_ends,
        connected: linked().count(),
        largest_connected: linked().map(|p| p.0).max().unwrap_or(0),
        isolated: lone().count(),
        isolated_length: lone().map(|p| p.0).sum(),
        separated: parts.len(),
        bubbles: bubbles(a, &beside),
        circular_segments: self_linked(a).len(),
    }
}

fn two(x: f64) -> String {
    if x.is_nan() {
        "nan".into()
    } else {
        format!("{x:.2}")
    }
}

/// Labels and what they are, in the order they are written.
pub type Table = Vec<(String, String)>;

fn row(table: &mut Table, label: impl Into<String>, value: impl ToString) {
    table.push((label.into(), value.to_string()));
}

/// The lines about a set of scaffolds or contigs.
fn block(t: &mut Table, (word, title): (&str, &str), l: &Lengths, genome: Option<u64>) {
    let total = l.total() as u64;
    let half = l.nx(50, total).unwrap_or_default();
    row(t, format!("# {word}s"), l.count());
    row(t, format!("Total {word} length"), total);
    row(t, format!("Average {word} length"), two(l.mean()));
    row(t, format!("{title} N50"), half.0);
    row(t, format!("{title} auN"), two(l.aun(total)));
    row(t, format!("{title} L50"), half.1);
    if let Some(g) = genome {
        let half = l.nx(50, g).unwrap_or_default();
        row(t, format!("{title} NG50"), half.0);
        row(t, format!("{title} auNG"), two(l.aun(g)));
        row(t, format!("{title} LG50"), half.1);
    }
    row(t, format!("Largest {word}"), l.largest());
    row(t, format!("Smallest {word}"), l.smallest());
}

fn live(a: &Assembly) -> impl Iterator<Item = &super::Segment> {
    a.segments.iter().filter(|s| !s.gone)
}

/// The lengths of the scaffolds, the contigs and the gaps in them.
fn lengths(paths: &[PathStats]) -> (Lengths, Lengths, Lengths) {
    (
        Lengths::new(paths.iter().map(|p| p.length).collect()),
        Lengths::new(paths.iter().flat_map(|p| p.contigs.clone()).collect()),
        Lengths::new(paths.iter().flat_map(|p| p.gaps.clone()).collect()),
    )
}

/// The summary; the branches of each bubble are listed when asked for.
pub fn summary(a: &Assembly, genome: Option<u64>, list_bubbles: bool) -> Table {
    let paths = path_stats(a);
    let (scaffolds, contigs, gaps) = lengths(&paths);
    let mut t = Table::new();
    if let Some(g) = genome {
        row(&mut t, "Expected genome size", g);
    }
    block(&mut t, ("scaffold", "Scaffold"), &scaffolds, genome);
    block(&mut t, ("contig", "Contig"), &contigs, genome);
    let gap_total = gaps.total() as u64;
    let half = gaps.nx(50, gap_total).unwrap_or_default();
    row(&mut t, "# gaps in scaffolds", gaps.count());
    row(&mut t, "Total gap length in scaffolds", gap_total);
    row(&mut t, "Average gap length in scaffolds", two(gaps.mean()));
    row(&mut t, "Gap N50 in scaffolds", half.0);
    row(&mut t, "Gap auN in scaffolds", two(gaps.aun(gap_total)));
    row(&mut t, "Gap L50 in scaffolds", half.1);
    row(&mut t, "Largest gap in scaffolds", gaps.largest());
    row(&mut t, "Smallest gap in scaffolds", gaps.smallest());
    let mut bases = Bases::default();
    for s in live(a) {
        bases.add(&s.seq);
    }
    let segments = live(a).count();
    let total: u64 = live(a).map(|s| s.len as u64).sum();
    row(
        &mut t,
        "Base composition (A:C:G:T)",
        format!("{}:{}:{}:{}", bases.a, bases.c, bases.g, bases.t),
    );
    row(
        &mut t,
        "GC content %",
        two(if segments == 0 { 0.0 } else { bases.gc() }),
    );
    row(&mut t, "# soft-masked bases", bases.soft);
    row(&mut t, "# segments", segments);
    row(&mut t, "Total segment length", total);
    row(
        &mut t,
        "Average segment length",
        two(total as f64 / segments as f64),
    );
    row(&mut t, "# gaps", gaps.count() + a.jumps.len());
    row(&mut t, "# paths", a.paths.len());
    if !a.links.is_empty() {
        let g = graph(a);
        row(&mut t, "# edges", a.links.len());
        row(
            &mut t,
            "Average degree",
            two(a.links.len() as f64 / segments as f64),
        );
        row(&mut t, "# connected components", g.connected);
        row(
            &mut t,
            "Largest connected component length",
            g.largest_connected,
        );
        row(&mut t, "# dead ends", g.dead_ends);
        row(&mut t, "# disconnected components", g.isolated);
        row(
            &mut t,
            "Total length disconnected components",
            g.isolated_length,
        );
        row(&mut t, "# separated components", g.separated);
        row(&mut t, "# bubbles", g.bubbles.len());
        if list_bubbles {
            for (i, branches) in g.bubbles.iter().enumerate() {
                let names: Vec<&str> = branches
                    .iter()
                    .map(|&id| a.segments[id].name.as_str())
                    .collect();
                row(&mut t, format!("Bubble {}", i + 1), names.join(","));
            }
        }
        row(&mut t, "# circular segments", g.circular_segments);
        row(
            &mut t,
            "# circular paths",
            paths.iter().filter(|p| p.circular).count(),
        );
    }
    t
}

/// N10 to N100 and L10 to L100 (and NG, LG when the genome size is given) of scaffolds, contigs and gaps.
pub fn nstar(a: &Assembly, genome: Option<u64>) -> Table {
    let (scaffolds, contigs, gaps) = lengths(&path_stats(a));
    let mut t = Table::new();
    let steps = || (1..=10).map(|i| i * 10);
    for (word, l, ng) in [
        ("Scaffold", &scaffolds, true),
        ("Contig", &contigs, true),
        ("Gap", &gaps, false),
    ] {
        let mut sizes = vec![("", l.total() as u64)];
        if let (Some(g), true) = (genome, ng) {
            sizes.push(("G", g));
        }
        for (g, size) in sizes {
            for x in steps() {
                row(
                    &mut t,
                    format!("{word} N{g}{x}"),
                    l.nx(x, size).unwrap_or_default().0,
                );
            }
            for x in steps() {
                row(
                    &mut t,
                    format!("{word} L{g}{x}"),
                    l.nx(x, size).unwrap_or_default().1,
                );
            }
        }
    }
    t
}

fn yes(b: bool) -> &'static str {
    if b {
        "Y"
    } else {
        "N"
    }
}

/// One row to a path.
pub fn path_report(a: &Assembly) -> String {
    let mut out = String::from("Seq\tHeader\tComment\tTotal path length\tTotal segment length\tContig N\tA\tC\tG\tT\t# soft-masked bases\tIs circular\n");
    for (i, (p, s)) in a.paths.iter().zip(path_stats(a)).enumerate() {
        let b = s.bases;
        out.push_str(&format!(
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\n",
            i + 1,
            p.name,
            p.comment,
            s.length,
            s.contigs.iter().sum::<usize>(),
            s.contigs.len(),
            b.a,
            b.c,
            b.g,
            b.t,
            b.soft,
            yes(s.circular)
        ));
    }
    out
}

/// One row to a segment, with its bases and qualities when `sequences` are asked for.
pub fn segment_report(a: &Assembly, sequences: bool) -> String {
    let mut out = String::from("Seq\tHeader\tComment\tTotal segment length\tA\tC\tG\tT\tGC content %\t# soft-masked bases\tIs circular");
    if sequences {
        out.push_str("\tSequence\tQuality");
    }
    out.push('\n');
    let loops = self_linked(a);
    for (i, (id, s)) in a
        .segments
        .iter()
        .enumerate()
        .filter(|(_, s)| !s.gone)
        .enumerate()
    {
        let mut b = Bases::default();
        b.add(&s.seq);
        out.push_str(&format!(
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            i + 1,
            s.name,
            s.comment,
            s.len,
            b.a,
            b.c,
            b.g,
            b.t,
            two(b.gc()),
            b.soft,
            yes(loops.contains(&id))
        ));
        if sequences {
            out.push_str(&format!(
                "\t{}\t{}",
                String::from_utf8_lossy(&s.seq),
                String::from_utf8_lossy(&s.qual)
            ));
        }
        out.push('\n');
    }
    out
}

/// What lies where in a path: each segment and gap, where its first new base is, and how many of its bases the one before has already
/// given.
pub fn walk(path: &Path) -> impl Iterator<Item = (&Item, usize, usize)> {
    let (mut at, mut overlap) = (0usize, 0usize);
    path.items.iter().filter_map(move |item| {
        let (len, skip) = match *item {
            Item::Overlap(n) => {
                overlap = n;
                return None;
            }
            Item::Seg { from, to, .. } => (to - from, overlap.min(to - from)),
            Item::Gap { len, .. } => (len, 0),
        };
        overlap = 0;
        let start = at;
        at += len - skip;
        Some((item, start, skip))
    })
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Of {
    Agp,
    Scaffolds,
    Contigs,
    Gaps,
}

/// Where the scaffolds, contigs or gaps lie: AGP 2.1, or BED (from 0, the end not included).
pub fn coordinates(a: &Assembly, of: Of) -> String {
    let mut out = String::new();
    for p in &a.paths {
        if of == Of::Scaffolds {
            out.push_str(&format!("{}\t0\t{}\n", p.name, a.path_len(p)));
            continue;
        }
        let mut part = 0;
        for (item, start, skip) in walk(p) {
            match *item {
                Item::Gap { len, .. } if len > 0 => {
                    part += 1;
                    if of == Of::Gaps {
                        out.push_str(&format!("{}\t{start}\t{}\n", p.name, start + len));
                    } else if of == Of::Agp {
                        out.push_str(&format!(
                            "{}\t{}\t{}\t{part}\tN\t{len}\tscaffold\tyes\tunspecified\n",
                            p.name,
                            start + 1,
                            start + len
                        ));
                    }
                }
                Item::Seg { id, rev, from, to } if to - from > skip => {
                    part += 1;
                    let end = start + (to - from - skip);
                    if of == Of::Contigs {
                        out.push_str(&format!("{}\t{start}\t{end}\n", p.name));
                    } else if of == Of::Agp {
                        // what overlaps is left to the segment before: it is at the start of this one as the path reads it
                        let (from, to) = if rev {
                            (from, to - skip)
                        } else {
                            (from + skip, to)
                        };
                        out.push_str(&format!(
                            "{}\t{}\t{end}\t{part}\tW\t{}\t{}\t{to}\t{}\n",
                            p.name,
                            start + 1,
                            a.segments[id].name,
                            from + 1,
                            if rev { '-' } else { '+' }
                        ));
                    }
                }
                _ => {}
            }
        }
    }
    out
}

/// The names and lengths of the scaffolds, contigs or gaps.
pub fn sizes(a: &Assembly, of: Of) -> String {
    let mut out = String::new();
    for p in &a.paths {
        if of == Of::Scaffolds {
            out.push_str(&format!("{}\t{}\n", p.name, a.path_len(p)));
        }
        for item in &p.items {
            match item {
                Item::Seg { id, from, to, .. } if of == Of::Contigs => {
                    out.push_str(&format!("{}\t{}\n", a.segments[*id].name, to - from));
                }
                Item::Gap { name, len } if of == Of::Gaps => {
                    out.push_str(&format!("{name}\t{len}\n"));
                }
                _ => {}
            }
        }
    }
    out
}

#[cfg(test)]
mod tests;
