//! The merging of one group: every pair near enough is an edge, the edges are taken from the shortest on, and the sets at the two ends
//! of an edge are joined unless an input would then be in a set twice (Kruskal's order with a condition). Jasmine finds the edges one
//! at a time with a tree of the points; here the records are sorted by their first coordinate, and only those within a record's reach
//! along it are looked at, which gives the same edges.

use super::record::Record;
use super::similar::{edit_similar, jaccard, kmers};
use super::Settings;

const EPS: f64 = 1e-9;

/// The most edges of one group, about a gigabyte of them.
// ponytail: all the edges of a group are held and sorted. k records at one place, from different inputs, are k(k-1)/2 edges (and the
// window is scanned k times k even from one input, which makes no edge). Taking the edges in bands of distance, and dropping those
// between sets that can no longer be joined, would lift this.
const MOST_EDGES: usize = 50_000_000;

/// `(distance, from, to)`, the ends counted within the group.
type Edge = (f64, u32, u32);

fn distance(a: (f64, f64), b: (f64, f64), norm: u32) -> f64 {
    let (dx, dy) = ((a.0 - b.0).abs(), (a.1 - b.1).abs());
    match norm {
        1 => dx + dy,
        2 => (dx * dx + dy * dy).sqrt(),
        p => {
            let m = dx.max(dy);
            if m == 0.0 {
                return 0.0;
            }
            // divided by the larger first, so that a high power neither overflows nor vanishes
            let p = p as i32;
            m * ((dx / m).powi(p) + (dy / m).powi(p)).powf(1.0 / f64::from(p))
        }
    }
}

fn between(a: &Record, b: &Record, s: &Settings) -> f64 {
    distance((a.x, a.y), (b.x, b.y), s.norm)
}

/// Whether the inserted sequences of two records are alike enough: yes when either has none to compare.
fn alike(a: &Record, b: &Record, words: [&[u64]; 2], s: &Settings) -> Result<bool, String> {
    let (Some(x), Some(y)) = (&a.seq, &b.seq) else {
        return Ok(true);
    };
    let need = a.min_id.min(b.min_id);
    let (short, long) = (x.len().min(y.len()), x.len().max(y.len()));
    if (short as f64) < long as f64 * need - EPS {
        return Ok(false);
    }
    if s.use_edit_dist {
        edit_similar(x.as_bytes(), y.as_bytes(), need)
    } else {
        Ok(jaccard(words[0], words[1]) >= need - EPS)
    }
}

/// Whether the intervals of two records overlap by enough of the longer one: yes when either has none.
fn overlapping(a: &Record, b: &Record, share: f64) -> bool {
    let (Some((s1, e1)), Some((s2, e2))) = (a.span, b.span) else {
        return true;
    };
    let both = (e1.min(e2) - s1.max(s2)) as f64;
    both > EPS && both + EPS >= (e1 - s1).max(e2 - s2) as f64 * share
}

/// The edges of a group, in the order they are taken in.
fn edges(at: &[&Record], s: &Settings, most: usize) -> Result<Vec<Edge>, String> {
    let words: Vec<Vec<u64>> = at
        .iter()
        .map(|r| match &r.seq {
            Some(seq) if !s.use_edit_dist => kmers(seq.as_bytes(), s.k),
            _ => Vec::new(),
        })
        .collect();
    let mut order: Vec<usize> = (0..at.len()).collect();
    order.sort_by(|&i, &j| at[i].x.total_cmp(&at[j].x).then(i.cmp(&j)));
    let mut all: Vec<Edge> = Vec::new();
    for (here, &i) in order.iter().enumerate() {
        let a = at[i];
        let window = a.reach + EPS;
        let before = order[..here].iter().rev();
        let after = order[here + 1..].iter();
        let near = before
            .take_while(|&&j| a.x - at[j].x <= window)
            .chain(after.take_while(|&&j| at[j].x - a.x <= window));
        for &j in near {
            let b = at[j];
            if !s.allow_intrasample && a.file == b.file {
                continue;
            }
            let d = between(a, b, s);
            let limit = if s.non_mutual {
                a.reach
            } else {
                a.reach.min(b.reach)
            };
            if d > limit + EPS {
                continue;
            }
            // The two directions of a pair say the same, so only the one that sorts first is kept; except for the centroid rule,
            // which a pair that failed it once may pass later.
            if !s.centroid && d <= b.reach + EPS && (b.hash, &b.id) < (a.hash, &a.id) {
                continue;
            }
            if !overlapping(a, b, s.min_overlap) || !alike(a, b, [&words[i], &words[j]], s)? {
                continue;
            }
            if all.len() == most {
                return Err(format!(
                    "more than {most} pairs of records are near enough to be merged; ask for a smaller --max-dist or merge fewer records at once"
                ));
            }
            all.push((d, i as u32, j as u32));
        }
    }
    sort(&mut all, at);
    Ok(all)
}

/// By distance (those within 1e-9 of the one before count as equal), then by the hashes and the IDs of the two ends.
fn sort(all: &mut [Edge], at: &[&Record]) {
    all.sort_unstable_by(|p, q| p.0.total_cmp(&q.0));
    let (mut last, mut as_one) = (f64::NEG_INFINITY, 0.0);
    for edge in all.iter_mut() {
        if edge.0 - last > EPS {
            as_one = edge.0;
        }
        last = edge.0;
        edge.0 = as_one;
    }
    let ends = |e: &Edge| {
        let (a, b) = (at[e.1 as usize], at[e.2 as usize]);
        (a.hash, b.hash, &a.id, &b.id)
    };
    all.sort_unstable_by(|p, q| p.0.total_cmp(&q.0).then_with(|| ends(p).cmp(&ends(q))));
}

/// The sets as they grow: union-find, with the members and the inputs of each root.
struct Sets {
    parent: Vec<usize>,
    members: Vec<Vec<usize>>,
    /// sorted; not kept up with `--allow-intrasample`, which asks nothing of it
    inputs: Vec<Vec<usize>>,
}

impl Sets {
    fn new(at: &[&Record]) -> Sets {
        Sets {
            parent: (0..at.len()).collect(),
            members: (0..at.len()).map(|i| vec![i]).collect(),
            inputs: at.iter().map(|r| vec![r.file]).collect(),
        }
    }

    fn root(&mut self, mut i: usize) -> usize {
        while self.parent[i] != i {
            self.parent[i] = self.parent[self.parent[i]];
            i = self.parent[i];
        }
        i
    }

    fn join(&mut self, a: usize, b: usize, at: &[&Record], s: &Settings) {
        let (mut big, mut small) = (self.root(a), self.root(b));
        if big == small {
            return;
        }
        if self.members[big].len() < self.members[small].len() {
            std::mem::swap(&mut big, &mut small);
        }
        let shared = |i: &usize| self.inputs[big].binary_search(i).is_ok();
        if !s.allow_intrasample && self.inputs[small].iter().any(shared) {
            return;
        }
        if s.clique && !self.is_clique(big, small, at, s) {
            return;
        }
        if !s.clique && s.centroid && !self.has_centroid(big, small, at, s) {
            return;
        }
        self.parent[small] = big;
        let moved = std::mem::take(&mut self.members[small]);
        self.members[big].extend(moved);
        let moved = std::mem::take(&mut self.inputs[small]);
        if !s.allow_intrasample {
            self.inputs[big].extend(moved);
            self.inputs[big].sort_unstable();
        }
    }

    /// `--clique-merging`: every record of one set within reach of every record of the other.
    fn is_clique(&self, a: usize, b: usize, at: &[&Record], s: &Settings) -> bool {
        self.members[a].iter().all(|&i| {
            self.members[b].iter().all(|&j| {
                let (x, y) = (at[i], at[j]);
                let limit = if s.non_mutual {
                    x.reach.max(y.reach)
                } else {
                    x.reach.min(y.reach)
                };
                between(x, y, s) <= limit + EPS
            })
        })
    }

    /// `--centroid-merging`: every record of the joined set within its own reach of the mean point.
    fn has_centroid(&self, a: usize, b: usize, at: &[&Record], s: &Settings) -> bool {
        let all = || {
            self.members[a]
                .iter()
                .chain(&self.members[b])
                .map(|&i| at[i])
        };
        let n = (self.members[a].len() + self.members[b].len()) as f64;
        let mean = (
            all().map(|r| r.x).sum::<f64>() / n,
            all().map(|r| r.y).sum::<f64>() / n,
        );
        all().all(|r| distance((r.x, r.y), mean, s.norm) <= r.reach + EPS)
    }
}

/// The sets of one group, each as the places of its records among all records, in order.
pub fn cluster(
    records: &[Record],
    group: &[usize],
    s: &Settings,
) -> Result<Vec<Vec<usize>>, String> {
    let at: Vec<&Record> = group.iter().map(|&i| &records[i]).collect();
    let mut sets = Sets::new(&at);
    for (_, a, b) in edges(&at, s, MOST_EDGES)? {
        sets.join(a as usize, b as usize, &at, s);
    }
    Ok(sets
        .members
        .into_iter()
        .filter(|m| !m.is_empty())
        .map(|m| {
            let mut places: Vec<usize> = m.into_iter().map(|i| group[i]).collect();
            places.sort_unstable();
            places
        })
        .collect())
}

#[cfg(test)]
mod tests;
