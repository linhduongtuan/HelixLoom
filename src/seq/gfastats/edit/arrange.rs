//! What is done to the paths as a whole: made from an AGP file or along the jumps, trimmed and sorted; and the overlaps looked for
//! between the ends of segments.

use super::super::{canonical, Assembly, Item, Link, Path};
use super::{gap_length, number, reversed, subpath};
use std::collections::{HashMap, HashSet};

/// The paths and the segments by name, for a file that names many.
struct Names<'a> {
    paths: HashMap<&'a str, usize>,
    segments: HashMap<&'a str, usize>,
}

impl<'a> Names<'a> {
    fn of(a: &'a Assembly) -> Names<'a> {
        let segments = a.segments.iter().enumerate().filter(|(_, s)| !s.gone);
        Names {
            paths: a
                .paths
                .iter()
                .enumerate()
                .map(|(i, p)| (p.name.as_str(), i))
                .collect(),
            segments: segments.map(|(i, s)| (s.name.as_str(), i)).collect(),
        }
    }
}

/// What a `W` line of an AGP file takes: a stretch (from 1, both included) of a path, or else of a segment.
fn component(
    a: &Assembly,
    names: &Names,
    name: &str,
    beg: usize,
    end: usize,
) -> Result<Vec<Item>, String> {
    let whole;
    let path = match (names.paths.get(name), names.segments.get(name)) {
        (Some(&p), _) => &a.paths[p],
        (None, Some(&id)) => {
            whole = Path {
                items: vec![a.whole(id, false)],
                ..Path::default()
            };
            &whole
        }
        (None, None) => return Err(format!("nothing is named '{name}'")),
    };
    let len = a.path_len(path);
    if beg == 0 || beg > end || end > len {
        return Err(format!("'{name}' has no {beg}-{end}: it is {len} long"));
    }
    Ok(if beg == 1 && end == len {
        path.items.clone()
    } else {
        subpath(path, beg - 1, end)
    })
}

/// Replaces the paths with the objects of an AGP file. Gaps at the ends of an object are left off, and said.
pub fn from_agp(a: &mut Assembly, text: &str) -> Result<Vec<String>, String> {
    let mut paths: Vec<Path> = Vec::new();
    let mut named: HashMap<String, usize> = HashMap::new();
    let mut gaps = 0;
    let names = Names::of(a);
    for (i, line) in text.lines().enumerate() {
        if line.trim().is_empty() || line.starts_with('#') {
            continue;
        }
        let bad = |e: String| format!("AGP line {}: {e}", i + 1);
        let f: Vec<&str> = line.trim_end().split('\t').collect();
        if f.len() < 8 {
            return Err(bad("an AGP line has eight or nine fields".into()));
        }
        let object = *named.entry(f[0].to_string()).or_insert_with(|| {
            paths.push(Path {
                name: f[0].to_string(),
                ..Path::default()
            });
            paths.len() - 1
        });
        let items = &mut paths[object].items;
        match f[4] {
            "N" | "U" => {
                gaps += 1;
                let name = match f[6] {
                    "scaffold" => format!("gap{gaps}"),
                    n => n.to_string(),
                };
                items.push(Item::Gap {
                    name,
                    len: gap_length(f[5]).map_err(bad)?,
                });
            }
            _ => {
                let beg = number(f[6]).map_err(bad)?;
                let end = number(f[7]).map_err(bad)?;
                let part = component(a, &names, f[5], beg, end).map_err(bad)?;
                items.extend(if f.get(8) == Some(&"-") {
                    reversed(&part)
                } else {
                    part
                });
            }
        }
    }
    let mut warnings = Vec::new();
    for p in &mut paths {
        if trim_gaps(p) {
            warnings.push(if p.items.is_empty() {
                format!("'{}' holds only gaps and was left out", p.name)
            } else {
                format!("the gaps at the ends of '{}' were left off", p.name)
            });
        }
    }
    paths.retain(|p| !p.items.is_empty());
    a.paths = paths;
    Ok(warnings)
}

fn trim_gaps(p: &mut Path) -> bool {
    let segment = |i: &Item| matches!(i, Item::Seg { .. });
    let first = p.items.iter().position(segment).unwrap_or(p.items.len());
    let end = p.items.iter().rposition(segment).map_or(first, |i| i + 1);
    let cut = first > 0 || end < p.items.len();
    if cut {
        p.items = p.items[first..end].to_vec();
    }
    cut
}

/// Takes the gaps off both ends of every path; a path of gaps only goes.
pub fn remove_terminal_gaps(a: &mut Assembly) {
    for p in &mut a.paths {
        trim_gaps(p);
    }
    a.paths.retain(|p| !p.items.is_empty());
}

/// A path for every segment no path holds, following the jumps from it both ways.
pub fn discover_paths(a: &mut Assembly) {
    let mut seen: HashSet<usize> = a
        .paths
        .iter()
        .flat_map(|p| &p.items)
        .filter_map(|i| match *i {
            Item::Seg { id, .. } => Some(id),
            _ => None,
        })
        .collect();
    // for an oriented segment, what a jump leads to from its end
    let mut next: HashMap<(usize, bool), ((usize, bool), usize)> = HashMap::new();
    for (i, j) in a.jumps.iter().enumerate() {
        next.entry((j.from, j.from_rev))
            .or_insert(((j.to, j.to_rev), i));
        next.entry((j.to, !j.to_rev))
            .or_insert(((j.from, !j.from_rev), i));
    }
    let mut used = HashSet::new();
    let mut names: HashSet<String> = a.paths.iter().map(|p| p.name.clone()).collect();
    for id in 0..a.segments.len() {
        if a.segments[id].gone || seen.contains(&id) {
            continue;
        }
        // back to where the chain starts, or to where it has come round
        let mut first = (id, false);
        let mut round = HashSet::from([id]);
        while let Some(&((s, rev), _)) = next.get(&(first.0, !first.1)) {
            // only a step that the way forward takes too, or the path made would pass this segment by
            if next.get(&(s, !rev)).map(|&(to, _)| to) != Some(first) {
                break;
            }
            if seen.contains(&s) || !round.insert(s) {
                break;
            }
            first = (s, !rev);
        }
        seen.insert(first.0);
        let mut items = vec![a.whole(first.0, first.1)];
        let mut at = first;
        while let Some(&(to, j)) = next.get(&at) {
            if !seen.insert(to.0) {
                break;
            }
            items.push(Item::Gap {
                name: a.jumps[j].name.clone(),
                len: a.jumps[j].len,
            });
            items.push(a.whole(to.0, to.1));
            used.insert(j);
            at = to;
        }
        let base = format!("{}_path", a.segments[first.0].name);
        let (mut name, mut n) = (base.clone(), 1);
        while !names.insert(name.clone()) {
            n += 1;
            name = format!("{base}{n}");
        }
        a.paths.push(Path {
            name,
            comment: String::new(),
            items,
        });
    }
    let mut n = 0;
    a.jumps.retain(|_| {
        n += 1;
        !used.contains(&(n - 1))
    });
}

/// The longest overlap looked for.
pub const MOST_OVERLAP: usize = 20_000;
const BASE: u64 = 0x100_0000_01b3;

fn hash(s: &[u8]) -> u64 {
    s.iter().fold(0u64, |h, &b| {
        h.wrapping_mul(BASE).wrapping_add(u64::from(b))
    })
}

/// Adds a link for every two segment ends that share `shortest` bases or more, exactly: the end of one with the start of the other, on
/// either strand. Returns how many were found.
///
/// ponytail: one hash of each window of the last 20000 bases of every segment; an index of minimizers would be needed for longer
/// overlaps or overlaps with differences.
pub fn discover_overlaps(a: &mut Assembly, shortest: usize) -> usize {
    if shortest == 0 || shortest > MOST_OVERLAP {
        return 0;
    }
    let ends: Vec<((usize, bool), Vec<u8>)> = a
        .segments
        .iter()
        .enumerate()
        .filter(|(_, s)| !s.gone && s.seq.len() >= shortest)
        .flat_map(|(id, s)| {
            let upper = s.seq.to_ascii_uppercase();
            let other = crate::seq::dna::revcom(&upper);
            [((id, false), upper), ((id, true), other)]
        })
        .collect();
    let mut starts: HashMap<u64, Vec<usize>> = HashMap::new();
    for (i, (_, s)) in ends.iter().enumerate() {
        starts.entry(hash(&s[..shortest])).or_default().push(i);
    }
    let top = (1..shortest).fold(1u64, |p, _| p.wrapping_mul(BASE));
    let mut known: HashSet<((usize, bool), (usize, bool))> = a
        .links
        .iter()
        .map(|l| canonical((l.from, l.from_rev), (l.to, l.to_rev)))
        .collect();
    let mut found = 0;
    for (from, s) in &ends {
        let low = s.len().saturating_sub(MOST_OVERLAP);
        let mut at = low;
        let mut h = hash(&s[at..at + shortest.min(s.len() - at)]);
        while at + shortest <= s.len() {
            // the longest overlap comes first: the earliest place
            for &i in starts.get(&h).into_iter().flatten() {
                let (to, t) = &ends[i];
                let n = s.len() - at;
                if to.0 != from.0
                    && t.get(..n) == Some(&s[at..])
                    && known.insert(canonical(*from, *to))
                {
                    a.links.push(Link {
                        from: from.0,
                        from_rev: from.1,
                        to: to.0,
                        to_rev: to.1,
                        cigar: format!("{n}M"),
                        tags: Vec::new(),
                    });
                    found += 1;
                }
            }
            if at + shortest < s.len() {
                h = h
                    .wrapping_sub(u64::from(s[at]).wrapping_mul(top))
                    .wrapping_mul(BASE)
                    .wrapping_add(u64::from(s[at + shortest]));
            }
            at += 1;
        }
    }
    found
}

#[derive(Clone, Debug, PartialEq)]
pub enum Order {
    Ascending,
    Descending,
    Largest,
    Smallest,
    /// The paths named, in this order; the others after them as they were.
    Listed(Vec<String>),
}

pub fn sort(a: &mut Assembly, order: &Order) {
    let lengths: HashMap<String, usize> = a
        .paths
        .iter()
        .map(|p| (p.name.clone(), a.path_len(p)))
        .collect();
    match order {
        Order::Ascending => a.paths.sort_by(|x, y| x.name.cmp(&y.name)),
        Order::Descending => a.paths.sort_by(|x, y| y.name.cmp(&x.name)),
        Order::Largest => a.paths.sort_by_key(|p| std::cmp::Reverse(lengths[&p.name])),
        Order::Smallest => a.paths.sort_by_key(|p| lengths[&p.name]),
        Order::Listed(names) => {
            let mut places = HashMap::new();
            for (i, name) in names.iter().enumerate() {
                places.entry(name.as_str()).or_insert(i);
            }
            a.paths
                .sort_by_key(|p| places.get(p.name.as_str()).copied().unwrap_or(names.len()));
        }
    }
}
