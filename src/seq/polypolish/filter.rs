//! The insert-size filter: an alignment of a read that has several is kept only where its mate lies at the usual distance and in the usual
//! direction.

use std::collections::{HashMap, HashSet};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Orientation {
    /// The left read forward and the right read reverse.
    Fr,
    /// The left read reverse and the right read forward.
    Rf,
    /// Both on one strand.
    Ff,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Naming {
    Equal,
    Slash,
    Dot,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Options {
    /// `None` finds it from the pairs.
    pub orientation: Option<Orientation>,
    /// Percentiles of the insert sizes (0 to 100): the least and the most that is usual.
    pub low: f64,
    pub high: f64,
}

impl Default for Options {
    fn default() -> Self {
        Options {
            orientation: None,
            low: 0.1,
            high: 99.9,
        }
    }
}

impl Options {
    /// The percentiles must be from 0 to 100 and in order.
    pub fn check(&self) -> Result<(), String> {
        if 0.0 <= self.low && self.low <= self.high && self.high <= 100.0 {
            return Ok(());
        }
        Err(format!(
            "The usual range of insert sizes is from the {}th to the {}th percentile, which is not in order from 0 to 100.",
            self.low, self.high
        ))
    }
}

/// Where an alignment lies, from `start` to `end` (not including it) of target number `target`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Hit {
    pub target: u32,
    pub reverse: bool,
    pub start: usize,
    pub end: usize,
}

/// A line of a SAM file: the read's name, and where it lies (`None` if it does not).
#[derive(Clone, Copy, Debug)]
pub struct Line<'a> {
    pub read: &'a str,
    pub hit: Option<Hit>,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Report {
    pub naming: Naming,
    /// The reads of the first file and of the second, each counted once however many lines it has.
    pub reads_first: usize,
    pub reads_second: usize,
    /// Reads of the first file with a mate in the second.
    pub pairs: usize,
    /// Pairs with one alignment each on one target: the ones that tell the insert size.
    pub measured: usize,
    pub orientation: Option<Orientation>,
    /// The least and the most insert size that is usual; `None` when no pair could be measured.
    pub range: Option<(usize, usize)>,
    pub failed: usize,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Judged {
    /// For each line of the first file, then of the second: does it stay?
    pub first: Vec<bool>,
    pub second: Vec<bool>,
    pub report: Report,
}

type Index<'a> = HashMap<&'a str, Vec<usize>>;

/// The key of a read in its file: its name, or the name without the `/1` (`/2`) or `.1` (`.2`) that ends it; `None` when it has no such ending.
fn stem(name: &str, naming: Naming, second: bool) -> Option<&str> {
    let digit = if second { "2" } else { "1" };
    match naming {
        Naming::Equal => Some(name),
        Naming::Slash => name.strip_suffix(digit)?.strip_suffix('/'),
        Naming::Dot => name.strip_suffix(digit)?.strip_suffix('.'),
    }
}

/// The lines of each read, by its key; the lines of a read need not lie together.
fn index<'a>(lines: &[Line<'a>], naming: Naming, second: bool) -> Index<'a> {
    let mut by_read: Index = HashMap::new();
    for (i, l) in lines.iter().enumerate() {
        if let Some(key) = stem(l.read, naming, second) {
            by_read.entry(key).or_default().push(i);
        }
    }
    by_read
}

/// How two alignments of mates lie: the one that starts first is the left one, and a forward one before a reverse one where they start together.
fn class(x: &Hit, y: &Hit) -> Orientation {
    if x.reverse == y.reverse {
        return Orientation::Ff;
    }
    let left = if (x.start, x.reverse) <= (y.start, y.reverse) {
        x
    } else {
        y
    };
    if left.reverse {
        Orientation::Rf
    } else {
        Orientation::Fr
    }
}

fn insert(x: &Hit, y: &Hit) -> usize {
    x.end.max(y.end) - x.start.min(y.start)
}

/// The value at the percentile `p` (0 to 100) of the sorted `sizes` by the nearest-rank method; the `1e-9` keeps a rank that is a whole
/// number (`0.1 x 1000 / 100`) from going up by one when floating point makes it a hair over.
fn percentile(sizes: &[usize], p: f64) -> usize {
    let n = sizes.len();
    let rank = (p * n as f64 / 100.0 - 1e-9).ceil().max(1.0) as usize;
    sizes[rank.min(n) - 1]
}

/// The mapped lines of a read, with their places.
fn mapped(lines: &[Line], ids: &[usize]) -> Vec<(usize, Hit)> {
    ids.iter()
        .filter_map(|&i| lines[i].hit.map(|h| (i, h)))
        .collect()
}

/// The pairs of reads, from the keys that both files have: the lines of each.
fn pairs_of<'a>(
    first: &'a Index,
    second: &'a Index,
) -> impl Iterator<Item = (&'a Vec<usize>, &'a Vec<usize>)> {
    first
        .iter()
        .filter_map(|(k, a)| second.get(k).map(|b| (a, b)))
}

/// The orientation that most pairs have; the first of FR, RF and FF where two have as many; `None` with no pair.
fn commonest(measured: &[(Orientation, usize)]) -> Option<Orientation> {
    let mut best: Option<(usize, Orientation)> = None;
    for c in [Orientation::Fr, Orientation::Rf, Orientation::Ff] {
        let n = measured.iter().filter(|m| m.0 == c).count();
        if n > 0 && best.is_none_or(|(most, _)| n > most) {
            best = Some((n, c));
        }
    }
    best.map(|b| b.1)
}

/// Tells for each line of the two files of alignments of the two reads files whether it stays.
///
/// The usual insert size comes from the pairs in which each read has one alignment (on one target); a read with one alignment is never
/// taken away. An alignment of a read with several stays when some alignment of its mate is the right way round, within the usual range
/// of the insert size, on the same target; a read whose mate has no alignment keeps them all. The lines of a read need not lie together.
pub fn judge(first: &[Line], second: &[Line], o: &Options) -> Result<Judged, String> {
    o.check()?;
    // the way of naming mates that pairs the most reads; the first of the three where two pair as many
    let mut best: Option<(usize, Naming, Index, Index)> = None;
    for naming in [Naming::Equal, Naming::Slash, Naming::Dot] {
        let (a, b) = (index(first, naming, false), index(second, naming, true));
        let pairs = pairs_of(&a, &b).count();
        if best.as_ref().is_none_or(|(most, ..)| pairs > *most) {
            best = Some((pairs, naming, a, b));
        }
    }
    let Some((pairs, naming, a, b)) = best.filter(|(pairs, ..)| *pairs > 0) else {
        return Err("No pair of reads was found: no read of the first file has a mate in the second, by the same name or by the name with /1 and /2 or .1 and .2 at its end.".into());
    };
    let reads = |lines: &[Line]| lines.iter().map(|l| l.read).collect::<HashSet<_>>().len();
    // the insert sizes of the pairs of reads with one alignment each on one target, and how the mates lie
    let mut measured: Vec<(Orientation, usize)> = Vec::new();
    for (x, y) in pairs_of(&a, &b) {
        if let ([(_, p)], [(_, q)]) = (mapped(first, x).as_slice(), mapped(second, y).as_slice()) {
            if p.target == q.target {
                measured.push((class(p, q), insert(p, q)));
            }
        }
    }
    let orientation = o.orientation.or_else(|| commonest(&measured));
    let mut sizes: Vec<usize> = measured
        .iter()
        .filter(|m| Some(m.0) == orientation)
        .map(|m| m.1)
        .collect();
    sizes.sort_unstable();
    let range =
        (!sizes.is_empty()).then(|| (percentile(&sizes, o.low), percentile(&sizes, o.high)));
    let mut judged = Judged {
        first: vec![true; first.len()],
        second: vec![true; second.len()],
        report: Report {
            naming,
            reads_first: reads(first),
            reads_second: reads(second),
            pairs,
            measured: sizes.len(),
            orientation,
            range,
            failed: 0,
        },
    };
    let (Some(orientation), Some((least, most))) = (orientation, range) else {
        return Ok(judged);
    };
    let fits = |p: &Hit, q: &Hit| {
        p.target == q.target && class(p, q) == orientation && (least..=most).contains(&insert(p, q))
    };
    for (x, y) in pairs_of(&a, &b) {
        let (mine, theirs) = (mapped(first, x), mapped(second, y));
        if mine.len() > 1 {
            for (i, p) in &mine {
                judged.first[*i] = theirs.is_empty() || theirs.iter().any(|(_, q)| fits(p, q));
            }
        }
        if theirs.len() > 1 {
            for (i, q) in &theirs {
                judged.second[*i] = mine.is_empty() || mine.iter().any(|(_, p)| fits(p, q));
            }
        }
    }
    judged.report.failed = judged
        .first
        .iter()
        .chain(&judged.second)
        .filter(|stays| !**stays)
        .count();
    Ok(judged)
}
