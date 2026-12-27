//! What the reads say as a whole: the background mismatch rate and the read length N90, which pieces and insertions can be believed,
//! and how many reads lie over a place.

use super::input::{Data, Piece};
use super::Options;
use std::collections::{BTreeMap, HashMap, HashSet};

/// Windows of this many bases hold the mismatch rates and the coverage.
pub(super) const WINDOW: u32 = 1000;

/// No read is asked to be longer than this.
const LONG_ENOUGH: u32 = 7000;

/// Intervals of one kind, to count those over a point.
#[derive(Debug, Default)]
struct Spans {
    starts: Vec<u32>,
    ends: Vec<u32>,
}

impl Spans {
    fn add(&mut self, start: u32, end: u32) {
        if end > start {
            self.starts.push(start);
            self.ends.push(end);
        }
    }

    /// The intervals `[start, end)` that hold `x`.
    fn over(&self, x: u32) -> u32 {
        let started = self.starts.partition_point(|&s| s <= x);
        let ended = self.ends.partition_point(|&e| e <= x);
        (started - ended) as u32
    }
}

/// The reads over a place of the reference, in one sample.
#[derive(Clone, Copy, Debug, Default)]
pub(super) struct Counts {
    /// Primary and supplementary records, by haplotype (0 for none, 1, 2).
    pub hp: [u32; 3],
    /// Secondary records that end near the place, that start near it, and all over it.
    pub sec_end: u32,
    pub sec_start: u32,
    pub sec_all: u32,
}

/// Sample, contig, haplotype.
type Key = (u16, u32, u8);

/// Alignments (start, end) by start, and the longest of them.
type Longest = (Vec<(u32, u32)>, u32);

#[derive(Debug, Default)]
pub(super) struct Depth {
    /// Mismatches per 1000 above which a read is unusual.
    pub background: f64,
    pub min_aligned: u32,
    records: BTreeMap<Key, Spans>,
    /// Believed reads, in windows.
    windows: BTreeMap<Key, Spans>,
    /// The secondary records, by sample and contig.
    secondary: BTreeMap<(u16, u32), Longest>,
}

impl Depth {
    pub fn counts(&self, sample: u16, contig: u32, pos: u32) -> Counts {
        let mut c = Counts::default();
        for (hp, count) in c.hp.iter_mut().enumerate() {
            let spans = self.records.get(&(sample, contig, hp as u8));
            *count = spans.map_or(0, |s| s.over(pos));
        }
        let Some((list, longest)) = self.secondary.get(&(sample, contig)) else {
            return c;
        };
        let started = &list[..list.partition_point(|s| s.0 <= pos)];
        let near = started.iter().rev().take_while(|s| s.0 + longest >= pos);
        for &(start, end) in near.filter(|s| s.1 >= pos) {
            c.sec_all += 1;
            if pos - start <= 50 {
                c.sec_start += 1;
            } else if end - pos <= 50 {
                c.sec_end += 1;
            }
        }
        c
    }

    /// The believed reads of a haplotype that touch a window.
    pub fn window(&self, sample: u16, contig: u32, hp: u8, window: u32) -> u32 {
        let spans = self.windows.get(&(sample, contig, hp));
        spans.map_or(0, |s| s.over(window))
    }
}

fn same_read(a: &Piece, b: &Piece) -> bool {
    (a.sample, a.read) == (b.sample, b.read)
}

/// numpy's quantile of values given as how often each of 0, 1, 2... is there.
fn quantile_of(counts: &[u64], q: f64) -> Option<f64> {
    let last = counts.iter().sum::<u64>().checked_sub(1)?;
    let at = q * last as f64;
    let value = |k: u64| {
        let mut seen = 0;
        let found = counts.iter().position(|&n| {
            seen += n;
            seen > k
        });
        found.unwrap_or(0) as f64
    };
    let (low, high) = (value(at.floor() as u64), value(at.ceil() as u64));
    Some(low + (high - low) * at.fract())
}

/// The longest length such that the reads longer than it hold at most 0.9 of the bases.
fn n90(lengths: &mut [u32]) -> Option<u32> {
    lengths.sort_unstable_by(|a, b| b.cmp(a));
    let total: u64 = lengths.iter().map(|&l| u64::from(l)).sum();
    let mut sum = 0;
    lengths.iter().copied().find(|&l| {
        sum += u64::from(l);
        sum * 10 > total * 9
    })
}

/// The background mismatch rate (the median over the samples of the 0.95 quantile) and, for each sample, the N90 of its reads, cut to
/// what is long enough.
fn statistics(data: &Data, samples: usize, o: &Options) -> (f64, Vec<Option<u32>>) {
    let mut rates = vec![vec![0u64; 1001]; samples];
    let mut lengths = vec![Vec::new(); samples];
    // a long alignment counts as often as it holds 2000 bases, and once more
    let mut add = |sample: u16, mm: u16, bases: u32| {
        rates[usize::from(sample)][usize::from(mm)] += u64::from(bases / 2000 + 1);
    };
    for r in data.rows.iter().filter(|r| !r.split) {
        add(r.sample, r.mm, r.read_len);
        lengths[usize::from(r.sample)].push(r.read_len);
    }
    for read in data.pieces.chunk_by(same_read).filter(|r| r.len() > 1) {
        read.iter()
            .for_each(|p| add(p.sample, p.mm, p.end - p.start));
        let longest = read.iter().map(|p| p.read_len).max();
        lengths[usize::from(read[0].sample)].extend(longest);
    }
    let mut each: Vec<f64> = rates.iter().filter_map(|r| quantile_of(r, 0.95)).collect();
    each.sort_by(f64::total_cmp);
    let background = match each.len() {
        0 => 0.0,
        n => (each[(n - 1) / 2] + each[n / 2]) / 2.0,
    };
    let enough = o.min_aligned_length.unwrap_or(LONG_ENOUGH);
    let each_n90 = lengths.iter_mut().map(|l| n90(l).map(|n| n.min(enough)));
    (background, each_n90.collect())
}

/// The windows where clean reads and unusual ones are mixed, which says that something is wrong with the reference there.
fn mismatch_windows(data: &Data, background: f64) -> HashSet<(u32, u32)> {
    // reads, reads at the background or above, reads above it
    let mut windows: HashMap<(u32, u32), [u32; 3]> = HashMap::new();
    let mut add = |contig: u32, start: u32, end: u32, mm: u16| {
        for w in start / WINDOW..=end / WINDOW {
            let n = windows.entry((contig, w)).or_default();
            n[0] += 1;
            n[1] += u32::from(f64::from(mm) >= background);
            n[2] += u32::from(f64::from(mm) > background);
        }
    };
    for r in data.rows.iter().filter(|r| !r.split) {
        add(r.contig, r.start, r.end, r.mm);
    }
    for read in data.pieces.chunk_by(same_read).filter(|r| r.len() > 1) {
        for p in read {
            add(p.contig, p.start, p.end, p.mm);
        }
    }
    let mixed = |[n, high, above]: [u32; 3]| {
        n >= 5 && high >= 4 && n - high >= (n / 10).clamp(5, 15) && above > 0
    };
    let kept = windows.into_iter().filter(|w| mixed(w.1));
    kept.map(|w| w.0).collect()
}

/// Sets `pass` on each piece and insertion: mapped well enough, not unusual where reads are mixed, and of a read that is long enough
/// and more than half aligned (with `--min-aligned-length`, only long enough).
fn mark(data: &mut Data, depth: &Depth, o: &Options) {
    let mixed = mismatch_windows(data, depth.background);
    let believed = |mapq: u8, mm: u16, contig: u32, start: u32, end: u32| {
        let unusual = f64::from(mm) >= depth.background
            && (start / WINDOW..=end / WINDOW).any(|w| mixed.contains(&(contig, w)));
        mapq >= o.min_mapq && !unusual
    };
    let mut whole: HashMap<(u16, u64), bool> = HashMap::new();
    for read in data.pieces.chunk_by_mut(same_read) {
        let aligned: u64 = read.iter().map(|p| u64::from(p.to - p.from)).sum();
        let length = read.iter().map(|p| p.read_len).max().unwrap_or(0);
        let long = aligned >= u64::from(depth.min_aligned)
            && (o.min_aligned_length.is_some() || 2 * aligned >= u64::from(length));
        whole.insert((read[0].sample, read[0].read), long);
        for p in read {
            p.pass = long && believed(p.mapq, p.mm, p.contig, p.start, p.end);
        }
    }
    for i in &mut data.inserted {
        let long = whole.get(&(i.sample, i.read)) == Some(&true);
        i.pass = long && believed(i.mapq, i.mm, i.contig, i.pos, i.pos);
    }
}

/// Labels the pieces and insertions and makes the counts.
pub(super) fn label(data: &mut Data, samples: usize, o: &Options) -> Depth {
    let (background, n90) = statistics(data, samples, o);
    let shortest = n90.iter().flatten().copied().min().unwrap_or(LONG_ENOUGH);
    let mut depth = Depth {
        background,
        min_aligned: o.min_aligned_length.unwrap_or(shortest),
        ..Depth::default()
    };
    mark(data, &depth, o);
    for r in &data.rows {
        if r.mapq <= o.min_mapq {
            continue;
        }
        // strictly over the place: after its first base and before its end
        let key = (r.sample, r.contig, r.hp);
        depth
            .records
            .entry(key)
            .or_default()
            .add(r.start + 1, r.end);
        let long = n90[usize::from(r.sample)].is_some_and(|n| r.read_len >= n);
        let clean = f64::from(r.mm) <= background && r.read_len - r.aligned < r.aligned;
        if !r.split && long && clean {
            let spans = depth.windows.entry(key).or_default();
            spans.add(r.start / WINDOW, r.end / WINDOW + 1);
        }
    }
    for read in data.pieces.chunk_by(same_read).filter(|r| r.len() > 1) {
        for p in read.iter().filter(|p| p.pass) {
            let spans = depth.windows.entry((p.sample, p.contig, p.hp)).or_default();
            spans.add(p.start / WINDOW, p.end / WINDOW + 1);
        }
    }
    for spans in depth.records.values_mut().chain(depth.windows.values_mut()) {
        spans.starts.sort_unstable();
        spans.ends.sort_unstable();
    }
    for s in &data.secondary {
        let list = depth.secondary.entry((s.sample, s.contig)).or_default();
        list.0.push((s.start, s.end));
        list.1 = list.1.max(s.end - s.start);
    }
    depth
        .secondary
        .values_mut()
        .for_each(|l| l.0.sort_unstable());
    depth
}

#[cfg(test)]
mod tests;
