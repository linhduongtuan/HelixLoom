//! The most probable state of each window (Viterbi), the minimum block lengths, and the blocks.

use super::cov::{window_span, Series};
use super::model::{Model, START};
use super::{Options, COL, DUP, ERR, HAP};
use crate::seq::par::par_map;

/// The labels of one contig.
#[derive(Clone, Debug, PartialEq)]
pub struct Called {
    pub name: String,
    pub size: usize,
    pub window_len: usize,
    /// The state of each window, after the minimum block lengths.
    pub labels: Vec<u8>,
}

/// A run of windows with one label: bases `[start, end)`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Block {
    pub start: usize,
    pub end: usize,
    pub label: usize,
}

impl Called {
    /// The bases `[start, end)` of each window.
    pub fn spans(&self) -> Vec<(usize, usize)> {
        (0..self.labels.len())
            .map(|i| window_span(self.size, self.window_len, i))
            .collect()
    }

    /// The windows of one label next to each other, as blocks of bases.
    pub fn blocks(&self) -> Vec<Block> {
        let spans = self.spans();
        let mut blocks: Vec<Block> = Vec::new();
        for (&label, &(start, end)) in self.labels.iter().zip(&spans) {
            match blocks.last_mut() {
                Some(b) if b.label == usize::from(label) => b.end = end,
                _ => blocks.push(Block {
                    start,
                    end,
                    label: usize::from(label),
                }),
            }
        }
        blocks
    }
}

/// The most probable path of states for the windows. Of equal paths the one with the lower state numbers is taken.
pub fn viterbi(model: &Model, means: &[f64]) -> Vec<u8> {
    let n = means.len();
    if n == 0 {
        return Vec::new();
    }
    let lt = model.trans.map(|row| row.map(f64::ln));
    let mut best = means.iter().map(|&x| model.log_emissions(x));
    let first = best.next().unwrap_or([0.0; 4]);
    let mut score: [f64; 4] = first.map(|e| START.ln() + e);
    let mut back: Vec<[u8; 4]> = Vec::with_capacity(n);
    for em in best {
        let mut from = [0u8; 4];
        let mut next = [0.0; 4];
        for s in 0..4 {
            let mut top = 0;
            for i in 1..4 {
                if score[i] + lt[i][s] > score[top] + lt[top][s] {
                    top = i;
                }
            }
            from[s] = top as u8;
            next[s] = score[top] + lt[top][s] + em[s];
        }
        score = next;
        back.push(from);
    }
    let mut state = (1..4).fold(0, |top, s| if score[s] > score[top] { s } else { top });
    let mut path = vec![state as u8];
    for from in back.iter().rev() {
        state = usize::from(from[state]);
        path.push(state as u8);
    }
    path.reverse();
    path
}

/// A block of Err, of Dup or of Col shorter than its minimum (`min`, in that order, in bases) becomes Hap. Blocks are runs of equal
/// labels in the windows as they were (so a block that is made Hap does not join a neighbour that is then too short or long).
pub fn min_blocks(labels: &[u8], windows: &[(usize, usize)], min: [usize; 3]) -> Vec<u8> {
    let mut out = labels.to_vec();
    let mut i = 0;
    while i < labels.len() {
        let mut j = i + 1;
        while j < labels.len() && labels[j] == labels[i] {
            j += 1;
        }
        let ends = (windows.get(i), windows.get(j - 1));
        let limit = match usize::from(labels[i]) {
            ERR => min[0],
            DUP => min[1],
            COL => min[2],
            _ => 0,
        };
        if let (Some(first), Some(last)) = ends {
            if last.1.saturating_sub(first.0) < limit {
                out[i..j].fill(HAP as u8);
            }
        }
        i = j;
    }
    out
}

/// The labels of every contig, and how many bases the minimum block lengths turned into Hap.
pub fn call_counted(series: &[Series], model: &Model, o: &Options) -> (Vec<Called>, u64) {
    let per_contig = par_map(series, |s| {
        let raw = viterbi(model, &s.means);
        let spans: Vec<(usize, usize)> = (0..raw.len())
            .map(|i| window_span(s.size, s.window_len, i))
            .collect();
        let labels = min_blocks(&raw, &spans, o.min_block_len);
        let changed: u64 = raw
            .iter()
            .zip(&labels)
            .zip(&spans)
            .filter(|((a, b), _)| a != b)
            .map(|(_, (start, end))| (end - start) as u64)
            .sum();
        let called = Called {
            name: s.name.clone(),
            size: s.size,
            window_len: s.window_len,
            labels,
        };
        (called, changed)
    });
    let changed = per_contig.iter().map(|c| c.1).sum();
    (per_contig.into_iter().map(|c| c.0).collect(), changed)
}

#[cfg(test)]
pub fn call(series: &[Series], model: &Model, o: &Options) -> Vec<Called> {
    call_counted(series, model, o).0
}

/// The bases and the windows of each state, over all contigs.
pub fn counts(contigs: &[Called]) -> ([u64; 4], [u64; 4]) {
    let (mut bases, mut windows) = ([0u64; 4], [0u64; 4]);
    for c in contigs {
        for (&label, (start, end)) in c.labels.iter().zip(c.spans()) {
            let l = usize::from(label).min(3);
            bases[l] += (end - start) as u64;
            windows[l] += 1;
        }
    }
    (bases, windows)
}
