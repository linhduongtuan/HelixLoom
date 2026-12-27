//! The windows of the targets: the layers of each (`build`), the consensus of each, and the joining of the consensuses.
//!
//! A window is `-w` bases of a target (the last may be shorter). Its **layers** are the pieces of reads that `pieces` cuts out of the
//! overlaps. A piece is left out when it covers fewer bases of the target than a fiftieth of the window (and at least one, and no more
//! than the window has), which also takes away a piece of an insertion at the edge that covers none; when the read has Phred scores and
//! their mean over the piece is below `-q`; and when the table of its alignment would be too large (`poa::MAX_CELLS`). A window with
//! fewer than two layers left is **not polished**: with one layer there is nothing to outvote (this program's own rule), and the window
//! keeps the target's bases. Layers go into the graph in the order of where they begin in the window, then in the order of the
//! overlaps; the weight of a base is its Phred score (1 when the sequence has none, and never less than 1), the target's own scores
//! counted for the target. Windows are done on all the cores or on `-t`; the answer does not depend on it.

use super::pieces::pieces;
use super::poa::Graph;
use super::select::Placed;
use super::seqs::Seq;
use super::Options;
use crate::seq::dna::revcom;
use crate::seq::par::par_queue_on;
use std::collections::{BTreeMap, BTreeSet};

/// The fewest layers with which a window is polished.
const LEAST_LAYERS: usize = 2;

/// A piece of a read that lies in a window: the read, whether it is turned over, its bases as it lies (from, to), and the span in the
/// window's own bases.
#[derive(Clone, Copy, Debug)]
struct Layer {
    read: usize,
    rev: bool,
    q: (usize, usize),
    span: (usize, usize),
}

struct Job {
    target: usize,
    window: usize,
    layers: Vec<Layer>,
}

/// A target put right: its bases, how many windows it has and how many of them were polished, and how many reads took part.
#[derive(Clone, Debug, PartialEq)]
pub struct Joined {
    pub name: String,
    pub bases: Vec<u8>,
    pub windows: usize,
    pub polished: usize,
    pub reads: usize,
}

/// How many layers were used, and how many were left out and why.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Counts {
    pub layers: usize,
    pub short: usize,
    pub weak: usize,
    pub refused: usize,
}

/// What a window came to.
#[derive(Default)]
struct Done {
    bases: Option<Vec<u8>>,
    readers: Vec<usize>,
    weak: usize,
    refused: usize,
}

/// The least a layer must cover of a window of `width` bases whose full size is `window`.
fn least_span(window: usize, width: usize) -> usize {
    (window / 50).max(1).min(width)
}

fn jobs(targets: &[Seq], placed: &[Placed], o: &Options, short: &mut usize) -> Vec<Job> {
    let mut by_window: BTreeMap<(usize, usize), Vec<Layer>> = BTreeMap::new();
    for p in placed {
        let t_len = targets[p.target].bases.len();
        for piece in pieces(p.q_begin, p.t_begin, &p.cigar, o.window, t_len) {
            let start = piece.window * o.window;
            let width = t_len.saturating_sub(start).min(o.window);
            let span = (
                piece.t.0.saturating_sub(start),
                piece.t.1.saturating_sub(start),
            );
            let covers = span.1.saturating_sub(span.0);
            if covers < least_span(o.window, width) || piece.q.1 <= piece.q.0 || span.1 > width {
                *short += 1;
                continue;
            }
            let layer = Layer {
                read: p.read,
                rev: p.rev,
                q: piece.q,
                span,
            };
            by_window
                .entry((p.target, piece.window))
                .or_default()
                .push(layer);
        }
    }
    by_window
        .into_iter()
        .map(|((target, window), layers)| Job {
            target,
            window,
            layers,
        })
        .collect()
}

/// The bases of a layer as they lie along the target, and their Phred scores (none for a read without).
fn layer_bases(read: &Seq, layer: &Layer) -> Option<(Vec<u8>, Vec<u32>)> {
    let n = read.bases.len();
    // the bases as written: the piece counts from the start of the read as it lies, which is the far end when it is turned over
    let (from, to) = if layer.rev {
        (n.checked_sub(layer.q.1)?, n.checked_sub(layer.q.0)?)
    } else {
        (layer.q.0, layer.q.1)
    };
    let part = read.bases.get(from..to)?;
    let quals: &[u8] = match read.qual.as_deref() {
        Some(q) => q.get(from..to)?,
        None => &[],
    };
    if layer.rev {
        let weights = quals.iter().rev().map(|&q| u32::from(q)).collect();
        Some((revcom(part), weights))
    } else {
        Some((part.to_vec(), quals.iter().map(|&q| u32::from(q)).collect()))
    }
}

fn mean(weights: &[u32]) -> f64 {
    weights.iter().map(|&w| f64::from(w)).sum::<f64>() / weights.len().max(1) as f64
}

/// Which ends of the target's consensus are trimmed: the start of its first window and the end of its last.
fn bars(job: &Job, windows: usize, layers: usize, o: &Options) -> (f64, f64) {
    let bar = if o.trim { layers as f64 / 2.0 } else { 0.0 };
    (
        if job.window == 0 { bar } else { 0.0 },
        if job.window + 1 == windows { bar } else { 0.0 },
    )
}

/// A layer that is used, with its bases as they lie along the target and their weights.
type Usable<'a> = (&'a Layer, Vec<u8>, Vec<u32>);

/// The layers of a job in the order they go into the graph, those whose mean quality is under `-q` left out and counted.
fn usable<'a>(reads: &[Seq], layers: &'a [Layer], o: &Options) -> (Vec<Usable<'a>>, usize) {
    let mut sorted: Vec<&Layer> = layers.iter().collect();
    sorted.sort_by_key(|l| l.span.0);
    let (mut weak, mut out) = (0, Vec::new());
    for layer in sorted {
        let Some((bases, weights)) = layer_bases(&reads[layer.read], layer) else {
            continue;
        };
        if !weights.is_empty() && mean(&weights) < o.quality {
            weak += 1;
        } else {
            out.push((layer, bases, weights));
        }
    }
    (out, weak)
}

/// The weights of the backbone: the target's Phred scores over the window, when it has them.
fn backbone_weights(target: &Seq, begin: usize, end: usize) -> Vec<u32> {
    target
        .qual
        .as_ref()
        .and_then(|q| q.get(begin..end))
        .map(|q| q.iter().map(|&w| u32::from(w)).collect())
        .unwrap_or_default()
}

fn consensus(reads: &[Seq], targets: &[Seq], job: &Job, o: &Options) -> Done {
    let target = &targets[job.target];
    let begin = job.window * o.window;
    let end = (begin + o.window).min(target.bases.len());
    let (usable, weak) = usable(reads, &job.layers, o);
    if usable.len() < LEAST_LAYERS {
        return Done {
            weak,
            ..Done::default()
        };
    }
    let mut graph = Graph::new(
        &target.bases[begin..end],
        &backbone_weights(target, begin, end),
    );
    let (mut readers, mut refused) = (Vec::new(), 0);
    for (layer, bases, weights) in &usable {
        if graph.add(bases, weights, Some(layer.span), &o.scores) {
            readers.push(layer.read);
        } else {
            refused += 1;
        }
    }
    if readers.len() < LEAST_LAYERS {
        return Done {
            weak,
            refused,
            ..Done::default()
        };
    }
    let windows = target.bases.len().div_ceil(o.window);
    let (start, finish) = bars(job, windows, readers.len(), o);
    Done {
        bases: Some(graph.consensus_ends(start, finish)),
        readers,
        weak,
        refused,
    }
}

/// Every target put right, in the order of the targets, and what was done.
pub fn run(
    reads: &[Seq],
    targets: &[Seq],
    placed: &[Placed],
    o: &Options,
) -> (Vec<Joined>, Counts) {
    let mut counts = Counts::default();
    let all = jobs(targets, placed, o, &mut counts.short);
    let done = par_queue_on(&all, o.threads, |job| consensus(reads, targets, job, o));
    let mut windows: Vec<Vec<Option<Vec<u8>>>> = targets
        .iter()
        .map(|t| vec![None; t.bases.len().div_ceil(o.window)])
        .collect();
    let mut readers: Vec<BTreeSet<usize>> = vec![BTreeSet::new(); targets.len()];
    for (job, result) in all.iter().zip(done) {
        counts.weak += result.weak;
        counts.refused += result.refused;
        if let Some(bases) = result.bases {
            counts.layers += result.readers.len();
            readers[job.target].extend(result.readers);
            windows[job.target][job.window] = Some(bases);
        }
    }
    let joined = targets
        .iter()
        .zip(windows)
        .zip(readers)
        .map(|((t, parts), readers)| join(t, parts, readers.len(), o.window))
        .collect();
    (joined, counts)
}

fn join(target: &Seq, parts: Vec<Option<Vec<u8>>>, reads: usize, window: usize) -> Joined {
    let polished = parts.iter().flatten().count();
    let windows = parts.len();
    let mut bases = Vec::with_capacity(target.bases.len());
    for (w, part) in parts.into_iter().enumerate() {
        match part {
            Some(done) => bases.extend(done),
            None => {
                let from = w * window;
                bases.extend_from_slice(
                    &target.bases[from..(from + window).min(target.bases.len())],
                );
            }
        }
    }
    Joined {
        name: target.name.clone(),
        bases,
        windows,
        polished,
        reads,
    }
}
