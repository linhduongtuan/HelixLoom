//! The haploid coverage to start from, and the first parameters. All of this is this program's own choice: the documents say that the fit
//! starts from a coverage that can be given, and nothing of how one is found or of the other first parameters (`docs/FLAGGER.md`).

use super::cov::{window_span, Series};
use super::model::{Model, END, REL_SD_MIN};

/// Bins of the histogram that finds the mode.
const BINS: usize = 100;
/// The window means that count for the spread at the start are those within this share of the expected coverage; with fewer than
/// `FEW` of them 1.2 is used, the ratio of variance to mean in the documents' example emission table.
const NEAR: f64 = 0.3;
const FEW: usize = 10;
const DOCS_DISPERSION: f64 = 1.2;
/// How much of its mass each state keeps at the start.
const STAY_HAP: f64 = 0.99;
const STAY_OTHER: f64 = 0.9;
/// The histogram reaches the 99th percentile of the means, and no further than this many times its estimate when the percentile is far
/// above it (then the bins were too wide to see the mode): it is made again, up to `NARROWINGS` times.
const TAIL: f64 = 4.0;
const NARROWINGS: usize = 16;
/// The first Err mean, as a share of the expected coverage.
const ERR_START: f64 = 0.1;

/// How many multiples of the haploid coverage above the highest part of Col a window mean may lie before it counts as no more than that.
const CLIP_ABOVE_COL: usize = 1;

/// The windows as the fit and the calls see them: a mean above `(comps + 1 + CLIP_ABOVE_COL)` times the haploid coverage (one multiple
/// above the highest part of Col) counts as that much. A collapsed stretch of 20 copies or more has no part of Col to be put in; left as it is
/// it drags the shared mean and spread so far that the haploid windows are called Dup (1 % of the windows at 20 times the coverage did so).
pub fn clip(series: &[Series], expected: f64, comps: usize) -> Vec<Series> {
    let limit = (comps + 1 + CLIP_ABOVE_COL) as f64 * expected;
    series
        .iter()
        .map(|s| Series {
            name: s.name.clone(),
            size: s.size,
            window_len: s.window_len,
            uncovered: s.uncovered,
            means: s.means.iter().map(|&x| x.min(limit)).collect(),
        })
        .collect()
}

/// The windows with coverage, as `(mean, bases)`.
fn covered(series: &[Series]) -> Vec<(f64, f64)> {
    let mut points = Vec::new();
    for s in series {
        for (i, &x) in s.means.iter().enumerate() {
            let (a, b) = window_span(s.size, s.window_len, i);
            if x > 0.0 && x.is_finite() {
                points.push((x, (b - a) as f64));
            }
        }
    }
    points.sort_by(|a, b| a.0.total_cmp(&b.0));
    points
}

/// The weighted mean of the points within a quarter of `centre`, or `centre` when none are.
fn shift(points: &[(f64, f64)], centre: f64) -> f64 {
    let near = points
        .iter()
        .filter(|p| (0.75 * centre..=1.25 * centre).contains(&p.0));
    let (sum, weight) = near.fold((0.0, 0.0), |(s, w), p| (s + p.0 * p.1, w + p.1));
    if weight > 0.0 {
        sum / weight
    } else {
        centre
    }
}

/// The mode of the window means on a histogram of `BINS` bins up to `top`, smoothed over three bins, moved twice to the mean of the windows
/// within a quarter of it.
fn mode(points: &[(f64, f64)], top: f64) -> f64 {
    let mut hist = [0.0f64; BINS];
    for p in points.iter().filter(|p| p.0 <= top) {
        hist[(((p.0 / top) * BINS as f64) as usize).min(BINS - 1)] += p.1;
    }
    let smooth: Vec<f64> = (0..BINS)
        .map(|b| {
            hist[b.saturating_sub(1)..=(b + 1).min(BINS - 1)]
                .iter()
                .sum()
        })
        .collect();
    let best = smooth
        .iter()
        .enumerate()
        .fold(
            (0, f64::NEG_INFINITY),
            |m, (b, &v)| if v > m.1 { (b, v) } else { m },
        )
        .0;
    let centre = (best as f64 + 0.5) / BINS as f64 * top;
    shift(points, shift(points, centre))
}

/// The haploid coverage taken from the windows: the mode of the window means (each weighted by its bases, windows with no coverage left
/// out) on a histogram of 100 bins up to the 99th percentile, smoothed over three bins, then moved twice to the mean of the windows
/// within a quarter of it. When the 99th percentile is more than `TAIL` times that answer (more than 1 % of the windows far above the
/// mode: 1 % at 100 times the coverage made the answer 18 for 30, since the bins were 30 wide) the histogram is made again up to `TAIL`
/// times the answer, and again until the percentile is within `TAIL` times it, `NARROWINGS` times at most (14 % of the windows at 1e9 needs
/// several). `None` when no window has any coverage. A collapsed majority would fool it: `--expected-coverage` is for that.
pub fn expected_coverage(series: &[Series]) -> Option<f64> {
    let points = covered(series);
    let total: f64 = points.iter().map(|p| p.1).sum();
    if points.is_empty() || total <= 0.0 {
        return None;
    }
    let mut below = 0.0;
    let top = points
        .iter()
        .find(|p| {
            below += p.1;
            below >= 0.99 * total
        })
        .map_or(points[points.len() - 1].0, |p| p.0);
    let (mut top, mut found) = (top, mode(&points, top));
    for _ in 0..NARROWINGS {
        if top <= TAIL * found {
            break;
        }
        top = TAIL * found;
        found = mode(&points, top);
    }
    Some(found)
}

/// The variance of the window means near `expected`, in units of the mean (the sample variance, `n - 1`).
fn initial_dispersion(series: &[Series], expected: f64) -> f64 {
    let near: Vec<f64> = series
        .iter()
        .flat_map(|s| s.means.iter().copied())
        .filter(|x| (x - expected).abs() <= NEAR * expected)
        .collect();
    if near.len() < FEW {
        return DOCS_DISPERSION;
    }
    let mean = near.iter().sum::<f64>() / near.len() as f64;
    let var = near.iter().map(|x| (x - mean).powi(2)).sum::<f64>() / (near.len() - 1) as f64;
    (var / expected).max(REL_SD_MIN * REL_SD_MIN * expected)
}

/// The parameters to begin from.
pub fn initial_model(series: &[Series], expected: f64, comps: usize) -> Model {
    let dispersion = initial_dispersion(series, expected);
    let err_mean = ERR_START * expected;
    let raw: Vec<f64> = (1..=comps).map(|k| 1.0 / k as f64).collect();
    let sum: f64 = raw.iter().sum();
    let mut trans = [[0.0; 4]; 4];
    for (i, row) in trans.iter_mut().enumerate() {
        let stay = if i == super::HAP {
            STAY_HAP
        } else {
            STAY_OTHER
        };
        for (j, p) in row.iter_mut().enumerate() {
            *p = if i == j { stay } else { (1.0 - stay) / 3.0 } * (1.0 - END);
        }
    }
    Model {
        hap_mean: expected,
        dispersion,
        err_mean,
        err_var: (dispersion * err_mean).max((REL_SD_MIN * expected).powi(2)),
        col_weights: raw.iter().map(|w| w / sum).collect(),
        trans,
    }
}
