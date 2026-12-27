//! The `.cov` text and the windows that the model sees. A `.cov` file is `>contig SIZE` and then lines of `start end coverage`, from 1 and
//! closed, one for each run of bases of one coverage (the shape that the documents show). It is read as it streams and only the sums of the
//! windows are kept, so that the file of a whole genome is not held.

use crate::seq::gzip;
use std::collections::HashSet;
use std::fs::File;
use std::io::{BufRead, BufReader};

/// What the model sees of one contig: the mean coverage of each window.
#[derive(Clone, Debug, PartialEq)]
pub struct Series {
    pub name: String,
    pub size: usize,
    pub window_len: usize,
    /// The bases that no run of the file covered; they count as coverage 0 in the means (alignments cover every base: 0 there).
    pub uncovered: usize,
    pub means: Vec<f64>,
}

/// A run of bases of one coverage, `[start, end)` counted from 0 (the file counts from 1 and closed).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Run {
    pub start: usize,
    pub end: usize,
    pub depth: u32,
}

/// The most windows of one contig: a header can claim any size, and a table of windows is made for it.
pub const MAX_WINDOWS: usize = 1 << 26;

/// The windows of a contig: a window is `window_len` bases and the last takes what is left over, so a contig shorter than a window is one
/// window and none is shorter than the others.
pub fn window_count(size: usize, window_len: usize) -> usize {
    (size / window_len.max(1)).max(1)
}

/// The bases `[start, end)` of window `i`.
pub fn window_span(size: usize, window_len: usize, i: usize) -> (usize, usize) {
    let last = window_count(size, window_len) - 1;
    let end = if i >= last {
        size
    } else {
        (i + 1) * window_len
    };
    (i * window_len, end)
}

pub fn check_windows(name: &str, size: usize, window_len: usize) -> Result<usize, String> {
    let n = window_count(size, window_len);
    if n > MAX_WINDOWS {
        return Err(format!(
            "{name} of {size} bases would have {n} windows, and the most is {MAX_WINDOWS}: make --window-len larger."
        ));
    }
    Ok(n)
}

struct Open {
    name: String,
    size: usize,
    /// The bases that the runs given so far cover (the reader refuses runs that overlap).
    covered: usize,
    sums: Vec<f64>,
}

/// Adds up runs into windows, one contig after the other.
pub struct Builder {
    window_len: usize,
    done: Vec<Series>,
    open: Option<Open>,
}

impl Builder {
    pub fn new(window_len: usize) -> Builder {
        Builder {
            window_len,
            done: Vec::new(),
            open: None,
        }
    }

    /// Starts a contig (the one before it is closed). The caller has checked the number of windows with `check_windows`.
    pub fn begin(&mut self, name: &str, size: usize) {
        self.close();
        let n = window_count(size, self.window_len);
        self.open = Some(Open {
            name: name.to_string(),
            size,
            covered: 0,
            sums: vec![0.0; n],
        });
    }

    /// Bases `[start, end)` of the open contig have this coverage.
    pub fn run(&mut self, start: usize, end: usize, value: f64) {
        let Some(open) = self.open.as_mut() else {
            return;
        };
        let end = end.min(open.size);
        if start >= end {
            return;
        }
        open.covered += end - start;
        let w = self.window_len;
        let n = open.sums.len();
        let first = (start / w).min(n - 1);
        let last = ((end - 1) / w).min(n - 1);
        for (i, sum) in open.sums.iter_mut().enumerate().take(last + 1).skip(first) {
            let (a, b) = window_span(open.size, w, i);
            let overlap = end.min(b).saturating_sub(start.max(a));
            *sum += value * overlap as f64;
        }
    }

    fn close(&mut self) {
        if let Some(open) = self.open.take() {
            let w = self.window_len;
            let means = open
                .sums
                .iter()
                .enumerate()
                .map(|(i, sum)| {
                    let (a, b) = window_span(open.size, w, i);
                    sum / (b - a) as f64
                })
                .collect();
            self.done.push(Series {
                name: open.name,
                size: open.size,
                window_len: w,
                uncovered: open.size.saturating_sub(open.covered),
                means,
            });
        }
    }

    pub fn finish(mut self) -> Vec<Series> {
        self.close();
        self.done
    }
}

/// The windows of one contig from its runs (what is not in a run has coverage 0).
pub fn series_of_runs(name: &str, size: usize, runs: &[Run], window_len: usize) -> Series {
    let mut builder = Builder::new(window_len);
    builder.begin(name, size);
    for r in runs {
        builder.run(r.start, r.end, f64::from(r.depth));
    }
    let mut done = builder.finish();
    done.pop().unwrap_or(Series {
        name: name.to_string(),
        size,
        window_len,
        uncovered: size,
        means: Vec::new(),
    })
}

/// The text of one contig: its header and a line for each run, tab-separated as the documents' own commands write them.
pub fn contig_text(name: &str, size: usize, runs: &[Run]) -> String {
    let mut text = format!(">{name} {size}\n");
    for r in runs {
        text.push_str(&format!("{}\t{}\t{}\n", r.start + 1, r.end, r.depth));
    }
    text
}

fn header_of(header: &str) -> Result<(&str, usize), String> {
    let mut words = header.split_whitespace();
    let (Some(name), Some(size), None) = (words.next(), words.next(), words.next()) else {
        return Err("a header is `>name size`".into());
    };
    let size: usize = size.parse().ok().filter(|&s| s > 0).ok_or_else(|| {
        format!("the size of {name} is {size}, and it must be a whole number above 0")
    })?;
    Ok((name, size))
}

/// A run line as `(start, end, coverage)`, from 1 and closed; `last` is the last base that an earlier run of the contig covered.
fn run_of(line: &str, size: usize, last: usize) -> Result<(usize, usize, f64), String> {
    let words: Vec<&str> = line.split_whitespace().collect();
    let [start, end, value] = words[..] else {
        return Err("a run is `start end coverage`".into());
    };
    let whole = |w: &str| {
        w.parse::<usize>()
            .map_err(|_| format!("{w} is not a base position"))
    };
    let (start, end) = (whole(start)?, whole(end)?);
    if start == 0 || end < start {
        return Err(format!(
            "the run {start} to {end} is not from base 1 or more, closed and in order"
        ));
    }
    if end > size {
        return Err(format!(
            "the run {start} to {end} ends after the end of the contig ({size} bases)"
        ));
    }
    if start <= last {
        return Err(format!("the run {start} to {end} starts at or before base {last}, where the run before it ended"));
    }
    let value: f64 = value
        .parse()
        .ok()
        .filter(|v: &f64| v.is_finite() && *v >= 0.0)
        .ok_or_else(|| format!("{value} is not a coverage (a number that is not below 0)"))?;
    Ok((start, end, value))
}

/// The windows of every contig of `.cov` text.
pub fn series_from(reader: impl BufRead, window_len: usize) -> Result<Vec<Series>, String> {
    let mut builder = Builder::new(window_len);
    let mut names = HashSet::new();
    // the size of the open contig and the last base (from 1) that a run of it has covered
    let mut open: Option<(usize, usize)> = None;
    for (n, line) in reader.lines().enumerate() {
        let at = |why: String| format!("line {}: {why}", n + 1);
        let line = line.map_err(|e| at(e.to_string()))?;
        let line = line.trim_start_matches('\u{feff}').trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        if let Some(header) = line.strip_prefix('>') {
            let (name, size) = header_of(header).map_err(&at)?;
            if !names.insert(name.to_string()) {
                return Err(at(format!("the contig {name} is there twice")));
            }
            check_windows(name, size, window_len).map_err(&at)?;
            builder.begin(name, size);
            open = Some((size, 0));
        } else {
            let (size, last) =
                open.ok_or_else(|| at("coverage before any `>name size` header".into()))?;
            let (start, end, value) = run_of(line, size, last).map_err(&at)?;
            builder.run(start - 1, end, value);
            open = Some((size, end));
        }
    }
    if names.is_empty() {
        return Err("it holds no contigs: a `.cov` file has `>name size` and then its runs".into());
    }
    Ok(builder.finish())
}

/// The windows of every contig of a `.cov` file (gzip or not).
pub fn read_series(path: &str, window_len: usize) -> Result<Vec<Series>, String> {
    let bad = |e: std::io::Error| format!("Could not read {path}: {e}");
    let file = File::open(path).map_err(bad)?;
    let reader = gzip::reader(BufReader::new(file)).map_err(bad)?;
    series_from(reader, window_len).map_err(|e| format!("{path}: {e}"))
}
