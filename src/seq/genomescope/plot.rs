//! The spectrum with the curves of the model, as an SVG picture (GenomeScope's `plot.png` and `plot.log.png`).

use super::report::{Curves, Summary};

const WIDTH: f64 = 720.0;
const HEIGHT: f64 = 520.0;
const LEFT: f64 = 80.0;
const TOP: f64 = 60.0;
const PLOT_W: f64 = 610.0;
const PLOT_H: f64 = 400.0;

/// Where values lie on one axis: from `low` to `high`, evenly or by their logarithm.
struct Axis {
    low: f64,
    high: f64,
    log: bool,
}

impl Axis {
    /// 0 at `low` to 1 at `high`, values outside held at the edge.
    fn at(&self, v: f64) -> f64 {
        let share = match self.log {
            true => (v.max(self.low) / self.low).ln() / (self.high / self.low).ln(),
            false => (v - self.low) / (self.high - self.low),
        };
        share.clamp(0.0, 1.0)
    }

    fn ticks(&self) -> Vec<f64> {
        if self.log {
            let first = self.low.log10().ceil() as i32;
            return (first..=self.high.log10().floor() as i32)
                .map(|e| 10f64.powi(e))
                .collect();
        }
        let rough = (self.high - self.low) / 6.0;
        let power = 10f64.powf(rough.log10().floor());
        let step = [1.0, 2.0, 5.0, 10.0]
            .into_iter()
            .map(|m| m * power)
            .find(|&s| s >= rough)
            .unwrap_or(power);
        (0..)
            .map(|i| self.low + step * f64::from(i))
            .take_while(|&v| v <= self.high)
            .collect()
    }
}

fn short(v: f64) -> String {
    match v {
        v if v >= 1e6 => format!("{}M", v / 1e6),
        v if v >= 1e3 => format!("{}k", v / 1e3),
        v => format!("{v}"),
    }
}

struct Chart {
    x: Axis,
    y: Axis,
    body: String,
}

impl Chart {
    fn point(&self, x: f64, y: f64) -> (f64, f64) {
        (
            LEFT + PLOT_W * self.x.at(x),
            TOP + PLOT_H * (1.0 - self.y.at(y)),
        )
    }

    /// Where `px` lies to the nearest half pixel: what falls on one of these is drawn once, so that a wide spectrum does not make a
    /// picture too large to open.
    fn column(px: f64) -> f64 {
        (2.0 * px).round() / 2.0
    }

    /// A line through the values at the coverages from `from` on, as far as the chart reaches.
    fn line(&mut self, values: &[f64], from: usize, colour: &str) {
        let mut places: Vec<(f64, f64)> = values
            .iter()
            .enumerate()
            .map(|(i, &v)| ((from + i) as f64, v))
            .filter(|&(x, v)| x >= self.x.low && x <= self.x.high && v.is_finite())
            .map(|(x, v)| self.point(x, v))
            .collect();
        places.dedup_by(|next, kept| Self::column(next.0) == Self::column(kept.0));
        let points: Vec<String> = places
            .iter()
            .map(|(px, py)| format!("{px:.1},{py:.1}"))
            .collect();
        self.body += &format!(
            "<polyline points=\"{}\" fill=\"none\" stroke=\"{colour}\" stroke-width=\"2\"/>\n",
            points.join(" ")
        );
    }

    fn upright(&mut self, x: f64, colour: &str, width: f64, from: f64) {
        if x < self.x.low || x > self.x.high {
            return;
        }
        let (px, py) = self.point(x, from);
        self.body += &format!(
            "<line x1=\"{px:.1}\" y1=\"{TOP}\" x2=\"{px:.1}\" y2=\"{py:.1}\" stroke=\"{colour}\" stroke-width=\"{width}\" stroke-dasharray=\"4 3\"/>\n"
        );
    }

    fn word(&mut self, x: f64, y: f64, anchor: &str, text: &str) {
        self.body +=
            &format!("<text x=\"{x:.1}\" y=\"{y:.1}\" text-anchor=\"{anchor}\">{text}</text>\n");
    }

    fn axes(&mut self) {
        for v in self.x.ticks() {
            let (px, _) = self.point(v, self.y.low);
            self.word(px, TOP + PLOT_H + 18.0, "middle", &short(v));
        }
        for v in self.y.ticks() {
            let (_, py) = self.point(self.x.low, v);
            self.word(LEFT - 6.0, py + 4.0, "end", &short(v));
        }
        self.word(LEFT + PLOT_W / 2.0, HEIGHT - 12.0, "middle", "Coverage");
        self.word(LEFT, TOP - 8.0, "start", "Distinct k-mers");
        self.body += &format!(
            "<rect x=\"{LEFT}\" y=\"{TOP}\" width=\"{PLOT_W}\" height=\"{PLOT_H}\" fill=\"none\" stroke=\"black\"/>\n"
        );
    }
}

/// How far the linear plot reaches: three times the coverage of the highest point after the errors, or a little past the fifth peak.
fn reach(counts: &[f64], from: usize, coverage: f64) -> (f64, f64) {
    let rest = &counts[from.min(counts.len() - 1)..];
    let (at, top) = rest
        .iter()
        .enumerate()
        .fold((0, 0.0), |best, (i, &n)| match n > best.1 {
            true => (i, n),
            false => best,
        });
    let x = (3.0 * (from + at + 1) as f64).max(5.1 * coverage);
    (x.min(counts.len() as f64).max(2.0), (1.1 * top).max(1.0))
}

/// The picture; `log` puts both axes on a logarithmic scale and shows every coverage.
pub fn svg(
    counts: &[f64],
    curves: Option<&Curves>,
    s: &Summary,
    coverage: f64,
    k: usize,
    log: bool,
) -> String {
    let highest = counts.iter().copied().fold(1.0, f64::max);
    // the errors end at the lowest point of the first coverages
    let start = (0..counts.len().min(15)).fold(0, |best, i| match counts[i] < counts[best] {
        true => i,
        false => best,
    });
    let (x, y) = match log {
        true => (
            Axis {
                low: 1.0,
                high: (counts.len() as f64).max(10.0),
                log,
            },
            Axis {
                low: 1.0,
                high: highest * 1.2,
                log,
            },
        ),
        false => {
            let (x, y) = reach(counts, start, coverage);
            (
                Axis {
                    low: 0.0,
                    high: x,
                    log,
                },
                Axis {
                    low: 0.0,
                    high: y,
                    log,
                },
            )
        }
    };
    let mut chart = Chart {
        x,
        y,
        body: String::new(),
    };
    let bar = (PLOT_W / chart.x.high).clamp(1.0, 6.0);
    // the tallest of the bars that fall in each half pixel across (the highest is the smallest `py`)
    let mut bars: Vec<(f64, f64)> = Vec::new();
    for (i, &n) in counts.iter().enumerate() {
        let at = (i + 1) as f64;
        if n > 0.0 && at <= chart.x.high {
            let (px, py) = chart.point(at, n);
            let px = Chart::column(px);
            match bars.last_mut() {
                Some(last) if last.0 == px => last.1 = last.1.min(py),
                _ => bars.push((px, py)),
            }
        }
    }
    for (px, py) in bars {
        chart.body += &format!(
            "<line x1=\"{px:.1}\" y1=\"{:.1}\" x2=\"{px:.1}\" y2=\"{py:.1}\" stroke=\"#56B4E9\" stroke-width=\"{bar:.1}\"/>\n",
            TOP + PLOT_H
        );
    }
    let title = match curves {
        None => "Failed to converge".to_string(),
        Some(c) => {
            for peak in 1..=4 {
                chart.upright(coverage * f64::from(peak), "black", 1.0, chart.y.low);
            }
            chart.line(&c.unique, 0, "#C9A800");
            chart.line(&c.full, 0, "black");
            chart.line(&c.errors, 1, "#D55E00");
            let legend = [
                ("#56B4E9", "observed"),
                ("black", "full model"),
                ("#C9A800", "unique sequence"),
                ("#D55E00", "errors"),
            ];
            for (i, (colour, name)) in legend.iter().enumerate() {
                let y = TOP + 20.0 + 18.0 * i as f64;
                chart.body += &format!(
                    "<rect x=\"{:.1}\" y=\"{:.1}\" width=\"14\" height=\"4\" fill=\"{colour}\"/>\n",
                    LEFT + PLOT_W - 150.0,
                    y - 6.0
                );
                chart.word(LEFT + PLOT_W - 130.0, y, "start", name);
            }
            let haploid = s.haploid[1];
            format!(
                "len:{} uniq:{:.1}% het:{:.3}% kcov:{coverage:.1} err:{:.3}% k:{k}",
                super::report::bases(haploid),
                100.0 * s.unique[1] / haploid,
                50.0 * (s.heterozygosity[0] + s.heterozygosity[1]),
                100.0 * s.error_rate
            )
        }
    };
    chart.axes();
    chart.word(WIDTH / 2.0, 20.0, "middle", "GenomeScope profile");
    chart.word(WIDTH / 2.0, 36.0, "middle", &title);
    format!(
        "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{WIDTH}\" height=\"{HEIGHT}\" viewBox=\"0 0 {WIDTH} {HEIGHT}\" \
         font-family=\"sans-serif\" font-size=\"12\">\n<rect width=\"100%\" height=\"100%\" fill=\"white\"/>\n{}</svg>\n",
        chart.body
    )
}
