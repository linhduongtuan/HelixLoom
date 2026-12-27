//! The spectra as SVG pictures, in place of the PNGs of `plot_spectra_cn.R`: filled (`fl`), lines (`ln`) and stacked (`st`). The R
//! script was not read: the axes, their limits and the colours are this program's.

use super::{first_rise, Hist};

const WIDTH: f64 = 720.0;
const HEIGHT: f64 = 480.0;
const LEFT: f64 = 80.0;
const TOP: f64 = 30.0;
const PLOT_W: f64 = 620.0;
const PLOT_H: f64 = 400.0;
const COLOURS: [&str; 6] = [
    "#333333", "#E41A1C", "#377EB8", "#4DAF4A", "#984EA3", "#FF7F00",
];

pub struct Picture<'a> {
    pub labels: Vec<String>,
    pub curves: &'a [Hist],
    /// Bars stacked at multiplicity 0: (which curve's colour, height).
    pub bars: Vec<(usize, u64)>,
    /// Upright lines: (which curve's colour, multiplicity).
    pub marks: Vec<(usize, u32)>,
}

/// How far the picture reaches: three times the multiplicity of the highest point after the errors, and a tenth above what is highest
/// from there on (or the bars at 0).
fn reach(p: &Picture, stacked: bool) -> (u32, f64) {
    let mut sum = Hist::new();
    for h in p.curves {
        for (&x, &n) in h {
            *sum.entry(x).or_insert(0) += n;
        }
    }
    let after = first_rise(&sum).unwrap_or(0).saturating_add(1);
    let (peak, _) = sum.range(after..).fold(
        (1, 0),
        |best, (&x, &n)| {
            if n > best.1 {
                (x, n)
            } else {
                best
            }
        },
    );
    let across = peak.saturating_mul(3).max(10);
    let curves = if stacked {
        std::slice::from_ref(&sum)
    } else {
        p.curves
    };
    let highest = curves
        .iter()
        .flat_map(|h| h.range(after..=across))
        .map(|(_, &n)| n)
        .max()
        .unwrap_or(0);
    let bars: u64 = p.bars.iter().map(|b| b.1).sum();
    (across, 1.1 * highest.max(bars).max(1) as f64)
}

/// The places of about six ticks from 0 to `max`.
fn ticks(max: f64) -> impl Iterator<Item = f64> {
    let rough = (max / 6.0).max(1.0);
    let power = 10f64.powf(rough.log10().floor());
    let step = [1.0, 2.0, 5.0, 10.0]
        .into_iter()
        .map(|m| m * power)
        .find(|&s| s >= rough)
        .unwrap_or(rough);
    (0..)
        .map(move |i| step * f64::from(i))
        .take_while(move |&v| v <= max)
}

fn short(v: f64) -> String {
    match v {
        v if v >= 1e6 => format!("{}M", v / 1e6),
        v if v >= 1e3 => format!("{}k", v / 1e3),
        v => format!("{v}"),
    }
}

fn escape(text: &str) -> String {
    text.replace('&', "&amp;")
        .replace('<', "&lt;")
        .replace('>', "&gt;")
}

fn word(x: f64, y: f64, anchor: &str, text: &str) -> String {
    format!(
        "<text x=\"{x:.1}\" y=\"{y:.1}\" text-anchor=\"{anchor}\">{}</text>\n",
        escape(text)
    )
}

fn svg(p: &Picture, style: &str) -> String {
    let (across, up) = reach(p, style == "st");
    let px = |x: f64| LEFT + PLOT_W * x / f64::from(across);
    let py = |y: f64| TOP + PLOT_H * (1.0 - (y / up).min(1.0));
    // no more than a few thousand points to a curve, however far it reaches
    let xs: Vec<u32> = (1..=across)
        .step_by((across / 2000).max(1) as usize)
        .collect();
    let mut under = vec![0.0; xs.len()];
    let mut shapes = Vec::new();
    for (i, h) in p.curves.iter().enumerate() {
        let colour = COLOURS[i % COLOURS.len()];
        let mut points = String::new();
        for (j, &x) in xs.iter().enumerate() {
            let mut y = h.get(&x).copied().unwrap_or(0) as f64;
            if style == "st" {
                under[j] += y;
                y = under[j];
            }
            points += &format!("{:.1},{:.1} ", px(f64::from(x)), py(y));
        }
        let (first, last) = (px(1.0), px(xs.last().map_or(1.0, |&x| f64::from(x))));
        let floor = py(0.0);
        shapes.push(match style {
            "ln" => format!(
                "<polyline points=\"{points}\" fill=\"none\" stroke=\"{colour}\" stroke-width=\"2\"/>\n"
            ),
            _ => {
                let opacity = if style == "st" { 1.0 } else { 0.35 };
                format!(
                    "<polygon points=\"{first:.1},{floor:.1} {points}{last:.1},{floor:.1}\" fill=\"{colour}\" fill-opacity=\"{opacity}\" stroke=\"{colour}\"/>\n"
                )
            }
        });
    }
    // the stacked sums go from the highest down, so that each lies over the one that holds it
    if style == "st" {
        shapes.reverse();
    }
    let mut body = shapes.concat();
    let mut base = 0.0;
    for &(colour, n) in &p.bars {
        let top = base + n as f64;
        body += &format!(
            "<rect class=\"bar\" x=\"{LEFT}\" y=\"{:.1}\" width=\"{:.1}\" height=\"{:.1}\" fill=\"{}\"/>\n",
            py(top),
            (px(1.0) - LEFT).max(6.0),
            py(base) - py(top),
            COLOURS[colour % COLOURS.len()]
        );
        base = top;
    }
    for &(colour, x) in &p.marks {
        if x <= across {
            let at = px(f64::from(x));
            body += &format!(
                "<line x1=\"{at:.1}\" y1=\"{TOP}\" x2=\"{at:.1}\" y2=\"{:.1}\" stroke=\"{}\" stroke-dasharray=\"4 3\"/>\n",
                TOP + PLOT_H,
                COLOURS[colour % COLOURS.len()]
            );
        }
    }
    for v in ticks(f64::from(across)) {
        body += &word(px(v), TOP + PLOT_H + 18.0, "middle", &short(v));
    }
    for v in ticks(up) {
        body += &word(LEFT - 6.0, py(v) + 4.0, "end", &short(v));
    }
    body += &word(
        LEFT + PLOT_W / 2.0,
        HEIGHT - 12.0,
        "middle",
        "kmer_multiplicity",
    );
    body += &word(LEFT, TOP - 8.0, "start", "Count");
    body += &format!(
        "<rect x=\"{LEFT}\" y=\"{TOP}\" width=\"{PLOT_W}\" height=\"{PLOT_H}\" fill=\"none\" stroke=\"black\"/>\n"
    );
    for (i, label) in p.labels.iter().enumerate() {
        let y = TOP + 20.0 + 18.0 * i as f64;
        body += &format!(
            "<rect x=\"{:.1}\" y=\"{:.1}\" width=\"10\" height=\"10\" fill=\"{}\"/>\n",
            LEFT + PLOT_W - 24.0,
            y - 9.0,
            COLOURS[i % COLOURS.len()]
        );
        body += &word(LEFT + PLOT_W - 30.0, y, "end", label);
    }
    format!(
        "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{WIDTH}\" height=\"{HEIGHT}\" viewBox=\"0 0 {WIDTH} {HEIGHT}\" \
         font-family=\"sans-serif\" font-size=\"12\">\n<rect width=\"100%\" height=\"100%\" fill=\"white\"/>\n{body}</svg>\n"
    )
}

/// The three pictures of a spectrum, each with the word merqury puts in its name.
pub fn svgs(p: &Picture) -> [(&'static str, String); 3] {
    ["fl", "ln", "st"].map(|style| (style, svg(p, style)))
}
