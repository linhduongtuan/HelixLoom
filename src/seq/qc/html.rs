//! The report as one page of HTML: the numbers, and charts drawn as SVG in the page, in the manner of fastp's report. No script is
//! run and nothing is loaded from outside. Colours are defined once, with those for a dark page.

use super::report::{summary, thousands};
use super::Qc;

const WIDTH: f64 = 640.0;
const HEIGHT: f64 = 220.0;
/// The room round a chart's plot: left, right, top and bottom.
const PAD: (f64, f64, f64, f64) = (52.0, 14.0, 12.0, 34.0);

fn esc(s: &str) -> String {
    s.replace('&', "&amp;")
        .replace('<', "&lt;")
        .replace('>', "&gt;")
        .replace('"', "&quot;")
}

/// A round number at or above `x`, for the top of an axis.
fn nice_top(x: f64) -> f64 {
    if x <= 0.0 {
        return 1.0;
    }
    let step = 10f64.powf(x.log10().floor());
    [1.0, 2.0, 2.5, 5.0, 10.0]
        .iter()
        .map(|m| m * step)
        .find(|&t| t >= x)
        .unwrap_or(10.0 * step)
}

fn frame(top: f64, left_label: &str, bottom_left: &str, bottom_right: &str) -> String {
    let (l, r, t, b) = PAD;
    let (w, h) = (WIDTH - l - r, HEIGHT - t - b);
    let mut s = format!("<rect x=\"{l}\" y=\"{t}\" width=\"{w}\" height=\"{h}\" class=\"plot\"/>");
    for k in 0..=4 {
        let y = t + h - h * f64::from(k) / 4.0;
        let v = top * f64::from(k) / 4.0;
        s.push_str(&format!(
            "<line x1=\"{l}\" x2=\"{}\" y1=\"{y:.1}\" y2=\"{y:.1}\" class=\"grid\"/>",
            l + w
        ));
        s.push_str(&format!(
            "<text x=\"{}\" y=\"{:.1}\" class=\"tick\" text-anchor=\"end\">{}</text>",
            l - 6.0,
            y + 4.0,
            tick(v)
        ));
    }
    s.push_str(&format!(
        "<text x=\"{l}\" y=\"{}\" class=\"tick\">{}</text>",
        HEIGHT - 8.0,
        esc(bottom_left)
    ));
    s.push_str(&format!(
        "<text x=\"{}\" y=\"{}\" class=\"tick\" text-anchor=\"end\">{}</text>",
        l + w,
        HEIGHT - 8.0,
        esc(bottom_right)
    ));
    s.push_str(&format!("<text x=\"12\" y=\"{}\" class=\"tick\" transform=\"rotate(-90 12 {})\" text-anchor=\"middle\">{}</text>", t + h / 2.0, t + h / 2.0, esc(left_label)));
    s
}

fn tick(v: f64) -> String {
    if v >= 1e6 {
        format!("{:.1}M", v / 1e6)
    } else if v >= 1e4 {
        format!("{:.0}k", v / 1e3)
    } else if v.fract() == 0.0 {
        format!("{v:.0}")
    } else {
        format!("{v:.1}")
    }
}

fn svg(title: &str, body: String) -> String {
    format!(
        "<svg viewBox=\"0 0 {WIDTH} {HEIGHT}\" role=\"img\" aria-label=\"{}\" class=\"chart\">{body}</svg>",
        esc(title)
    )
}

/// Bars, one for each value.
pub fn bar_chart(title: &str, values: &[f64], left_label: &str, from: &str, to: &str) -> String {
    let (l, r, t, b) = PAD;
    let (w, h) = (WIDTH - l - r, HEIGHT - t - b);
    let top = nice_top(values.iter().copied().fold(0.0, f64::max));
    let mut s = frame(top, left_label, from, to);
    let slot = w / values.len().max(1) as f64;
    for (i, &v) in values.iter().enumerate() {
        let bar = h * (v / top).min(1.0);
        s.push_str(&format!(
            "<rect x=\"{:.2}\" y=\"{:.2}\" width=\"{:.2}\" height=\"{bar:.2}\" class=\"bar\"/>",
            l + slot * i as f64 + slot * 0.08,
            t + h - bar,
            slot * 0.84
        ));
    }
    svg(title, s)
}

/// Lines, one for each series of `(name, class, values)`, the vertical axis from 0 to `top`.
pub fn line_chart(
    title: &str,
    series: &[(&str, &str, Vec<f64>)],
    top: f64,
    left_label: &str,
    from: &str,
    to: &str,
) -> String {
    let (l, r, t, b) = PAD;
    let (w, h) = (WIDTH - l - r, HEIGHT - t - b);
    let mut s = frame(top, left_label, from, to);
    for (name, class, values) in series {
        let n = values.len().max(2) - 1;
        let points: Vec<String> = values
            .iter()
            .enumerate()
            // where there is no value (no read has qualities there) there is no point
            .filter(|(_, v)| v.is_finite())
            .map(|(i, &v)| {
                format!(
                    "{:.2},{:.2}",
                    l + w * i as f64 / n as f64,
                    t + h - h * (v / top).clamp(0.0, 1.0)
                )
            })
            .collect();
        s.push_str(&format!(
            "<polyline points=\"{}\" class=\"line {class}\"><title>{}</title></polyline>",
            points.join(" "),
            esc(name)
        ));
    }
    svg(title, s)
}

fn legend(items: &[(&str, &str)]) -> String {
    let spans: Vec<String> = items
        .iter()
        .map(|(name, class)| {
            format!(
                "<span class=\"key\"><i class=\"swatch {class}\"></i>{}</span>",
                esc(name)
            )
        })
        .collect();
    format!("<p class=\"legend\">{}</p>", spans.join(""))
}

const STYLE: &str = "\
:root{--bg:#fafaf8;--ink:#1d1d1b;--muted:#6b6b66;--rule:#dcdcd6;--panel:#ffffff;--a:#2a7f62;--c:#2f6db5;--g:#c47a1a;--t:#b33a3a;--n:#7a6bb0;--q:#2f6db5}\
@media (prefers-color-scheme:dark){:root{--bg:#161614;--ink:#ecece6;--muted:#9a9a92;--rule:#33332f;--panel:#1d1d1a;--a:#5cc4a0;--c:#7fb0ee;--g:#e6a64a;--t:#e07a7a;--n:#b3a6e0;--q:#7fb0ee}}\
body{margin:0;padding:24px 16px;background:var(--bg);color:var(--ink);font:15px/1.5 system-ui,sans-serif}\
main{max-width:720px;margin:0 auto}h1{font-size:1.5rem;margin:0 0 4px}h2{font-size:1.05rem;margin:28px 0 8px}\
table{border-collapse:collapse;width:100%;background:var(--panel)}td,th{padding:5px 10px;border-bottom:1px solid var(--rule);text-align:left}td.num,th.num{text-align:right;font-variant-numeric:tabular-nums}\
.chart{width:100%;height:auto;background:var(--panel);border:1px solid var(--rule);border-radius:6px}.plot{fill:none;stroke:var(--rule)}.grid{stroke:var(--rule)}.tick{fill:var(--muted);font-size:11px}\
.bar{fill:var(--q)}.line{fill:none;stroke-width:1.6}.line.a,.swatch.a{stroke:var(--a);background:var(--a)}.line.c,.swatch.c{stroke:var(--c);background:var(--c)}.line.g,.swatch.g{stroke:var(--g);background:var(--g)}\
.line.t,.swatch.t{stroke:var(--t);background:var(--t)}.line.n,.swatch.n{stroke:var(--n);background:var(--n)}.line.q,.swatch.q{stroke:var(--q);background:var(--q)}.line.ref{stroke:var(--muted);stroke-dasharray:4 4;stroke-width:1}\
.legend{margin:6px 0 0;color:var(--muted);font-size:13px}.key{margin-right:14px}.swatch{display:inline-block;width:10px;height:10px;margin-right:5px;border-radius:2px}.note{color:var(--muted)}";

/// The page.
pub fn page(q: &Qc, title: &str) -> String {
    let mut out = format!(
        "<!doctype html>\n<html lang=\"en\"><head><meta charset=\"utf-8\"><meta name=\"viewport\" content=\"width=device-width,initial-scale=1\"><title>{}</title><style>{STYLE}</style></head><body><main>\n<h1>{}</h1>\n<p class=\"note\">{} reads, {} bases.</p>\n",
        esc(title),
        esc(title),
        thousands(q.reads as u64),
        thousands(q.bases)
    );
    out.push_str("<h2>Summary</h2>\n<table>\n");
    // the adapters have a table of their own below
    for (what, value) in summary(q, thousands)
        .into_iter()
        .filter(|(what, _)| *what != "adapter reads")
    {
        out.push_str(&format!(
            "<tr><th scope=\"row\">{}</th><td class=\"num\">{}</td></tr>\n",
            esc(what),
            esc(&value)
        ));
    }
    out.push_str("</table>\n");
    let counts: Vec<f64> = q.length_histogram.iter().map(|b| b.count as f64).collect();
    let (lo, hi) = (
        q.length_histogram.first().map_or(0, |b| b.from),
        q.length_histogram
            .last()
            .map_or(0, |b| b.to.saturating_sub(1)),
    );
    out.push_str("<h2>Read length</h2>\n");
    out.push_str(&bar_chart(
        "The number of reads of each length",
        &counts,
        "reads",
        &format!("{lo} bases"),
        &format!("{hi} bases"),
    ));
    if q.has_quality {
        let mean: Vec<f64> = q.quality_histogram.iter().map(|&c| c as f64).collect();
        out.push_str("<h2>Mean quality of a read</h2>\n");
        out.push_str(&bar_chart(
            "The number of reads of each mean quality",
            &mean,
            "reads",
            "Q0",
            &format!("Q{}", mean.len().saturating_sub(1)),
        ));
        let quality: Vec<f64> = q
            .positions
            .iter()
            .map(|p| p.quality.unwrap_or(f64::NAN))
            .collect();
        let top = nice_top(quality.iter().copied().fold(40.0, f64::max));
        let flat = |v: f64| vec![v; quality.len().max(2)];
        out.push_str("<h2>Quality by position</h2>\n");
        out.push_str(&line_chart(
            "Mean quality at each position of the read, with Q20 and Q30 marked",
            &[
                ("Q30", "ref", flat(30.0)),
                ("Q20", "ref", flat(20.0)),
                ("mean quality", "q", quality),
            ],
            top,
            "Phred quality",
            "start of the read",
            "end of the longest read",
        ));
    }
    let series = |k: usize| {
        q.positions
            .iter()
            .map(|p| p.content[k])
            .collect::<Vec<f64>>()
    };
    out.push_str("<h2>Bases by position</h2>\n");
    out.push_str(&line_chart(
        "The share of each base at each position of the read",
        &[
            ("A", "a", series(0)),
            ("C", "c", series(1)),
            ("G", "g", series(2)),
            ("T", "t", series(3)),
            ("N", "n", series(4)),
        ],
        100.0,
        "% of bases",
        "start of the read",
        "end of the longest read",
    ));
    out.push_str(&legend(&[
        ("A", "a"),
        ("C", "c"),
        ("G", "g"),
        ("T", "t"),
        ("N", "n"),
    ]));
    out.push_str(
        "<h2>Adapters</h2>\n<table>\n<tr><th>Adapter</th><th class=\"num\">Reads</th><th class=\"num\">Share</th></tr>\n",
    );
    for a in &q.adapters {
        out.push_str(&format!(
            "<tr><td>{}</td><td class=\"num\">{}</td><td class=\"num\">{:.2} %</td></tr>\n",
            esc(&a.name),
            thousands(a.reads as u64),
            a.percent
        ));
    }
    out.push_str(&format!(
        "</table>\n<h2>Duplication</h2>\n<p>{} reads ({:.2} %) have exactly the bases of a read before them.</p>\n</main></body></html>\n",
        thousands(q.duplicate_reads as u64),
        q.duplicate_percent
    ));
    out
}

#[cfg(test)]
mod tests;
