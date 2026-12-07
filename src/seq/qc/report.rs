//! The report as text for people, a table of the numbers, and JSON for programs.

use super::Qc;

/// Digits grouped in threes, as 1,234,567.
pub fn thousands(n: u64) -> String {
    let digits = n.to_string();
    let mut out = String::new();
    for (i, c) in digits.chars().enumerate() {
        if i > 0 && (digits.len() - i).is_multiple_of(3) {
            out.push(',');
        }
        out.push(c);
    }
    out
}

/// The summary lines as `(what, value)`, the large numbers written by `number`.
pub fn summary(q: &Qc, number: fn(u64) -> String) -> Vec<(&'static str, String)> {
    let mut rows = vec![
        ("reads", number(q.reads as u64)),
        ("bases", number(q.bases)),
        ("length min", q.min_length.to_string()),
        ("length max", q.max_length.to_string()),
        ("length mean", format!("{:.1}", q.mean_length)),
        ("length median", format!("{:.1}", q.median_length)),
        ("length N50", q.n50.to_string()),
        ("GC content %", format!("{:.2}", q.gc_percent)),
        ("N content %", format!("{:.3}", q.n_percent)),
    ];
    if q.has_quality {
        rows.push(("mean quality", format!("{:.2}", q.mean_quality)));
        rows.push(("Q20 bases %", format!("{:.2}", q.q20_percent)));
        rows.push(("Q30 bases %", format!("{:.2}", q.q30_percent)));
    }
    rows.push(("duplicate reads", number(q.duplicate_reads as u64)));
    rows.push(("duplicate reads %", format!("{:.2}", q.duplicate_percent)));
    for a in &q.adapters {
        rows.push((
            "adapter reads",
            format!(
                "{}: {} ({:.2} %)",
                a.name,
                number(a.reads as u64),
                a.percent
            ),
        ));
    }
    rows
}

/// The report for people.
pub fn text(q: &Qc) -> String {
    let mut out = String::from("Read quality report\n\n");
    for (what, value) in summary(q, thousands) {
        out.push_str(&format!("{what:<18} {value}\n"));
    }
    out.push_str("\nLength distribution\n");
    for b in &q.length_histogram {
        out.push_str(&format!(
            "  {:>8} to {:<8} {}\n",
            b.from,
            b.to.saturating_sub(1),
            thousands(b.count as u64)
        ));
    }
    if q.has_quality {
        out.push_str("\nMean quality of a read\n");
        for (mean, &count) in q
            .quality_histogram
            .iter()
            .enumerate()
            .filter(|(_, &c)| c > 0)
        {
            out.push_str(&format!("  Q{mean:<3} {}\n", thousands(count as u64)));
        }
    }
    out.push_str("\nBy position of the read (from 1)\n");
    out.push_str(&format!(
        "  {:>8} {:>8} {:>9} {:>6} {:>6} {:>6} {:>6} {:>6}\n",
        "from", "to", "quality", "A %", "C %", "G %", "T %", "N %"
    ));
    for p in &q.positions {
        out.push_str(&format!(
            "  {:>8} {:>8} {:>9} {:>6.1} {:>6.1} {:>6.1} {:>6.1} {:>6.1}\n",
            p.from + 1,
            p.to,
            p.quality.map_or("-".into(), |q| format!("{q:.1}")),
            p.content[0],
            p.content[1],
            p.content[2],
            p.content[3],
            p.content[4]
        ));
    }
    out
}

/// The summary as a table of two columns.
pub fn tsv(q: &Qc) -> String {
    let mut out = String::from("metric\tvalue\n");
    for (what, value) in summary(q, |n| n.to_string()) {
        out.push_str(&format!("{what}\t{value}\n"));
    }
    out
}

fn json_text(s: &str) -> String {
    let mut out = String::from("\"");
    for c in s.chars() {
        match c {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            '\n' => out.push_str("\\n"),
            '\t' => out.push_str("\\t"),
            c if (c as u32) < 0x20 => out.push_str(&format!("\\u{:04x}", c as u32)),
            c => out.push(c),
        }
    }
    out.push('"');
    out
}

/// Everything, for programs.
pub fn json(q: &Qc) -> String {
    let hist: Vec<String> = q
        .length_histogram
        .iter()
        .map(|b| {
            format!(
                "{{\"from\":{},\"to\":{},\"count\":{}}}",
                b.from, b.to, b.count
            )
        })
        .collect();
    let quals: Vec<String> = q.quality_histogram.iter().map(usize::to_string).collect();
    let positions: Vec<String> = q
        .positions
        .iter()
        .map(|p| {
            format!(
                "{{\"from\":{},\"to\":{},\"bases\":{},\"quality\":{},\"a\":{:.3},\"c\":{:.3},\"g\":{:.3},\"t\":{:.3},\"n\":{:.3}}}",
                p.from, p.to, p.bases, p.quality.map_or("null".into(), |q| format!("{q:.3}")), p.content[0], p.content[1], p.content[2], p.content[3], p.content[4]
            )
        })
        .collect();
    let adapters: Vec<String> = q
        .adapters
        .iter()
        .map(|a| {
            format!(
                "{{\"name\":{},\"reads\":{},\"percent\":{:.3}}}",
                json_text(&a.name),
                a.reads,
                a.percent
            )
        })
        .collect();
    format!(
        "{{\"reads\":{},\"bases\":{},\"length\":{{\"min\":{},\"max\":{},\"mean\":{:.3},\"median\":{:.1},\"n50\":{}}},\"gc_percent\":{:.3},\"n_percent\":{:.4},\"has_quality\":{},\"mean_quality\":{:.3},\"q20_percent\":{:.3},\"q30_percent\":{:.3},\"duplicate_reads\":{},\"duplicate_percent\":{:.3},\"length_histogram\":[{}],\"quality_histogram\":[{}],\"positions\":[{}],\"adapters\":[{}]}}\n",
        q.reads,
        q.bases,
        q.min_length,
        q.max_length,
        q.mean_length,
        q.median_length,
        q.n50,
        q.gc_percent,
        q.n_percent,
        q.has_quality,
        q.mean_quality,
        q.q20_percent,
        q.q30_percent,
        q.duplicate_reads,
        q.duplicate_percent,
        hist.join(","),
        quals.join(","),
        positions.join(","),
        adapters.join(",")
    )
}

#[cfg(test)]
mod tests;
