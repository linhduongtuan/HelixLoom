//! The report as text for people, a table (one row to a sequence), JSON for programs, and the consensus as FASTA.

use super::{Report, TargetReport};
use crate::seq::variants::call::Kind;

/// At most this many runs of uncovered positions and differences are listed in the text.
const MOST_LISTED: usize = 20;

fn verdict(pass: bool) -> &'static str {
    if pass {
        "PASS"
    } else {
        "FAIL"
    }
}

fn kind_word(k: Kind) -> &'static str {
    match k {
        Kind::Snp => "substitution",
        Kind::Insertion => "insertion",
        Kind::Deletion => "deletion",
    }
}

pub(super) fn runs_text(runs: &[(usize, usize)]) -> String {
    let shown: Vec<String> = runs
        .iter()
        .take(MOST_LISTED)
        .map(|&(a, b)| {
            if a == b {
                a.to_string()
            } else {
                format!("{a}-{b}")
            }
        })
        .collect();
    let more = runs.len().saturating_sub(MOST_LISTED);
    if more > 0 {
        format!("{}, and {more} more runs", shown.join(", "))
    } else {
        shown.join(", ")
    }
}

fn target_text(t: &TargetReport, r: &Report) -> String {
    let o = &r.options;
    let mut out = format!("{}: {} bases\n", t.name, t.length);
    out.push_str(&format!(
        "  Alignments used: {}; depth: mean {:.1}, lowest {}\n",
        t.reads, t.mean_depth, t.lowest_depth
    ));
    out.push_str(&format!(
        "  Positions with {} or more usable reads: {} of {} ({:.1} %){}\n",
        o.min_depth,
        t.covered,
        t.asked,
        100.0 * t.coverage,
        if t.margin > 0 {
            format!(", the first and last {} not asked for", t.margin)
        } else {
            String::new()
        }
    ));
    if !t.uncovered.is_empty() {
        out.push_str(&format!(
            "  Positions with fewer: {}\n",
            runs_text(&t.uncovered)
        ));
    }
    if !t.unsupported.is_empty() {
        out.push_str(&format!(
            "  Positions that the reads do not bear out: {}\n",
            runs_text(&t.unsupported)
        ));
    }
    if !t.breaks.is_empty() {
        out.push_str(&format!("  Reads break off at: {}\n", runs_text(&t.breaks)));
    }
    if t.unchecked > 0 {
        out.push_str(&format!(
            "  Not checked: {} positions of the expected sequence are not A, C, G or T\n",
            t.unchecked
        ));
    }
    if t.differences.is_empty() {
        out.push_str("  Differences from the expected sequence: none\n");
    } else {
        out.push_str(&format!(
            "  Differences from the expected sequence: {}\n",
            t.differences.len()
        ));
        for d in t.differences.iter().take(MOST_LISTED) {
            out.push_str(&format!(
                "    {} at {}: {} -> {} ({} of {} reads)\n",
                kind_word(d.kind),
                d.pos,
                d.reference,
                d.alt,
                d.alt_reads,
                d.depth
            ));
        }
        if t.differences.len() > MOST_LISTED {
            out.push_str(&format!(
                "    and {} more\n",
                t.differences.len() - MOST_LISTED
            ));
        }
    }
    out.push_str(&format!(
        "  Identity of the consensus to the expected sequence: {:.3} %\n",
        100.0 * t.identity
    ));
    out.push_str(&format!("  Verdict: {}\n", verdict(t.pass)));
    for why in &t.reasons {
        out.push_str(&format!("    because {why}\n"));
    }
    out
}

/// The report for people.
pub fn text(r: &Report) -> String {
    let o = &r.options;
    let mut out = format!("Sequence verification: {}\n", verdict(r.pass));
    out.push_str(&format!(
        "Reads: {}, of which {} map ({:.1} %)\n",
        r.reads,
        r.mapped,
        100.0 * r.mapped as f64 / r.reads.max(1) as f64
    ));
    if 2 * r.mapped < r.reads {
        out.push_str("Note: most reads map to none of the expected sequences. The verdict does not count them.\n");
    }
    out.push_str(&format!(
        "Rule: at least {} % of the positions under {} or more usable reads, the reads bearing out the sequence there, at most {} differences{}\n\n",
        (100_000.0 * o.min_coverage).round() / 1000.0,
        o.min_depth,
        o.max_differences,
        if o.circular { ", the sequence is a circle" } else { "" }
    ));
    let blocks: Vec<String> = r.targets.iter().map(|t| target_text(t, r)).collect();
    out.push_str(&blocks.join("\n"));
    out
}

/// A table: one row to a sequence.
pub fn tsv(r: &Report) -> String {
    let mut out = String::from(
        "target\tlength\treads\tmean_depth\tlowest_depth\tasked\tcovered\tcoverage\tsubstitutions\tinsertions\tdeletions\tunsupported\tbreaks\tunchecked\tidentity\tverdict\n",
    );
    for t in &r.targets {
        let count = |k: Kind| t.differences.iter().filter(|d| d.kind == k).count();
        let positions =
            |runs: &[(usize, usize)]| runs.iter().map(|&(a, b)| b - a + 1).sum::<usize>();
        out.push_str(&format!(
            "{}\t{}\t{}\t{:.1}\t{}\t{}\t{}\t{:.4}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.5}\t{}\n",
            t.name,
            t.length,
            t.reads,
            t.mean_depth,
            t.lowest_depth,
            t.asked,
            t.covered,
            t.coverage,
            count(Kind::Snp),
            count(Kind::Insertion),
            count(Kind::Deletion),
            positions(&t.unsupported),
            positions(&t.breaks),
            t.unchecked,
            t.identity,
            verdict(t.pass)
        ));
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
            '\r' => out.push_str("\\r"),
            '\t' => out.push_str("\\t"),
            c if (c as u32) < 0x20 => out.push_str(&format!("\\u{:04x}", c as u32)),
            c => out.push(c),
        }
    }
    out.push('"');
    out
}

fn runs_json(runs: &[(usize, usize)]) -> String {
    let each: Vec<String> = runs.iter().map(|&(a, b)| format!("[{a},{b}]")).collect();
    each.join(",")
}

fn target_json(t: &TargetReport) -> String {
    let diffs: Vec<String> = t
        .differences
        .iter()
        .map(|d| {
            format!(
                "{{\"kind\":{},\"pos\":{},\"ref\":{},\"alt\":{},\"depth\":{},\"alt_reads\":{}}}",
                json_text(kind_word(d.kind)),
                d.pos,
                json_text(&d.reference),
                json_text(&d.alt),
                d.depth,
                d.alt_reads
            )
        })
        .collect();
    let reasons: Vec<String> = t.reasons.iter().map(|w| json_text(w)).collect();
    format!(
        "{{\"name\":{},\"length\":{},\"reads\":{},\"mean_depth\":{:.3},\"lowest_depth\":{},\"asked\":{},\"covered\":{},\"coverage\":{:.6},\"uncovered\":[{}],\"unsupported\":[{}],\"breaks\":[{}],\"unchecked\":{},\"differences\":[{}],\"identity\":{:.6},\"verdict\":{},\"reasons\":[{}]}}",
        json_text(&t.name),
        t.length,
        t.reads,
        t.mean_depth,
        t.lowest_depth,
        t.asked,
        t.covered,
        t.coverage,
        runs_json(&t.uncovered),
        runs_json(&t.unsupported),
        runs_json(&t.breaks),
        t.unchecked,
        diffs.join(","),
        t.identity,
        json_text(verdict(t.pass)),
        reasons.join(",")
    )
}

/// The report for programs.
pub fn json(r: &Report) -> String {
    let o = &r.options;
    let targets: Vec<String> = r.targets.iter().map(target_json).collect();
    format!(
        "{{\"verdict\":{},\"reads\":{},\"mapped\":{},\"rule\":{{\"min_depth\":{},\"min_coverage\":{},\"max_differences\":{},\"circular\":{}}},\"targets\":[{}]}}\n",
        json_text(verdict(r.pass)),
        r.reads,
        r.mapped,
        o.min_depth,
        o.min_coverage,
        o.max_differences,
        o.circular,
        targets.join(",")
    )
}

/// The consensus of each sequence, named `NAME consensus`, in lines of 60.
pub fn consensus_fasta(r: &Report) -> String {
    let mut out = String::new();
    for t in &r.targets {
        out.push_str(&format!(">{} consensus\n", t.name));
        for line in t.consensus.chunks(60) {
            out.push_str(&String::from_utf8_lossy(line));
            out.push('\n');
        }
    }
    out
}

#[cfg(test)]
mod tests;
