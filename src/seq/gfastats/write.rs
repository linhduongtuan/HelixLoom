//! Writing an assembly: FASTA and FASTQ (the paths, then the segments no path holds), GFA 1.2 and GFA 2.

use super::stats::walk;
use super::{overlap_bases, overlaps_of, Assembly, End, Item, Jump, Link, Path};
use std::collections::{HashMap, HashSet};
use std::fmt::Write as _;

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Format {
    Fasta,
    Fastq,
    Gfa,
    Gfa2,
}

impl Format {
    pub fn named(name: &str) -> Option<Format> {
        match name {
            "fasta" | "fa" | "fna" | "fsa" => Some(Format::Fasta),
            "fastq" | "fq" => Some(Format::Fastq),
            "gfa" | "gfa1" => Some(Format::Gfa),
            "gfa2" => Some(Format::Gfa2),
            _ => None,
        }
    }
}

#[derive(Clone, Copy, Debug)]
pub struct Layout {
    /// Bases to a line of FASTA; 0 is the whole sequence on one.
    pub line: usize,
    /// GFA without the bases: `*` and the length.
    pub sequences: bool,
}

impl Default for Layout {
    fn default() -> Self {
        Layout {
            line: 0,
            sequences: true,
        }
    }
}

/// One sequence to write: its name, comment, bases and qualities.
struct Record {
    name: String,
    comment: String,
    seq: Vec<u8>,
    qual: Vec<u8>,
}

fn no_bases(a: &Assembly, id: usize) -> String {
    format!(
        "segment '{}' has no bases: FASTA and FASTQ cannot be written (write GFA)",
        a.segments[id].name
    )
}

/// The bases and qualities of a stretch of a segment as an item reads it, without the first `skip`; `!` where there is no quality.
fn stretch(
    a: &Assembly,
    id: usize,
    rev: bool,
    (from, to): (usize, usize),
    skip: usize,
    r: &mut Record,
) -> Result<(), String> {
    let seq = a.bases(id, rev, from, to).ok_or_else(|| no_bases(a, id))?;
    r.seq.extend_from_slice(&seq[skip..]);
    match a.segments[id].qual.get(from..to) {
        Some(q) if rev => r.qual.extend(q.iter().rev().skip(skip)),
        Some(q) => r.qual.extend_from_slice(&q[skip..]),
        None => r.qual.resize(r.seq.len(), b'!'),
    }
    Ok(())
}

fn records(a: &Assembly) -> Result<Vec<Record>, String> {
    let mut out = Vec::new();
    let mut held = HashSet::new();
    for p in &a.paths {
        let mut r = Record {
            name: p.name.clone(),
            comment: p.comment.clone(),
            seq: Vec::new(),
            qual: Vec::new(),
        };
        for (item, _, skip) in walk(p) {
            match *item {
                Item::Seg { id, rev, from, to } => {
                    held.insert(id);
                    stretch(a, id, rev, (from, to), skip, &mut r)?;
                }
                Item::Gap { len, .. } => {
                    r.seq.resize(r.seq.len() + len, b'N');
                    r.qual.resize(r.seq.len(), b'!');
                }
                Item::Overlap(_) => {}
            }
        }
        out.push(r);
    }
    for (id, s) in a.segments.iter().enumerate() {
        if !s.gone && !held.contains(&id) {
            let mut r = Record {
                name: s.name.clone(),
                comment: s.comment.clone(),
                seq: Vec::new(),
                qual: Vec::new(),
            };
            stretch(a, id, false, (0, s.len), 0, &mut r)?;
            out.push(r);
        }
    }
    Ok(out)
}

fn text(bytes: &[u8]) -> std::borrow::Cow<'_, str> {
    String::from_utf8_lossy(bytes)
}

fn sequences(a: &Assembly, fastq: bool, line: usize) -> Result<String, String> {
    let mut out = String::new();
    for r in records(a)? {
        out.push(if fastq { '@' } else { '>' });
        out.push_str(&r.name);
        if !r.comment.is_empty() {
            out.push(' ');
            out.push_str(&r.comment);
        }
        out.push('\n');
        if fastq {
            let _ = writeln!(out, "{}\n+\n{}", text(&r.seq), text(&r.qual));
        } else if line == 0 {
            let _ = writeln!(out, "{}", text(&r.seq));
        } else {
            for part in r.seq.chunks(line) {
                let _ = writeln!(out, "{}", text(part));
            }
        }
    }
    Ok(out)
}

/// The segments as GFA writes them: those of the assembly and, for a path that takes only part of one, that part as a segment of its own
/// (`name:from-to`). A segment that paths take only in parts is not written whole, and what a link or a jump had at one of its ends goes
/// to the part that has that end, or is dropped when no part has it.
struct Pieces {
    /// (name, segment, from, to): the segments by their numbers, then the parts
    all: Vec<(String, usize, usize, usize)>,
    /// Which of `all` are written.
    written: Vec<bool>,
    /// The paths, links and jumps on the numbers of `all`.
    paths: Vec<Path>,
    links: Vec<Link>,
    jumps: Vec<Jump>,
}

fn pieces(a: &Assembly) -> Pieces {
    let n = a.segments.len();
    let mut all: Vec<(String, usize, usize, usize)> = a
        .segments
        .iter()
        .enumerate()
        .map(|(id, s)| (s.name.clone(), id, 0, s.len))
        .collect();
    let (mut part, mut whole) = (vec![false; n], vec![false; n]);
    let mut known: HashMap<(usize, usize, usize), usize> = HashMap::new();
    // what already has a name: a part is not to be taken for it
    let mut names: HashSet<String> = a
        .segments
        .iter()
        .filter(|s| !s.gone)
        .map(|s| s.name.clone())
        .chain(a.paths.iter().map(|p| p.name.clone()))
        .collect();
    // the first part that has the 5' end of a segment, and the first that has its 3' end
    let mut with_end: HashMap<(usize, bool), usize> = HashMap::new();
    let paths = a
        .paths
        .iter()
        .map(|p| {
            let items = p
                .items
                .iter()
                .map(|item| match *item {
                    Item::Seg { id, rev, from, to } if from > 0 || to < a.segments[id].len => {
                        part[id] = true;
                        let at = *known.entry((id, from, to)).or_insert_with(|| {
                            let plain = format!("{}:{from}-{to}", a.segments[id].name);
                            let (mut name, mut n) = (plain.clone(), 1);
                            while !names.insert(name.clone()) {
                                n += 1;
                                name = format!("{plain}_{n}");
                            }
                            all.push((name, id, from, to));
                            all.len() - 1
                        });
                        if from == 0 {
                            with_end.entry((id, false)).or_insert(at);
                        }
                        if to == a.segments[id].len {
                            with_end.entry((id, true)).or_insert(at);
                        }
                        Item::Seg {
                            id: at,
                            rev,
                            from: 0,
                            to: to - from,
                        }
                    }
                    ref other => {
                        if let Item::Seg { id, .. } = *other {
                            whole[id] = true;
                        }
                        other.clone()
                    }
                })
                .collect();
            Path {
                name: p.name.clone(),
                comment: p.comment.clone(),
                items,
            }
        })
        .collect();
    let in_parts = |id: usize| part[id] && !whole[id];
    // where an end of a segment is now
    let moved = |id: usize, three: bool| {
        if in_parts(id) {
            with_end.get(&(id, three)).copied()
        } else {
            Some(id)
        }
    };
    let len = |at: usize| all[at].3 - all[at].2;
    let links = a
        .links
        .iter()
        .filter_map(|l| {
            let (from, to) = (moved(l.from, !l.from_rev)?, moved(l.to, l.to_rev)?);
            let (first, second) = overlap_bases(&l.cigar);
            // a link moved to a part shorter than its overlap says nothing true any more: it is left out
            if (from != l.from && first > len(from)) || (to != l.to && second > len(to)) {
                return None;
            }
            Some(Link {
                from,
                to,
                ..l.clone()
            })
        })
        .collect();
    let jumps = a
        .jumps
        .iter()
        .filter_map(|j| {
            Some(Jump {
                from: moved(j.from, !j.from_rev)?,
                to: moved(j.to, j.to_rev)?,
                ..j.clone()
            })
        })
        .collect();
    let written = (0..all.len())
        .map(|at| at >= n || (!a.segments[at].gone && !in_parts(at)))
        .collect();
    Pieces {
        all,
        written,
        paths,
        links,
        jumps,
    }
}

fn sign(rev: bool) -> char {
    if rev {
        '-'
    } else {
        '+'
    }
}

/// What a path becomes: its segments in order, what lies between two of them, and the gaps at its ends.
struct Walked {
    segments: Vec<End>,
    /// For each join: `Ok` the length of an overlap, `Err` a gap.
    joins: Vec<Result<usize, (String, usize)>>,
    before: Option<(String, usize)>,
    after: Option<(String, usize)>,
}

fn walked(p: &Path) -> Result<Walked, String> {
    let mut w = Walked {
        segments: Vec::new(),
        joins: Vec::new(),
        before: None,
        after: None,
    };
    let mut gap: Option<(String, usize)> = None;
    let mut overlap = 0;
    for item in &p.items {
        match item {
            Item::Overlap(n) => overlap = *n,
            // two gaps with nothing between are one
            Item::Gap { name, len } => match &mut gap {
                Some(g) => g.1 += len,
                None => gap = Some((name.clone(), *len)),
            },
            &Item::Seg { id, rev, .. } => {
                if w.segments.is_empty() {
                    w.before = gap.take();
                } else {
                    w.joins.push(match gap.take() {
                        Some(g) => Err(g),
                        None => Ok(overlap),
                    });
                }
                overlap = 0;
                w.segments.push((id, rev));
            }
        }
    }
    if w.segments.is_empty() {
        return Err(format!(
            "path '{}' has no segment: GFA cannot hold it",
            p.name
        ));
    }
    w.after = gap;
    Ok(w)
}

/// The `L` lines.
fn link_line(out: &mut String, pieces: &Pieces) {
    let name = |id: usize| pieces.all[id].0.as_str();
    for l in &pieces.links {
        let _ = write!(
            out,
            "L\t{}\t{}\t{}\t{}\t{}",
            name(l.from),
            sign(l.from_rev),
            name(l.to),
            sign(l.to_rev),
            l.cigar
        );
        for tag in &l.tags {
            let _ = write!(out, "\t{tag}");
        }
        out.push('\n');
    }
}

fn gfa1(a: &Assembly, sequences: bool) -> Result<String, String> {
    let pieces = pieces(a);
    let name = |id: usize| pieces.all[id].0.as_str();
    let mut out = String::from("H\tVN:Z:1.2\n");
    for (at, (name, id, from, to)) in pieces.all.iter().enumerate() {
        let s = &a.segments[*id];
        if !pieces.written[at] {
            continue;
        }
        let bases = s
            .seq
            .get(*from..*to)
            .filter(|_| sequences && !s.seq.is_empty());
        let _ = write!(out, "S\t{name}\t");
        match bases {
            Some(b) => out.push_str(&text(b)),
            None => {
                let _ = write!(out, "*\tLN:i:{}", to - from);
            }
        }
        for tag in &s.tags {
            let _ = write!(out, "\t{tag}");
        }
        if let (Some(_), Some(q)) = (bases, s.qual.get(*from..*to)) {
            let _ = write!(out, "\tQL:Z:{}", text(q));
        }
        out.push('\n');
    }
    link_line(&mut out, &pieces);
    // a jump from a segment to itself says whose gap it is (`pn:Z:`), or that it is none (`np:i:1`): a reader would else give it to
    // any path that begins or ends there
    let jump = |out: &mut String, from: End, to: End, len: usize, tag: Option<String>| {
        let _ = write!(
            out,
            "J\t{}\t{}\t{}\t{}\t{len}",
            name(from.0),
            sign(from.1),
            name(to.0),
            sign(to.1)
        );
        if let Some(tag) = tag {
            let _ = write!(out, "\t{tag}");
        }
        out.push('\n');
    };
    let mut linked = overlaps_of(&pieces.links);
    let mut lines = String::new();
    for p in &pieces.paths {
        let w = walked(p)?;
        let own = || Some(format!("pn:Z:{}", p.name));
        // a `,` or `;` after + or - ends a name in a path line
        if let Some(&(id, _)) = w.segments.iter().find(|&&(id, _)| {
            ["+,", "-,", "+;", "-;"]
                .iter()
                .any(|end| name(id).contains(end))
        }) {
            return Err(format!(
                "segment '{}' cannot be named in a path line of GFA 1: write GFA 2 instead",
                name(id)
            ));
        }
        let _ = write!(lines, "P\t{}\t", p.name);
        for (i, &end) in w.segments.iter().enumerate() {
            if i > 0 {
                let from = w.segments[i - 1];
                match &w.joins[i - 1] {
                    Err((_, len)) => {
                        lines.push(';');
                        let tag = own().filter(|_| from.0 == end.0);
                        jump(&mut out, from, end, *len, tag);
                    }
                    Ok(overlap) => {
                        lines.push(',');
                        // a `,` needs a link
                        if !linked.contains_key(&(from, end)) {
                            linked.insert((from, end), *overlap);
                            linked.insert(((end.0, !end.1), (from.0, !from.1)), *overlap);
                            let _ = writeln!(
                                out,
                                "L\t{}\t{}\t{}\t{}\t{overlap}M",
                                name(from.0),
                                sign(from.1),
                                name(end.0),
                                sign(end.1)
                            );
                        }
                    }
                }
            }
            let _ = write!(lines, "{}{}", name(end.0), sign(end.1));
        }
        // A gap at an end of a path is a jump from its segment to itself, as gfastats writes it. After the path's other jumps: a
        // reader gives those out first.
        if let (Some((_, len)), Some(&first)) = (&w.before, w.segments.first()) {
            jump(&mut out, first, first, *len, own());
        }
        if let (Some((_, len)), Some(&last)) = (&w.after, w.segments.last()) {
            jump(&mut out, last, (last.0, !last.1), *len, own());
        }
        // said when there is an overlap, and when a reader would take another from the link
        let say = w.joins.iter().enumerate().any(|(i, j)| {
            matches!(j, Ok(n) if *n > 0 || linked.get(&(w.segments[i], w.segments[i + 1])) != Some(n))
        });
        if say {
            let overlaps: Vec<String> = w
                .joins
                .iter()
                .map(|j| match j {
                    Ok(n) => format!("{n}M"),
                    Err(_) => "*".into(),
                })
                .collect();
            let _ = write!(lines, "\t{}", overlaps.join(","));
        } else {
            lines.push_str("\t*");
        }
        if !p.comment.is_empty() {
            let _ = write!(lines, "\tCM:Z:{}", p.comment.replace('\t', " "));
        }
        lines.push('\n');
    }
    // the jumps no path took, after those of the paths
    for j in &pieces.jumps {
        let tag = (j.from == j.to).then(|| "np:i:1".to_string());
        jump(&mut out, (j.from, j.from_rev), (j.to, j.to_rev), j.len, tag);
    }
    out.push_str(&lines);
    Ok(out)
}

/// A name that neither a segment nor a path has, for a line of GFA 2 that needs one.
fn fresh(word: &str, n: &mut usize, taken: &HashSet<&str>) -> String {
    loop {
        *n += 1;
        let name = format!("{word}{n}");
        if !taken.contains(name.as_str()) {
            return name;
        }
    }
}

fn gfa2(a: &Assembly, sequences: bool) -> Result<String, String> {
    let pieces = pieces(a);
    let name = |id: usize| pieces.all[id].0.as_str();
    let taken: HashSet<&str> = pieces
        .all
        .iter()
        .map(|piece| piece.0.as_str())
        .chain(pieces.paths.iter().map(|p| p.name.as_str()))
        .collect();
    let mut out = String::from("H\tVN:Z:2.0\n");
    for (at, (name, id, from, to)) in pieces.all.iter().enumerate() {
        let s = &a.segments[*id];
        if !pieces.written[at] {
            continue;
        }
        let bases = s
            .seq
            .get(*from..*to)
            .filter(|_| sequences && !s.seq.is_empty());
        let _ = write!(
            out,
            "S\t{name}\t{}\t{}",
            to - from,
            bases.map_or("*".into(), text)
        );
        for tag in &s.tags {
            let _ = write!(out, "\t{tag}");
        }
        if let (Some(_), Some(q)) = (bases, s.qual.get(*from..*to).filter(|q| !q.is_empty())) {
            let _ = write!(out, "\tQL:Z:{}", text(q));
        }
        out.push('\n');
    }
    // the stretch of an overlap, on the strand the segment is written in: at its 3' end or at its 5'
    let span = |id: usize, at_three: bool, n: usize| {
        let len = pieces.all[id].3 - pieces.all[id].2;
        let n = n.min(len);
        let (beg, end) = if at_three { (len - n, len) } else { (0, n) };
        let place = |x: usize| {
            if x == len {
                format!("{x}$")
            } else {
                x.to_string()
            }
        };
        format!("{}\t{}", place(beg), place(end))
    };
    let edge = |out: &mut String, id: &str, from: End, to: End, cigar: &str| {
        let (first, second) = overlap_bases(cigar);
        let _ = write!(
            out,
            "E\t{id}\t{}{}\t{}{}\t{}\t{}\t{cigar}",
            name(from.0),
            sign(from.1),
            name(to.0),
            sign(to.1),
            span(from.0, !from.1, first),
            span(to.0, to.1, second),
        );
    };
    for l in &pieces.links {
        edge(
            &mut out,
            "*",
            (l.from, l.from_rev),
            (l.to, l.to_rev),
            &l.cigar,
        );
        for tag in &l.tags {
            let _ = write!(out, "\t{tag}");
        }
        out.push('\n');
    }
    let (mut gaps, mut edges) = (0, 0);
    let mut gap = |out: &mut String, from: End, to: End, len: usize| {
        let id = fresh("gap", &mut gaps, &taken);
        let _ = writeln!(
            out,
            "G\t{id}\t{}{}\t{}{}\t{len}\t*",
            name(from.0),
            sign(from.1),
            name(to.0),
            sign(to.1)
        );
        id
    };
    for j in &pieces.jumps {
        gap(&mut out, (j.from, j.from_rev), (j.to, j.to_rev), j.len);
    }
    let mut linked = overlaps_of(&pieces.links);
    let mut lines = String::new();
    for p in &pieces.paths {
        let w = walked(p)?;
        let mut refs = Vec::new();
        if let (Some((_, len)), Some(&first)) = (&w.before, w.segments.first()) {
            refs.push(format!("{}+", gap(&mut out, first, first, *len)));
        }
        for (i, &end) in w.segments.iter().enumerate() {
            if i > 0 {
                let from = w.segments[i - 1];
                match &w.joins[i - 1] {
                    Err((_, len)) => refs.push(format!("{}+", gap(&mut out, from, end, *len))),
                    // without an edge named, a reader takes the first link between the two: when that says otherwise, or there
                    // is none, the path has an edge of its own
                    Ok(n) if linked.get(&(from, end)) != Some(n) => {
                        let id = fresh("edge", &mut edges, &taken);
                        edge(&mut out, &id, from, end, &format!("{n}M"));
                        out.push('\n');
                        refs.push(format!("{id}+"));
                        linked.entry((from, end)).or_insert(*n);
                        linked
                            .entry(((end.0, !end.1), (from.0, !from.1)))
                            .or_insert(*n);
                    }
                    Ok(_) => {}
                }
            }
            refs.push(format!("{}{}", name(end.0), sign(end.1)));
        }
        if let (Some((_, len)), Some(&last)) = (&w.after, w.segments.last()) {
            refs.push(format!("{}+", gap(&mut out, last, (last.0, !last.1), *len)));
        }
        let _ = write!(lines, "O\t{}\t{}", p.name, refs.join(" "));
        if !p.comment.is_empty() {
            let _ = write!(lines, "\tCM:Z:{}", p.comment.replace('\t', " "));
        }
        lines.push('\n');
    }
    out.push_str(&lines);
    Ok(out)
}

pub fn write(a: &Assembly, format: Format, layout: Layout) -> Result<String, String> {
    match format {
        Format::Fasta => sequences(a, false, layout.line),
        Format::Fastq => sequences(a, true, 0),
        Format::Gfa => gfa1(a, layout.sequences),
        Format::Gfa2 => gfa2(a, layout.sequences),
    }
}

#[cfg(test)]
mod tests;
