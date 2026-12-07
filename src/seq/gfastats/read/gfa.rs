//! The GFA side of the reader: GFA 1 (`S`, `L`, `J`, `P`) and GFA 2 (`S`, `E`, `G`, `O`). Walks, containments, fragments and unordered
//! groups (`W`, `C`, `F`, `U`) are passed over, and so are other records of one capital letter.

use super::super::{
    canonical, length, overlap_bases, Assembly, End, Item, Jump, Link, Path, Segment, MOST_GAP,
    MOST_SEGMENT,
};
use super::Filters;
use std::collections::{HashMap, HashSet};

/// The length given to a jump of unknown length (`*`): the one NCBI writes for gaps of unknown length.
const UNKNOWN_GAP: usize = 100;

#[derive(Default)]
struct Reader<'a> {
    a: Assembly,
    segments: HashMap<&'a str, usize>,
    /// Segments the lists left out: what names them is passed over.
    dropped: HashSet<&'a str>,
    /// GFA 2 names its edges and gaps, for the ordered groups.
    edges: HashMap<&'a str, usize>,
    gaps: HashMap<&'a str, usize>,
    /// The jumps that became a gap of a path.
    used: HashSet<usize>,
    /// The overlaps along the links and the jumps between two ends, made once these are read.
    overlaps: HashMap<(End, End), usize>,
    jumps_at: HashMap<(End, End), Vec<usize>>,
    paths: HashSet<String>,
    /// The jumps that say which path they are a gap of (`pn:Z:`), as this program writes them, or that they are no path's (`np:i:1`:
    /// held as a tab, which no name has).
    owner: HashMap<usize, &'a str>,
    /// GFA 2 edges and gaps of segments left out, and edges that are no overlap of one end with another.
    skipped: HashSet<&'a str>,
    inner: HashSet<&'a str>,
    /// Segments that the lists or the compression made shorter.
    shortened: HashSet<usize>,
}

type Fields<'a> = Vec<&'a str>;

fn need(p: &[&str], n: usize, line: usize) -> Result<(), String> {
    if p.len() < n {
        return Err(format!(
            "line {line}: a {} line has {n} fields or more",
            p[0]
        ));
    }
    Ok(())
}

fn orientation(o: &str, line: usize) -> Result<bool, String> {
    match o {
        "+" => Ok(false),
        "-" => Ok(true),
        _ => Err(format!("line {line}: an orientation is + or -, not '{o}'")),
    }
}

/// `name+` or `name-`.
fn oriented(r: &str, line: usize) -> Result<(&str, bool), String> {
    let cut = r.len().saturating_sub(1);
    match (r.get(..cut), r.get(cut..)) {
        (Some(name), Some(o)) if !name.is_empty() => Ok((name, orientation(o, line)?)),
        _ => Err(format!("line {line}: '{r}' is not a name with + or -")),
    }
}

/// The distance of a gap or a jump; one below nothing is nothing.
fn distance(text: &str, line: usize) -> Result<usize, String> {
    match text.strip_prefix('-') {
        Some(n) if !n.is_empty() && n.bytes().all(|b| b.is_ascii_digit()) => Ok(0),
        _ => length(text, MOST_GAP).map_err(|e| format!("line {line}: {e}")),
    }
}

impl<'a> Reader<'a> {
    /// `None`: the segment was left out.
    fn find(&self, name: &str, line: usize) -> Result<Option<usize>, String> {
        match self.segments.get(name) {
            Some(&id) => Ok(Some(id)),
            None if self.dropped.contains(name) => Ok(None),
            None => Err(format!("line {line}: no segment is named '{name}'")),
        }
    }

    fn segment(&mut self, p: &[&'a str], line: usize, f: &Filters) -> Result<(), String> {
        need(p, 3, line)?;
        let name = p[1];
        // GFA 2 has the length before the bases
        let two = p.len() >= 4 && p[2].bytes().all(|b| b.is_ascii_digit()) && !p[2].is_empty();
        let long = |n: &str| length(n, MOST_SEGMENT).map_err(|e| format!("line {line}: {e}"));
        let (bases, mut len, tags) = if two {
            (p[3], long(p[2])?, &p[4..])
        } else {
            (p[2], 0, &p[3..])
        };
        let mut seq = if bases == "*" {
            Vec::new()
        } else {
            bases.as_bytes().to_vec()
        };
        let mut qual = Vec::new();
        let mut kept = Vec::new();
        for &tag in tags {
            if let Some(n) = tag.strip_prefix("LN:i:") {
                len = long(n)?;
            } else if let Some(q) = tag.strip_prefix("QL:Z:") {
                qual = q.as_bytes().to_vec();
            } else {
                kept.push(tag.to_string());
            }
        }
        if !qual.is_empty() && qual.len() != seq.len() {
            return Err(format!(
                "line {line}: segment '{name}' has as many qualities as bases, or none"
            ));
        }
        if self.segments.contains_key(name) || self.dropped.contains(name) {
            return Err(format!("line {line}: two segments are named '{name}'"));
        }
        if seq.is_empty() {
            // no bases to cut: the lists keep or leave it by name
            if f.kept(name, len).is_none() {
                self.dropped.insert(name);
                return Ok(());
            }
        } else {
            let before = seq.len();
            let Some(cut) = f.apply(name, seq, qual) else {
                self.dropped.insert(name);
                return Ok(());
            };
            (seq, qual) = cut;
            len = seq.len();
            if len != before {
                self.shortened.insert(self.a.segments.len());
            }
        }
        let id = self.a.add_segment(Segment {
            name: name.to_string(),
            seq,
            len,
            qual,
            tags: kept,
            ..Segment::default()
        });
        self.segments.insert(name, id);
        Ok(())
    }

    fn link(&mut self, p: &[&str], line: usize) -> Result<(), String> {
        need(p, 5, line)?;
        let (from, to) = (self.find(p[1], line)?, self.find(p[3], line)?);
        let (from_rev, to_rev) = (orientation(p[2], line)?, orientation(p[4], line)?);
        if let (Some(from), Some(to)) = (from, to) {
            self.a.links.push(Link {
                from,
                from_rev,
                to,
                to_rev,
                cigar: p.get(5).copied().unwrap_or("*").to_string(),
                tags: p.iter().skip(6).map(|t| t.to_string()).collect(),
            });
        }
        Ok(())
    }

    fn add_jump(&mut self, name: Option<&str>, from: (usize, bool), to: (usize, bool), len: usize) {
        let name = match name {
            Some(n) if n != "*" => n.to_string(),
            _ => format!("gap{}", self.a.jumps.len() + 1),
        };
        self.a.jumps.push(Jump {
            name,
            from: from.0,
            from_rev: from.1,
            to: to.0,
            to_rev: to.1,
            len,
        });
    }

    fn jump(&mut self, p: &[&'a str], line: usize) -> Result<(), String> {
        need(p, 6, line)?;
        let (from, to) = (self.find(p[1], line)?, self.find(p[3], line)?);
        let (from_rev, to_rev) = (orientation(p[2], line)?, orientation(p[4], line)?);
        let len = match p[5] {
            "*" => UNKNOWN_GAP,
            d => distance(d, line)?,
        };
        if let (Some(from), Some(to)) = (from, to) {
            let tags = p.get(6..).unwrap_or_default();
            if tags.contains(&"np:i:1") {
                self.owner.insert(self.a.jumps.len(), "\t");
            } else if let Some(path) = tags.iter().find_map(|t| t.strip_prefix("pn:Z:")) {
                self.owner.insert(self.a.jumps.len(), path);
            }
            self.add_jump(None, (from, from_rev), (to, to_rev), len);
        }
        Ok(())
    }

    /// A GFA 2 gap: `G name from+ to+ distance variance`.
    fn gap(&mut self, p: &[&'a str], line: usize) -> Result<(), String> {
        need(p, 5, line)?;
        let (a, from_rev) = oriented(p[2], line)?;
        let (b, to_rev) = oriented(p[3], line)?;
        let len = distance(p[4], line)?;
        if let (Some(from), Some(to)) = (self.find(a, line)?, self.find(b, line)?) {
            if p[1] != "*" {
                self.gaps.insert(p[1], self.a.jumps.len());
            }
            self.add_jump(Some(p[1]), (from, from_rev), (to, to_rev), len);
        } else {
            self.skipped.insert(p[1]);
        }
        Ok(())
    }

    /// A GFA 2 edge: `E name one+ two+ begin1 end1 begin2 end2 alignment`. Only an overlap of the end of one segment with the start of
    /// the other (a dovetail) is a link; a segment inside another is passed over.
    fn edge(&mut self, p: &[&'a str], line: usize) -> Result<(), String> {
        need(p, 8, line)?;
        let (a, a_rev) = oriented(p[2], line)?;
        let (b, b_rev) = oriented(p[3], line)?;
        let (Some(a), Some(b)) = (self.find(a, line)?, self.find(b, line)?) else {
            self.skipped.insert(p[1]);
            return Ok(());
        };
        let at = |s: &str| -> Result<(usize, bool), String> {
            let n = s.strip_suffix('$');
            let v = n
                .unwrap_or(s)
                .parse()
                .map_err(|_| format!("line {line}: '{s}' is not a position"))?;
            Ok((v, n.is_some()))
        };
        let (beg1, end1, beg2, end2) = (at(p[4])?, at(p[5])?, at(p[6])?, at(p[7])?);
        // on the strand it is read on: whether the stretch reaches the 3' end, and the 5' end
        let three = |rev: bool, beg: (usize, bool), end: (usize, bool)| {
            if rev {
                beg.0 == 0
            } else {
                end.1
            }
        };
        let five = |rev: bool, beg: (usize, bool), end: (usize, bool)| three(!rev, beg, end);
        let (from, to, swapped) = if three(a_rev, beg1, end1) && five(b_rev, beg2, end2) {
            ((a, a_rev), (b, b_rev), false)
        } else if three(b_rev, beg2, end2) && five(a_rev, beg1, end1) {
            ((b, b_rev), (a, a_rev), true)
        } else {
            self.inner.insert(p[1]);
            return Ok(());
        };
        let cigar = match p.get(8) {
            // the alignment is of the second to the first: with the two the other way round, what one gained the other lost
            Some(&c) if c != "*" && !c.contains(',') && swapped => c
                .chars()
                .map(|x| match x {
                    'I' => 'D',
                    'D' => 'I',
                    other => other,
                })
                .collect(),
            Some(&c) if c != "*" && !c.contains(',') => c.to_string(),
            _ => format!("{}M", end1.0.saturating_sub(beg1.0)),
        };
        if p[1] != "*" {
            self.edges.insert(p[1], self.a.links.len());
        }
        self.a.links.push(Link {
            from: from.0,
            from_rev: from.1,
            to: to.0,
            to_rev: to.1,
            cigar,
            tags: p.iter().skip(9).map(|t| t.to_string()).collect(),
        });
        Ok(())
    }

    /// Looks up what joins what, once every link and jump is read.
    fn index(&mut self) {
        self.overlaps = self.a.overlaps();
        for (i, j) in self.a.jumps.iter().enumerate() {
            let at = canonical((j.from, j.from_rev), (j.to, j.to_rev));
            self.jumps_at.entry(at).or_default().push(i);
        }
    }

    fn overlap_between(&self, from: End, to: End) -> usize {
        self.overlaps.get(&(from, to)).copied().unwrap_or(0)
    }

    /// The first jump between the two that no path, this one included, has taken, of those that say they are `owner`'s (of those that
    /// say nothing, when `owner` is none).
    fn spare_jump(
        &self,
        from: End,
        to: End,
        taken: &HashSet<usize>,
        owner: Option<&str>,
    ) -> Option<usize> {
        // a name that ends in blanks lost them where its tag ended the line
        let owner = owner.map(str::trim_end);
        self.jumps_at
            .get(&canonical(from, to))?
            .iter()
            .copied()
            .find(|i| {
                self.owner.get(i).copied() == owner && !self.used.contains(i) && !taken.contains(i)
            })
    }

    /// A jump that joins the two inside a path: one that says it is this path's, else one nothing has taken when there is one.
    fn jump_between(
        &self,
        path: &str,
        from: End,
        to: End,
        taken: &HashSet<usize>,
    ) -> Option<usize> {
        let own = self.spare_jump(from, to, taken, Some(path));
        own.or_else(|| self.spare_jump(from, to, taken, None))
            .or_else(|| {
                self.jumps_at
                    .get(&canonical(from, to))?
                    .iter()
                    .copied()
                    .find(|i| !self.owner.contains_key(i))
            })
    }

    fn gap_of(&self, i: usize) -> Item {
        let j = &self.a.jumps[i];
        Item::Gap {
            name: j.name.clone(),
            len: j.len,
        }
    }

    /// A jump from the first or the last segment of a path to itself, that no join took, is a gap at that end (gfastats writes them
    /// so, and so does this program). One that says it is this path's comes before one that says nothing.
    fn end_gaps(
        &self,
        path: &str,
        items: &mut Vec<Item>,
        taken: &mut HashSet<usize>,
        first: End,
        last: End,
    ) {
        for (from, to, at_start) in [(first, first, true), (last, (last.0, !last.1), false)] {
            let found = self
                .spare_jump(from, to, taken, Some(path))
                .or_else(|| self.spare_jump(from, to, taken, None));
            if let Some(i) = found {
                let at = if at_start { 0 } else { items.len() };
                items.insert(at, self.gap_of(i));
                taken.insert(i);
            }
        }
    }

    fn add_path(&mut self, name: &str, comment: String, items: Vec<Item>) -> Result<(), String> {
        if !self.paths.insert(name.to_string()) {
            return Err(format!("two paths are named '{name}'"));
        }
        self.a.paths.push(Path {
            name: name.to_string(),
            comment,
            items,
        });
        Ok(())
    }

    /// `P name one+,two-;three+ overlaps`: `,` follows an edge, `;` a jump.
    fn path(&mut self, p: &[&str], line: usize) -> Result<(), String> {
        need(p, 3, line)?;
        let overlaps: Vec<&str> = match p.get(3) {
            Some(&o) if o != "*" => o.split(',').collect(),
            _ => Vec::new(),
        };
        let mut items = Vec::new();
        // marked as used only if the path is kept
        let mut taken = HashSet::new();
        let mut previous = None;
        let mut first = None;
        let mut jumped = false;
        let mut rest = p[2];
        for joint in 0.. {
            // a `,` or `;` that follows an orientation: a name may hold them
            let cut = rest
                .match_indices([',', ';'])
                .map(|m| m.0)
                .find(|&i| rest[..i].ends_with(['+', '-']));
            let (one, next) = match cut {
                Some(i) => (&rest[..i], &rest[i + 1..]),
                None => (rest, ""),
            };
            let (name, rev) = oriented(one, line)?;
            let Some(id) = self.find(name, line)? else {
                // a segment of it was left out: so is the path
                return Ok(());
            };
            if let Some(from) = previous {
                if jumped {
                    let i = self
                        .jump_between(p[1], from, (id, rev), &taken)
                        .ok_or_else(|| {
                            format!(
                            "line {line}: path '{}' jumps to '{name}', but no J line joins them",
                            p[1]
                        )
                        })?;
                    items.push(self.gap_of(i));
                    taken.insert(i);
                } else {
                    let n = match overlaps.get(joint - 1) {
                        Some(&c) => overlap_bases(c).1,
                        None => self.overlap_between(from, (id, rev)),
                    };
                    if n > 0 {
                        items.push(Item::Overlap(n));
                    }
                }
            }
            items.push(self.a.whole(id, rev));
            previous = Some((id, rev));
            first = first.or(previous);
            let Some(i) = cut else { break };
            jumped = rest.as_bytes()[i] == b';';
            rest = next;
        }
        let comment = p
            .iter()
            .skip(3)
            .find_map(|t| t.strip_prefix("CM:Z:"))
            .unwrap_or_default();
        if let (Some(first), Some(last)) = (first, previous) {
            self.end_gaps(p[1], &mut items, &mut taken, first, last);
        }
        self.used.extend(taken);
        self.add_path(p[1], comment.to_string(), items)
    }

    /// A GFA 2 ordered group: segments, with the gaps and edges between them when it names them. A segment that an edge leads to
    /// or from need not be named.
    fn group(&mut self, p: &[&str], line: usize) -> Result<(), String> {
        need(p, 3, line)?;
        let mut items = Vec::new();
        let mut taken = Vec::new();
        let mut previous: Option<End> = None;
        let mut between = false;
        // the segment the last edge leads to, until it is named or has to be put in
        let mut owed: Option<End> = None;
        for one in p[2].split_whitespace() {
            let (name, rev) = oriented(one, line)?;
            if let Some(&i) = self.gaps.get(name) {
                if let Some(end) = owed.take() {
                    items.push(self.a.whole(end.0, end.1));
                    previous = Some(end);
                }
                items.push(self.gap_of(i));
                taken.push(i);
                between = true;
            } else if let Some(&i) = self.edges.get(name) {
                if let Some(end) = owed.take() {
                    items.push(self.a.whole(end.0, end.1));
                    previous = Some(end);
                }
                let l = &self.a.links[i];
                let (first, second) = overlap_bases(&l.cigar);
                let forth = ((l.from, l.from_rev), (l.to, l.to_rev), second);
                let back = ((l.to, !l.to_rev), (l.from, !l.from_rev), first);
                let (from, to, n) = match previous {
                    Some(at) if at == forth.0 => forth,
                    Some(at) if at == back.0 => back,
                    Some(_) => {
                        return Err(format!(
                            "line {line}: edge '{name}' does not go on from the segment before it"
                        ))
                    }
                    None if rev => back,
                    None => forth,
                };
                if previous.is_none() {
                    items.push(self.a.whole(from.0, from.1));
                    previous = Some(from);
                }
                if n > 0 {
                    items.push(Item::Overlap(n));
                }
                owed = Some(to);
                between = true;
            } else if self.skipped.contains(name) {
                // of a segment that was left out: so is the path
                return Ok(());
            } else if self.inner.contains(name) {
                return Err(format!(
                    "line {line}: edge '{name}' is not an overlap of one end with another, so a path cannot follow it"
                ));
            } else {
                let Some(id) = self.find(name, line)? else {
                    return Ok(());
                };
                let here = (id, rev);
                if owed == Some(here) {
                    owed = None;
                } else if let Some(end) = owed.take() {
                    items.push(self.a.whole(end.0, end.1));
                    previous = Some(end);
                    between = false;
                }
                if let (Some(from), false) = (previous, between) {
                    let n = self.overlap_between(from, here);
                    if n > 0 {
                        items.push(Item::Overlap(n));
                    }
                }
                items.push(self.a.whole(id, rev));
                previous = Some(here);
                between = false;
            }
        }
        if let Some(end) = owed {
            items.push(self.a.whole(end.0, end.1));
        }
        let name = match p[1] {
            "*" => format!("path{}", self.a.paths.len() + 1),
            n => n.to_string(),
        };
        self.used.extend(taken);
        let comment = p.iter().skip(3).find_map(|t| t.strip_prefix("CM:Z:"));
        self.add_path(&name, comment.unwrap_or_default().to_string(), items)
    }
}

impl Reader<'_> {
    /// A segment made shorter no longer has the bases that its overlaps count: that is refused, not guessed at.
    fn overlaps_still_true(&self) -> Result<(), String> {
        if self.shortened.is_empty() {
            return Ok(());
        }
        let refuse = |id: usize| {
            Err(format!(
                "segment '{}' has overlaps and would be made shorter: -i, -e, a region and --homopolymer-compress cannot be used there",
                self.a.segments[id].name
            ))
        };
        for l in &self.a.links {
            if overlap_bases(&l.cigar) != (0, 0) {
                for id in [l.from, l.to] {
                    if self.shortened.contains(&id) {
                        return refuse(id);
                    }
                }
            }
        }
        for p in &self.a.paths {
            for (k, item) in p.items.iter().enumerate() {
                if matches!(item, Item::Overlap(_)) {
                    for beside in [k.checked_sub(1), Some(k + 1)].into_iter().flatten() {
                        if let Some(&Item::Seg { id, .. }) = p.items.get(beside) {
                            if self.shortened.contains(&id) {
                                return refuse(id);
                            }
                        }
                    }
                }
            }
        }
        Ok(())
    }
}

pub(super) fn parse(text: &str, f: &Filters) -> Result<Assembly, String> {
    let mut r = Reader::default();
    let lines: Vec<(usize, Fields)> = text
        .lines()
        .enumerate()
        .map(|(i, l)| (i + 1, l.trim_end().split('\t').collect::<Fields>()))
        .filter(|(_, p)| !p[0].is_empty() && !p[0].starts_with('#'))
        .collect();
    // segments first, then what joins them, then the paths over both: lines may come in any order
    for (n, p) in &lines {
        match p[0] {
            "S" => r.segment(p, *n, f)?,
            "H" | "L" | "J" | "P" | "C" | "W" | "E" | "G" | "O" | "F" | "U" => {}
            // other records of one capital letter are for other programs (hifiasm's `A`, say)
            t if t.len() == 1 && t.starts_with(|c: char| c.is_ascii_uppercase()) => {}
            _ => {
                return Err(format!(
                    "line {n} is not a line of FASTA, FASTQ or GFA: {}",
                    p[0].chars().take(40).collect::<String>()
                ))
            }
        }
    }
    for (n, p) in &lines {
        match p[0] {
            "L" => r.link(p, *n)?,
            "J" => r.jump(p, *n)?,
            "G" => r.gap(p, *n)?,
            "E" => r.edge(p, *n)?,
            _ => {}
        }
    }
    r.index();
    for (n, p) in &lines {
        match p[0] {
            "P" => r.path(p, *n)?,
            "O" => r.group(p, *n)?,
            _ => {}
        }
    }
    r.overlaps_still_true()?;
    let used = r.used;
    let mut a = r.a;
    a.jumps = a
        .jumps
        .into_iter()
        .enumerate()
        .filter(|(i, _)| !used.contains(i))
        .map(|(_, j)| j)
        .collect();
    Ok(a)
}
