//! Changing an assembly: the instructions of gfastats's list (its SAK), scaffolds from an AGP file, paths and overlaps found, terminal
//! gaps taken off and the order of the paths.

use super::stats::walk;
use super::{length, overlap_bases, Assembly, Item, Link, Path, Segment, MOST_GAP};
use std::collections::HashSet;

mod arrange;
pub use arrange::{
    discover_overlaps, discover_paths, from_agp, remove_terminal_gaps, sort, Order, MOST_OVERLAP,
};

/// The items of a path between two places (from 0, the end not included): segments and gaps are cut where a place falls inside them.
fn subpath(path: &Path, start: usize, end: usize) -> Vec<Item> {
    let mut out = Vec::new();
    for (item, at, skip) in walk(path) {
        // an overlap with the piece before is kept when that piece is
        let joined = skip > 0 && !out.is_empty() && start < at;
        match *item {
            Item::Seg { id, rev, from, to } => {
                let stop = at + (to - from - skip);
                if stop <= start || at >= end {
                    continue;
                }
                // an overlap longer than what is kept of the piece before is cut to that
                let shared = match out.last() {
                    Some(&Item::Seg { from, to, .. }) if joined => skip.min(to - from),
                    _ => 0,
                };
                let first = if joined {
                    skip - shared
                } else {
                    start.max(at) - at + skip
                };
                let last = end.min(stop) - at + skip;
                let (from, to) = if rev {
                    (to - last, to - first)
                } else {
                    (from + first, from + last)
                };
                if shared > 0 {
                    out.push(Item::Overlap(shared));
                }
                out.push(Item::Seg { id, rev, from, to });
            }
            Item::Gap { ref name, len } => {
                let (a, b) = (start.max(at), end.min(at + len));
                if a < b {
                    out.push(Item::Gap {
                        name: name.clone(),
                        len: b - a,
                    });
                }
            }
            Item::Overlap(_) => {}
        }
    }
    out
}

/// The same path read on the other strand.
fn reversed(items: &[Item]) -> Vec<Item> {
    items
        .iter()
        .rev()
        .map(|item| match *item {
            Item::Seg { id, rev, from, to } => Item::Seg {
                id,
                rev: !rev,
                from,
                to,
            },
            ref other => other.clone(),
        })
        .collect()
}

fn path_of(a: &Assembly, name: &str) -> Result<usize, String> {
    a.path_named(name)
        .ok_or_else(|| format!("no path is named '{name}'"))
}

fn segment_of(a: &Assembly, name: &str) -> Result<usize, String> {
    a.segment_named(name)
        .ok_or_else(|| format!("no segment is named '{name}'"))
}

fn free_name(a: &Assembly, name: &str, taken: &[usize]) -> Result<(), String> {
    match a.path_named(name) {
        Some(i) if !taken.contains(&i) => Err(format!("a path is already named '{name}'")),
        _ => Ok(()),
    }
}

fn number(s: &str) -> Result<usize, String> {
    s.parse().map_err(|_| format!("'{s}' is not a number"))
}

fn gap_length(s: &str) -> Result<usize, String> {
    length(s, MOST_GAP)
}

/// Takes segments out: with them go the links and jumps that touch them.
fn forget(a: &mut Assembly, gone: &HashSet<usize>) {
    for &id in gone {
        a.segments[id].gone = true;
    }
    a.links
        .retain(|l| !gone.contains(&l.from) && !gone.contains(&l.to));
    a.jumps
        .retain(|j| !gone.contains(&j.from) && !gone.contains(&j.to));
}

fn holds(p: &Path, seg: usize) -> bool {
    p.items
        .iter()
        .any(|i| matches!(*i, Item::Seg { id, .. } if id == seg))
}

/// `name+`, `name-` or `name(start:end)+` with places from 1, both included.
fn piece(a: &Assembly, text: &str) -> Result<(usize, bool, Vec<Item>), String> {
    let (head, rev) = match (text.strip_suffix('+'), text.strip_suffix('-')) {
        (Some(h), _) => (h, false),
        (_, Some(h)) => (h, true),
        _ => return Err(format!("'{text}' needs + or - after the path's name")),
    };
    let (name, range) = match head.strip_suffix(')').and_then(|h| h.rsplit_once('(')) {
        Some((name, range)) => {
            let (s, e) = range
                .split_once(':')
                .ok_or_else(|| format!("a range is (start:end), not ({range})"))?;
            (name, Some((number(s)?, number(e)?)))
        }
        None => (head, None),
    };
    let i = path_of(a, name)?;
    let path = &a.paths[i];
    let len = a.path_len(path);
    let items = match range {
        None => path.items.clone(),
        Some((s, e)) if s >= 1 && s <= e && e <= len => subpath(path, s - 1, e),
        Some((s, e)) => return Err(format!("'{name}' has no {s}:{e}: it is {len} long")),
    };
    // a path used whole is used up
    Ok((
        i,
        range.is_none(),
        if rev { reversed(&items) } else { items },
    ))
}

fn join(a: &mut Assembly, f: &[&str]) -> Result<(), String> {
    let [one, two, dist, gap, name] = f else {
        return Err("JOIN path1+ path2- distance gap-name new-name".into());
    };
    let ((i, whole_i, mut items), (j, whole_j, second)) = (piece(a, one)?, piece(a, two)?);
    items.push(Item::Gap {
        name: gap.to_string(),
        len: gap_length(dist)?,
    });
    items.extend(second);
    let used: Vec<usize> = [(i, whole_i), (j, whole_j)]
        .iter()
        .filter(|u| u.1)
        .map(|u| u.0)
        .collect();
    free_name(a, name, &used)?;
    let mut n = 0;
    a.paths.retain(|_| {
        n += 1;
        !used.contains(&(n - 1))
    });
    a.paths.push(Path {
        name: name.to_string(),
        comment: String::new(),
        items,
    });
    Ok(())
}

fn split(a: &mut Assembly, f: &[&str]) -> Result<(), String> {
    let [one, two, first, second] = f else {
        return Err("SPLIT contig1 contig2 new-name1 new-name2".into());
    };
    let (x, y) = (segment_of(a, one)?, segment_of(a, two)?);
    // where the two follow each other, with nothing but gaps between
    let found = a.paths.iter().enumerate().find_map(|(p, path)| {
        let mut last: Option<(usize, usize)> = None;
        for (i, item) in path.items.iter().enumerate() {
            if let Item::Seg { id, .. } = *item {
                if let Some((before, at)) = last {
                    if before == x && id == y {
                        return Some((p, at, i));
                    }
                }
                last = Some((id, i));
            }
        }
        None
    });
    let (p, i, j) = found.ok_or_else(|| format!("no path has '{two}' right after '{one}'"))?;
    free_name(a, first, &[p])?;
    free_name(a, second, &[p])?;
    if first == second {
        return Err("the two halves need two names".into());
    }
    let old = a.paths.remove(p);
    for (name, items) in [(first, &old.items[..=i]), (second, &old.items[j..])] {
        a.paths.push(Path {
            name: name.to_string(),
            comment: old.comment.clone(),
            items: items.to_vec(),
        });
    }
    Ok(())
}

/// The segment and the gaps beside it become one gap.
fn excise(a: &mut Assembly, f: &[&str]) -> Result<(), String> {
    let [name, dist, gap] = f else {
        return Err("EXCISE segment distance gap-name".into());
    };
    let (id, len) = (segment_of(a, name)?, gap_length(dist)?);
    let mut found = false;
    for path in &mut a.paths {
        let mut out: Vec<Item> = Vec::with_capacity(path.items.len());
        // what is before `floor` is not taken back: it is the gap made for the use of the segment before
        let (mut floor, mut taking) = (0, false);
        for item in path.items.drain(..) {
            match item {
                Item::Seg { id: s, .. } if s == id => {
                    while out.len() > floor && !matches!(out.last(), Some(Item::Seg { .. })) {
                        out.pop();
                    }
                    out.push(Item::Gap {
                        name: gap.to_string(),
                        len,
                    });
                    (floor, taking, found) = (out.len(), true, true);
                }
                Item::Seg { .. } => {
                    taking = false;
                    out.push(item);
                }
                _ if taking => {}
                _ => out.push(item),
            }
        }
        path.items = out;
    }
    found
        .then_some(())
        .ok_or_else(|| format!("no path holds segment '{name}'"))
}

/// Takes out of a path the segment items that `gone` picks, and with each the overlaps on both its sides.
fn take_out(items: &mut Vec<Item>, gone: impl Fn(&Item) -> bool) {
    let mut kept = Vec::with_capacity(items.len());
    let mut overlap = None;
    let mut after_one = false;
    for item in items.drain(..) {
        match item {
            Item::Overlap(_) => overlap = Some(item),
            Item::Seg { .. } if gone(&item) => (overlap, after_one) = (None, true),
            _ => {
                if !after_one {
                    kept.extend(overlap.take());
                }
                (overlap, after_one) = (None, false);
                kept.push(item);
            }
        }
    }
    *items = kept;
}

/// Applies a change of positions within one segment to every path item on it; items left with nothing go.
fn remap(a: &mut Assembly, seg: usize, f: impl Fn(usize, usize) -> (usize, usize)) {
    for path in &mut a.paths {
        for item in &mut path.items {
            if let Item::Seg { id, from, to, .. } = item {
                if *id == seg {
                    (*from, *to) = f(*from, *to);
                }
            }
        }
        // only of this segment: one that the file says nothing of is no bases long from the start
        take_out(
            &mut path.items,
            |i| matches!(*i, Item::Seg { id, from, to, .. } if id == seg && from == to),
        );
    }
}

/// How many of the bases `s..e` of a segment lie among the `n` at one end of the stretch `from..to`: its upper end when `upper`.
fn among(s: usize, e: usize, (from, to): (usize, usize), n: usize, upper: bool) -> usize {
    let n = n.min(to - from);
    let (a, b) = if upper {
        (to - n, to)
    } else {
        (from, from + n)
    };
    e.min(b).saturating_sub(s.max(a))
}

/// Makes the overlaps of the paths and of the links as much shorter as they lose bases when `s..e` of a segment goes. To be done
/// while everything still has its places from before.
fn shorten_overlaps(a: &mut Assembly, seg: usize, s: usize, e: usize) {
    for path in &mut a.paths {
        // a piece that goes whole, with overlaps on both sides that overlap each other: its neighbours share what both covered
        let mut k = 1;
        while k + 1 < path.items.len() {
            if let [Item::Overlap(x), Item::Seg { id, from, to, .. }, Item::Overlap(y)] =
                path.items[k - 1..=k + 1]
            {
                let long = to - from;
                if id == seg && s <= from && to <= e && x <= long && y <= long && x + y > long {
                    path.items
                        .splice(k - 1..=k + 1, [Item::Overlap(x + y - long)]);
                    // the new overlap is before the next piece now, which may go whole too
                    continue;
                }
            }
            k += 1;
        }
        let mut before: Option<(usize, bool, usize, usize)> = None;
        for k in 0..path.items.len() {
            match path.items[k] {
                Item::Seg { id, rev, from, to } => before = Some((id, rev, from, to)),
                Item::Gap { .. } => before = None,
                Item::Overlap(n) => {
                    let mut lost = 0;
                    // the last bases of the segment before, and the first of the one after, as the path reads them
                    if let Some((id, rev, from, to)) = before {
                        if id == seg {
                            lost += among(s, e, (from, to), n, !rev);
                        }
                    }
                    if let Some(&Item::Seg { id, rev, from, to }) = path.items.get(k + 1) {
                        if id == seg {
                            lost += among(s, e, (from, to), n, rev);
                        }
                    }
                    path.items[k] = Item::Overlap(n.saturating_sub(lost));
                }
            }
        }
        path.items.retain(|i| *i != Item::Overlap(0));
    }
    let len = a.segments[seg].len;
    for l in a.links.iter_mut().filter(|l| l.from == seg || l.to == seg) {
        let (first, second) = overlap_bases(&l.cigar);
        let mut lost = 0;
        if l.from == seg {
            lost = among(s, e, (0, len), first, !l.from_rev);
        }
        if l.to == seg {
            // both when the link goes from an end of the segment to that same end: the shared bases are then cut twice
            lost += among(s, e, (0, len), second, l.to_rev);
        }
        if lost > 0 {
            let n = second.saturating_sub(lost);
            l.cigar = format!("{n}M");
        }
    }
}

/// Whether `s..e` of a segment takes bases of a link whose overlap has insertions or deletions: how long it is on the two sides
/// afterwards cannot be told from the numbers. (A segment erased whole takes its links with it.)
fn cuts_a_gapped_overlap(a: &Assembly, seg: usize, s: usize, e: usize) -> bool {
    let len = a.segments[seg].len;
    e - s < len
        && a.links.iter().any(|l| {
            let (first, second) = overlap_bases(&l.cigar);
            l.cigar.contains(['I', 'D'])
                && ((l.from == seg && among(s, e, (0, len), first, !l.from_rev) > 0)
                    || (l.to == seg && among(s, e, (0, len), second, l.to_rev) > 0))
        })
}

/// Whether erasing `s..e` of a segment would cut into an overlap of a link or a path without reaching the end of the segment (or of the
/// piece) at which the overlap lies. What is left on the two sides would then no longer be the same bases.
fn cuts_into_an_overlap(a: &Assembly, seg: usize, s: usize, e: usize) -> bool {
    let inside = |(from, to): (usize, usize), n: usize, upper: bool| {
        among(s, e, (from, to), n, upper) > 0 && if upper { e < to } else { s > from }
    };
    let len = a.segments[seg].len;
    let of_a_link = a.links.iter().any(|l| {
        let (first, second) = overlap_bases(&l.cigar);
        (l.from == seg && inside((0, len), first, !l.from_rev))
            || (l.to == seg && inside((0, len), second, l.to_rev))
    });
    of_a_link
        || a.paths.iter().any(|p| {
            p.items.windows(3).any(|w| {
                let [Item::Seg {
                    id: x,
                    rev: x_rev,
                    from: x_from,
                    to: x_to,
                }, Item::Overlap(n), Item::Seg {
                    id: y,
                    rev: y_rev,
                    from: y_from,
                    to: y_to,
                }] = *w
                else {
                    return false;
                };
                (x == seg && inside((x_from, x_to), n, !x_rev))
                    || (y == seg && inside((y_from, y_to), n, y_rev))
            })
        })
}

/// `ERASE segment:start-end`: bases from 0, the end not included.
fn erase(a: &mut Assembly, f: &[&str]) -> Result<(), String> {
    let [what] = f else {
        return Err("ERASE segment:start-end".into());
    };
    let (name, range) = what
        .rsplit_once(':')
        .ok_or("ERASE segment:start-end".to_string())?;
    let (s, e) = range
        .split_once('-')
        .ok_or("ERASE segment:start-end".to_string())?;
    let (id, s, e) = (segment_of(a, name)?, number(s)?, number(e)?);
    let len = a.segments[id].len;
    if s >= e || e > len {
        return Err(format!("'{name}' has no {s}-{e}: it is {len} long"));
    }
    if cuts_into_an_overlap(a, id, s, e) {
        return Err(format!(
            "ERASE {what} would cut into the middle of an overlap of '{name}': an overlap can be cut from the end of the segment where it lies, or not at all"
        ));
    }
    if cuts_a_gapped_overlap(a, id, s, e) {
        return Err(format!(
            "ERASE {what} would cut into an overlap of '{name}' that has insertions or deletions: what would be left of it cannot be told"
        ));
    }
    let held: Vec<bool> = a.paths.iter().map(|p| holds(p, id)).collect();
    shorten_overlaps(a, id, s, e);
    let seg = &mut a.segments[id];
    if !seg.seq.is_empty() {
        seg.seq.drain(s..e);
    }
    if !seg.qual.is_empty() {
        seg.qual.drain(s..e);
    }
    seg.len -= e - s;
    let moved = move |x: usize| {
        if x >= e {
            x - (e - s)
        } else {
            x.min(s)
        }
    };
    remap(a, id, move |from, to| (moved(from), moved(to)));
    // a segment with nothing left is no segment
    if a.segments[id].len == 0 {
        forget(a, &HashSet::from([id]));
    }
    // and a path of which this left nothing but gaps is no path
    let mut held = held.into_iter();
    a.paths.retain(|p| {
        !held.next().unwrap_or(false) || p.items.iter().any(|i| matches!(i, Item::Seg { .. }))
    });
    Ok(())
}

/// The pieces of one use of a segment that a path has with only gaps between them change places, as the segment's two ends do. A piece
/// that does not go on where the one before stopped is another use of the segment.
fn turn_pieces(items: &mut [Item], seg: usize) {
    let mut at = 0;
    while at < items.len() {
        let mut before = match items[at] {
            Item::Seg { id, rev, from, to } if id == seg => (rev, from, to),
            _ => {
                at += 1;
                continue;
            }
        };
        let mut last = at;
        for (k, item) in items.iter().enumerate().skip(at + 1) {
            match *item {
                Item::Seg { id, rev, from, to }
                    if id == seg
                        && rev == before.0
                        && (if rev {
                            to <= before.1
                        } else {
                            from >= before.2
                        }) =>
                {
                    (last, before) = (k, (rev, from, to));
                }
                Item::Seg { .. } => break,
                _ => {}
            }
        }
        items[at..=last].reverse();
        at = last + 1;
    }
}

/// Takes away the overlaps a path has beside a segment: with its bases turned round they are not true.
fn no_overlaps_beside(items: &mut Vec<Item>, seg: usize) {
    let mut previous = None;
    let mut pending: Option<usize> = None;
    let mut untrue = Vec::new();
    for (k, item) in items.iter().enumerate() {
        match *item {
            Item::Overlap(_) => pending = Some(k),
            Item::Seg { id, .. } => {
                if let Some(o) = pending.take() {
                    if id == seg || previous == Some(seg) {
                        untrue.push(o);
                    }
                }
                previous = Some(id);
            }
            Item::Gap { .. } => pending = None,
        }
    }
    for &o in untrue.iter().rev() {
        items.remove(o);
    }
}

/// The bases of a segment the other way round, complemented too when asked.
fn flip(a: &mut Assembly, id: usize, complemented: bool) {
    let seg = &mut a.segments[id];
    if complemented {
        seg.seq = crate::seq::dna::revcom(&seg.seq);
    } else {
        seg.seq.reverse();
    }
    seg.qual.reverse();
    let len = seg.len;
    for path in &mut a.paths {
        no_overlaps_beside(&mut path.items, id);
        turn_pieces(&mut path.items, id);
    }
    // (a segment of no bases has nothing to move, and remapping would take it out of the paths)
    if len > 0 {
        remap(a, id, move |from, to| (len - to, len - from));
    }
    // a link or a jump at one end of the segment is now at its other end; without the complement, an overlap says nothing any more
    if complemented {
        for l in &mut a.links {
            l.from_rev ^= l.from == id;
            l.to_rev ^= l.to == id;
        }
    } else {
        a.links.retain(|l| l.from != id && l.to != id);
    }
    for j in &mut a.jumps {
        j.from_rev ^= j.from == id;
        j.to_rev ^= j.to == id;
    }
}

fn reverse(a: &mut Assembly, f: &[&str]) -> Result<(), String> {
    let [name] = f else {
        return Err("RVCP path-or-segment".into());
    };
    match a.path_named(name) {
        Some(p) => a.paths[p].items = reversed(&a.paths[p].items),
        None => flip(a, segment_of(a, name)?, true),
    }
    Ok(())
}

fn resize(a: &mut Assembly, f: &[&str]) -> Result<(), String> {
    let [name, size] = f else {
        return Err("RESIZE gap size".into());
    };
    let size = gap_length(size)?;
    let mut found = false;
    for item in a.paths.iter_mut().flat_map(|p| &mut p.items) {
        if let Item::Gap { name: n, len } = item {
            if n == name {
                (*len, found) = (size, true);
            }
        }
    }
    for j in a.jumps.iter_mut().filter(|j| j.name == *name) {
        (j.len, found) = (size, true);
    }
    found
        .then_some(())
        .ok_or_else(|| format!("no gap is named '{name}'"))
}

/// `MASK path start end [distance]`: that stretch of the path (from 0, the end not included) becomes a gap.
fn mask(a: &mut Assembly, f: &[&str]) -> Result<(), String> {
    let (name, s, e, dist) = match f {
        [name, s, e] => (name, number(s)?, number(e)?, None),
        [name, s, e, d] => (name, number(s)?, number(e)?, Some(gap_length(d)?)),
        _ => return Err("MASK path start end [distance]".into()),
    };
    let p = path_of(a, name)?;
    let total = a.path_len(&a.paths[p]);
    if s >= e || e > total {
        return Err(format!("'{name}' has no {s}-{e}: it is {total} long"));
    }
    let path = &a.paths[p];
    let mut items = subpath(path, 0, s);
    items.push(Item::Gap {
        name: format!("{name}.mask{s}"),
        len: dist.unwrap_or(e - s),
    });
    items.extend(subpath(path, e, total));
    let ids = |items: &[Item]| -> Vec<usize> {
        items
            .iter()
            .filter_map(|i| match *i {
                Item::Seg { id, .. } => Some(id),
                _ => None,
            })
            .collect()
    };
    let covered: HashSet<usize> = ids(&path.items).into_iter().collect();
    a.paths[p].items = items;
    // what the mask covers whole is gone: it does not come back as a sequence of its own
    let held: HashSet<usize> = a.paths.iter().flat_map(|p| ids(&p.items)).collect();
    forget(a, &covered.difference(&held).copied().collect());
    Ok(())
}

/// After a cut inside an overlap, the half beside it is shorter than the overlap: the rest of the shared bases are in the other half, so
/// the segment across the overlap gives them up and the overlap is as long as the half beside it.
fn fit_overlaps(items: &mut [Item], halves: [usize; 2]) {
    let half = |i: Option<&Item>| match i {
        Some(&Item::Seg { id, from, to, .. }) if halves.contains(&id) => Some(to - from),
        _ => None,
    };
    for k in 1..items.len().saturating_sub(1) {
        let Item::Overlap(n) = items[k] else { continue };
        // the half that is too short, with the other half on its far side
        let before = half(items.get(k - 1)).filter(|&l| l < n && k >= 2);
        let after = half(items.get(k + 1)).filter(|&l| l < n);
        let (short, across, at_start) = match (before, after) {
            (Some(short), _) if half(items.get(k.wrapping_sub(2))).is_some() => {
                (short, k + 1, true)
            }
            (_, Some(short)) if half(items.get(k + 2)).is_some() => (short, k - 1, false),
            _ => continue,
        };
        if let Item::Seg { rev, from, to, .. } = &mut items[across] {
            let cut = (n - short).min(*to - *from);
            // the start of a piece, as the path reads it, is its `to` when it is read backwards
            if at_start != *rev {
                *from += cut;
            } else {
                *to -= cut;
            }
        }
        items[k] = Item::Overlap(short);
    }
}

/// `CLEAVE segment position name1 name2 [edge]`: two segments where one was, joined by a link when `edge` is said.
fn cleave(a: &mut Assembly, f: &[&str]) -> Result<(), String> {
    let (name, at, first, second, edge) = match f {
        [n, at, x, y] => (n, number(at)?, x, y, false),
        [n, at, x, y, e] if e.eq_ignore_ascii_case("edge") => (n, number(at)?, x, y, true),
        _ => return Err("CLEAVE segment position name1 name2 [edge]".into()),
    };
    let id = segment_of(a, name)?;
    let len = a.segments[id].len;
    if at == 0 || at >= len {
        return Err(format!("'{name}' is {len} long: it cannot be cut at {at}"));
    }
    if first == second || [first, second].iter().any(|n| a.segment_named(n).is_some()) {
        return Err("the two halves need two new names".into());
    }
    // taken, not copied: the two halves hold the bases from here on
    let old = std::mem::take(&mut a.segments[id]);
    let part = |name: &str, from: usize, to: usize| Segment {
        name: name.to_string(),
        comment: old.comment.clone(),
        seq: old.seq.get(from..to).unwrap_or_default().to_vec(),
        len: to - from,
        qual: old.qual.get(from..to).unwrap_or_default().to_vec(),
        tags: Vec::new(),
        gone: false,
    };
    let left = a.add_segment(part(first, 0, at));
    let right = a.add_segment(part(second, at, old.len));
    for path in &mut a.paths {
        let mut items = Vec::with_capacity(path.items.len());
        for item in path.items.drain(..) {
            let Item::Seg {
                id: s,
                rev,
                from,
                to,
            } = item
            else {
                items.push(item);
                continue;
            };
            if s != id {
                items.push(item);
                continue;
            }
            let mut parts = Vec::new();
            if from < at {
                parts.push((left, from, to.min(at)));
            }
            if to > at {
                parts.push((right, from.max(at) - at, to - at));
            }
            if rev {
                parts.reverse();
            }
            for (id, from, to) in parts {
                items.push(Item::Seg { id, rev, from, to });
            }
        }
        fit_overlaps(&mut items, [left, right]);
        path.items = items;
    }
    // the 5' end of the old one is the first half's, the 3' end the second's
    let moved = |seg: usize, three: bool| {
        if seg != id {
            seg
        } else if three {
            right
        } else {
            left
        }
    };
    for l in &mut a.links {
        (l.from, l.to) = (moved(l.from, !l.from_rev), moved(l.to, l.to_rev));
    }
    for j in &mut a.jumps {
        (j.from, j.to) = (moved(j.from, !j.from_rev), moved(j.to, j.to_rev));
    }
    // a link whose overlap is longer than the half at its end says nothing true any more: it goes
    a.links.retain(|l| {
        let (first, second) = overlap_bases(&l.cigar);
        let fits = |s: usize, n: usize| (s != left && s != right) || n <= a.segments[s].len;
        fits(l.from, first) && fits(l.to, second)
    });
    if edge {
        a.links.push(Link {
            from: left,
            to: right,
            cigar: "0M".into(),
            ..Link::default()
        });
    }
    a.segments[id].gone = true;
    Ok(())
}

fn instruction(a: &mut Assembly, line: &str) -> Result<(), String> {
    let words: Vec<&str> = if line.contains('\t') {
        line.split('\t').filter(|w| !w.is_empty()).collect()
    } else {
        line.split_whitespace().collect()
    };
    let Some((action, f)) = words.split_first() else {
        return Ok(());
    };
    match action.to_ascii_uppercase().as_str() {
        "JOIN" => join(a, f),
        "SPLIT" => split(a, f),
        "EXCISE" => excise(a, f),
        "REMOVE" => {
            let [name] = f else {
                return Err("REMOVE segment".into());
            };
            let id = segment_of(a, name)?;
            a.paths.retain(|p| !holds(p, id));
            forget(a, &HashSet::from([id]));
            Ok(())
        }
        "EXCLUDE" => {
            let [name] = f else {
                return Err("EXCLUDE path".into());
            };
            let path = a.paths.remove(path_of(a, name)?);
            // its segments go with it, unless another path holds them
            let gone = path
                .items
                .iter()
                .filter_map(|i| match *i {
                    Item::Seg { id, .. } if !a.paths.iter().any(|p| holds(p, id)) => Some(id),
                    _ => None,
                })
                .collect();
            forget(a, &gone);
            Ok(())
        }
        "ERASE" => erase(a, f),
        "RVCP" => reverse(a, f),
        "INVERT" => {
            let [name] = f else {
                return Err("INVERT segment".into());
            };
            flip(a, segment_of(a, name)?, false);
            Ok(())
        }
        "RESIZE" => resize(a, f),
        "MASK" => mask(a, f),
        "CLEAVE" => cleave(a, f),
        "RENAME" => {
            let [name, new] = f else {
                return Err("RENAME path new-name".into());
            };
            let p = path_of(a, name)?;
            free_name(a, new, &[p])?;
            a.paths[p].name = new.to_string();
            Ok(())
        }
        "COMMENT" => {
            let Some((name, text)) = f.split_first() else {
                return Err("COMMENT path text".into());
            };
            let p = path_of(a, name)?;
            a.paths[p].comment = text.join(" ");
            Ok(())
        }
        other => Err(format!("'{other}' is not an instruction")),
    }
}

/// Does the instructions of a list, one to a line, in order. `#` starts a line that is passed over.
pub fn instructions(a: &mut Assembly, text: &str) -> Result<(), String> {
    for (i, line) in text.lines().enumerate() {
        if !line.trim_start().starts_with('#') {
            instruction(a, line.trim_end()).map_err(|e| format!("instruction {}: {e}", i + 1))?;
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests;
