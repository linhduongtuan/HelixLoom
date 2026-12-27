//! Junctions: two pieces that follow each other on a read join two breakends. The breakends of all reads are clustered, and the
//! junctions between two clusters are one event.

use super::input::Piece;
use super::{mean_deviation, median, quantile, Entry, Event, Options, Place, Side, PASS};
use std::collections::{BTreeMap, BTreeSet};

/// One end of a junction.
#[derive(Clone, Copy, Debug)]
struct Break {
    contig: u32,
    dir: i8,
    /// Where it is clustered, and where it is.
    at: u32,
    pos: u32,
    piece: usize,
}

#[derive(Clone, Copy, Debug)]
struct Junction {
    /// By contig, place and direction.
    ends: [Break; 2],
    /// Bases of the read between the two pieces (less than 0 when they overlap).
    between: i64,
}

/// The breakends of all reads that lie together.
#[derive(Debug)]
struct Cluster {
    place: Place,
    spread: u32,
    qual: u32,
    side: Side,
}

/// The end of a piece where the read leaves it, or where the read enters it.
fn end_of(pieces: &[Piece], i: usize, leaving: bool) -> Break {
    let p = &pieces[i];
    let right = leaving != p.reverse;
    let (at, pos, dir) = match right {
        true => (p.reach, p.end, 1),
        false => (p.start, p.start, -1),
    };
    Break {
        contig: p.contig,
        dir,
        at,
        pos,
        piece: i,
    }
}

/// A junction for each two pieces that follow each other on a read with less than `--max-unmapped-seq` between them. A piece that is
/// not believed is stepped over unless it is as long as that.
fn junctions(pieces: &[Piece], o: &Options) -> Vec<Junction> {
    let mut out = Vec::new();
    let mut first = 0;
    for read in pieces.chunk_by(|a, b| (a.sample, a.read) == (b.sample, b.read)) {
        let long = |p: &Piece| p.pass || p.to - p.from >= o.max_unmapped_seq;
        let kept: Vec<usize> = (first..first + read.len())
            .filter(|&i| long(&pieces[i]))
            .collect();
        first += read.len();
        for pair in kept.windows(2) {
            let between = i64::from(pieces[pair[1]].from) - i64::from(pieces[pair[0]].to);
            if between >= i64::from(o.max_unmapped_seq) {
                continue;
            }
            let mut ends = [
                end_of(pieces, pair[0], true),
                end_of(pieces, pair[1], false),
            ];
            ends.sort_by_key(|e| (e.contig, e.at, e.dir));
            out.push(Junction { ends, between });
        }
    }
    out
}

/// Single linkage of the breakends of one contig and direction. A cluster is kept when it has two ends, one of a believed piece, and
/// lies `--min-reference-flank` from both ends of its contig. The second answer is the cluster of each end of each junction.
fn cluster(
    junctions: &[Junction],
    pieces: &[Piece],
    targets: &[(String, usize)],
    o: &Options,
) -> (Vec<Cluster>, Vec<[Option<usize>; 2]>) {
    let mut ends: Vec<(u32, i8, u32, usize, usize)> = Vec::new();
    for (j, junction) in junctions.iter().enumerate() {
        let each = junction.ends.iter().enumerate();
        ends.extend(each.map(|(side, e)| (e.contig, e.dir, e.at, j, side)));
    }
    ends.sort_unstable();
    let mut clusters = Vec::new();
    let mut of = vec![[None; 2]; junctions.len()];
    let near = |a: &(u32, i8, u32, usize, usize), b: &(u32, i8, u32, usize, usize)| {
        (a.0, a.1) == (b.0, b.1) && b.2 - a.2 <= o.bp_cluster_size
    };
    for members in ends.chunk_by(near) {
        let (mut places, mut quals, mut partners) = (Vec::new(), Vec::new(), BTreeSet::new());
        for &(.., j, side) in members {
            let end = junctions[j].ends[side];
            let piece = &pieces[end.piece];
            if piece.pass {
                places.push(end.pos);
                quals.push(u32::from(piece.mapq));
                partners.insert(junctions[j].ends[1 - side].contig);
            }
        }
        if members.len() < 2 || places.is_empty() {
            continue;
        }
        let pos = median(&mut places);
        let (contig, dir) = (members[0].0, members[0].1);
        let length = targets[contig as usize].1 as u64;
        if pos < o.flank || u64::from(pos) + u64::from(o.flank) > length {
            continue;
        }
        for &(.., j, side) in members {
            of[j][side] = Some(clusters.len());
        }
        clusters.push(Cluster {
            place: Place { contig, pos, dir },
            // `median` has sorted them
            spread: places[places.len() - 1] - places[0],
            qual: median(&mut quals),
            side: Side {
                ends: members.len(),
                pass: places.len(),
                partners: partners.len(),
                length: 0.0,
            },
        });
    }
    (clusters, of)
}

/// The junctions between each two clusters (with whether the junction's ends are the other way round), without the clusters whose
/// reads mostly have no partner or too many, and without pairs closer than the shortest variant.
fn pairs(
    clusters: &[Cluster],
    of: &[[Option<usize>; 2]],
    o: &Options,
) -> BTreeMap<(usize, usize), Vec<(usize, bool)>> {
    let mut pairs: BTreeMap<(usize, usize), Vec<(usize, bool)>> = BTreeMap::new();
    let mut alone = vec![0usize; clusters.len()];
    for (j, ends) in of.iter().enumerate() {
        match *ends {
            [Some(a), Some(b)] => {
                let flip = clusters[b].place < clusters[a].place;
                let key = if flip { (b, a) } else { (a, b) };
                pairs.entry(key).or_default().push((j, flip));
            }
            [Some(a), None] | [None, Some(a)] => alone[a] += 1,
            [None, None] => {}
        }
    }
    let mut paired = vec![0usize; clusters.len()];
    let mut partners = vec![0usize; clusters.len()];
    for (&(a, b), list) in &pairs {
        for c in [a, b] {
            paired[c] += list.len();
            partners[c] += 1;
        }
    }
    let single: Vec<bool> = (0..clusters.len())
        .map(|c| {
            let most = (paired[c] + alone[c]) as f64 * 0.67;
            paired[c] == 0 || (alone[c] > 0 && (alone[c] as f64 > most || partners[c] > 7))
        })
        .collect();
    pairs.retain(|&(a, b), _| {
        let (x, y) = (clusters[a].place, clusters[b].place);
        let close = x.contig == y.contig && x.pos.abs_diff(y.pos) < o.min_sv_size;
        !single[a] && !single[b] && !close
    });
    pairs
}

/// What the junctions between two clusters say, with the first end of each at the first cluster.
#[derive(Default)]
struct Evidence {
    places: [Vec<u32>; 2],
    lengths: [Vec<u32>; 2],
    entries: BTreeMap<(u16, u8, u8), BTreeSet<u64>>,
    passing: BTreeSet<(u16, u8, u8, u64)>,
    between: Vec<u32>,
    dup: bool,
    in_record: bool,
}

fn evidence(list: &[(usize, bool)], junctions: &[Junction], pieces: &[Piece]) -> Evidence {
    let mut seen = Evidence::default();
    for (n, &(j, flip)) in list.iter().enumerate() {
        let mut ends = junctions[j].ends;
        if flip {
            ends.swap(0, 1);
        }
        let [a, b] = ends.map(|e| pieces[e.piece]);
        for (i, p) in [a, b].iter().enumerate() {
            seen.places[i].push(ends[i].pos);
            seen.lengths[i].push(p.to - p.from);
        }
        let entry = seen.entries.entry((a.sample, a.hp, b.hp)).or_default();
        entry.insert(a.read);
        if a.pass && b.pass {
            seen.passing.insert((a.sample, a.hp, b.hp, a.read));
            seen.between
                .extend(u32::try_from(junctions[j].between.max(0)));
        }
        seen.dup |= b.end <= a.end && a.start <= b.end;
        seen.in_record |= n < 10 && a.record == b.record;
    }
    seen
}

/// The event of the junctions between two clusters; `None` when no read has both pieces believed.
fn event(
    sides: [&Cluster; 2],
    list: &[(usize, bool)],
    junctions: &[Junction],
    pieces: &[Piece],
    o: &Options,
) -> Option<Event> {
    let mut seen = evidence(list, junctions, pieces);
    let mut of_sample: BTreeMap<u16, usize> = BTreeMap::new();
    for &(sample, ..) in &seen.passing {
        *of_sample.entry(sample).or_default() += 1;
    }
    let most = of_sample.values().copied().max()?;
    let mut ends = sides.map(|c| c.place);
    for (end, places) in ends.iter_mut().zip(&mut seen.places) {
        end.pos = median(places);
    }
    let [a, b] = ends;
    let mut side = sides.map(|c| c.side);
    for (side, lengths) in side.iter_mut().zip(&mut seen.lengths) {
        side.length = quantile(lengths, 0.9);
    }
    let (_, deviation) = mean_deviation(&seen.between);
    let gap = median(&mut seen.between);
    Some(Event {
        ends,
        entries: seen
            .entries
            .into_iter()
            .map(|((sample, first, second), reads)| Entry {
                sample,
                hp: [first, second],
                reads,
                merged: false,
            })
            .collect(),
        filter: if most < 2 { "FAIL" } else { PASS },
        imprecise: sides.iter().any(|c| c.spread >= 50),
        spread: sides.map(|c| c.spread),
        qual: f64::from(sides[0].qual + sides[1].qual) / 2.0,
        side,
        dup: seen.dup && a.contig == b.contig && (a.dir, b.dir) == (-1, 1),
        in_record: seen.in_record,
        between: (gap >= o.cut() && deviation < 25.0).then_some(gap),
        ..Event::default()
    })
}

/// Deletions of up to 20 kb that overlap and are of nearly one length, which is how a deletion in a repeat is aligned, are one.
fn merge_deletions(events: &mut [Event]) {
    let mut order: Vec<usize> = (0..events.len())
        .filter(|&i| {
            let [a, b] = events[i].ends;
            a.contig == b.contig && (a.dir, b.dir) == (1, -1) && events[i].length() <= 20_000
        })
        .collect();
    order.sort_by_key(|&i| events[i].ends);
    let mut chain: Vec<usize> = Vec::new();
    for &i in &order {
        if let Some(&last) = chain.last() {
            let (l, n) = (&events[last], &events[i]);
            let follows = l.ends[0].contig == n.ends[0].contig
                && n.ends[0].pos < l.ends[1].pos
                && l.ends[1].pos < n.ends[1].pos
                && l.length().abs_diff(n.length()) < 50;
            if !follows {
                fold(events, &chain);
                chain.clear();
            }
        }
        chain.push(i);
    }
    fold(events, &chain);
}

/// Moves the reads of a chain of deletions into its first.
fn fold(events: &mut [Event], chain: &[usize]) {
    let Some((&first, rest)) = chain.split_first() else {
        return;
    };
    for &i in rest {
        for entry in events[i].entries.clone() {
            events[first].add(&entry);
        }
        if events[i].filter == PASS {
            events[first].filter = PASS;
        }
        events[i].filter = "FAIL_IMPREC_DEL";
        events[first].imprecise = true;
    }
}

/// The events of the split reads.
pub(super) fn find(pieces: &[Piece], targets: &[(String, usize)], o: &Options) -> Vec<Event> {
    let junctions = junctions(pieces, o);
    let (clusters, of) = cluster(&junctions, pieces, targets, o);
    let mut events: Vec<Event> = pairs(&clusters, &of, o)
        .iter()
        .filter_map(|(&(a, b), list)| {
            event([&clusters[a], &clusters[b]], list, &junctions, pieces, o)
        })
        .collect();
    merge_deletions(&mut events);
    events
}
