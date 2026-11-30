use super::*;
use crate::seq::dna::revcom;
use crate::seq::minimap::sim::genome;

/// Reads cut from `g` at the places given, those marked turned round, and the graph of each joined to the next as they lie (with
/// `circle`, the last to the first).
fn tiled(g: &[u8], places: &[(usize, usize, bool)], circle: bool) -> (Vec<Read>, Graph) {
    let at = |from: usize, len: usize| -> Vec<u8> {
        (from..from + len).map(|i| g[i % g.len()]).collect()
    };
    let reads: Vec<Read> = places
        .iter()
        .enumerate()
        .map(|(i, &(from, len, turned))| {
            let s = at(from, len);
            Read {
                name: format!("r{i}"),
                seq: if turned { revcom(&s) } else { s },
                qual: Vec::new(),
            }
        })
        .collect();
    let mut graph = Graph::new(reads.len());
    let n = places.len();
    let last = if circle { n } else { n - 1 };
    for i in 0..last {
        let (a, b) = (places[i], places[(i + 1) % n]);
        let ext = (b.0 + g.len() - a.0) % g.len();
        // two places that share nothing, or one inside the other, have no edge
        let Some(overlap) = a.1.checked_sub(ext).filter(|&o| o <= b.1) else {
            continue;
        };
        let v = 2 * i + usize::from(a.2);
        let w = 2 * ((i + 1) % n) + usize::from(b.2);
        graph.add(v, w, ext, overlap);
        // seen from the other end: how far the first begins into the second, both turned round
        graph.add(w ^ 1, v ^ 1, b.1 - overlap, overlap);
    }
    (reads, graph)
}

fn either_strand(whole: &[u8], part: &[u8]) -> bool {
    let holds = |s: &[u8]| whole.windows(s.len()).any(|w| w == s);
    holds(part) || holds(&revcom(part))
}

#[test]
fn a_line_of_reads_on_either_strand_is_one_contig_with_the_bases_they_came_from() {
    let g = genome(1000, 8);
    let places = [
        (0, 400, false),
        (250, 400, true),
        (500, 300, false),
        (650, 350, true),
    ];
    let (reads, graph) = tiled(&g, &places, false);
    let found = contigs(&graph, &reads, &[None; 4]);
    assert_eq!(found.len(), 1);
    let c = &found[0];
    assert_eq!((c.circular, c.reads, c.seq.len()), (false, 4, 1000));
    assert!(c.seq == g || c.seq == revcom(&g));
}

#[test]
fn a_ring_of_reads_is_one_circle_with_each_base_once() {
    let g = genome(900, 9);
    let places = [(0, 400, false), (300, 400, false), (600, 400, true)];
    let (reads, graph) = tiled(&g, &places, true);
    let found = contigs(&graph, &reads, &[None; 3]);
    assert_eq!(found.len(), 1, "{found:?}");
    let c = &found[0];
    assert_eq!((c.circular, c.reads, c.seq.len()), (true, 3, 900));
    let twice = [g.clone(), g.clone()].concat();
    assert!(either_strand(&twice, &c.seq));
}

#[test]
fn a_contig_ends_where_the_ways_part_or_meet() {
    // 0 1 2 in a line, and from 2 two ways: to 3 and to 4
    let g = genome(2000, 10);
    let places = [
        (0, 400, false),
        (200, 400, false),
        (400, 400, false),
        (600, 400, false),
    ];
    let (mut reads, mut graph) = tiled(&g, &places, false);
    reads.push(Read {
        name: "other".into(),
        seq: genome(400, 11),
        qual: Vec::new(),
    });
    let mut wider = Graph::new(5);
    for v in 0..8 {
        for e in graph.out(v).to_vec() {
            wider.add(v, e.to, e.ext, e.overlap);
        }
    }
    wider.add(4, 8, 250, 150);
    wider.add(9, 5, 250, 150);
    graph = wider;
    let found = contigs(&graph, &reads, &[None; 5]);
    let mut sizes: Vec<(usize, usize)> = found.iter().map(|c| (c.reads, c.seq.len())).collect();
    sizes.sort_unstable();
    assert_eq!(sizes, [(1, 400), (1, 400), (3, 800)]);
}

#[test]
fn reads_that_lie_inside_a_member_count_for_its_contig_and_have_none_of_their_own() {
    let g = genome(1000, 12);
    let places = [
        (0, 600, false),
        (400, 600, false),
        (100, 200, false),
        (120, 100, false),
    ];
    let (reads, _) = tiled(&g, &places, false);
    let mut graph = Graph::new(4);
    graph.add(0, 2, 400, 200);
    graph.add(3, 1, 400, 200);
    // 2 lies in 0, and 3 lies in 2
    let found = contigs(&graph, &reads, &[None, None, Some(0), Some(2)]);
    assert_eq!(found.len(), 1);
    assert_eq!((found[0].reads, found[0].seq.len()), (4, 1000));
}

#[test]
fn contigs_come_longest_first() {
    let g = genome(3000, 13);
    let places = [(0, 100, false), (200, 700, false), (1000, 300, true)];
    let (reads, _) = tiled(&g, &places, false);
    let found = contigs(&Graph::new(3), &reads, &[None; 3]);
    let lengths: Vec<usize> = found.iter().map(|c| c.seq.len()).collect();
    assert_eq!(lengths, [700, 300, 100]);
}

#[test]
fn a_contig_neither_begins_in_the_middle_of_a_line_nor_runs_on_into_a_meeting() {
    // 3 goes on to 2 and to 4; 2 0 1 in a line; 1 and 5 meet in 6. The line is numbered so that its middle comes first.
    let reads: Vec<Read> = (0..7)
        .map(|i| Read {
            name: format!("r{i}"),
            seq: genome(400, 80 + i),
            qual: Vec::new(),
        })
        .collect();
    let mut graph = Graph::new(7);
    for (a, b) in [(3, 2), (3, 4), (2, 0), (0, 1), (1, 6), (5, 6)] {
        graph.add(2 * a, 2 * b, 100, 300);
        graph.add(2 * b + 1, 2 * a + 1, 100, 300);
    }
    let found = contigs(&graph, &reads, &[None; 7]);
    let mut sizes: Vec<usize> = found.iter().map(|c| c.reads).collect();
    sizes.sort_unstable();
    assert_eq!(sizes, [1, 1, 1, 1, 3]);
}
