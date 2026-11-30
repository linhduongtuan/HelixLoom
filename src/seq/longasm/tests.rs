use super::*;
use crate::seq::dna::revcom;
use crate::seq::minimap::sim::{genome, noisy, Rng};
use crate::seq::minimap::{map_read, Index, Options};

/// Reads of `length` bases and up to half as much again from `g`, `cover` times it, on either strand, from a circle or from a line,
/// each base wrong, followed by an extra one or lost with the chance `error`.
fn simulated(
    g: &[u8],
    circle: bool,
    cover: usize,
    length: usize,
    error: f64,
    seed: u32,
) -> Vec<Read> {
    let mut r = Rng::new(seed);
    let n = g.len() * cover / (length * 5 / 4);
    (0..n)
        .map(|i| {
            let len = length + r.below(length / 2);
            let seq: Vec<u8> = if circle {
                let start = r.below(g.len());
                (start..start + len).map(|k| g[k % g.len()]).collect()
            } else {
                // starts before the line and ends after it, so that its ends are covered
                let start = r.below(g.len() + len / 2).saturating_sub(len / 2);
                let start = start.min(g.len() - len / 2);
                g[start..(start + len).min(g.len())].to_vec()
            };
            let seq = noisy(&seq, error, error, error, &mut r);
            let seq = if i % 2 == 0 { seq } else { revcom(&seq) };
            Read {
                name: format!("s{i}"),
                qual: Vec::new(),
                seq,
            }
        })
        .collect()
}

/// Is `part` a stretch of `whole`, on either strand?
fn stretch_of(whole: &[u8], part: &[u8]) -> bool {
    let holds = |s: &[u8]| whole.windows(s.len()).any(|w| w == s);
    part.len() <= whole.len() && (holds(part) || holds(&revcom(part)))
}

/// The share of columns that match when `contig` is mapped to `truth`, and the bases of the contig that the mappings cover.
fn identity(truth: &[u8], contig: &[u8]) -> (f64, usize) {
    let o = Options {
        cigar: true,
        ..Options::default()
    };
    let index = Index::build(vec![("t".to_string(), truth.to_vec())], &o).unwrap();
    let (mut matches, mut block, mut covered) = (0, 0, 0);
    for h in map_read(&index, contig, &o, &|_| false) {
        if h.primary {
            let b = h.base.unwrap();
            matches += b.matches;
            block += b.block;
            covered += h.qend - h.qstart;
        }
    }
    (matches as f64 / block.max(1) as f64, covered)
}

#[test]
fn error_free_reads_of_a_circle_give_one_circle_that_is_the_genome() {
    let g = genome(30_000, 41);
    let reads = simulated(&g, true, 20, 3000, 0.0, 1);
    let found = assemble(&reads, &[], &Params::default()).unwrap();
    assert_eq!(found.contigs.len(), 1, "{:?}", found.stats);
    let c = &found.contigs[0];
    assert!(c.circular, "{:?}", found.stats);
    assert_eq!(c.seq.len(), 30_000);
    assert!(stretch_of(&[&g[..], &g[..]].concat(), &c.seq));
    let s = &found.stats;
    assert_eq!(s.reads, reads.len());
    assert!(s.contained > 0 && s.used == reads.len());
}

#[test]
fn error_free_reads_of_a_line_give_one_stretch_of_it_that_is_nearly_all() {
    let g = genome(30_000, 42);
    let reads = simulated(&g, false, 25, 3000, 0.0, 2);
    let found = assemble(&reads, &[], &Params::default()).unwrap();
    assert_eq!(found.contigs.len(), 1, "{:?}", found.stats);
    let c = &found.contigs[0];
    assert!(!c.circular);
    assert!(c.seq.len() > 29_000, "{}", c.seq.len());
    assert!(stretch_of(&g, &c.seq));
}

#[test]
fn reads_with_a_few_errors_give_a_circle_nearly_as_good_as_they_are() {
    let g = genome(30_000, 43);
    let reads = simulated(&g, true, 30, 3000, 0.003, 3);
    let found = assemble(&reads, &[], &Params::default()).unwrap();
    assert_eq!(found.contigs.len(), 1, "{:?}", found.stats);
    let c = &found.contigs[0];
    assert!(c.circular);
    assert!(c.seq.len().abs_diff(30_000) < 200, "{}", c.seq.len());
    let (same, covered) = identity(&[&g[..], &g[..]].concat(), &c.seq);
    assert!(same > 0.98 && covered > 29_000, "{same} {covered}");
}

#[test]
fn a_read_made_of_two_distant_parts_is_cut_and_does_not_join_them() {
    let g = genome(30_000, 44);
    let mut reads = simulated(&g, false, 25, 3000, 0.0, 4);
    let chimera = [&g[2000..4000], &g[20_000..23_000]].concat();
    reads.push(Read {
        name: "chimera".into(),
        seq: chimera,
        qual: Vec::new(),
    });
    let found = assemble(&reads, &[], &Params::default()).unwrap();
    assert_eq!(found.contigs.len(), 1, "{:?}", found.stats);
    assert!(stretch_of(&g, &found.contigs[0].seq));
    assert!(found.stats.trimmed > 0);
}

#[test]
fn two_molecules_give_two_contigs() {
    let (a, b) = (genome(20_000, 45), genome(12_000, 46));
    let mut reads = simulated(&a, true, 20, 2500, 0.0, 5);
    reads.extend(simulated(&b, true, 20, 2500, 0.0, 6));
    let found = assemble(&reads, &[], &Params::default()).unwrap();
    let lengths: Vec<(usize, bool)> = found
        .contigs
        .iter()
        .map(|c| (c.seq.len(), c.circular))
        .collect();
    assert_eq!(
        lengths,
        [(20_000, true), (12_000, true)],
        "{:?}",
        found.stats
    );
}

#[test]
fn a_repeat_longer_than_the_reads_breaks_the_assembly_and_joins_nothing_wrongly() {
    // the same 6,000 bases twice, between stretches of their own
    let (u, repeat) = (genome(30_000, 47), genome(6000, 48));
    let g = [&u[..8000], &repeat, &u[8000..20_000], &repeat, &u[20_000..]].concat();
    let reads = simulated(&g, false, 25, 2000, 0.0, 7);
    let found = assemble(&reads, &[], &Params::default()).unwrap();
    assert!(found.contigs.len() > 1, "{:?}", found.stats);
    for c in &found.contigs {
        // a contig that ends where the repeat does may carry a little of the wrong side, less than may hang over
        let overhang = Params::default().max_overhang;
        let inner = &c.seq[overhang..c.seq.len() - overhang];
        assert!(
            stretch_of(&g, inner),
            "a contig of {} is not of the genome",
            c.seq.len()
        );
    }
    assert!(found.contigs.iter().all(|c| c.seq.len() < 20_000));
}

#[test]
fn raw_reads_join_contigs_across_a_stretch_that_no_corrected_read_covers() {
    let g = genome(30_000, 49);
    // corrected reads of 0..14,000 and of 15,000..30,000 only
    let mut corrected = simulated(&g[..14_000], false, 20, 2500, 0.0, 8);
    corrected.extend(simulated(&g[15_000..], false, 20, 2500, 0.0, 9));
    let without = assemble(&corrected, &[], &Params::default()).unwrap();
    assert_eq!(without.contigs.len(), 2, "{:?}", without.stats);
    let raw = simulated(&g, false, 15, 4000, 0.03, 10);
    let joined = assemble(&corrected, &raw, &Params::default()).unwrap();
    assert_eq!(joined.contigs.len(), 1, "{:?}", joined.stats);
    assert_eq!(joined.stats.bridged, 1);
    let (same, covered) = identity(&g, &joined.contigs[0].seq);
    assert!(same > 0.99 && covered > 29_000, "{same} {covered}");
}

#[test]
fn contigs_of_too_few_reads_are_not_written() {
    let g = genome(30_000, 50);
    let mut reads = simulated(&g, true, 20, 3000, 0.0, 11);
    // two reads of something else that overlap each other
    let other = genome(4000, 51);
    reads.push(Read {
        name: "x".into(),
        seq: other[..3000].to_vec(),
        qual: Vec::new(),
    });
    reads.push(Read {
        name: "y".into(),
        seq: other[1000..].to_vec(),
        qual: Vec::new(),
    });
    let found = assemble(&reads, &[], &Params::default()).unwrap();
    assert_eq!(found.contigs.len(), 1);
    let all = assemble(
        &reads,
        &[],
        &Params {
            min_reads: 1,
            ..Params::default()
        },
    )
    .unwrap();
    assert!(all.contigs.len() >= 2, "{}", all.contigs.len());
}

#[test]
fn with_the_size_of_the_genome_only_the_longest_reads_are_used() {
    let g = genome(10_000, 52);
    let reads = simulated(&g, true, 40, 2000, 0.0, 12);
    let total: usize = reads.iter().map(|r| r.seq.len()).sum();
    assert!(total > 300_000);
    let p = Params {
        genome_size: Some(10_000),
        coverage: 15,
        ..Params::default()
    };
    let chosen = longest(&reads, &p);
    let bases: usize = chosen.iter().map(|r| r.seq.len()).sum();
    assert!((150_000..153_000).contains(&bases), "{bases}");
    let shortest = chosen.iter().map(|r| r.seq.len()).min().unwrap();
    let left = reads.iter().filter(|r| !chosen.contains(r));
    assert!(left.map(|r| r.seq.len()).max().unwrap() <= shortest);
    let found = assemble(&reads, &[], &p).unwrap();
    assert_eq!(found.stats.used, chosen.len());
    assert!(found.stats.used < found.stats.reads);
    // without the size, all of them
    assert_eq!(longest(&reads, &Params::default()).len(), reads.len());
}

#[test]
fn no_reads_and_reads_that_share_nothing_are_told_apart() {
    assert!(assemble(&[], &[], &Params::default())
        .unwrap_err()
        .contains("no reads"));
    let lonely = [
        Read {
            name: "a".into(),
            seq: genome(2000, 53),
            qual: Vec::new(),
        },
        Read {
            name: "b".into(),
            seq: genome(2000, 54),
            qual: Vec::new(),
        },
    ];
    let found = assemble(&lonely, &[], &Params::default()).unwrap();
    assert!(found.contigs.is_empty());
    assert_eq!(found.stats.uncovered, 2);
}

#[test]
fn a_size_is_read_with_its_letter() {
    assert_eq!(parse_size("5000"), Some(5000));
    assert_eq!(parse_size("60k"), Some(60_000));
    assert_eq!(parse_size("1.5M"), Some(1_500_000));
    assert_eq!(parse_size("2g"), Some(2_000_000_000));
    for bad in ["", "k", "-5", "0", "5x", "5kk", "nan"] {
        assert_eq!(parse_size(bad), None, "{bad}");
    }
}

#[test]
fn reads_covered_more_than_allowed_are_left_out_and_counted() {
    let g = genome(10_000, 55);
    let reads = simulated(&g, true, 20, 2000, 0.0, 13);
    let p = Params {
        max_coverage: Some(5),
        ..Params::default()
    };
    let found = assemble(&reads, &[], &p).unwrap();
    assert!(found.stats.filtered > reads.len() / 2, "{:?}", found.stats);
}

#[test]
fn contigs_come_longest_first_after_joining_too() {
    // one molecule of 15,000 bases, and another of 21,000 that the corrected reads hold in two halves
    let (a, b) = (genome(15_000, 56), genome(21_000, 57));
    let mut corrected = simulated(&a, false, 20, 2500, 0.0, 14);
    corrected.extend(simulated(&b[..10_000], false, 20, 2500, 0.0, 15));
    corrected.extend(simulated(&b[11_000..], false, 20, 2500, 0.0, 16));
    let raw = simulated(&b, false, 15, 4000, 0.02, 17);
    let found = assemble(&corrected, &raw, &Params::default()).unwrap();
    let lengths: Vec<usize> = found.contigs.iter().map(|c| c.seq.len()).collect();
    assert_eq!(lengths.len(), 2, "{lengths:?} {:?}", found.stats);
    assert!(lengths[0] > 19_000 && lengths[1] < 16_000, "{lengths:?}");
}

#[test]
fn stretches_are_one_when_nine_columns_in_ten_match_however_long() {
    let p = Params::default();
    // short ones are aligned whole, long ones (over 40 million cells) are mapped
    for length in [1500usize, 9000] {
        let g = genome(length, 58);
        let mut random = Rng::new(2);
        let noisy_copy = noisy(&g, 0.01, 0.01, 0.01, &mut random);
        assert!(same_stretch(&g, &g, &p), "{length}");
        assert!(same_stretch(&g, &noisy_copy, &p), "{length}");
        assert!(!same_stretch(&g, &genome(length, 59), &p), "{length}");
        // the same first half and then something else
        let half = [&g[..length / 2], &genome(length / 2, 60)].concat();
        assert!(!same_stretch(&g, &half, &p), "{length}");
        // and the other way round, so that both are asked to be covered
        assert!(!same_stretch(&g[..length / 2], &g, &p), "{length}");
        assert!(!same_stretch(&g, &g[..length / 2], &p), "{length}");
    }
}

#[test]
fn a_way_is_spelled_by_each_nodes_bases_up_to_where_the_next_begins() {
    let reads = [
        Read {
            name: "a".into(),
            seq: b"AAACCC".to_vec(),
            qual: Vec::new(),
        },
        Read {
            name: "b".into(),
            seq: b"GGGGTT".to_vec(),
            qual: Vec::new(),
        },
    ];
    // read a as written for 4 bases, then read b turned round for 3
    assert_eq!(spelled(&reads, &[(0, 4), (3, 3)]), b"AAACAAC");
}
