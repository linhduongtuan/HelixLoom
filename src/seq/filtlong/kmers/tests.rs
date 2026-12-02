use super::*;
use crate::seq::dna::revcom;
use crate::seq::minimap::sim::genome;

fn record(seq: &[u8]) -> Result<Record, String> {
    Ok(Record {
        header: "r".into(),
        seq: seq.to_vec(),
        qual: None,
    })
}

#[test]
fn a_16_mer_and_its_reverse_complement_are_one() {
    let g = genome(200, 1);
    let there: Vec<u32> = kmers(&g).map(|k| k.1).collect();
    let mut back: Vec<u32> = kmers(&revcom(&g)).map(|k| k.1).collect();
    back.reverse();
    assert_eq!(there.len(), 200 - 15);
    assert_eq!(there, back);
    // the place is that of the last base
    assert_eq!(
        kmers(&g).map(|k| k.0).collect::<Vec<_>>(),
        (15..200).collect::<Vec<_>>()
    );
}

#[test]
fn small_letters_and_u_count_like_capitals_and_t() {
    let g = genome(40, 2);
    let small = g.to_ascii_lowercase();
    let rna: Vec<u8> = g
        .iter()
        .map(|&b| if b == b'T' { b'U' } else { b })
        .collect();
    let want: Vec<(usize, u32)> = kmers(&g).collect();
    assert_eq!(kmers(&small).collect::<Vec<_>>(), want);
    assert_eq!(kmers(&rna).collect::<Vec<_>>(), want);
}

#[test]
fn a_letter_that_is_no_base_breaks_the_stretches_that_would_hold_it() {
    let mut g = genome(60, 3);
    g[30] = b'N';
    let places: Vec<usize> = kmers(&g).map(|k| k.0).collect();
    // stretches ending at 30 to 45 hold the N
    assert!(places.iter().all(|&p| !(30..=45).contains(&p)));
    assert_eq!(places.len(), (15..30).count() + (46..60).count());
    assert_eq!(kmers(b"ACGTACGTACGTACG").count(), 0);
}

#[test]
fn an_assembly_has_all_its_16_mers_on_either_strand() {
    let g = genome(500, 4);
    let set = KmerSet::from_assembly([record(&g)].into_iter()).unwrap();
    assert_eq!(set.0.len(), 500 - 15);
    for read in [g[100..300].to_vec(), revcom(&g[100..300])] {
        assert!(set.covered(&read).iter().all(|&c| c));
    }
    // sequences of other bases are not in it
    let other = genome(200, 5);
    assert!(set.covered(&other).iter().all(|&c| !c));
}

#[test]
fn the_bases_covered_are_those_inside_a_16_mer_of_the_set() {
    let g = genome(400, 6);
    let set = KmerSet::from_assembly([record(&g)].into_iter()).unwrap();
    // 30 bases of the assembly, 10 of others, 30 of the assembly, 40 of others, 20 more of the assembly
    // (a junk base that is the base the assembly goes on with would be covered with it: those at the edges are made to differ)
    let mut junk = genome(80, 7);
    let other = |b: u8| if b == b'A' { b'C' } else { b'A' };
    (junk[0], junk[9], junk[10], junk[49]) =
        (other(g[30]), other(g[99]), other(g[130]), other(g[199]));
    let read = [
        &g[..30],
        &junk[..10],
        &g[100..130],
        &junk[10..50],
        &g[200..220],
    ]
    .concat();
    let covered = set.covered(&read);
    let runs: Vec<(usize, usize)> = {
        let mut out = Vec::new();
        let mut start = None;
        for (i, &c) in covered.iter().enumerate() {
            match (c, start) {
                (true, None) => start = Some(i),
                (false, Some(s)) => {
                    out.push((s, i));
                    start = None;
                }
                _ => {}
            }
        }
        out.extend(start.map(|s| (s, covered.len())));
        out
    };
    // a stretch of the assembly with a few chance matches of 16 bases at the junction is no more than a base or two longer
    assert_eq!(runs, [(0, 30), (40, 70), (110, 130)]);
}

#[test]
fn short_reads_give_the_16_mers_seen_often_enough() {
    let g = genome(300, 8);
    let wrong = genome(100, 9);
    // the genome three times, and a stretch of other bases once and twice
    let reads = [
        record(&g),
        record(&g),
        record(&g),
        record(&wrong),
        record(&wrong[..60]),
    ];
    let set = KmerSet::from_short_reads(reads.into_iter(), 3).unwrap();
    assert_eq!(set.0.len(), 300 - 15);
    assert!(set.covered(&g).iter().all(|&c| c));
    assert!(set.covered(&wrong).iter().all(|&c| !c));
    let twice = KmerSet::from_short_reads(
        [record(&g), record(&g), record(&wrong), record(&wrong)].into_iter(),
        2,
    )
    .unwrap();
    assert_eq!(twice.0.len(), 300 - 15 + 100 - 15);
    // the reverse strand is the same
    let mixed = [record(&g), record(&revcom(&g)), record(&g)];
    assert_eq!(
        KmerSet::from_short_reads(mixed.into_iter(), 3)
            .unwrap()
            .0
            .len(),
        300 - 15
    );
}

#[test]
fn a_reference_with_no_16_mer_is_refused_and_a_fault_in_it_is_passed_on() {
    let err = KmerSet::from_assembly([record(b"ACGTACGT")].into_iter())
        .err()
        .unwrap();
    assert!(err.contains("no stretch of 16 bases"), "{err}");
    let err = KmerSet::from_short_reads([record(&genome(100, 10))].into_iter(), 3)
        .err()
        .unwrap();
    assert!(err.contains("seen 3 times"), "{err}");
    let err = KmerSet::from_assembly([Err("it broke".to_string())].into_iter())
        .err()
        .unwrap();
    assert_eq!(err, "it broke");
}

#[test]
fn bases_before_a_covered_stretch_are_left_alone_and_covered_stretches_that_overlap_make_one() {
    let g = genome(100, 11);
    let set = KmerSet::from_assembly([record(&g[20..60])].into_iter()).unwrap();
    let covered = set.covered(&g);
    let want: Vec<bool> = (0..100).map(|i| (20..60).contains(&i)).collect();
    assert_eq!(covered, want);
}

#[test]
fn the_covered_bases_agree_with_a_plain_search_of_every_window_on_many_reads() {
    let mut rng = crate::seq::minimap::sim::Rng::new(33);
    for case in 0..60 {
        let source = genome(300, 600 + case);
        // an assembly of some pieces of the source, some of them on the other strand
        let mut asm = Vec::new();
        for _ in 0..3 {
            let (from, len) = (rng.below(200), 20 + rng.below(80));
            let piece = source[from..(from + len).min(300)].to_vec();
            asm.push(if rng.chance(0.5) {
                revcom(&piece)
            } else {
                piece
            });
        }
        let set = KmerSet::from_assembly(asm.iter().map(|a| record(a)))
            .unwrap_or_else(|_| KmerSet::from_assembly([record(&source)].into_iter()).unwrap());
        // a read of the source with a base or two changed, so that some windows are lost
        let mut read = source[rng.below(100)..].to_vec();
        read.truncate(100 + rng.below(100));
        for _ in 0..rng.below(4) {
            let at = rng.below(read.len());
            read[at] = if read[at] == b'A' { b'C' } else { b'A' };
        }
        // plain: a base is covered when a window of 16 that holds it is a window of the assembly, on either strand
        let windows: std::collections::HashSet<Vec<u8>> = asm
            .iter()
            .flat_map(|a| {
                let both = [a.clone(), revcom(a)];
                both.into_iter()
                    .flat_map(|s| s.windows(16).map(<[u8]>::to_vec).collect::<Vec<_>>())
                    .collect::<Vec<_>>()
            })
            .collect();
        let mut plain = vec![false; read.len()];
        for (start, w) in read.windows(16).enumerate() {
            if windows.contains(w) {
                plain[start..start + 16].fill(true);
            }
        }
        // a set that fell back to the whole source (no piece was long enough) has other windows
        if asm.iter().any(|a| a.len() >= 16) {
            assert_eq!(set.covered(&read), plain, "case {case}");
        }
    }
}
