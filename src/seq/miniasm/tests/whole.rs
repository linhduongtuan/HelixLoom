//! Whole runs: exact reads, noisy reads through this program's own mapper, and input made to break things.

use super::*;

#[test]
fn six_tiled_reads_give_the_genome_back_and_every_output_kind_is_as_miniasm_writes_it() {
    let g = genome(25_000, 71);
    let places: Vec<(usize, usize, bool)> = (0..6).map(|i| (3000 * i, 10_000, false)).collect();
    let paf = exact_paf(&places, 1);
    let o = Options {
        skip_first: true,
        skip_second: true,
        max_tip: 1,
        ..Options::default()
    };
    // overlaps of 1,000 are under -s; the arcs two reads on are reduced away
    let bases = std::str::from_utf8(&g).unwrap();
    let gfa = run(&paf, Some(exact_reads(&g, &places)), &o, Output::Ug).unwrap();
    let mut expected = format!("S\tutg000001l\t{bases}\tLN:i:25000\n");
    for i in 0..6 {
        let len = if i == 5 { 10_000 } else { 3000 };
        expected.push_str(&format!("a\tutg000001l\t{}\tr{i}\t+\t{len}\n", 3000 * i));
    }
    expected.push_str("x\tutg000001l\t25000\t6\t0\t0\tr0\t+\tr5\t-\n");
    assert_eq!(gfa, expected);
    // without the reads there are no bases
    let bare = run(&paf, None, &o, Output::Ug).unwrap();
    assert!(bare.starts_with("S\tutg000001l\t*\tLN:i:25000\n"));

    let sg = run(&paf, None, &o, Output::Sg).unwrap();
    assert_eq!(sg.lines().count(), 10);
    assert_eq!(sg.lines().next(), Some("L\tr0\t+\tr1\t+\t7000:\tL1:i:3000"));

    // with the first pass and one read of cover enough: the ends that no other read covers are trimmed off the first and last read
    let trimmed = Options {
        min_cover: 1,
        skip_first: false,
        ..o.clone()
    };
    let bed = run(&paf, None, &trimmed, Output::Bed).unwrap();
    assert_eq!(
        bed.lines().collect::<Vec<_>>(),
        [
            "r0\t3000\t10000",
            "r1\t0\t10000",
            "r2\t0\t10000",
            "r3\t0\t10000",
            "r4\t0\t10000",
            "r5\t0\t7000"
        ]
    );
    let hits = run(&paf, None, &trimmed, Output::Paf).unwrap();
    assert_eq!(
        hits.lines().next(),
        Some("r0:3001-10000\t7000\t0\t7000\t+\tr1:1-10000\t10000\t0\t7000\t7000\t7000\t255")
    );
    let gfa = run(&paf, Some(exact_reads(&g, &places)), &trimmed, Output::Ug).unwrap();
    // trimmed, the first read lies inside the second and the last inside the one before it: the unitig is that of reads 1 to 4
    assert!(
        gfa.contains(&format!(
            "S\tutg000001l\t{}\tLN:i:19000\n",
            &bases[3000..22_000]
        )),
        "{}",
        &gfa[..40]
    );
    assert!(gfa.contains("a\tutg000001l\t0\tr1:1-10000\t+\t3000\n"));
    assert!(gfa.ends_with("x\tutg000001l\t19000\t4\t0\t0\tr1:1-10000\t+\tr4:1-10000\t-\n"));

    // bed and paf are about the reads chosen: with no choosing there is nothing to write
    assert!(run(&paf, None, &o, Output::Bed)
        .unwrap_err()
        .contains("selection"));
}

#[test]
fn error_free_reads_on_both_strands_give_an_exact_stretch_of_the_genome() {
    let g = genome(60_000, 72);
    let mut r = Rng::new(9);
    let places: Vec<(usize, usize, bool)> = (0..220)
        .map(|_| {
            let len = 6000 + r.below(6000);
            (r.below(g.len() - len), len, r.chance(0.5))
        })
        .collect();
    let paf = exact_paf(&places, 1000);
    let o = Options::default();
    let gfa = run(&paf, Some(exact_reads(&g, &places)), &o, Output::Ug).unwrap();
    let segments: Vec<&str> = gfa.lines().filter(|l| l.starts_with("S\t")).collect();
    assert_eq!(segments.len(), 1, "{}", segments.len());
    let seq = segments[0].split('\t').nth(2).unwrap().as_bytes();
    let holds = |s: &[u8]| g.windows(s.len()).any(|w| w == s);
    assert!(holds(seq) || holds(&revcom(seq)));
    assert!(seq.len() > 56_000, "{}", seq.len());
    // the same input gives the same bytes
    assert_eq!(
        gfa,
        run(&paf, Some(exact_reads(&g, &places)), &o, Output::Ug).unwrap()
    );
    // HelixLoom's own GFA reader takes the graph once the `a` and `x` lines, which are miniasm's own, are gone
    let plain: String = gfa
        .lines()
        .filter(|l| !l.starts_with(['a', 'x']))
        .map(|l| format!("{l}\n"))
        .collect();
    let seen = crate::seq::gfa::inspect(plain.as_bytes()).unwrap();
    assert_eq!((seen.segments, seen.known_bases), (1, seq.len() as u64));
}

// ---- noisy reads through this program's own mapper --------------------------------------------------------------------------

/// Prints its numbers: `cargo test miniasm -- --nocapture`.
#[test]
fn noisy_reads_overlapped_by_the_mapper_assemble_into_unitigs_that_cover_the_genome() {
    use crate::seq::minimap::{map_read, overlap_text, Index, Options as Map};
    let g = genome(50_000, 73);
    let mut r = Rng::new(10);
    // about 9 % errors (3 % of each kind), 30 times cover, 6 to 10 kb, either strand
    let reads: Vec<(String, Vec<u8>)> = (0..190)
        .map(|i| {
            let len = 6000 + r.below(4000);
            // some begin before the genome and end after it, so that its ends are covered
            let start = r
                .below(g.len())
                .saturating_sub(len / 2)
                .min(g.len() - len / 2);
            let len = len.min(g.len() - start);
            (
                format!("read{i}"),
                read(&g, start, len, i % 2 == 1, 0.03, &mut r),
            )
        })
        .collect();
    let paf = overlap_text(&reads, &Map::preset("ava-ont").unwrap()).unwrap();
    let bases: Vec<Read> = reads
        .iter()
        .map(|(name, seq)| Read {
            name: name.clone(),
            seq: seq.clone(),
            qual: Vec::new(),
        })
        .collect();
    let done = assemble(
        &mut || Ok(Box::new(paf.as_bytes())),
        Some(bases),
        &Options::default(),
        Output::Ug,
    )
    .unwrap();
    let gfa = String::from_utf8(done.text).unwrap();
    let unitigs: Vec<&[u8]> = gfa
        .lines()
        .filter(|l| l.starts_with("S\t"))
        .map(|l| l.split('\t').nth(2).unwrap().as_bytes())
        .collect();

    // map each unitig back to the genome and mark what it covers
    let o = Map {
        cigar: true,
        ..Map::default()
    };
    let index = Index::build(vec![("g".to_string(), g.clone())], &o).unwrap();
    let mut covered = vec![false; g.len()];
    let (mut matches, mut block) = (0, 0);
    for u in &unitigs {
        for h in map_read(&index, u, &o, &|_| false) {
            if h.primary {
                let b = h.base.unwrap();
                matches += b.matches;
                block += b.block;
                covered[h.tstart..h.tend].fill(true);
            }
        }
    }
    let share = covered.iter().filter(|&&c| c).count() as f64 / g.len() as f64;
    let identity = matches as f64 / block.max(1) as f64;
    let lengths: Vec<usize> = unitigs.iter().map(|u| u.len()).collect();
    println!(
        "genome 50000, 190 reads, {} PAF lines: unitigs {lengths:?}, {:.2} % of the genome covered, identity {:.2} %",
        paf.lines().count(),
        100.0 * share,
        100.0 * identity
    );
    for line in &done.notes {
        println!("  {line}");
    }
    assert_eq!(unitigs.len(), 1, "{lengths:?}");
    assert!(share > 0.95, "{share}");
    assert!(lengths[0].abs_diff(50_000) < 2500, "{lengths:?}");
    assert!(identity > 0.88, "{identity}");
}

#[test]
fn the_largest_numbers_and_one_sided_input_are_taken_without_harm() {
    let places: Vec<(usize, usize, bool)> = (0..6).map(|i| (3000 * i, 10_000, false)).collect();
    let paf = exact_paf(&places, 1);
    let most = i32::MAX as u32;
    let o = Options {
        max_hang: most,
        gap_fuzz: most,
        bubble_dist: most,
        max_tip: most,
        min_overlap: Some(most),
        rounds: 1,
        ..Options::default()
    };
    for want in [Output::Ug, Output::Sg, Output::Bed, Output::Paf] {
        run(&paf, None, &o, want).unwrap();
        let none = Options {
            min_span: most,
            min_match: most,
            min_cover: most,
            ..o.clone()
        };
        assert_eq!(run(&paf, None, &none, want).unwrap(), "");
        // -b on a PAF that has each overlap once: some reads are never a query
        let one_sided = Options {
            both_given: true,
            min_cover: 1,
            ..Options::default()
        };
        run(&paf, None, &one_sided, want).unwrap();
    }
    // miniasm stops after the step -S names: before the transitive reduction every overlap is there
    let early = Options {
        stage: 5,
        skip_first: true,
        skip_second: true,
        ..Options::default()
    };
    assert_eq!(
        run(&paf, None, &early, Output::Sg).unwrap().lines().count(),
        18
    );
}

/// Overlaps that are partly true and partly nonsense, under options picked at random: whatever they are, there is no panic, no
/// arithmetic that overflows (tests check it), and the same answer twice.
#[test]
fn random_overlaps_under_random_options_never_panic() {
    let mut with_unitigs = 0;
    for seed in 0..1500 {
        let mut r = Rng::new(seed);
        let places: Vec<(usize, usize, bool)> = (0..3 + r.below(30))
            .map(|_| {
                let len = 200 + r.below(400);
                (r.below(3000 - len), len, r.chance(0.5))
            })
            .collect();
        let mut paf = exact_paf(&places, 20 + r.below(100));
        for _ in 0..r.below(20) {
            let (q, t) = (r.below(places.len()), r.below(places.len()));
            let span = |len: usize, r: &mut Rng| match r.below(3) {
                0 => (0, 1 + r.below(len)),
                1 => (r.below(len), len),
                _ => {
                    let a = r.below(len);
                    (a, a + r.below(len - a + 1))
                }
            };
            let ((qs, qe), (ts, te)) = (span(places[q].1, &mut r), span(places[t].1, &mut r));
            let strand = if r.chance(0.5) { '+' } else { '-' };
            paf.push_str(&format!(
                "r{q}\t{}\t{qs}\t{qe}\t{strand}\tr{t}\t{}\t{ts}\t{te}\t{}\t{}\t0\n",
                places[q].1,
                places[t].1,
                r.below(300),
                r.below(600)
            ));
        }
        if paf.is_empty() {
            continue;
        }
        let o = Options {
            min_span: r.below(60) as u32,
            min_match: r.below(30) as u32,
            min_cover: 1 + r.below(3) as u32,
            max_hang: r.below(200) as u32,
            int_frac: r.below(11) as f32 / 10.0,
            gap_fuzz: r.below(200) as u32,
            bubble_dist: r.below(5000) as u32,
            max_tip: r.below(6) as u32,
            rounds: r.below(4) as u32,
            stage: 1 + r.below(12) as u32,
            skip_first: r.chance(0.2),
            skip_second: r.chance(0.2),
            both_given: r.chance(0.2),
            prefilter: r.chance(0.2),
            ..Options::default()
        };
        let g = genome(3000, seed);
        for want in [Output::Ug, Output::Sg, Output::Bed, Output::Paf] {
            let bases = || Some(exact_reads(&g, &places));
            let first = run(&paf, bases(), &o, want);
            assert_eq!(first, run(&paf, bases(), &o, want), "seed {seed}");
            match first {
                Ok(text) => with_unitigs += usize::from(text.starts_with("S\t")),
                Err(why) => assert!(why.contains("selection"), "seed {seed}: {why}"),
            }
        }
    }
    assert!(with_unitigs > 100, "{with_unitigs}");
}
