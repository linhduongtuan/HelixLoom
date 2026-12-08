use super::testing::*;
use super::*;
use crate::seq::dna::revcom;

fn run(genome: &Genome, protein: &[u8]) -> Vec<Alignment> {
    let index = Index::build(genome, 5).unwrap();
    align(&index, genome, protein, &Params::default())
}

#[test]
fn a_gene_with_three_introns_in_three_phases_is_found_with_every_boundary_to_the_base() {
    // cuts at 150 (phase 0), 401 (phase 2) and 640 (phase 1) of the 900 bases of the coding sequence
    for reverse in [false, true] {
        let made = make(7, 300, &[150, 401, 640], &[80, 150, 60], reverse);
        let found = run(&made.genome, &made.protein);
        assert_eq!(found.len(), 1, "reverse {reverse}");
        let a = &found[0];
        assert_eq!(
            (a.strand, a.introns, a.frameshifts),
            (if reverse { '-' } else { '+' }, 3, 0)
        );
        assert_eq!((a.p_start, a.p_end), (0, 300));
        assert_eq!(a.exons, made.exons, "reverse {reverse}");
        assert!((a.identity - 1.0).abs() < 1e-9);
        assert_eq!(a.translated, made.protein);
    }
}

#[test]
fn a_protein_that_differs_in_a_third_of_its_residues_and_misses_three_is_still_found_whole() {
    let made = make(11, 320, &[200, 520, 800], &[120, 300, 90], false);
    let mut rng = Rng(5);
    let mut reference = made.protein.clone();
    for r in reference.iter_mut() {
        if rng.below(100) < 30 {
            *r = AMINO[rng.below(20)];
        }
    }
    reference.drain(100..103);
    let found = run(&made.genome, &reference);
    assert!(!found.is_empty());
    let a = &found[0];
    assert_eq!((a.strand, a.introns), ('+', 3));
    assert!(
        a.p_start <= 10 && a.p_end >= reference.len() - 10,
        "{}..{}",
        a.p_start,
        a.p_end
    );
    assert!(a.identity > 0.55 && a.identity < 0.9, "{}", a.identity);
    // the span is the gene's, to within the ends
    let (s, e) = (made.exons[0].0, made.exons[3].1);
    assert!(
        a.start.abs_diff(s) < 40 && a.end.abs_diff(e) < 40,
        "{}..{} for {s}..{e}",
        a.start,
        a.end
    );
}

#[test]
fn a_second_copy_is_a_second_alignment_and_a_weaker_one_is_not() {
    let made = make(3, 250, &[300, 600], &[100, 200], false);
    let mut contig = made.genome.seqs[0].clone();
    let second = made.genome.seqs[0].clone();
    contig.extend_from_slice(&second);
    let genome = Genome {
        names: vec!["c1".into()],
        seqs: vec![contig],
    };
    let found = run(&genome, &made.protein);
    assert_eq!(found.len(), 2);
    assert_eq!(found[0].score, found[1].score);
    assert_eq!(found[0].introns, 2);
    // the copy is another contig, with a quarter of its residues changed: below 95 % of the best, it is not kept
    let mut rng = Rng(9);
    let changed: Vec<u8> = made.genome.seqs[0]
        .iter()
        .enumerate()
        .map(|(x, &b)| {
            if (3000..3900).contains(&x) && rng.below(100) < 25 {
                b"ACGT"[rng.below(4)]
            } else {
                b
            }
        })
        .collect();
    let genome = Genome {
        names: vec!["c1".into(), "c2".into()],
        seqs: vec![made.genome.seqs[0].clone(), changed],
    };
    assert_eq!(run(&genome, &made.protein).len(), 1);
}

#[test]
fn a_protein_with_no_gene_in_the_genome_has_no_alignment() {
    let made = make(1, 300, &[450], &[100], false);
    let mut rng = Rng(77);
    assert!(run(&made.genome, &random_protein(&mut rng, 300)).is_empty());
}

#[test]
fn an_extra_base_in_the_gene_is_a_frameshift_and_the_rest_of_the_protein_is_still_aligned() {
    let made = make(21, 300, &[450], &[100], false);
    let mut contig = made.genome.seqs[0].clone();
    // one more base inside the first exon, at residue 100 of 300
    contig.insert(made.exons[0].0 + 300, b'A');
    let genome = Genome {
        names: vec!["c1".into()],
        seqs: vec![contig],
    };
    let found = run(&genome, &made.protein);
    let a = &found[0];
    assert_eq!((a.introns, a.frameshifts), (1, 1));
    assert!(
        a.p_start <= 3 && a.p_end >= 297,
        "{}..{}",
        a.p_start,
        a.p_end
    );
}

#[test]
fn a_genome_is_read_from_fasta_and_what_is_wrong_with_it_is_said() {
    let g = Genome::from_fasta(">a first\nACGu\nnnRt\n>b\nGG\n").unwrap();
    assert_eq!(g.names, ["a", "b"]);
    assert_eq!(g.seqs, [b"ACGTNNNT".to_vec(), b"GG".to_vec()]);
    assert_eq!(g.bases(), 10);
    assert!(Genome::from_fasta("ACGT\n").is_err());
    assert!(Genome::from_fasta(">a\n>b\n")
        .unwrap_err()
        .contains("no sequence"));
    assert!(Genome::from_fasta(">\nACGT\n")
        .unwrap_err()
        .contains("no name"));
}

#[test]
fn a_record_with_no_bases_goes_with_its_name_and_not_with_the_next_ones() {
    let g = Genome::from_fasta(">a\nACGT\n>b\n>c\nGGGG\n").unwrap();
    assert_eq!(g.names, ["a", "c"]);
    assert_eq!(g.seqs, [b"ACGT".to_vec(), b"GGGG".to_vec()]);
    // a nameless record that has no bases is dropped, not refused
    let g = Genome::from_fasta(">\n>b\nACGT\n").unwrap();
    assert_eq!(
        (g.names.as_slice(), g.seqs.len()),
        (&["b".to_string()][..], 1)
    );
}

#[test]
fn the_index_finds_a_word_on_either_strand_where_it_starts() {
    // MKVLA = ATG AAA GTG CTG GCT, put at base 10 of the contig, then the reverse complement of it at base 40
    let word: &[u8] = b"ATGAAAGTGCTGGCT";
    let mut contig = vec![b'T'; 100];
    contig[10..25].copy_from_slice(word);
    contig[40..55].copy_from_slice(&revcom(word));
    let genome = Genome {
        names: vec!["c".into()],
        seqs: vec![contig],
    };
    let index = Index::build(&genome, 5).unwrap();
    let anchors = chain::anchors_of(&index, b"MKVLA");
    let at: Vec<(u8, u32)> = anchors.iter().map(|a| (a.strand, a.x)).collect();
    // forward: base 10; reverse: the reverse strand has the word at 100 - 55 = 45
    assert!(at.contains(&(0, 10)), "{at:?}");
    assert!(at.contains(&(1, 45)), "{at:?}");
    assert!(Index::build(&genome, 2).is_err());
    assert_eq!(index::word_length(1_000_000), 5);
    assert_eq!(index::word_length(500_000_000), 6);
}

/// Genes of random structure and a reference that differs from the protein: how many are found with every intron and the ends of
/// the protein, and of the boundaries of the exons how many are exact.
fn stress(divergence: usize, seeds: std::ops::Range<u64>) -> (usize, usize, f64, Vec<String>) {
    let (mut ok, mut total, mut notes) = (0, 0, Vec::new());
    let (mut exact, mut boundaries) = (0usize, 0usize);
    for seed in seeds {
        let mut rng = Rng(seed * 7919 + 13);
        let residues = 200 + rng.below(400);
        let n_introns = 1 + rng.below(6);
        let mut cuts: Vec<usize> = Vec::new();
        let mut at = 0;
        for _ in 0..n_introns {
            at += 60 + 3 * rng.below(120);
            cuts.push(at + rng.below(3));
        }
        if cuts.last().is_none_or(|&c| c + 60 > 3 * residues) {
            continue;
        }
        let introns: Vec<usize> = (0..n_introns).map(|_| 40 + rng.below(1500)).collect();
        let made = make(seed + 100, residues, &cuts, &introns, seed % 2 == 0);
        let mut reference = made.protein.clone();
        for r in reference.iter_mut() {
            if rng.below(100) < divergence {
                *r = AMINO[rng.below(20)];
            }
        }
        total += 1;
        let found = run(&made.genome, &reference);
        let good = found
            .first()
            .is_some_and(|a| a.introns == n_introns && a.p_start <= 8 && a.p_end + 8 >= residues);
        if good {
            ok += 1;
            let a = &found[0];
            boundaries += 2 * n_introns;
            exact += a
                .exons
                .iter()
                .zip(&made.exons)
                .map(|(x, y)| usize::from(x.0 == y.0) + usize::from(x.1 == y.1))
                .sum::<usize>()
                - usize::from(a.exons[0].0 == made.exons[0].0)
                - usize::from(a.exons.last().map(|e| e.1) == made.exons.last().map(|e| e.1));
        } else {
            notes.push(format!(
                "seed {seed}: {residues} residues, {n_introns} introns, cuts {cuts:?}, {:?}",
                found
                    .first()
                    .map(|a| (a.introns, a.p_start, a.p_end, a.exons.len()))
            ));
        }
    }
    (ok, total, exact as f64 / boundaries.max(1) as f64, notes)
}

#[test]
fn made_up_genes_are_found_with_every_intron_as_far_as_their_references_allow() {
    // how many of 42 genes (1 to 6 introns, 200 to 600 residues, introns of 40 to 1540 bases, both strands) are found with every
    // intron and both ends of the protein, and how many of the intron boundaries are to the base, at three divergences of the
    // reference; the least of what these seeds gave, with a little to spare
    for (divergence, least_found, least_exact) in [(0, 42, 0.99), (20, 38, 0.95), (35, 28, 0.9)] {
        let (ok, total, exact, notes) = stress(divergence, 0..60);
        assert_eq!(total, 42);
        assert!(
            ok >= least_found,
            "{divergence} %: {ok} of {total} found; {notes:?}"
        );
        assert!(
            exact >= least_exact,
            "{divergence} %: {exact:.3} of the boundaries exact"
        );
    }
}

#[test]
fn a_protein_in_lower_case_is_aligned_as_the_same_protein_in_capitals() {
    let made = make(7, 300, &[150, 401], &[80, 150], false);
    let lower = made.protein.to_ascii_lowercase();
    let (a, b) = (run(&made.genome, &made.protein), run(&made.genome, &lower));
    assert_eq!(a.len(), 1);
    assert_eq!(a[0].exons, b[0].exons);
    assert!((b[0].identity - 1.0).abs() < 1e-9, "{}", b[0].identity);
}

#[test]
fn an_empty_protein_and_one_shorter_than_a_word_find_nothing() {
    let made = make(7, 300, &[150], &[80], false);
    assert!(run(&made.genome, b"").is_empty());
    assert!(run(&made.genome, &made.protein[..4]).is_empty());
}

#[test]
fn two_contigs_of_one_name_are_refused() {
    let said = Genome::from_fasta(">c1 first\nACGT\n>c1 second\nGGCC\n").unwrap_err();
    assert!(said.contains("c1"), "{said}");
    // a record with no bases takes no name with it
    assert!(Genome::from_fasta(">c1\n>c1\nACGT\n").is_ok());
}

#[test]
fn an_exon_past_the_ends_of_the_chain_is_not_looked_for_beyond_the_longest_intron() {
    // a first and a last exon of 20 residues that no word anchors: every fourth residue of the reference differs there
    let longest = |made: &Made, max_intron: usize| {
        let mut reference = made.protein.clone();
        for j in (2..20).chain(182..200).step_by(4) {
            reference[j] = if reference[j] == b'A' { b'W' } else { b'A' };
        }
        let index = Index::build(&made.genome, 5).unwrap();
        let params = Params {
            max_intron,
            ..Params::default()
        };
        let a = align(&index, &made.genome, &reference, &params).remove(0);
        (a.introns, a.p_start, a.p_end)
    };
    for reverse in [false, true] {
        let far = make(11, 200, &[60, 540], &[500, 500], reverse);
        assert_eq!(longest(&far, 100_000), (2, 0, 200));
        let (introns, from, to) = longest(&far, 100);
        assert!(
            introns == 0 && from > 10 && to < 190,
            "{introns} {from} {to}"
        );
        // an intron that is short enough is still crossed
        let near = make(11, 200, &[60, 540], &[80, 80], reverse);
        assert_eq!(longest(&near, 100), (2, 0, 200));
    }
}
