//! Reads of 100 bases simulated from random genomes, through the command, against what was planted.

use super::*;
use crate::seq::dna::revcom;
use crate::seq::minimap::sim::{noisy, Rng};
use std::io::Write as _;

const K: usize = 21;

/// A FASTQ file of reads of 100 bases from both strands, `depth` times each sequence, with 0.2 % wrong bases; gzip when so named.
fn reads(dir: &std::path::Path, name: &str, from: &[&[u8]], depth: usize, seed: u32) -> String {
    let mut r = Rng::new(seed);
    let mut text = String::new();
    for genome in from {
        let n = genome.len() * depth / 100;
        // and as many more at both ends as the middle has, so that no k-mer of the genome is missed
        for i in 0..n + depth {
            let start = match i.checked_sub(n) {
                None => r.below(genome.len() - 99),
                Some(extra) => (extra % 2) * (genome.len() - 100),
            };
            let mut read = noisy(&genome[start..start + 100], 0.002, 0.0, 0.0, &mut r);
            if r.chance(0.5) {
                read = revcom(&read);
            }
            let read = String::from_utf8(read).unwrap();
            text += &format!("@r{i}\n{read}\n+\n{}\n", "I".repeat(100));
        }
    }
    let path = dir.join(name);
    if name.ends_with(".gz") {
        let mut pack = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::fast());
        pack.write_all(text.as_bytes()).unwrap();
        std::fs::write(&path, pack.finish().unwrap()).unwrap();
    } else {
        std::fs::write(&path, text).unwrap();
    }
    path.to_string_lossy().into_owned()
}

/// The rows of a table without its first column's other rows: the fields of each line.
fn table(dir: &std::path::Path, name: &str) -> Vec<Vec<String>> {
    read(dir, name)
        .lines()
        .map(|l| l.split('\t').map(String::from).collect())
        .collect()
}

fn num(text: &str) -> f64 {
    text.parse().unwrap_or_else(|_| panic!("{text}"))
}

#[test]
fn planted_errors_a_deletion_and_a_duplication_are_what_the_numbers_say() {
    let g = genome(60_000, 11);
    // twenty wrong bases, 3,000 bases left out, and 1,000 bases a second time
    let planted: Vec<usize> = (1..=20).map(|i| 2500 * i).collect();
    let mut draft = planted.iter().fold(g.clone(), |s, &at| changed(&s, at));
    draft.drain(52_000..55_000);
    let dir = folder("haploid");
    let asm = fasta(
        &dir,
        "draft.fa",
        &[("chr", &draft), ("dup", &g[10_500..11_500])],
    );
    let first = reads(&dir, "one.fastq.gz", &[&g], 15, 21);
    let second = reads(&dir, "two.fastq", &[&g], 15, 22);
    let out = dir.join("run").to_string_lossy().into_owned();
    run_inner(&words(&[&format!("{first},{second}"), &asm, &out])).unwrap();

    // 21 k-mers for each wrong base and 20 across the deletion are in no read: 440 of 57,960 (a read with the same wrong base as one
    // that was planted hides a few)
    let qv = &table(&dir, "run.qv")[0];
    assert_eq!((qv[0].as_str(), qv[2].as_str()), ("draft", "57960"));
    assert!((400.0..=440.0).contains(&num(&qv[1])), "{qv:?}");
    let truth = -10.0 * (440.0 / 57_960.0 / K as f64).log10();
    assert!((num(&qv[3]) - truth).abs() < 0.5, "{qv:?} {truth}");
    let per = table(&dir, "run.draft.qv");
    assert_eq!(per[1], ["dup", "0", "980", "inf", "0"]);

    // of the genome's 59,980 k-mers, 420 are lost to the wrong bases and 3,020 to the deletion
    let done = &table(&dir, "run.completeness.stats")[0];
    assert!((num(&done[3]) - 59_980.0).abs() < 100.0, "{done:?}");
    assert!(
        (num(&done[4]) - 100.0 * 56_540.0 / 59_980.0).abs() < 0.3,
        "{done:?}"
    );

    let spectrum = table(&dir, "run.draft.spectra-cn.hist");
    let sum = |class: &str, from: f64| -> f64 {
        spectrum
            .iter()
            .filter(|r| r[0] == class && num(&r[1]) > from)
            .map(|r| num(&r[2]))
            .sum()
    };
    assert!(
        (sum("2", 5.0) - 980.0).abs() < 10.0,
        "twice: {}",
        sum("2", 5.0)
    );
    assert!(
        (sum("read-only", 5.0) - 3440.0).abs() < 100.0,
        "{}",
        sum("read-only", 5.0)
    );
    assert_eq!(sum("3", 5.0) + sum("4", 5.0) + sum(">4", 5.0), 0.0);

    // every planted base is in the BED (but for one that a read with the same wrong base may hide), and the BED holds nothing else but
    // the join of the deletion
    let bed = table(&dir, "draft_only.bed");
    let covers = |row: &[String], at: usize| {
        row[0] == "chr" && (num(&row[1]) as usize..num(&row[2]) as usize).contains(&at)
    };
    let hidden: Vec<usize> = planted
        .iter()
        .copied()
        .filter(|&at| !bed.iter().any(|r| covers(r, at)))
        .collect();
    assert!(hidden.len() <= 1, "{hidden:?}");
    for row in &bed {
        let near = planted.iter().any(|&at| covers(row, at));
        assert!(near || covers(row, 52_000), "{row:?}");
    }
    assert_eq!(bed.len() as f64, num(&qv[1]));
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn a_trio_gives_the_planted_switches_the_phase_blocks_and_the_sizes() {
    // two haplotypes for each parent, each 0.5 % from one ancestor; the child has the first of each
    let ancestor = genome(60_000, 31);
    let mut r = Rng::new(32);
    let mut hap = || noisy(&ancestor, 0.006, 0.0, 0.0, &mut r);
    let (m1, m2, p1, p2) = (hap(), hap(), hap(), hap());
    // the mother's haplotype with 10 kb of the father's in it, and five single bases of his elsewhere
    let mut mine = m1.clone();
    mine[20_000..30_000].copy_from_slice(&p1[20_000..30_000]);
    let alone = |at: usize| {
        m1[at] != p1[at]
            && m2[at] != p1[at]
            && (at - 20..=at + 20).all(|i| i == at || (m1[i] == p1[i] && m2[i] == m1[i]))
            && p2[at - 20..=at + 20] != p1[at - 20..=at + 20]
    };
    let flips: Vec<usize> = [5000, 11_000, 38_000, 45_000, 52_000]
        .map(|from| {
            (from..from + 4000)
                .find(|&at| alone(at))
                .expect("a lone difference")
        })
        .to_vec();
    for &at in &flips {
        mine[at] = p1[at];
    }
    // the father's haplotype in two scaffolds, the first with a gap
    let mut first = p1[..20_000].to_vec();
    first.extend([b'N'; 100]);
    first.extend(&p1[20_000..40_000]);
    let dir = folder("trio");
    let a = fasta(&dir, "mine.fa", &[("c1", &mine)]);
    let b = fasta(
        &dir,
        "theirs.fasta",
        &[("s1", &first), ("s2", &p1[40_000..])],
    );
    let child = reads(&dir, "child.fq", &[&m1, &p1], 20, 41);
    let mother = reads(&dir, "mother.fq", &[&m1, &m2], 15, 42);
    let father = reads(&dir, "father.fq", &[&p1, &p2], 15, 43);
    let out = dir.join("t").to_string_lossy().into_owned();
    run_inner(&words(&[
        "-g", "60000", &child, &mother, &father, &a, &b, &out,
    ]))
    .unwrap();

    let found = table(&dir, "t.mine.100_20000.phased_block.bed");
    let parents: Vec<&str> = found.iter().map(|r| r[3].as_str()).collect();
    assert_eq!(
        parents,
        ["mat.hapmer", "pat.hapmer", "mat.hapmer"],
        "{found:?}"
    );
    for (edge, truth) in [(&found[0][2], 20_000.0), (&found[1][2], 30_000.0)] {
        assert!((num(edge) - truth).abs() < 600.0, "{found:?}");
    }
    // each of the five single bases gives some 21 hap-mers of the father inside the mother's blocks
    let switches: Vec<f64> = found.iter().map(|r| num(&r[5])).collect();
    let all: f64 = switches.iter().sum();
    assert!(
        (60.0..=105.0).contains(&all) && switches[1] == 0.0,
        "{switches:?}"
    );
    let markers: f64 = found.iter().map(|r| num(&r[6])).sum();
    let said = read(&dir, "t.mine.100_20000.switches.txt");
    assert_eq!(
        said,
        format!(
            "t.mine.100_20000 switch error rate (%) (Num. switches / Total markers found): {all}\t{markers}\t{}%\n",
            g6(100.0 * all / markers)
        )
    );
    let counts = table(&dir, "t.mine.100_20000.phased_block.counts");
    assert_eq!(
        counts[0],
        ["Block", "Range", "mat.hapmer", "pat.hapmer", "Size"]
    );
    // the father's block: his hap-mers under his name
    assert_eq!(counts[2][2..4], [found[1][5].clone(), found[1][6].clone()]);
    let stats = table(&dir, "t.mine.100_20000.phased_block.stats");
    assert_eq!(stats[0][1], "3");

    // the father's scaffolds: one block each (the gap does not end one), no switch
    let theirs = table(&dir, "t.theirs.100_20000.phased_block.bed");
    assert_eq!(theirs.len(), 2, "{theirs:?}");
    assert!(theirs.iter().all(|r| r[3] == "pat.hapmer" && r[5] == "0"));

    let done = table(&dir, "t.completeness.stats");
    let of = |asm: &str, set: &str| {
        let row = done.iter().find(|r| r[0] == asm && r[1] == set);
        num(&row.unwrap_or_else(|| panic!("{asm} {set}: {done:?}"))[4])
    };
    assert_eq!(done.len(), 9);
    assert!(of("mine", "mat.hapmer") > 78.0 && of("mine", "mat.hapmer") < 87.0);
    assert!(of("mine", "pat.hapmer") > 12.0 && of("mine", "pat.hapmer") < 24.0);
    assert!(of("theirs", "pat.hapmer") > 99.0 && of("theirs", "mat.hapmer") < 1.0);
    assert!(of("both", "pat.hapmer") > 99.0 && of("both", "all") > 96.0);
    // neither assembly has anything that the child has not (the join of the 10 kb may make a few)
    let qv = table(&dir, "t.qv");
    assert!(qv.iter().all(|r| num(&r[1]) < 45.0), "{qv:?}");

    let blob = table(&dir, "t.hapmers.count");
    assert_eq!(
        blob[0],
        ["Assembly", "Contig", "mat.hapmer", "pat.hapmer", "Size"]
    );
    assert_eq!(blob.len(), 4);
    assert_eq!((blob[1][1].as_str(), blob[1][4].as_str()), ("c1", "59980"));
    assert!(num(&blob[2][3]) > 100.0 * (num(&blob[2][2]) + 1.0));
    // the hap-mer spectra: what the father's assembly lacks of the mother's hap-mers is nearly all of them
    let spectrum = table(&dir, "t.theirs.mat.hapmer.spectra-hap-cn.hist");
    let lacking: f64 = spectrum
        .iter()
        .filter(|r| r[0] == "mat.hapmer-only")
        .map(|r| num(&r[2]))
        .sum();
    let mat = done
        .iter()
        .find(|r| r[0] == "theirs" && r[1] == "mat.hapmer");
    assert!(lacking > 0.99 * num(&mat.unwrap()[3]));
    assert!(dir.join("t.theirs.mat.hapmer.spectra-cn.st.svg").exists());

    let cuts = table(&dir, "cutoffs.txt");
    assert_eq!(
        cuts.iter().map(|r| r[0].as_str()).collect::<Vec<_>>(),
        ["mat", "pat", "shared"]
    );
    assert!(
        cuts[..2].iter().all(|r| (1.0..=8.0).contains(&num(&r[1]))),
        "{cuts:?}"
    );
    let inherited = table(&dir, "inherited_hapmers.hist");
    assert_eq!(inherited[0], ["k-mer", "kmer_multiplicity", "Count"]);
    for set in ["child-only", "mat", "pat", "shared"] {
        assert!(inherited.iter().any(|r| r[0] == set), "{set}");
    }
    assert!(read(&dir, "inherited_hapmers.ln.svg").contains("stroke-dasharray"));

    // the sizes: contigs of 20 kb, scaffolds of 40,100 and 20,000 bases
    assert_eq!(
        read(&dir, "t.theirs.contig.sizes"),
        "contig\ttheirs\t20000\n".repeat(3)
    );
    assert_eq!(
        read(&dir, "t.theirs.scaff.sizes"),
        "scaffold\ttheirs\t40100\nscaffold\ttheirs\t20000\n"
    );
    assert!(!dir.join("t.mine.scaff.sizes").exists());
    let sizes = table(&dir, "t.N50.stats");
    assert!(sizes.contains(&words(&["mine", "contig", "1", "60000", "60000", "60000"])));
    assert!(sizes.contains(&words(&[
        "theirs", "contig", "3", "60000", "20000", "20000"
    ])));
    assert!(sizes.contains(&words(&[
        "theirs", "scaffold", "2", "60100", "40100", "40100"
    ])));
    let blocks: Vec<f64> = table(&dir, "t.mine.100_20000.phased_block.sizes")
        .iter()
        .map(|r| num(&r[2]))
        .collect();
    assert!(blocks[0] >= blocks[1] && blocks[1] >= blocks[2]);
    let n50 = sizes.iter().find(|r| r[0] == "mine" && r[1] == "block");
    assert_eq!(
        num(&n50.unwrap()[4]),
        blocks[0].max(blocks[1]),
        "{blocks:?}"
    );

    // ended at gaps, and with cut-offs set: the scaffold with the gap has two blocks
    let again = dir.join("g").to_string_lossy().into_owned();
    run_inner(&words(&[
        "--break-at-gaps",
        "--hapmer-cutoffs",
        "3,4",
        "-g",
        "200000",
        &child,
        &mother,
        &father,
        &b,
        &again,
    ]))
    .unwrap();
    let theirs = table(&dir, "g.theirs.100_20000.phased_block.bed");
    assert_eq!(theirs.len(), 3, "{theirs:?}");
    assert!(read(&dir, "g.theirs.sort.bed").contains("s1\t20000\t20100\tgap\n"));
    assert_eq!(theirs[0][2], "20000");
    assert_eq!(theirs[1][1], "20100");
    assert!(read(&dir, "cutoffs.txt").starts_with("mat\t3\npat\t4\n"));
    // the three do not add up to half of 200 kb
    let sizes = table(&dir, "g.N50.stats");
    assert!(sizes.contains(&words(&["theirs", "contig", "3", "60000", "20000", "na"])));
    assert_eq!(table(&dir, "g.completeness.stats").len(), 3);

    // parents that are one and the same have no k-mers of their own
    let none = dir.join("n").to_string_lossy().into_owned();
    let why = run_inner(&words(&[&child, &mother, &mother, &a, &none])).unwrap_err();
    assert!(why.contains("--parent-cutoffs"), "{why}");
    let why = run_inner(&words(&[
        "--hapmer-cutoffs",
        "9999,3",
        &child,
        &mother,
        &father,
        &a,
        &none,
    ]))
    .unwrap_err();
    assert!(why.contains("No hap-mer of the mother"), "{why}");
    assert!(!dir.join("n.qv").exists());
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn reads_listed_twice_have_every_count_even_and_give_the_completeness_of_the_reads_once() {
    // with a count of 0 taken for a multiplicity that no k-mer has, the errors seen twice were taken for the genome
    let g = genome(30_000, 31);
    let dir = folder("twice");
    let asm = fasta(&dir, "asm.fa", &[("chr", &g)]);
    let once = reads(&dir, "one.fastq", &[&g], 30, 41);
    let complete = |set: &str, name: &str| {
        let out = dir.join(name).to_string_lossy().into_owned();
        run_inner(&words(&[set, &asm, &out])).unwrap();
        num(&table(&dir, &format!("{name}.completeness.stats"))[0][4])
    };
    let (one, two) = (
        complete(&once, "a"),
        complete(&format!("{once},{once}"), "b"),
    );
    assert!(one > 99.0 && two > 99.0, "{one} {two}");
    let _ = std::fs::remove_dir_all(&dir);
}
