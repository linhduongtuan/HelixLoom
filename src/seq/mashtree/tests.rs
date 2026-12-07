use super::*;
use crate::seq::tree::Node;
use std::io::Write as _;
use std::path::PathBuf;

/// An empty folder of this test's own.
pub(super) fn folder(name: &str) -> PathBuf {
    let dir =
        std::env::temp_dir().join(format!("helixloom-mashtree-{name}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

pub(super) fn put_file(dir: &std::path::Path, name: &str, bytes: impl AsRef<[u8]>) -> String {
    let path = dir.join(name);
    std::fs::write(&path, bytes).unwrap();
    path.to_string_lossy().into_owned()
}

pub(super) fn dna(len: usize, rng: &mut Rng) -> Vec<u8> {
    (0..len).map(|_| b"ACGT"[rng.below(4)]).collect()
}

/// `seq` with about `rate` of its bases changed to another.
pub(super) fn mutate(seq: &[u8], rate: f64, rng: &mut Rng) -> Vec<u8> {
    seq.iter()
        .map(|&base| {
            if rng.unit() < rate {
                let at = b"ACGT".iter().position(|&x| x == base).unwrap_or(0);
                b"ACGT"[(at + 1 + rng.below(3)) % 4]
            } else {
                base
            }
        })
        .collect()
}

pub(super) fn fasta(seq: &[u8]) -> String {
    format!(">contig\n{}\n", String::from_utf8_lossy(seq))
}

/// Reads of 150 bases from either strand of `genome`, `cover` deep, with a share `errors` of their bases wrong.
pub(super) fn reads(genome: &[u8], cover: usize, errors: f64, rng: &mut Rng) -> String {
    let mut out = String::new();
    for i in 0..genome.len() * cover / 150 {
        let at = rng.below(genome.len() - 149);
        let mut read = mutate(&genome[at..at + 150], errors, rng);
        if rng.below(2) == 1 {
            read = crate::seq::dna::revcom(&read);
        }
        out += &format!(
            "@r{i}\n{}\n+\n{}\n",
            String::from_utf8_lossy(&read),
            "I".repeat(150)
        );
    }
    out
}

/// Four genomes of 60 000 bases from one history: ((a,b),(c,d)).
pub(super) fn family(rng: &mut Rng) -> [Vec<u8>; 4] {
    let root = dna(60_000, rng);
    let (x, y) = (mutate(&root, 0.01, rng), mutate(&root, 0.01, rng));
    [
        mutate(&x, 0.003, rng),
        mutate(&x, 0.003, rng),
        mutate(&y, 0.003, rng),
        mutate(&y, 0.003, rng),
    ]
}

fn io_genbank(seq: &[u8]) -> String {
    crate::seq::io::to_genbank(&crate::seq::doc::Doc::new("x", seq.to_vec()))
}

fn gzipped(bytes: &[u8]) -> Vec<u8> {
    let mut out = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
    out.write_all(bytes).unwrap();
    out.finish().unwrap()
}

fn names(n: &[&str]) -> Vec<String> {
    n.iter().map(|s| s.to_string()).collect()
}

#[test]
fn what_a_file_holds_is_read_from_how_it_begins() {
    let dir = folder("kind");
    let of = |name: &str, bytes: &[u8]| kind(&put_file(&dir, name, bytes));
    assert_eq!(of("a", b">x\nACGT\n"), Ok(Kind::Fasta));
    assert_eq!(of("b", b"@x\nACGT\n+\nIIII\n"), Ok(Kind::Reads));
    assert_eq!(of("c", b"\xEF\xBB\xBF\n\n  >x\nACGT\n"), Ok(Kind::Fasta));
    assert_eq!(of("d", b"LOCUS       x 4 bp\n"), Ok(Kind::GenBank));
    assert_eq!(of("e", b"ID   x; SV 1;\n"), Ok(Kind::Embl));
    assert_eq!(of("f", &gzipped(b"@x\nA\n+\nI\n")), Ok(Kind::Reads));
    let fault = |name: &str, bytes: &[u8]| of(name, bytes).unwrap_err();
    assert!(fault("g", b"").ends_with("is empty."));
    assert!(fault("h", b" \n\n").ends_with("is empty."));
    assert!(fault("i", b"BZh91AY&SY").contains("bzip2 or zip"));
    assert!(fault("j", b"PK\x03\x04rest").contains("bzip2 or zip"));
    assert!(fault("k", b"IDENTITY\n").contains("is not FASTA"));
    assert!(kind(dir.join("none").to_str().unwrap())
        .unwrap_err()
        .starts_with("Could not read"));
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn a_flat_file_is_read_between_the_sequence_line_and_the_end_of_each_record() {
    let embl = |text: &str| flat_sequences(text, "ID ", "SQ ");
    let text = "\u{feff}ID   a;\nXX\nDE   with SQ in it\nSQ   Sequence 12 BP;\n     acgtacgtac gt        12\n//\n\nID   b;\nSQ   Sequence 4 BP;\n     ttga  4\n// \n";
    assert_eq!(
        embl(text).unwrap(),
        vec![b"acgtacgtacgt".to_vec(), b"ttga".to_vec()]
    );
    // cut short in the sequence, before it, or with another record following at once
    for cut in [
        "ID   a;\nSQ   x\n     acgt  4\n",
        "ID   a;\nXX\n",
        "ID   a;\nSQ   x\n     acgt\nID   b;\nSQ   x\n     acgt\n//\n",
    ] {
        assert!(embl(cut).unwrap_err().contains("cut short"), "{cut}");
    }
    assert!(embl("ID   a;\nXX\n//\n")
        .unwrap_err()
        .contains("no sequence (no SQ line)"));
    let gb = |text: &str| flat_sequences(text, "LOCUS", "ORIGIN");
    // a first record after a byte order mark is not lost
    let two = "\u{feff}LOCUS       a\nCOMMENT     ORIGIN of the LOCUS\nORIGIN      \n        1 acgt\n//\nLOCUS       b\nORIGIN\n        1 gg\n//\n";
    assert_eq!(gb(two).unwrap(), vec![b"acgt".to_vec(), b"gg".to_vec()]);
    assert!(gb("LOCUS a\nORIGIN\n 1 acgt\n")
        .unwrap_err()
        .contains("cut short"));
    assert!(gb("LOCUS a\nCONTIG join(x:1..5)\n//\n")
        .unwrap_err()
        .contains("no ORIGIN line"));
}

#[test]
fn one_assembly_gives_the_same_sketch_however_it_is_written() {
    let dir = folder("formats");
    let mut rng = Rng::new(3);
    let (a, b) = (dna(3000, &mut rng), dna(2000, &mut rng));
    let text = |s: &[u8]| String::from_utf8_lossy(s).into_owned();
    let fa = format!(">1\n{}\n>2\n{}\n", text(&a), text(&b));
    let genbank: String = [&a, &b].iter().map(|s| io_genbank(s)).collect();
    let embl = format!(
        "ID   1;\nSQ   Sequence;\n     {} 3000\n//\nID   2;\nSQ   Sequence;\n     {} 2000\n//\n",
        text(&a),
        text(&b)
    );
    let o = Options {
        size: 200,
        ..Options::default()
    };
    let of = |name: &str, bytes: &[u8]| sketch_one(&put_file(&dir, name, bytes), &o).unwrap();
    let plain = of("a.fa", fa.as_bytes());
    assert_eq!(
        (plain.kind, plain.depth, plain.hashes.len()),
        (Kind::Fasta, 1, 200)
    );
    for (name, bytes, kind) in [
        ("a.fa.gz", gzipped(fa.as_bytes()), Kind::Fasta),
        ("a.gb", genbank.into_bytes(), Kind::GenBank),
        ("a.embl", embl.into_bytes(), Kind::Embl),
    ] {
        let other = of(name, &bytes);
        assert_eq!(other.kind, kind, "{name}");
        assert!(other.hashes == plain.hashes, "{name}");
    }
    // a file cut short is a fault, not a genome in part
    let cut = fa.len() / 2;
    let gb = io_genbank(&a);
    let broken = put_file(&dir, "cut.gb", &gb[..cut.min(gb.len() - 3)]);
    assert!(sketch_one(&broken, &o)
        .unwrap_err()
        .contains("cut.gb: a record is cut short"));
    // no k-mer spans two records
    let apart = Options {
        size: usize::MAX >> 8,
        ..Options::default()
    };
    let whole = sketch_one(&put_file(&dir, "w.fa", fa.as_bytes()), &apart).unwrap();
    assert_eq!(whole.hashes.len(), (3000 - 20) + (2000 - 20));
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn a_file_with_no_k_mer_to_keep_is_a_fault() {
    let dir = folder("nothing");
    let o = Options::default();
    let short = put_file(&dir, "s.fa", ">x\nACGTACGT\n");
    assert!(sketch_one(&short, &o)
        .unwrap_err()
        .contains("holds no k-mer of 21"));
    let ns = put_file(&dir, "n.fa", format!(">x\n{}\n", "N".repeat(100)));
    assert!(sketch_one(&ns, &o).unwrap_err().contains("holds no k-mer"));
    // reads that are read once each cannot give five of anything
    let mut rng = Rng::new(5);
    let once = put_file(&dir, "r.fq", reads(&dna(5000, &mut rng), 1, 0.0, &mut rng));
    let deep = Options {
        min_depth: 50,
        ..Options::default()
    };
    assert!(sketch_one(&once, &deep)
        .unwrap_err()
        .contains("occurs 50 times or more"));
    // a fault in the file is said with the file
    let broken = put_file(&dir, "b.fq", "@x\nACGT\n+\nII\n");
    assert!(sketch_one(&broken, &o)
        .unwrap_err()
        .contains("b.fq: record 1"));
    // the first faulty file in the order given is the one named
    let good = put_file(&dir, "g.fa", fasta(&dna(100, &mut rng)));
    let paths = vec![good, short.clone(), ns];
    assert!(sketch_all(&paths, &o).unwrap_err().contains("s.fa"));
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn reads_are_filtered_by_how_often_a_k_mer_occurs() {
    let dir = folder("depth");
    let mut rng = Rng::new(17);
    let genome = dna(30_000, &mut rng);
    let assembly = put_file(&dir, "g.fa", fasta(&genome));
    let run = put_file(&dir, "r.fq", reads(&genome, 30, 0.005, &mut rng));
    let o = Options {
        size: 1000,
        ..Options::default()
    };
    let truth = sketch_one(&assembly, &o).unwrap();
    let gap = |depth: u32| {
        let got = sketch_one(
            &run,
            &Options {
                min_depth: depth,
                ..o.clone()
            },
        )
        .unwrap();
        let d = distances(&[&truth.hashes, &got.hashes], &o)[0][1];
        (got, d)
    };
    let (filtered, near) = gap(5);
    assert_eq!(
        (filtered.kind, filtered.depth, filtered.no_valley),
        (Kind::Reads, 5, false)
    );
    assert!(near < 0.001, "{near}");
    // with every k-mer taken, the errors fill the sketch
    let (_, far) = gap(1);
    assert!(far > 0.01, "{far}");
    // 0: the depth is found from the counts
    let (found, d) = gap(0);
    assert!((3..=15).contains(&found.depth), "{}", found.depth);
    assert!(!found.no_valley && d < 0.001, "{d}");
    // reads too few to show a valley keep everything, and say so
    let thin = put_file(&dir, "t.fq", reads(&genome, 1, 0.005, &mut rng));
    let got = sketch_one(
        &thin,
        &Options {
            min_depth: 0,
            ..o.clone()
        },
    )
    .unwrap();
    assert_eq!((got.depth, got.no_valley), (1, true));
    // the depth is only for reads
    let strict = Options {
        min_depth: 9,
        ..o.clone()
    };
    assert_eq!(sketch_one(&assembly, &strict).unwrap().depth, 1);
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn the_matrix_is_the_distance_of_every_pair() {
    let a: Vec<u64> = (0..100).collect();
    let b: Vec<u64> = (50..150).collect();
    let c: Vec<u64> = (1000..1100).collect();
    let o = Options {
        size: 100,
        k: 21,
        ..Options::default()
    };
    let m = distances(&[&a, &b, &c], &o);
    // a and b share 50 of the 100 smallest of their union
    assert_eq!(m[0][1], distance(50, 100, 21));
    assert_eq!(m[0][2], 1.0);
    for i in 0..3 {
        assert_eq!(m[i][i], 0.0);
        for j in 0..3 {
            assert_eq!(m[i][j], m[j][i]);
        }
    }
}

#[test]
fn a_tree_of_genomes_with_a_known_history_has_its_split_and_support() {
    let dir = folder("history");
    let mut rng = Rng::new(23);
    let paths: Vec<String> = family(&mut rng)
        .iter()
        .zip(["a", "b", "c", "d"])
        .map(|(s, n)| put_file(&dir, &format!("{n}.fa"), fasta(s)))
        .collect();
    let names = names(&["a", "b", "c", "d"]);
    let o = Options {
        size: 2000,
        ..Options::default()
    };
    let found = sketch_all(&paths, &o).unwrap();
    let views: Vec<&[u64]> = found.iter().map(|s| s.hashes.as_slice()).collect();
    let dist = distances(&views, &o);
    // a to b about 0.6 per cent, a to c about 2.6
    assert!(dist[0][1] < 0.009 && dist[0][2] > 0.018, "{dist:?}");
    let tree = tree_of(&names, &dist).unwrap();
    // the one split of four leaves: (c,d) away from a
    assert_eq!(splits(&tree, &names), [vec![2, 3]].into_iter().collect());
    for jack in [false, true] {
        let mut supported = tree.clone();
        if jack {
            jackknife(&mut supported, &names, &found, &o, 20).unwrap();
        } else {
            bootstrap(&mut supported, &names, &paths, &found, &o, 20).unwrap();
        }
        assert_eq!(inner_supports(&supported), vec![Some(100.0)], "jack {jack}");
    }
    assert!(tree_of(&names[..1], &[vec![0.0]]).is_err());
    std::fs::remove_dir_all(&dir).ok();
}

fn inner_supports(node: &Node) -> Vec<Option<f64>> {
    let mut all = Vec::new();
    for child in &node.children {
        if !child.is_leaf() {
            all.push(child.support);
            all.extend(inner_supports(child));
        }
    }
    all
}

#[test]
fn support_is_the_share_of_the_replicates_with_the_split() {
    let names = names(&["a", "b", "c", "d", "e"]);
    // distances of a tree whose near pairs are the ones given
    let tree = |first: (usize, usize), second: (usize, usize)| {
        let mut m = vec![vec![10.0; 5]; 5];
        for (i, row) in m.iter_mut().enumerate() {
            row[i] = 0.0;
        }
        for (i, j) in [first, second] {
            m[i][j] = 1.0;
            m[j][i] = 1.0;
        }
        tree_of(&names, &m).unwrap()
    };
    let main = tree((0, 1), (2, 3));
    assert_eq!(splits(&main, &names).len(), 2);
    let mut got = main.clone();
    let mut asked = Vec::new();
    // replicate 1 has both splits, 2 and 3 only (c,d), 4 neither
    support(&mut got, &names, 4, |r| {
        asked.push(r);
        Ok(match r {
            1 => main.clone(),
            2 | 3 => tree((2, 3), (0, 4)),
            _ => tree((0, 2), (1, 3)),
        })
    })
    .unwrap();
    assert_eq!(asked, vec![1, 2, 3, 4]);
    let mut have = inner_supports(&got);
    have.sort_by(|a, b| a.partial_cmp(b).unwrap());
    assert_eq!(have, vec![Some(25.0), Some(75.0)]);
    // a split no replicate has is at 0, not left blank
    let mut none = main.clone();
    support(&mut none, &names, 2, |_| Ok(tree((0, 2), (1, 3)))).unwrap();
    assert_eq!(inner_supports(&none), vec![Some(0.0), Some(0.0)]);
    // a replicate that fails stops it
    assert_eq!(
        support(&mut main.clone(), &names, 2, |_| Err("no".into())),
        Err("no".to_string())
    );
}

#[test]
fn a_half_is_half_rounded_up_and_each_place_has_its_turn() {
    let mut rng = Rng::new(1);
    for n in 0..30 {
        let h = half(n, &mut rng);
        assert_eq!(h.len(), n);
        assert_eq!(h.iter().filter(|&&x| x).count(), n.div_ceil(2));
    }
    let mut times = [0u32; 10];
    for _ in 0..4000 {
        for (t, taken) in times.iter_mut().zip(half(10, &mut rng)) {
            *t += u32::from(taken);
        }
    }
    assert!(
        times.iter().all(|&t| (1800..2200).contains(&t)),
        "{times:?}"
    );
}

#[test]
fn a_name_is_the_file_name_without_its_endings() {
    for (path, name) in [
        ("/x/y/sample_1.fastq.gz", "sample_1"),
        ("sample.v2.FASTA", "sample.v2"),
        ("a.contigs.fa", "a.contigs"),
        ("reads.txt", "reads.txt"),
        ("a b(c):d,e;f'[g].gbk", "a_b_c__d_e_f__g_"),
        ("dir.fa/x", "x"),
        ("x.gz", "x"),
    ] {
        assert_eq!(name_of(path, 250), name, "{path}");
    }
    assert_eq!(name_of("abcdefgh.fa", 3), "abc");
    // characters, not bytes
    assert_eq!(name_of("ééé.fa", 2), "éé");
}

#[test]
fn the_genomes_are_ordered_by_name_as_given_or_at_random() {
    let n = names(&["b", "C", "a", "d", "e", "f", "g", "h"]);
    assert_eq!(order(&n, Order::Input, 1), (0..8).collect::<Vec<_>>());
    // capitals before small letters, as bytes sort
    assert_eq!(order(&n, Order::Abc, 1)[..4], [1, 2, 0, 3]);
    let random = order(&n, Order::Random, 42);
    assert_eq!(order(&n, Order::Random, 42), random);
    let mut sorted = random.clone();
    sorted.sort_unstable();
    assert_eq!(sorted, (0..8).collect::<Vec<_>>());
    assert!((0..5).any(|seed| order(&n, Order::Random, seed) != random));
    assert!(order(&[], Order::Random, 1).is_empty());
}

#[test]
fn a_jackknife_distance_counts_the_halves_over_half_the_walk_and_takes_the_mean() {
    let found = |hashes: &[u64]| Sketched {
        hashes: hashes.to_vec(),
        kind: Kind::Fasta,
        depth: 1,
        no_valley: false,
    };
    let two = [found(&[1, 2, 3, 4]), found(&[1, 2, 5, 6])];
    let o = Options {
        size: 4,
        k: 21,
        ..Options::default()
    };
    // 1 2 3 4 are walked, 1 and 2 are shared; the first genome has 1 in its half and not 2, the second has both
    let halves = [
        vec![true, false, true, false],
        vec![true, true, false, false],
    ];
    let m = halved(&two, &halves, &o);
    let want = (distance(1, 2, 21) + distance(2, 2, 21)) / 2.0;
    assert_eq!(m[0][1], want);
    assert_eq!(m[1][0], want);
    assert_eq!(m[0][0], 0.0);
    // an odd walk is halved upward: 5 walked, 2 shared, and both halves hold both
    let odd = [found(&[1, 2, 3, 4, 5]), found(&[1, 2, 6, 7, 8])];
    let o = Options { size: 5, ..o };
    let all = [vec![true; 5], vec![true; 5]];
    let d = halved(&odd, &all, &o)[0][1];
    assert_eq!(d, distance(2, 3, 21));
    assert!(d > 0.01);
}

#[test]
fn a_jackknife_draws_other_halves_each_time_so_a_close_call_is_not_full_support() {
    // four genomes whose pairs share almost the same number of hashes: (a,b) and (c,d) a little more
    let mut next = 0u64;
    let mut hashes = vec![Vec::new(); 4];
    let mut share = |of: &[usize], count: usize| {
        for _ in 0..count {
            next += 1;
            of.iter().for_each(|&g| hashes[g].push(mix(next)));
        }
    };
    for (pair, count) in [
        ([0, 1], 50),
        ([2, 3], 50),
        ([0, 2], 45),
        ([1, 3], 45),
        ([0, 3], 45),
        ([1, 2], 45),
    ] {
        share(&pair, count);
    }
    (0..4).for_each(|g| share(&[g], 200));
    let found: Vec<Sketched> = hashes
        .into_iter()
        .map(|mut h| {
            h.sort_unstable();
            Sketched {
                hashes: h,
                kind: Kind::Fasta,
                depth: 1,
                no_valley: false,
            }
        })
        .collect();
    let o = Options {
        size: 340,
        ..Options::default()
    };
    let names = names(&["a", "b", "c", "d"]);
    let views: Vec<&[u64]> = found.iter().map(|s| s.hashes.as_slice()).collect();
    let mut tree = tree_of(&names, &distances(&views, &o)).unwrap();
    jackknife(&mut tree, &names, &found, &o, 40).unwrap();
    let have = inner_supports(&tree);
    assert_eq!(have.len(), 1);
    let share = have[0].unwrap();
    assert!(share > 0.0 && share < 100.0, "{share}");
}

#[test]
fn a_close_call_is_not_at_100_as_every_replicate_draws_other_hashes() {
    // x and y are the root with a few changes, so that ((a,b),(c,d)) is a call that the hashes drawn may turn round
    let dir = folder("closecall");
    let mut rng = Rng::new(23);
    let root = dna(60_000, &mut rng);
    let (x, y) = (
        mutate(&root, 0.0005, &mut rng),
        mutate(&root, 0.0005, &mut rng),
    );
    let leaves = [&x, &x, &y, &y].map(|s| mutate(s, 0.004, &mut rng));
    let paths: Vec<String> = leaves
        .iter()
        .zip(["a", "b", "c", "d"])
        .map(|(s, n)| put_file(&dir, &format!("{n}.fa"), fasta(s)))
        .collect();
    let names = names(&["a", "b", "c", "d"]);
    let o = Options {
        size: 200,
        ..Options::default()
    };
    let found = sketch_all(&paths, &o).unwrap();
    let views: Vec<&[u64]> = found.iter().map(|s| s.hashes.as_slice()).collect();
    let tree = tree_of(&names, &distances(&views, &o)).unwrap();
    let mut supported = tree.clone();
    bootstrap(&mut supported, &names, &paths, &found, &o, 20).unwrap();
    let share = inner_supports(&supported)[0].unwrap();
    assert!(share > 0.0 && share < 100.0, "{share}");
    std::fs::remove_dir_all(&dir).ok();
}
