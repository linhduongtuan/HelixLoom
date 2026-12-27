use super::*;
use crate::seq::minimap::sim::{genome, noisy, Rng};
use std::path::PathBuf;

struct Folder(PathBuf);

impl Folder {
    fn new(name: &str) -> Folder {
        let dir = std::env::temp_dir().join(format!("helixloom-wfa-{name}-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        Folder(dir)
    }

    fn path(&self, file: &str) -> String {
        self.0.join(file).to_string_lossy().into_owned()
    }

    fn fasta(&self, file: &str, seqs: &[(&str, &[u8])]) -> String {
        let text: String = seqs
            .iter()
            .map(|(name, seq)| format!(">{name}\n{}\n", String::from_utf8_lossy(seq)))
            .collect();
        let path = self.path(file);
        std::fs::write(&path, text).unwrap();
        path
    }
}

impl Drop for Folder {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

fn args(list: &[&str]) -> Vec<String> {
    list.iter().map(|s| s.to_string()).collect()
}

fn lines(done: &Done) -> Vec<Vec<String>> {
    let text = String::from_utf8(done.shown.clone()).unwrap();
    text.lines()
        .map(|l| l.split('\t').map(str::to_string).collect())
        .collect()
}

/// Cost of a `cg:Z:` CIGAR under the default penalties, and the bases it takes of reference and query.
fn read_cigar(tag: &str) -> (usize, usize, usize) {
    let (mut cost, mut r, mut q, mut n) = (0, 0, 0, 0);
    for c in tag.strip_prefix("cg:Z:").unwrap().chars() {
        if let Some(d) = c.to_digit(10) {
            n = n * 10 + d as usize;
            continue;
        }
        match c {
            '=' => (r, q) = (r + n, q + n),
            'X' => (cost, r, q) = (cost + 4 * n, r + n, q + n),
            'I' => (cost, q) = (cost + 6 + 2 * n, q + n),
            'D' => (cost, r) = (cost + 6 + 2 * n, r + n),
            other => panic!("{other}"),
        }
        n = 0;
    }
    (cost, r, q)
}

#[test]
fn each_query_is_aligned_with_each_reference_sequence_and_the_lines_are_paf() {
    let dir = Folder::new("paf");
    let (one, two) = (genome(2000, 1), genome(900, 2));
    let mut changed = one.clone();
    changed[10] = if changed[10] == b'A' { b'G' } else { b'A' };
    changed.drain(1000..1005);
    let noisy_two = noisy(&two, 0.03, 0.02, 0.02, &mut Rng::new(3));
    let reference = dir.fasta("ref.fa", &[("one first words", &one), ("two", &two)]);
    let queries = dir.fasta("q.fa", &[("near one", &changed), ("near_two", &noisy_two)]);
    let done = run_inner(&args(&[&reference, &queries])).unwrap();
    assert!(done.given_up.is_empty());
    let lines = lines(&done);
    let pairs: Vec<(&str, &str)> = lines
        .iter()
        .map(|l| (l[0].as_str(), l[5].as_str()))
        .collect();
    assert_eq!(
        pairs,
        [
            ("near", "one"),
            ("near", "two"),
            ("near_two", "one"),
            ("near_two", "two")
        ]
    );
    // one mismatch and one deletion of five
    let first = &lines[0];
    assert_eq!(
        first[..12],
        args(&[
            "near", "1995", "0", "1995", "+", "one", "2000", "0", "2000", "1994", "2000", "255"
        ])
    );
    assert_eq!(first[12..14], args(&["NM:i:6", "AS:i:-20"]));
    for line in &lines {
        let (cost, r, q) = read_cigar(&line[14]);
        assert_eq!(line[13], format!("AS:i:-{cost}"));
        assert_eq!((r, q), (line[6].parse().unwrap(), line[1].parse().unwrap()));
        assert_eq!((&line[3], &line[8]), (&line[1], &line[6]));
        let (matches, columns): (usize, usize) =
            (line[9].parse().unwrap(), line[10].parse().unwrap());
        assert_eq!(line[12], format!("NM:i:{}", columns - matches));
    }
}

#[test]
fn both_strands_gives_the_cheaper_one_and_the_cigar_of_the_turned_query() {
    let dir = Folder::new("strands");
    let reference = genome(3000, 4);
    let forward = noisy(&reference, 0.01, 0.01, 0.01, &mut Rng::new(5));
    let reverse = revcom(&forward);
    let r = dir.fasta("ref.fa", &[("r", &reference)]);
    let q = dir.fasta("q.fa", &[("f", &forward), ("b", &reverse)]);
    let done = run_inner(&args(&[&r, &q, "--both-strands"])).unwrap();
    let found = lines(&done);
    assert_eq!((found[0][4].as_str(), found[1][4].as_str()), ("+", "-"));
    // the turned query gives the same alignment as the query it was turned from
    assert_eq!(found[0][9..], found[1][9..]);
    // and without the option it is aligned as it stands, at far greater cost
    let plain = lines(&run_inner(&args(&[&r, &q])).unwrap());
    let cost = |line: &[String]| -> i64 { line[13][5..].parse().unwrap() };
    assert_eq!(plain[1][4], "+");
    assert!(cost(&plain[1]) < 3 * cost(&found[1]));
}

#[test]
fn the_strand_is_right_where_the_shared_words_cannot_say_which_to_try_first() {
    // no 15-mer here begins with AC, so the forward strand goes first and the reverse one has to beat it
    let reference = b"GGGGGGTTGGTTGGGTTTGGTGTTGG".to_vec();
    let turned = revcom(&reference);
    assert!(!turned_first(&reference, &turned, &reference));
    let (p, limits) = (Penalties::default(), Limits::default());
    let (found, reverse) = either_strand(&reference, &turned, &p, &limits).unwrap();
    assert_eq!((found.cost, reverse), (0, true));
    // a sequence that is its own reverse complement is reported forward
    let both = b"GGGGATATCCCC";
    let (found, reverse) = either_strand(both, both, &p, &limits).unwrap();
    assert_eq!((found.cost, reverse), (0, false));
    // and so is one whose two strands cost the same to align
    let (found, reverse) = either_strand(both, b"GGGAATATCCCC", &p, &limits).unwrap();
    assert_eq!((found.cost, reverse), (4, false));
    // the first strand is too dear to be had at all, the second is not
    let tight = Limits {
        max_cost: 0,
        ..limits
    };
    assert!(either_strand(&reference, &turned, &p, &tight).unwrap().1);
    assert!(either_strand(&reference, b"ACGT", &p, &tight).is_err());
}

#[test]
fn the_likelier_strand_is_the_one_that_shares_words_with_the_reference() {
    let reference = genome(5000, 6);
    let read = noisy(&reference[1000..2000], 0.03, 0.03, 0.03, &mut Rng::new(7));
    let turned = revcom(&read);
    assert!(!turned_first(&reference, &read, &turned));
    assert!(turned_first(&reference, &turned, &read));
}

#[test]
fn the_penalties_given_are_those_used() {
    let dir = Folder::new("penalties");
    let r = dir.fasta("ref.fa", &[("r", b"ACGTACGTTTGACCA")]);
    let q = dir.fasta("q.fa", &[("q", b"ACGTACCTTTGCCA")]);
    let cost = |extra: &[&str]| {
        let done = run_inner(&args(&[&[r.as_str(), q.as_str()], extra].concat())).unwrap();
        lines(&done)[0][13].clone()
    };
    // one mismatch and one deletion of one
    assert_eq!(cost(&[]), "AS:i:-12");
    assert_eq!(cost(&["-B", "7"]), "AS:i:-15");
    assert_eq!(cost(&["-O", "0"]), "AS:i:-6");
    assert_eq!(cost(&["-E", "5"]), "AS:i:-15");
}

#[test]
fn a_pair_given_up_is_said_and_the_others_are_written() {
    let dir = Folder::new("giveup");
    let reference = genome(500, 8);
    let r = dir.fasta("ref.fa", &[("r", &reference)]);
    let far = genome(500, 9);
    let q = dir.fasta("q.fa", &[("far", &far), ("same", &reference)]);
    let out = dir.path("out.paf");
    let list = args(&[&r, &q, "--max-cost", "100"]);
    let done = run_inner(&list).unwrap();
    assert_eq!(lines(&done).len(), 1);
    assert_eq!(done.given_up.len(), 1);
    assert!(done.given_up[0].starts_with("far against r: "));
    assert!(done.given_up[0].contains("--max-cost"));
    let with_out = [list, args(&["-o", &out])].concat();
    assert_eq!(run(&with_out), 2);
    assert!(std::fs::read_to_string(&out).unwrap().starts_with("same\t"));
    assert_eq!(run(&args(&[&r, &q, "-o", &out])), 0);
    assert_eq!(std::fs::read_to_string(&out).unwrap().lines().count(), 2);
    assert_eq!(run(&args(&[&r, &dir.path("not there"), "-o", &out])), 1);
}

#[test]
fn an_input_is_never_written_over() {
    let dir = Folder::new("over");
    let r = dir.fasta("ref.fa", &[("r", b"ACGT")]);
    let q = dir.fasta("q.fa", &[("q", b"ACGA")]);
    for input in [&r, &q] {
        let before = std::fs::read(input).unwrap();
        let why = run_inner(&args(&[&r, &q, "-o", input])).err().unwrap();
        assert!(why.contains("not written over"), "{why}");
        assert_eq!(std::fs::read(input).unwrap(), before);
    }
    let why = run_inner(&args(&[&r, &q, "-o", &dir.path("")]))
        .err()
        .unwrap();
    assert!(why.contains("not a plain file"), "{why}");
}

#[test]
fn lower_case_and_rna_are_read_as_dna_in_capitals() {
    let dir = Folder::new("case");
    let r = dir.fasta("ref.fa", &[("r", b"acgtTTAC")]);
    let q = dir.fasta("q.fa", &[("q", b"ACGUUUAC")]);
    assert_eq!(
        lines(&run_inner(&args(&[&r, &q])).unwrap())[0][14],
        "cg:Z:8="
    );
}

#[test]
fn bad_input_gets_a_plain_message() {
    let dir = Folder::new("bad");
    let good = dir.fasta("good.fa", &[("g", b"ACGT")]);
    let empty = dir.fasta("empty.fa", &[("g", b"ACGT"), ("nothing", b"")]);
    let gaps = dir.fasta("gaps.fa", &[("row", b"AC-GT")]);
    let text = dir.path("text.txt");
    std::fs::write(&text, "hello\n").unwrap();
    for (list, part) in [
        (vec![good.as_str()], "two files"),
        (vec![&good, &good, &good], "two files"),
        (vec![&good, &empty], "nothing in"),
        (vec![&empty, &good], "has no bases"),
        (vec![&good, &gaps], "which is no letter"),
        (vec![&good, &text], "neither FASTA nor FASTQ"),
        (vec![&good, &good, "-z"], "not an option"),
        (vec![&good, &good, "-B"], "needs a value"),
        (vec![&good, &good, "-B", "0"], "from 1 to 1000"),
        (vec![&good, &good, "-E", "0"], "from 1 to 1000"),
        (vec![&good, &good, "-O", "x"], "from 0 to 1000"),
        (vec![&good, &good, "--max-cost", "-1"], "whole number"),
    ] {
        let why = run_inner(&args(&list)).err().unwrap();
        assert!(why.contains(part), "{list:?}: {why}");
    }
    assert_eq!(run(&[]), 0);
}
