use super::cli::{changed_in_answer, run};
use super::*;

fn named(rows: &[(&str, &str)]) -> Vec<Named> {
    rows.iter()
        .map(|(n, s)| (n.to_string(), s.as_bytes().to_vec()))
        .collect()
}

/// The row without the gaps the alignment put there.
fn letters(row: &[u8]) -> Vec<u8> {
    row.iter().copied().filter(|&c| c != b'-').collect()
}

/// A made-up sequence of `len` letters drawn from `alphabet` (a plain generator: the same for the same seed).
fn random(seed: u64, len: usize, alphabet: &[u8]) -> String {
    let mut x = seed.wrapping_mul(0x9E37_79B9_7F4A_7C15) | 1;
    (0..len)
        .map(|_| {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            char::from(alphabet[(x % alphabet.len() as u64) as usize])
        })
        .collect()
}

const PROTEIN: &[u8] = b"ACDEFGHIKLMNPQRSTVWY";

#[test]
fn every_row_holds_its_own_letters_as_they_were_and_all_rows_are_one_length() {
    let core = random(1, 60, PROTEIN);
    // names with blanks and bars, lower case, a stop, letters that are no amino acid, and gaps in what came in
    let seqs = named(&[
        ("first one |x", &core),
        ("first one |y", &core.to_lowercase()),
        ("z", &format!("{}-{}*", &core[..20], &core[20..])),
        ("w", &format!("{}?1X{}", &core[..30], &core[35..])),
    ]);
    let aligned = align(&seqs).unwrap();
    assert_eq!(aligned.rows.len(), seqs.len());
    for (row, seq) in aligned.rows.iter().zip(&seqs) {
        assert_eq!(row.0, seq.0);
        assert_eq!(row.1.len(), aligned.columns());
        let given: Vec<u8> = seq.1.iter().copied().filter(|&c| c != b'-').collect();
        assert_eq!(letters(&row.1), given, "{}", seq.0);
    }
    assert!(aligned.engine.starts_with(NAME), "{}", aligned.engine);
    assert!(aligned.engine.contains("protein"), "{}", aligned.engine);
}

#[test]
fn nucleotides_lose_no_base_at_the_end_and_rna_and_ambiguity_codes_stay() {
    // 34 bases: squint's codon mode would drop the last one, so this program does not ask for it
    let dna = "ACGTACGTACGTAAGGCCTTAAGGCCATGCATGC";
    let seqs = named(&[
        ("a", dna),
        ("b", &dna.replace('T', "U")),
        ("c", "acgtacgtacgtaaggNNttaaggccatgcRYgc"),
    ]);
    let aligned = align(&seqs).unwrap();
    for (row, seq) in aligned.rows.iter().zip(&seqs) {
        assert_eq!(letters(&row.1), seq.1, "{}", seq.0);
    }
    assert!(aligned.engine.contains("DNA"), "{}", aligned.engine);
}

#[test]
fn sequences_with_nothing_in_common_are_put_in_columns_of_their_own_and_it_is_said() {
    let (one, two) = (random(5, 80, PROTEIN), random(99, 80, PROTEIN));
    let seqs = named(&[("a1", &one), ("b1", &two), ("a2", &one), ("b2", &two)]);
    let aligned = align(&seqs).unwrap();
    assert!(aligned.engine.contains("2 groups"), "{}", aligned.engine);
    for (row, seq) in aligned.rows.iter().zip(&seqs) {
        assert_eq!(letters(&row.1), seq.1);
    }
    // no column holds letters of both families
    let row = |i: usize| &aligned.rows[i].1;
    for col in 0..aligned.columns() {
        assert!(
            row(0)[col] == b'-' || row(1)[col] == b'-',
            "column {col} mixes the two"
        );
        assert_eq!(row(0)[col] == b'-', row(2)[col] == b'-');
    }
}

#[test]
fn a_sequence_with_no_letters_gets_a_row_of_gaps() {
    let core = random(2, 50, PROTEIN);
    let seqs = named(&[("a", &core), ("empty", "---"), ("b", &core)]);
    let aligned = align(&seqs).unwrap();
    assert_eq!(aligned.rows[1].1, vec![b'-'; aligned.columns()]);
    assert_eq!(letters(&aligned.rows[2].1), core.as_bytes());
}

#[test]
fn one_sequence_or_none_with_letters_is_refused() {
    assert!(align(&named(&[("a", "ACGT")])).is_err());
    assert!(align(&named(&[("a", ""), ("b", "--")])).is_err());
}

#[test]
fn the_version_named_is_the_vendored_one() {
    let manifest = include_str!("../../../vendor/squint/Cargo.toml");
    assert!(manifest.contains(&format!("\nversion = \"{VERSION}\"\n")));
}

fn folder(name: &str) -> std::path::PathBuf {
    let dir = std::env::temp_dir().join(format!("helixloom-squint-{name}-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

fn args(a: &[&str]) -> Vec<String> {
    a.iter().map(|s| s.to_string()).collect()
}

#[test]
fn the_command_writes_an_alignment_and_never_over_a_file_it_reads() {
    let dir = folder("cli");
    let path = |n: &str| dir.join(n).to_string_lossy().into_owned();
    let core = random(3, 60, PROTEIN);
    let fasta = format!(">a\n{core}\n>b\n{core}\n");
    std::fs::write(path("in.fa"), &fasta).unwrap();

    assert_eq!(run(&args(&[&path("in.fa"), "-o", &path("out.fa")])), 0);
    assert!(std::fs::read_to_string(path("out.fa"))
        .unwrap()
        .starts_with(">a\n"));

    // the input as an output, by its own name, by another name of it, and as a second output
    for bad in [
        vec![path("in.fa"), "-o".into(), path("in.fa")],
        vec![path("in.fa"), "-j".into(), path("./in.fa")],
        vec![
            path("in.fa"),
            "-o".into(),
            path("x.fa"),
            "--hnex".into(),
            path("in.fa"),
        ],
    ] {
        assert_eq!(run(&bad), 1, "{bad:?}");
    }
    assert_eq!(std::fs::read_to_string(path("in.fa")).unwrap(), fasta);
    // two outputs in one file, and an output that is a folder
    let same = args(&[&path("in.fa"), "-o", &path("y.fa"), "--hnex", &path("y.fa")]);
    assert_eq!(run(&same), 1);
    let into_folder = args(&[&path("in.fa"), "-o", &dir.to_string_lossy()]);
    assert_eq!(run(&into_folder), 1);
    assert!(!std::path::Path::new(&path("x.fa")).exists());
    std::fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn the_command_says_which_sequences_squint_changed() {
    let dir = folder("changed");
    let path = |n: &str| dir.join(n).to_string_lossy().into_owned();
    // 34 bases: squint takes them for codons on its own, and leaves the last one out
    let dna = "ACGTACGTACGTAAGGCCTTAAGGCCATGCATGC";
    std::fs::write(
        path("in.fa"),
        format!(">a\n{dna}\n>a\n{dna}\n>b c\n{dna}\n"),
    )
    .unwrap();

    let own = args(&[
        &path("in.fa"),
        "-o",
        &path("own.fa"),
        "-j",
        &path("own.json"),
    ]);
    assert_eq!(run(&own), 0);
    assert_eq!(changed_in_answer(&own), ["a", "a", "b"]);

    let kept = args(&[
        &path("in.fa"),
        "--mode",
        "dna",
        "-o",
        &path("dna.fa"),
        "--hnex",
        &path("dna.hnex"),
    ]);
    assert_eq!(run(&kept), 0);
    assert_eq!(changed_in_answer(&kept), Vec::<String>::new());
    // nothing to compare: no FASTA answer
    let nexus = args(&[&path("in.fa"), "-o", &path("own.hnex")]);
    assert_eq!(run(&nexus), 0);
    assert!(changed_in_answer(&nexus).is_empty());
    std::fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn more_than_squint_can_hold_is_refused_before_it_starts() {
    let many: Vec<Named> = (0..=MOST_SEQUENCES)
        .map(|i| (i.to_string(), b"ACGT".to_vec()))
        .collect();
    let long = named(&[("a", &"A".repeat(MOST_IN_ONE + 1)), ("b", "ACGT")]);
    let much: Vec<Named> = (0..=MOST_LETTERS / MOST_IN_ONE)
        .map(|i| (i.to_string(), vec![b'A'; MOST_IN_ONE]))
        .collect();
    for seqs in [many, long, much] {
        let why = align(&seqs).err().expect("refused");
        assert!(why.starts_with("Too much for SQUINT"), "{why}");
    }
    // and an answer too large to hold, as 1,400 unrelated proteins of 300 would give
    assert!(small_enough_to_show(1_000, 200_000, 1_000).is_ok());
    let why = small_enough_to_show(1_400, 420_000, 1_400).expect_err("too large");
    assert!(why.contains("1400 groups"), "{why}");
}

#[test]
fn a_long_row_of_alike_sequences_does_not_end_the_program() {
    let dir = folder("alike");
    let path = |n: &str| dir.join(n).to_string_lossy().into_owned();
    let core = random(4, 40, PROTEIN);
    let fasta: String = (0..12_000).map(|i| format!(">s{i}\n{core}\n")).collect();
    std::fs::write(path("in.fa"), fasta).unwrap();
    // a test's thread has 2 MiB of stack, which about 6,000 alike sequences fill
    assert_eq!(run(&args(&[&path("in.fa"), "-o", &path("out.fa")])), 0);
    std::fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn the_files_a_manifest_lists_are_not_written_over() {
    let dir = folder("manifest");
    let path = |n: &str| dir.join(n).to_string_lossy().into_owned();
    let core = random(6, 60, b"ACGT");
    std::fs::write(path("in.fa"), format!(">a\n{core}\n>b\n{core}\n")).unwrap();
    let archive = args(&[&path("in.fa"), "--mode", "dna", "-o", &path("gene1.hnex")]);
    assert_eq!(run(&archive), 0);
    let held = std::fs::read(path("gene1.hnex")).unwrap();
    for manifest in ["gene1.hnex\n", "# a comment\ng1\tgene1.hnex\thuman\n"] {
        std::fs::write(path("list.txt"), manifest).unwrap();
        for command in ["index", "search"] {
            let words = args(&[command, &path("list.txt"), "-o", &path("gene1.hnex")]);
            assert_eq!(run(&words), 1, "{command} {manifest:?}");
        }
    }
    assert_eq!(std::fs::read(path("gene1.hnex")).unwrap(), held);
    std::fs::remove_dir_all(&dir).unwrap();
}

#[cfg(unix)]
#[test]
fn an_input_under_another_name_is_not_written_into() {
    let dir = folder("hardlink");
    let path = |n: &str| dir.join(n).to_string_lossy().into_owned();
    let fasta = format!(">a first\n{0}\n>b\n{0}\n", random(7, 60, PROTEIN));
    std::fs::write(path("in.fa"), &fasta).unwrap();
    std::fs::hard_link(path("in.fa"), path("same.fa")).unwrap();
    assert_eq!(run(&args(&[&path("in.fa"), "-o", &path("same.fa")])), 1);
    assert_eq!(std::fs::read_to_string(path("in.fa")).unwrap(), fasta);
    std::fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn a_nexus_name_with_a_blank_is_not_said_to_have_changed() {
    let dir = folder("nexus");
    let path = |n: &str| dir.join(n).to_string_lossy().into_owned();
    let core = random(8, 48, PROTEIN);
    let nexus = format!(
        "#NEXUS\nbegin data;\ndimensions ntax=2 nchar=48;\nformat datatype=protein;\nmatrix\n'Homo sapiens' {core}\n\
         'Mus musculus' {core}\n;\nend;\n"
    );
    std::fs::write(path("in.nex"), nexus).unwrap();
    let words = args(&[&path("in.nex"), "-o", &path("out.fa")]);
    assert_eq!(run(&words), 0);
    assert_eq!(changed_in_answer(&words), Vec::<String>::new());
    std::fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn a_character_of_more_than_one_byte_is_refused_not_cut_in_two() {
    let core = random(7, 70, PROTEIN);
    // a non-breaking space, as text copied out of a document has, and an accented letter
    for stray in ["\u{a0}", "é"] {
        let copied = format!("{}{stray}{}", &core[..33], &core[33..]);
        let seqs = named(&[("clean", &core), ("copied", &copied), ("short", &core[5..])]);
        let why = align(&seqs).err().expect(stray);
        assert!(why.starts_with("copied holds a character"), "{why}");
    }
}
