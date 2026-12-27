//! The command line and its files.

use super::*;

// ---- the command line -------------------------------------------------------------------------------------------------------

fn words(list: &[&str]) -> Vec<String> {
    list.iter().map(|s| (*s).to_string()).collect()
}

#[test]
fn the_options_are_read_as_getopt_reads_them() {
    let a = cli::parse(&words(&[
        "-c2",
        "-Rc",
        "5",
        "-12b",
        "-r",
        "0.8,0.4",
        "-n4",
        "--min-ovlp=500",
        "-m",
        "50",
        "-i0.1",
        "-s",
        "1500",
        "-h700",
        "-I",
        "0.9",
        "-g100",
        "-d9000",
        "-e2",
        "-F0.6",
        "-S",
        "7",
        "-psg",
        "-f",
        "reads.fq",
        "-o",
        "out.gfa",
        "in.paf",
    ]))
    .unwrap();
    let expected = Options {
        min_cover: 5,
        prefilter: true,
        skip_first: true,
        skip_second: true,
        both_given: true,
        max_drop: 0.8,
        min_drop: 0.4,
        rounds: 4,
        min_overlap: Some(500),
        min_match: 50,
        min_identity: 0.1,
        min_span: 1500,
        max_hang: 700,
        int_frac: 0.9,
        gap_fuzz: 100,
        bubble_dist: 9000,
        max_tip: 2,
        final_drop: 0.6,
        stage: 7,
    };
    assert_eq!(a.options, expected);
    assert_eq!((a.want, a.input.as_str()), (Output::Sg, "in.paf"));
    assert_eq!(a.reads.as_deref(), Some("reads.fq"));
    assert_eq!(a.out.as_deref(), Some("out.gfa"));
    // `-r` with one number sets the highest ratio only
    let a = cli::parse(&words(&["-r", "0.9", "-"])).unwrap();
    assert_eq!((a.options.max_drop, a.options.min_drop), (0.9, 0.5));
    assert_eq!((a.input.as_str(), a.want), ("-", Output::Ug));
    // `--` ends the options, so a file whose name starts with a dash can be named
    let a = cli::parse(&words(&["-c2", "--", "-in.paf"])).unwrap();
    assert_eq!((a.options.min_cover, a.input.as_str()), (2, "-in.paf"));
}

#[test]
fn what_cannot_be_asked_is_refused_with_a_reason() {
    let why = |list: &[&str], part: &str| {
        let said = cli::parse(&words(list)).err().expect(part);
        assert!(said.contains(part), "{list:?}: {said}");
    };
    // miniasm's -o is the least overlap: a number there is not taken for a file
    why(&["-o", "1000", "a.paf"], "--min-ovlp");
    why(&["-z", "a.paf"], "-z");
    why(&["--bandage", "a.paf"], "--bandage");
    why(&["-p", "gfa2", "a.paf"], "bed, paf, sg or ug");
    why(&["a.paf", "-n"], "value");
    why(&["a.paf", "b.paf"], "one PAF");
    why(&["-c3"], "PAF");
    why(&["-R", "-"], "twice");
    why(&["-f", "-", "a.paf"], "-f");
    why(&["-s", "-1", "a.paf"], "-s");
    why(&["-m", "99999999999", "a.paf"], "-m");
    why(&["-c0", "a.paf"], "-c");
    why(&["-n", "100000", "a.paf"], "-n");
    why(&["-i", "nan", "a.paf"], "-i");
    why(&["-F", "2", "a.paf"], "-F");
    why(&["-r", "0.7,x", "a.paf"], "-r");
    why(&["-p", "bed", "-12", "a.paf"], "selection");
    why(&["-p", "paf", "-S", "1", "a.paf"], "selection");
}

#[test]
fn files_are_read_packed_or_not_the_output_is_written_whole_and_never_over_an_input() {
    use std::io::Write as _;
    let dir = crate::pipeline::tools::work_folder("miniasm-cli").unwrap();
    let at = |name: &str| dir.join(name).display().to_string();
    let g = genome(25_000, 74);
    let places: Vec<(usize, usize, bool)> =
        (0..6).map(|i| (3000 * i, 10_000, i % 2 == 1)).collect();
    let paf = exact_paf(&places, 1);
    let mut packed = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
    packed.write_all(paf.as_bytes()).unwrap();
    std::fs::write(at("o.paf.gz"), packed.finish().unwrap()).unwrap();
    let fasta: String = exact_reads(&g, &places)
        .iter()
        .map(|r| format!(">{} a note\n{}\n", r.name, String::from_utf8_lossy(&r.seq)))
        .collect();
    std::fs::write(at("reads.fa"), &fasta).unwrap();

    let (paf_at, fa_at, out) = (at("o.paf.gz"), at("reads.fa"), at("out.gfa"));
    let (shown, said) =
        cli::run_inner(&words(&["-12", "-e1", "-f", &fa_at, "-o", &out, &paf_at])).unwrap();
    assert!(shown.is_empty());
    assert!(said.iter().any(|l| l.contains("25000 bases")), "{said:?}");
    let gfa = std::fs::read_to_string(&out).unwrap();
    let seq = gfa.split('\t').nth(2).unwrap().as_bytes();
    assert!(seq == g || seq == revcom(&g), "{}", seq.len());
    assert!(gfa.contains("a\tutg000001l\t3000\tr1\t-\t3000\n"));

    for input in [&paf_at, &fa_at] {
        let before = std::fs::read(input).unwrap();
        let why = cli::run_inner(&words(&["-f", &fa_at, "-o", input, &paf_at])).unwrap_err();
        assert!(why.contains("not written over"), "{why}");
        assert_eq!(std::fs::read(input).unwrap(), before);
    }
    // a failed run leaves no output behind
    std::fs::write(at("short.fa"), ">r0\nACGT\n").unwrap();
    let why = cli::run_inner(&words(&[
        "-12",
        "-f",
        &at("short.fa"),
        "-o",
        &at("never.gfa"),
        &paf_at,
    ]))
    .unwrap_err();
    assert!(why.contains("r0") && why.contains("4 bases"), "{why}");
    assert!(!dir.join("never.gfa").exists());
    let why = cli::run_inner(&words(&[&at("absent.paf")])).unwrap_err();
    assert!(why.contains("absent.paf"), "{why}");
    // -R needs a file that can be read a second time
    let why = cli::run_inner(&words(&["-R", &dir.display().to_string()])).unwrap_err();
    assert!(why.contains("twice"), "{why}");
    std::fs::remove_dir_all(dir).unwrap();
}
