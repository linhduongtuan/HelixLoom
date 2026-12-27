use super::sim::{genome, other, Rng};
use crate::seq::dna::revcom;
use crate::seq::polypolish::cli::run_inner;
use std::path::PathBuf;

struct Dir(PathBuf);

impl Dir {
    fn new(name: &str) -> Dir {
        let d = std::env::temp_dir().join(format!("polypolish-{name}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&d);
        std::fs::create_dir_all(&d).unwrap();
        Dir(d)
    }

    fn put(&self, name: &str, bytes: impl AsRef<[u8]>) -> String {
        let p = self.0.join(name);
        std::fs::write(&p, bytes).unwrap();
        p.to_string_lossy().into_owned()
    }

    fn at(&self, name: &str) -> String {
        self.0.join(name).to_string_lossy().into_owned()
    }

    fn text(&self, name: &str) -> String {
        std::fs::read_to_string(self.0.join(name)).unwrap_or_default()
    }
}

impl Drop for Dir {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

fn args(a: &[&str]) -> Vec<String> {
    a.iter().map(|s| s.to_string()).collect()
}

fn fasta(name: &str, bases: &[u8]) -> String {
    format!(">{name}\n{}\n", String::from_utf8_lossy(bases))
}

/// The bases of the first record of a FASTA file's text.
fn bases_of(text: &str) -> Vec<u8> {
    text.lines()
        .filter(|l| !l.starts_with('>'))
        .flat_map(|l| l.bytes())
        .collect()
}

/// A genome of two copies of a 300-base repeat between unique stretches, and 40-fold paired reads from it (fragments of 300 bases,
/// reads of 100, from both strands, without errors), as FASTQ text.
fn genome_and_pairs() -> (Vec<u8>, String, String) {
    let u = genome(1400, 51);
    let r = genome(300, 52);
    let mut g = u[..500].to_vec();
    g.extend(&r);
    g.extend(&u[500..900]);
    g.extend(&r);
    g.extend(&u[900..]);
    let mut rng = Rng::new(53);
    let (mut one, mut two) = (String::new(), String::new());
    let count = 40 * g.len() / 200;
    for i in 0..count {
        let start = rng.below(g.len() - 300 + 1);
        let fragment = g[start..start + 300].to_vec();
        let (head, tail) = (fragment[..100].to_vec(), revcom(&fragment[200..]));
        // half the fragments the other way round
        let (a, b) = if rng.below(2) == 0 {
            (head, tail)
        } else {
            (tail, head)
        };
        for (text, bases, end) in [(&mut one, &a, 1), (&mut two, &b, 2)] {
            text.push_str(&format!(
                "@f{i}/{end}\n{}\n+\n{}\n",
                String::from_utf8_lossy(bases),
                "I".repeat(bases.len())
            ));
        }
    }
    (g, one, two)
}

#[test]
fn run_puts_right_two_errors_one_of_them_in_a_repeat() {
    let (truth, r1, r2) = genome_and_pairs();
    let mut draft = truth.clone();
    // base 250 is in a unique stretch, and base 1350 is in the middle of the second copy of the repeat (copies are at 500 and 1200)
    draft[250] = other(draft[250]);
    draft[1350] = other(draft[1350]);
    let d = Dir::new("run");
    let (draft_file, r1f, r2f) = (
        d.put("draft.fa", fasta("chr desc", &draft)),
        d.put("r1.fq", r1),
        d.put("r2.fq", r2),
    );
    let out = d.at("out.fa");
    let said = run_inner(&args(&[
        "run",
        &draft_file,
        "-1",
        &r1f,
        "-2",
        &r2f,
        "-o",
        &out,
    ]))
    .unwrap();
    let written = d.text("out.fa");
    assert_eq!(bases_of(&written), truth);
    assert!(written.starts_with(">chr desc polypolish\n"), "{written}");
    assert!(
        said.iter().any(|l| l.contains("2 bases changed")),
        "{said:?}"
    );
}

#[test]
fn map_filter_and_polish_apart_give_the_same_and_the_filter_only_adds_a_tag() {
    let (truth, r1, r2) = genome_and_pairs();
    let mut draft = truth.clone();
    draft[250] = other(draft[250]);
    draft[1350] = other(draft[1350]);
    let d = Dir::new("apart");
    let (draft_file, r1f, r2f) = (
        d.put("draft.fa", fasta("chr", &draft)),
        d.put("r1.fq", r1),
        d.put("r2.fq", r2),
    );
    run_inner(&args(&["map", &draft_file, &r1f, "-o", &d.at("a1.sam")])).unwrap();
    run_inner(&args(&["map", &draft_file, &r2f, "-o", &d.at("a2.sam")])).unwrap();
    let said = run_inner(&args(&[
        "filter",
        "--in1",
        &d.at("a1.sam"),
        "--in2",
        &d.at("a2.sam"),
        "--out1",
        &d.at("f1.sam"),
        "--out2",
        &d.at("f2.sam"),
    ]))
    .unwrap();
    let (before, after) = (d.text("a1.sam"), d.text("f1.sam"));
    assert_eq!(before.lines().count(), after.lines().count());
    let failed: Vec<&str> = after
        .lines()
        .filter(|l| l.ends_with("\tZP:Z:fail"))
        .collect();
    assert!(
        !failed.is_empty(),
        "the repeat's reads have places that their mates rule out: {said:?}"
    );
    for (b, a) in before.lines().zip(after.lines()) {
        assert!(a == b || a == format!("{b}\tZP:Z:fail"), "{b} / {a}");
    }
    run_inner(&args(&[
        "polish",
        &draft_file,
        &d.at("f1.sam"),
        &d.at("f2.sam"),
        "-o",
        &d.at("out.fa"),
        "--debug",
        &d.at("debug.tsv"),
    ]))
    .unwrap();
    assert_eq!(bases_of(&d.text("out.fa")), truth);
    assert!(d.text("debug.tsv").starts_with("name\tpos\tbase\t"));
}

#[test]
fn an_orientation_that_no_pair_has_is_said_so() {
    let (_, r1, r2) = genome_and_pairs();
    let draft = genome_and_pairs().0;
    let d = Dir::new("orient");
    let (draft_file, r1f, r2f) = (
        d.put("draft.fa", fasta("chr", &draft)),
        d.put("r1.fq", r1),
        d.put("r2.fq", r2),
    );
    run_inner(&args(&["map", &draft_file, &r1f, "-o", &d.at("a1.sam")])).unwrap();
    run_inner(&args(&["map", &draft_file, &r2f, "-o", &d.at("a2.sam")])).unwrap();
    let said = run_inner(&args(&[
        "filter",
        "--orientation",
        "rf",
        "--in1",
        &d.at("a1.sam"),
        "--in2",
        &d.at("a2.sam"),
        "--out1",
        &d.at("f1.sam"),
        "--out2",
        &d.at("f2.sam"),
    ]))
    .unwrap();
    assert!(
        said.iter()
            .any(|l| l.contains("Rf") && l.contains("no alignment is taken away")),
        "{said:?}"
    );
    assert_eq!(
        d.text("a1.sam").lines().count(),
        d.text("f1.sam").lines().count()
    );
}

#[test]
fn a_range_of_percentiles_out_of_order_is_refused_before_any_file_is_read() {
    for line in [
        vec![
            "filter", "--in1", "a", "--in2", "b", "--out1", "c", "--out2", "d", "--low", "50",
            "--high", "10",
        ],
        vec![
            "run", "draft.fa", "-1", "r1.fq", "-2", "r2.fq", "--high", "101",
        ],
    ] {
        let e = run_inner(&args(&line)).unwrap_err();
        assert!(e.contains("percentile"), "{line:?}: {e}");
    }
}

#[test]
fn an_output_that_is_an_input_is_refused_before_anything_is_written() {
    let d = Dir::new("guard");
    let draft = d.put("draft.fa", fasta("chr", &genome(500, 1)));
    let sam = d.put("a.sam", "@HD\tVN:1.6\n");
    for line in [
        args(&["polish", &draft, &sam, "-o", &draft]),
        args(&["polish", &draft, &sam, "-o", &sam]),
        args(&["polish", &draft, &sam, "--debug", &draft]),
        args(&[
            "filter",
            "--in1",
            &sam,
            "--in2",
            &sam,
            "--out1",
            &sam,
            "--out2",
            &d.at("o2.sam"),
        ]),
        args(&["map", &draft, &sam, "-o", &draft]),
    ] {
        let e = run_inner(&line).unwrap_err();
        assert!(e.contains("not written over"), "{e}");
    }
    assert_eq!(d.text("a.sam"), "@HD\tVN:1.6\n");
}

#[test]
fn bad_commands_options_and_numbers_are_errors_that_say_what_is_wrong() {
    for (line, word) in [
        (vec![], "polypolish"),
        (vec!["polish"], "ASSEMBLY"),
        (vec!["polish", "-d", "0", "a", "b"], "-d"),
        (vec!["polish", "-i", "0.8", "-v", "0.5", "a", "b"], "-i"),
        (vec!["polish", "-m", "many", "a", "b"], "-m"),
        (vec!["polish", "--nonsense", "a", "b"], "--nonsense"),
        (vec!["filter", "--in1", "a"], "--in2"),
        (
            vec![
                "filter",
                "--orientation",
                "sideways",
                "--in1",
                "a",
                "--in2",
                "b",
                "--out1",
                "c",
                "--out2",
                "d",
            ],
            "orientation",
        ),
        (vec!["run", "draft.fa"], "-1"),
        (vec!["run", "draft.fa", "-1", "r1.fq"], "-2"),
        (vec!["thing"], "thing"),
    ] {
        let e = run_inner(&args(&line)).unwrap_err();
        assert!(e.contains(word), "{line:?}: {e}");
    }
}

#[test]
fn a_sam_of_another_draft_is_an_error_that_names_the_contig() {
    let d = Dir::new("other");
    let draft = d.put("draft.fa", fasta("chr", &genome(300, 2)));
    let sam = d.put(
        "a.sam",
        format!(
            "r\t0\tplasmid\t5\t60\t20M\t*\t0\t0\t{}\t*\n",
            "A".repeat(20)
        ),
    );
    let e = run_inner(&args(&["polish", &draft, &sam])).unwrap_err();
    assert!(e.contains("plasmid"), "{e}");
}
