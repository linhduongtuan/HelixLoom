use super::*;
use std::path::PathBuf;

fn args(a: &[&str]) -> Vec<String> {
    a.iter().map(|s| s.to_string()).collect()
}

fn folder(name: &str) -> PathBuf {
    let dir =
        std::env::temp_dir().join(format!("helixloom-gfastats-{name}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

const TWO: &str = ">s1\nACGTACGTNNNNNacgt\n>s2\nGGCC\n";

/// A folder with the assembly, and a way to name files in it.
fn setup(name: &str) -> (PathBuf, impl Fn(&str) -> String) {
    let dir = folder(name);
    std::fs::write(dir.join("a.fa"), TWO).unwrap();
    let d = dir.clone();
    (dir, move |f: &str| d.join(f).to_string_lossy().into_owned())
}

fn said(a: &[&str]) -> String {
    String::from_utf8(run_inner(&args(a)).unwrap().0).unwrap()
}

fn refused(a: &[&str]) -> String {
    run_inner(&args(a)).unwrap_err()
}

#[test]
fn the_summary_is_written_when_nothing_else_is_asked() {
    let (dir, path) = setup("summary");
    let plain = said(&[&path("a.fa")]);
    assert!(
        plain.starts_with("+++Assembly summary+++\n# scaffolds: 2\n"),
        "{plain}"
    );
    let tab = said(&[&path("a.fa"), "30", "-t"]);
    assert!(
        tab.starts_with("Expected genome size\t30\n# scaffolds\t2\n"),
        "{tab}"
    );
    // asked for beside coordinates
    let both = said(&[&path("a.fa"), "-b", "s", "--stats"]);
    assert!(
        both.starts_with("s1\t0\t17\ns2\t0\t4\n+++Assembly"),
        "{both}"
    );
    std::fs::remove_dir_all(dir).unwrap();
}

#[test]
fn each_report_takes_the_place_of_the_summary() {
    let (dir, path) = setup("reports");
    let a = path("a.fa");
    for (flags, start) in [
        (&["-b", "a"][..], "s1\t1\t8\t1\tW"),
        (&["-s", "g"][..], "s1.2\t5\n"),
        (
            &["--path-report"][..],
            "Seq\tHeader\tComment\tTotal path length",
        ),
        (
            &["--segment-report"][..],
            "Seq\tHeader\tComment\tTotal segment length",
        ),
        (&["--nstar-report"][..], "Scaffold N10: 17\n"),
        (&["-o", "fasta"][..], TWO),
        (&["-o", "gfa"][..], "H\tVN:Z:1.2\n"),
    ] {
        let mut all = vec![a.as_str()];
        all.extend(flags);
        let out = said(&all);
        assert!(out.starts_with(start), "{flags:?}: {out}");
        assert!(!out.contains("+++"), "{flags:?}: {out}");
    }
    std::fs::remove_dir_all(dir).unwrap();
}

#[test]
fn files_are_written_packed_when_their_names_say_so() {
    let (dir, path) = setup("files");
    let (gz, gfa) = (path("b.fa.gz"), path("b.gfa"));
    let out = said(&[&path("a.fa"), "-o", &gz, &gfa]);
    // writing files, the summary is still said
    assert!(out.starts_with("+++Assembly summary+++"), "{out}");
    let bytes = std::fs::read(&gz).unwrap();
    assert_eq!(&bytes[..2], [0x1f, 0x8b]);
    assert_eq!(gzip::unpacked(bytes).unwrap(), TWO.as_bytes());
    assert!(std::fs::read_to_string(&gfa)
        .unwrap()
        .starts_with("H\tVN:Z:1.2"));
    // a packed input is read like any other
    assert!(said(&[&gz]).contains("# scaffolds: 2\n"));
    std::fs::remove_dir_all(dir).unwrap();
}

#[test]
fn the_input_is_never_written_over() {
    let (dir, path) = setup("over");
    let a = path("a.fa");
    assert!(refused(&[&a, "-o", &a]).contains("is the input"));
    assert_eq!(std::fs::read_to_string(&a).unwrap(), TWO);
    // before the input is named, `-o` takes one value: what follows is the input
    let x = parse(&args(&["-o", "out.gfa", "in.fa"])).unwrap();
    assert_eq!(
        (x.outputs, x.input.as_deref()),
        (vec!["out.gfa".to_string()], Some("in.fa"))
    );
    std::fs::remove_dir_all(dir).unwrap();
}

#[test]
fn an_error_leaves_no_file_behind() {
    let (dir, path) = setup("leaves");
    std::fs::write(dir.join("bare.gfa"), "S\ta\t*\tLN:i:3\n").unwrap();
    let (gfa, fa) = (path("o.gfa"), path("o.fa"));
    assert!(refused(&[&path("bare.gfa"), "-o", &gfa, &fa]).contains("has no bases"));
    assert!(!PathBuf::from(&gfa).exists());
    std::fs::remove_dir_all(dir).unwrap();
}

#[test]
fn the_changes_asked_for_are_made() {
    let (dir, path) = setup("changes");
    std::fs::write(dir.join("sak"), "RENAME s2 z\n").unwrap();
    std::fs::write(dir.join("keep"), "s1 0 8\ns2\n").unwrap();
    std::fs::write(dir.join("drop"), "s1 0 4\n").unwrap();
    std::fs::write(dir.join("order"), "z\ns1\n").unwrap();
    let out = said(&[
        &path("a.fa"),
        "-k",
        &path("sak"),
        "-i",
        &path("keep"),
        "-e",
        &path("drop"),
        "--sort",
        &path("order"),
        "-o",
        "fasta",
        "--line-length=2",
    ]);
    assert_eq!(out, ">z\nGG\nCC\n>s1\nAC\nGT\n");
    // one name, or a stretch of it as in BED
    assert_eq!(
        said(&[&path("a.fa"), "30", "s2", "-o", "fa"]),
        ">s2\nGGCC\n"
    );
    assert_eq!(said(&[&path("a.fa"), "s1:0-4", "-o", "fa"]), ">s1\nACGT\n");
    assert_eq!(
        said(&[
            &path("a.fa"),
            "--homopolymer-compress",
            "1",
            "s2",
            "-o",
            "fa"
        ]),
        ">s2\nGC\n"
    );
    std::fs::remove_dir_all(dir).unwrap();
}

#[test]
fn bad_options_are_named() {
    for (a, why) in [
        (&["-o", "fasta"][..], "Name the assembly"),
        (&["x.fa", "--nope"][..], "--nope is not an option"),
        (&["x.fa", "-b", "q"][..], "does not take 'q'"),
        (&["x.fa", "-s", "a"][..], "does not take 'a'"),
        (&["x.fa", "-o", "x.bam"][..], "an output is fasta"),
        (&["x.fa", "--stats=1"][..], "takes no value"),
        (&["x.fa", "--line-length", "x"][..], "needs a number"),
        (&["x.fa", "--homopolymer-compress", "0"][..], "1 or more"),
        (&["x.fa", "0"][..], "above 0"),
        (&["x.fa", "5", "n", "m"][..], "one argument too many"),
        (&["x.fa", "-k"][..], "needs a value"),
        (&["/no/such/file.fa"][..], "Could not read"),
    ] {
        let e = refused(a);
        assert!(e.contains(why), "{a:?}: {e}");
    }
}

#[test]
fn the_overlap_length_may_be_left_out() {
    let p = |a: &[&str]| parse(&args(a)).unwrap().overlaps;
    assert_eq!(p(&["x", "--discover-terminal-overlaps"]), Some(1000));
    assert_eq!(p(&["x", "--discover-terminal-overlaps", "40"]), Some(40));
    assert_eq!(
        p(&["x", "--discover-terminal-overlaps=7", "--stats"]),
        Some(7)
    );
}

#[test]
fn a_report_with_nothing_in_it_stays_empty() {
    let dir = folder("empty");
    std::fs::write(dir.join("a.fa"), ">a\nACGT\n").unwrap();
    let a = dir.join("a.fa").to_string_lossy().into_owned();
    assert_eq!(said(&[&a, "-b", "g"]), "");
    assert_eq!(said(&[&a, "-s", "g"]), "");
    std::fs::remove_dir_all(dir).unwrap();
}

#[test]
fn no_output_is_left_when_another_cannot_be_written() {
    let (dir, path) = setup("partial");
    let why = refused(&[&path("a.fa"), "-o", &path("ok.fa"), &path("no/such.gfa")]);
    assert!(why.contains("Could not write"), "{why}");
    let left: Vec<_> = std::fs::read_dir(&dir)
        .unwrap()
        .map(|e| e.unwrap().file_name())
        .collect();
    assert_eq!(left, ["a.fa"]);
    std::fs::remove_dir_all(dir).unwrap();
}

#[test]
fn another_name_of_the_input_is_not_written_through() {
    let (dir, path) = setup("link");
    std::fs::hard_link(path("a.fa"), path("same.fa")).unwrap();
    said(&[&path("a.fa"), "s2", "-o", &path("same.fa")]);
    assert_eq!(
        std::fs::read_to_string(path("same.fa")).unwrap(),
        ">s2\nGGCC\n"
    );
    assert_eq!(std::fs::read_to_string(path("a.fa")).unwrap(), TWO);
    std::fs::remove_dir_all(dir).unwrap();
}

#[test]
fn the_lists_of_changes_are_not_written_over() {
    let (dir, path) = setup("lists");
    let sak = path("changes.fa");
    std::fs::write(&sak, "RENAME s1 one\n").unwrap();
    let why = refused(&[&path("a.fa"), "-k", &sak, "-o", &sak]);
    assert!(why.contains("not written over"), "{why}");
    std::fs::remove_dir_all(dir).unwrap();
}

#[test]
fn an_overlap_length_that_cannot_be_looked_for_is_refused() {
    let why = refused(&["x.fa", "--discover-terminal-overlaps", "100000000000"]);
    assert!(why.contains("20000"), "{why}");
}

#[test]
fn only_a_plain_file_is_replaced() {
    let (dir, path) = setup("plain");
    std::fs::create_dir(dir.join("d.fa")).unwrap();
    let why = refused(&[&path("a.fa"), "-o", &path("d.fa")]);
    assert!(why.contains("not a plain file"), "{why}");
    // a file of the temporary name is someone's: it stays, and nothing is written
    let temp = format!("{}.{}.tmp", path("o.fa"), std::process::id());
    std::fs::write(&temp, "kept").unwrap();
    let why = refused(&[&path("a.fa"), "-o", &path("o.fa")]);
    assert!(why.contains("Could not write"), "{why}");
    assert_eq!(std::fs::read_to_string(&temp).unwrap(), "kept");
    assert!(!dir.join("o.fa").exists());
    std::fs::remove_dir_all(dir).unwrap();
}

#[test]
fn the_gaps_at_the_ends_are_removed_when_asked() {
    let dir = folder("terminal");
    let path = dir.join("t.fa").to_string_lossy().into_owned();
    std::fs::write(&path, ">t\nNNACGTNN\n").unwrap();
    assert_eq!(said(&[&path, "-o", "fasta"]), ">t\nNNACGTNN\n");
    assert_eq!(
        said(&[&path, "--remove-terminal-gaps", "-o", "fasta"]),
        ">t\nACGT\n"
    );
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn nothing_is_written_when_one_of_the_places_is_a_folder() {
    let dir = folder("put-folder");
    let old = dir.join("old.txt");
    std::fs::write(&old, "OLD").unwrap();
    let sub = dir.join("sub");
    std::fs::create_dir(&sub).unwrap();
    let (first, second) = (old.to_str().unwrap(), sub.to_str().unwrap());
    let said = put(&[(first, b"NEW".to_vec()), (second, b"X".to_vec())]).unwrap_err();
    assert!(said.contains("not a plain file"), "{said}");
    assert_eq!(std::fs::read_to_string(&old).unwrap(), "OLD");
    assert_eq!(
        std::fs::read_dir(&dir).unwrap().count(),
        2,
        "a file was left"
    );
}

#[test]
fn a_file_that_is_not_there_yet_is_known_by_its_folder_and_name_however_written() {
    let dir = folder("same");
    let at = |p: &str| format!("{}/{p}", dir.display());
    assert!(same_file(&at("out.fa"), &at("./out.fa")));
    assert!(same_file(&at("out.fa"), &at("OUT.fa")));
    assert!(same_file("no-such-file.fa", "./no-such-file.fa"));
    assert!(!same_file(&at("out.fa"), &at("other.fa")));
    std::fs::write(at("out.fa"), "x").unwrap();
    assert!(!same_file(&at("out.fa"), &at("other.fa")));
    // on a disk that does not tell cases apart, the one file under both
    if std::path::Path::new(&at("OUT.fa")).exists() {
        assert!(same_file(&at("out.fa"), &at("OUT.fa")));
    }
}

#[test]
fn an_output_with_no_name_is_refused_before_anything_is_written() {
    let dir = folder("put-empty");
    let old = dir.join("old.txt");
    std::fs::write(&old, "OLD").unwrap();
    let first = old.to_str().unwrap();
    let said = put(&[(first, b"NEW".to_vec()), ("", b"X".to_vec())]).unwrap_err();
    assert!(said.contains("empty name"), "{said}");
    assert_eq!(std::fs::read_to_string(&old).unwrap(), "OLD");
}

#[test]
fn two_names_that_the_disk_holds_as_one_lose_neither_output() {
    let dir = folder("put-one");
    let at = |p: &str| format!("{}/{p}", dir.display());
    // another case, and the same letter written as one code or as two
    for (a, b) in [("x.fa", "X.FA"), ("\u{e9}.fa", "e\u{301}.fa")] {
        std::fs::write(at(a), "probe").unwrap();
        let one = std::path::Path::new(&at(b)).exists();
        std::fs::remove_file(at(a)).unwrap();
        let done = put(&[(&at(a), b"first".to_vec()), (&at(b), b"second".to_vec())]);
        assert_eq!(done.is_err(), one, "{a} {b}: {done:?}");
        if !one {
            assert_eq!(std::fs::read(at(a)).unwrap(), b"first");
        }
        let _ = (std::fs::remove_file(at(a)), std::fs::remove_file(at(b)));
        assert_eq!(
            std::fs::read_dir(&dir).unwrap().count(),
            0,
            "a file was left"
        );
    }
    // the very same output asked for twice is written once
    put(&[(&at("y"), b"same".to_vec()), (&at("y"), b"same".to_vec())]).unwrap();
    assert_eq!(std::fs::read(at("y")).unwrap(), b"same");
}
