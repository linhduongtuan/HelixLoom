use super::*;
use crate::seq::compleasm::testing::{genome, lineage, references};
#[cfg(unix)]
use std::os::unix::fs::PermissionsExt;

fn args(list: &[&str]) -> Vec<String> {
    list.iter().map(|s| s.to_string()).collect()
}

fn refused(list: &[&str]) -> String {
    run_inner(&args(list)).unwrap_err()
}

#[test]
fn what_is_asked_wrongly_is_refused_before_anything_is_read() {
    assert!(refused(&["g.fa"]).contains("--lineage"));
    assert!(refused(&["--lineage", "d"]).contains("Name the genome"));
    assert!(refused(&["--lineage", "d", "a", "b"]).contains("one genome"));
    assert!(
        refused(&["--lineage", "d", "--odb", "odb9", "g.fa"]).contains("odb10, odb12 or odb12.2")
    );
    assert!(refused(&["--lineage", "d", "--max-intron", "5", "g.fa"]).contains("--max-intron"));
    assert!(refused(&["--lineage", "d", "--what", "g.fa"]).contains("not an option"));
    assert!(refused(&["--lineage"]).contains("needs a value"));
    assert!(refused(&["--lineage", "/no/such/dir_odb12", "g.fa"]).contains("scores_cutoff"));
    // a flag with no value takes none
    assert!(refused(&["--lineage", "d", "--retrocopy=yes", "g.fa"]).contains("takes no value"));
}

#[test]
fn two_dashes_end_the_options_so_that_a_genome_can_be_named_like_one() {
    let a = parse(&args(&["--lineage", "d", "--", "-genome.fa"])).unwrap();
    assert_eq!(a.genome, "-genome.fa");
    // what comes after them is a file, not an option, and one genome only
    assert!(refused(&["--lineage", "d", "--", "--out", "x"]).contains("one genome"));
    assert!(parse(&args(&["--lineage", "d", "--", "a", "--"])).is_err());
}

#[test]
fn the_program_named_is_given_in_full_and_must_be_one_that_can_be_run() {
    assert!(find_hmmsearch(&Some("/no/such/hmmsearch".into()))
        .unwrap_err()
        .contains("is not a file"));
    #[cfg(unix)]
    {
        let dir = std::env::temp_dir().join(format!("helixloom-hmmsearch-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let file = dir.join("not-a-program");
        std::fs::write(&file, "x").unwrap();
        let named = Some(file.to_str().unwrap().to_string());
        assert!(find_hmmsearch(&named)
            .unwrap_err()
            .contains("cannot be run"));
        std::fs::set_permissions(&file, std::fs::Permissions::from_mode(0o755)).unwrap();
        assert!(find_hmmsearch(&named).unwrap().is_absolute());
        let _ = std::fs::remove_dir_all(&dir);
    }
}

#[cfg(unix)]
mod whole {
    use super::*;
    use std::os::unix::fs::PermissionsExt;

    /// A program that stands in for `hmmsearch`: it makes a table that has every sequence of the FASTA it is given covering the
    /// profile of 300 residues from 1 to its own length with a score of 200.
    fn stand_in(dir: &Path) -> PathBuf {
        let script = dir.join("hmmsearch");
        let body = "#!/bin/sh\nout=''\nprev=''\nfor a in \"$@\"; do\n  [ \"$prev\" = '--domtblout' ] && out=\"$a\"\n  prev=\"$a\"\n  last=\"$a\"\ndone\nawk '/^>/{if(n)print n, l; n=substr($1,2); l=0; next}{l+=length($0)} END{if(n)print n, l}' \"$last\" | while read n l; do\n  to=$l; [ \"$to\" -gt 300 ] && to=300\n  echo \"$n - $l gene - 300 1e-50 200.0 0.0 1 1 1e-40 1e-40 200.0 0.0 1 $to 1 $l 1 $l 0.99 desc\"\ndone > \"$out\"\n";
        std::fs::write(&script, body).unwrap();
        std::fs::set_permissions(&script, std::fs::Permissions::from_mode(0o755)).unwrap();
        script
    }

    #[test]
    fn a_made_up_genome_is_checked_and_its_files_are_written() {
        let (genome, proteins) = genome();
        let dir = lineage("cli", &references(&proteins));
        let work = dir.parent().unwrap().to_path_buf();
        let fasta: String = genome
            .names
            .iter()
            .zip(&genome.seqs)
            .map(|(n, s)| format!(">{n}\n{}\n", String::from_utf8_lossy(s)))
            .collect();
        let path = work.join("genome.fa");
        std::fs::write(&path, fasta).unwrap();
        let program = stand_in(&work);
        let out = work.join("out");
        let list = [
            "--lineage",
            dir.to_str().unwrap(),
            "--out",
            out.to_str().unwrap(),
            "--hmmsearch",
            program.to_str().unwrap(),
            "--retrocopy",
            path.to_str().unwrap(),
        ];
        let (shown, said) = run_inner(&args(&list)).unwrap();
        assert!(shown.contains("## lineage: mini_odb12\nS:33.33%, 2\nD:16.67%, 1\nR:16.67%, 1\nF:16.67%, 1\nI:0.00%, 0\nM:16.67%, 1\nN:6\n"), "{shown}");
        assert!(said
            .iter()
            .any(|l| l.contains("18 reference proteins aligned")));
        assert_eq!(
            std::fs::read_to_string(out.join("summary.txt")).unwrap(),
            shown
        );
        let table = std::fs::read_to_string(out.join("mini_odb12/full_table.tsv")).unwrap();
        assert_eq!(table.lines().count(), 1 + 1 + 1 + 1 + 2 + 1 + 2);
        assert!(table.contains("5at1\tMissing"));
        let busco =
            std::fs::read_to_string(out.join("mini_odb12/full_table_busco_format.tsv")).unwrap();
        assert!(busco.contains("1at1\tComplete\tc1\t"));
        let gff = std::fs::read_to_string(out.join("mini_odb12/detected_genes.gff")).unwrap();
        assert!(gff.starts_with("##gff-version 3\n") && gff.contains("Status=Retrocopy"));

        // the genome is not written over, nor is a program that cannot be found accepted, nor a lineage short of a profile
        let same = out.join("summary.txt");
        std::fs::copy(&path, &same).unwrap();
        let mut over = list.to_vec();
        *over.last_mut().unwrap() = same.to_str().unwrap();
        assert!(refused(&over).contains("is the genome"));
        // nor by way of a folder that is not there until the run makes it
        let around = out.join("not-yet").join("..");
        let mut by_way = list.to_vec();
        by_way[3] = around.to_str().unwrap();
        *by_way.last_mut().unwrap() = same.to_str().unwrap();
        let said = refused(&by_way);
        assert!(said.contains("is the genome"), "{said}");
        assert_eq!(std::fs::read(&same).unwrap(), std::fs::read(&path).unwrap());
        let mut missing = list.to_vec();
        missing[5] = "/no/such/hmmsearch";
        assert!(refused(&missing).contains("is not a file"));
        // a report whose place holds a folder is found out before the long part, which would here fail for another reason
        let table = out.join("mini_odb12/full_table.tsv");
        std::fs::remove_file(&table).unwrap();
        std::fs::create_dir(&table).unwrap();
        std::fs::write(&program, "#!/bin/sh\nexit 3\n").unwrap();
        let said = refused(&list);
        assert!(said.contains("not a plain file"), "{said}");
        std::fs::remove_dir(&table).unwrap();
        std::fs::remove_file(dir.join("hmms/3at1.hmm")).unwrap();
        assert!(refused(&list).contains("profile of 3at1"));
        let _ = std::fs::remove_dir_all(&work);
    }
}

/// The real programs: profiles made by `hmmbuild` from the reference proteins of each gene (they are all of one length, so the
/// alignment needs no gaps), and the real `hmmsearch` in the run. Not part of the usual run (HMMER is another project's program):
/// `cargo test --bin helixloom -- real_hmmsearch --ignored`.
#[test]
#[ignore = "needs HMMER 3 (hmmbuild and hmmsearch) installed"]
fn real_hmmsearch_calls_the_made_up_genome_as_the_stand_in_does() {
    use crate::seq::compleasm::testing::GENES;
    let hmmbuild = tools::locate(&["hmmbuild"]).expect("hmmbuild is installed");
    let hmmsearch = tools::locate(&["hmmsearch"]).expect("hmmsearch is installed");
    let (genome, proteins) = genome();
    let refs = references(&proteins);
    let dir = lineage("cli-real", &refs);
    let work = dir.parent().unwrap().to_path_buf();
    for gene in GENES {
        let aligned: String = refs
            .iter()
            .filter(|(n, _)| n.starts_with(gene))
            .map(|(n, s)| format!(">{n}\n{}\n", String::from_utf8_lossy(s)))
            .collect();
        let afa = work.join(format!("{gene}.afa"));
        std::fs::write(&afa, aligned).unwrap();
        let profile = dir.join("hmms").join(format!("{gene}.hmm"));
        tools::run(
            &hmmbuild,
            &[
                "--amino",
                "--informat",
                "afa",
                profile.to_str().unwrap(),
                afa.to_str().unwrap(),
            ],
            &work,
        )
        .unwrap();
    }
    let fasta: String = genome
        .names
        .iter()
        .zip(&genome.seqs)
        .map(|(n, s)| format!(">{n}\n{}\n", String::from_utf8_lossy(s)))
        .collect();
    let path = work.join("genome.fa");
    std::fs::write(&path, fasta).unwrap();
    let out = work.join("out");
    let (shown, _) = run_inner(&args(&[
        "--lineage",
        dir.to_str().unwrap(),
        "--out",
        out.to_str().unwrap(),
        "--hmmsearch",
        hmmsearch.to_str().unwrap(),
        "--retrocopy",
        path.to_str().unwrap(),
    ]))
    .unwrap();
    println!("{shown}");
    println!(
        "{}",
        std::fs::read_to_string(out.join("mini_odb12/full_table.tsv")).unwrap()
    );
    assert!(
        shown.contains(
            "S:33.33%, 2\nD:16.67%, 1\nR:16.67%, 1\nF:16.67%, 1\nI:0.00%, 0\nM:16.67%, 1\nN:6\n"
        ),
        "{shown}"
    );
    let _ = std::fs::remove_dir_all(&work);
}
