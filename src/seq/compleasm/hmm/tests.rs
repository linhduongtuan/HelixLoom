use super::*;

/// A line of the table in the order of the HMMER 3.4 User's Guide: target (a sequence), its length, the profile and its length,
/// the score of the whole sequence, and the domain's stretch of the profile.
fn row(target: &str, tlen: usize, qlen: usize, score: f64, from: usize, to: usize) -> String {
    format!(
        "{target} - {tlen} 1000at4751 - {qlen} 1e-30 {score} 0.0 1 1 1e-20 1e-20 {score} 0.0 {from} {to} 1 {tlen} 1 {tlen} 0.95 gene\n"
    )
}

fn candidate(protein: &str, length: usize) -> (Hit, Vec<u8>) {
    let hit = Hit {
        protein: protein.into(),
        p_start: 0,
        p_end: length,
        contig: "c".into(),
        start: 0,
        end: 3 * length,
        strand: '+',
        score: 100,
        identity: 0.9,
        introns: 0,
        frameshifts: 0,
        mapped: 0,
        model_len: 0,
        translated_len: 0,
        exons: Vec::new(),
    };
    (hit, vec![b'A'; length])
}

#[test]
fn the_profile_covered_is_the_union_of_the_stretches_each_counted_as_to_minus_from() {
    assert_eq!(covered(vec![]), 0);
    assert_eq!(covered(vec![(1, 11)]), 10);
    // apart, overlapping, touching, and one inside another
    assert_eq!(covered(vec![(50, 60), (1, 11)]), 20);
    assert_eq!(covered(vec![(1, 11), (5, 21)]), 20);
    assert_eq!(covered(vec![(1, 11), (11, 21)]), 20);
    assert_eq!(covered(vec![(1, 100), (10, 20)]), 99);
}

#[test]
fn the_table_is_read_into_one_record_a_sequence_with_its_domains_merged() {
    let text = format!(
        "# a comment\n\n{}{}{}",
        row("a0", 300, 400, 90.5, 1, 101),
        row("a0", 300, 400, 90.5, 101, 201),
        row("a1", 120, 400, 40.0, 5, 15)
    );
    let found = parse_search(&text).unwrap();
    assert_eq!(found.len(), 2);
    assert_eq!(
        found[0],
        Found {
            target: "a0".into(),
            translated_len: 300,
            model_len: 400,
            score: 90.5,
            mapped: 200
        }
    );
    assert_eq!((found[1].target.as_str(), found[1].mapped), ("a1", 10));
    assert_eq!(parse_search("# only comments\n").unwrap(), []);
}

#[test]
fn a_table_that_does_not_read_is_refused_with_its_line() {
    assert!(parse_search("a0 - 300 x - 400\n")
        .unwrap_err()
        .contains("Line 1"));
    assert!(parse_search(&row("a0", 300, 400, 9.0, 0, 5))
        .unwrap_err()
        .contains("0-5"));
    assert!(parse_search(&row("a0", 300, 400, 9.0, 1, 401))
        .unwrap_err()
        .contains("1-401"));
    assert!(parse_search(&row("a0", 300, 400, 9.0, 9, 5))
        .unwrap_err()
        .contains("9-5"));
    let bad_score = row("a0", 300, 400, 9.0, 1, 5).replace(" 9 ", " nan ");
    assert!(parse_search(&bad_score).unwrap_err().contains("field 8"));
}

/// Run `confirm` with a fixed table, noting the FASTA it was asked to search.
fn confirmed(
    candidates: Vec<(Hit, Vec<u8>)>,
    cutoff: f64,
    table: String,
) -> (Result<Vec<Hit>, String>, String) {
    let mut asked = String::new();
    let got = confirm(candidates, cutoff, &mut |fasta| {
        asked = fasta.to_string();
        Ok(table.clone())
    });
    (got, asked)
}

#[test]
fn only_the_alignments_of_the_best_protein_that_reach_the_cutoff_stay_with_the_profiles_numbers() {
    let cs = vec![
        candidate("g_1", 300),
        candidate("g_2", 310),
        candidate("g_1", 280),
    ];
    let table = format!(
        "{}{}{}",
        row("a1", 310, 400, 120.0, 1, 301),
        row("a0", 300, 400, 100.0, 1, 201),
        row("a2", 280, 400, 80.0, 1, 101)
    );
    // g_2 scores best: only its alignment is the gene's, whatever g_1 reaches
    let (got, asked) = confirmed(cs.clone(), 90.0, table.clone());
    assert_eq!(
        asked,
        ">a0\n".to_string()
            + &"A".repeat(300)
            + "\n>a1\n"
            + &"A".repeat(310)
            + "\n>a2\n"
            + &"A".repeat(280)
            + "\n"
    );
    let hits = got.unwrap();
    assert_eq!(hits.len(), 1);
    assert_eq!(
        (
            hits[0].protein.as_str(),
            hits[0].mapped,
            hits[0].model_len,
            hits[0].translated_len
        ),
        ("g_2", 300, 400, 310)
    );
    // the score a hit must reach is the gene's: g_2 at 120 does not reach 130, and then nothing of the gene is left
    assert!(confirmed(cs.clone(), 130.0, table).0.unwrap().is_empty());
    // with g_1 the best, both its alignments stay when both reach the cutoff, in the order given, and one that does not is dropped
    let table = format!(
        "{}{}{}",
        row("a2", 280, 400, 150.0, 1, 51),
        row("a0", 300, 400, 100.0, 1, 201),
        row("a1", 310, 400, 50.0, 1, 5)
    );
    assert_eq!(
        confirmed(cs.clone(), 90.0, table.clone())
            .0
            .unwrap()
            .iter()
            .map(|h| (h.p_end, h.mapped))
            .collect::<Vec<_>>(),
        [(300, 200), (280, 50)]
    );
    assert_eq!(confirmed(cs, 120.0, table).0.unwrap().len(), 1);
}

#[test]
fn nothing_found_or_nothing_to_search_is_no_hit_and_a_wrong_answer_is_an_error() {
    assert!(confirmed(vec![candidate("g_1", 300)], 0.0, String::new())
        .0
        .unwrap()
        .is_empty());
    let mut called = false;
    assert!(confirm(vec![], 0.0, &mut |_| {
        called = true;
        Ok(String::new())
    })
    .unwrap()
    .is_empty());
    assert!(!called, "an empty gene is not searched");
    let cs = || vec![candidate("g_1", 300)];
    assert!(confirmed(cs(), 0.0, row("zz", 300, 400, 90.0, 1, 5))
        .0
        .unwrap_err()
        .contains("not searched"));
    assert!(confirmed(cs(), 0.0, row("a0", 299, 400, 90.0, 1, 5))
        .0
        .unwrap_err()
        .contains("length of 299"));
    let failed = confirm(cs(), 0.0, &mut |_| Err("hmmsearch stopped".into()));
    assert_eq!(failed.unwrap_err(), "hmmsearch stopped");
}

#[cfg(unix)]
#[test]
fn a_program_is_run_with_the_profile_and_the_table_is_read_back() {
    use std::os::unix::fs::PermissionsExt;
    let dir = tools::work_folder("compleasm-hmm").unwrap();
    let script = dir.join("hmmsearch");
    let table = dir.join("fixture.tbl");
    std::fs::write(&table, row("a0", 5, 10, 33.0, 1, 6)).unwrap();
    let body = format!(
        "#!/bin/sh\nout=''\nprev=''\nfor a in \"$@\"; do\n  [ \"$prev\" = '--domtblout' ] && out=\"$a\"\n  prev=\"$a\"\ndone\ncp '{}' \"$out\"\n",
        table.display()
    );
    std::fs::write(&script, body).unwrap();
    std::fs::set_permissions(&script, std::fs::Permissions::from_mode(0o755)).unwrap();
    let text = run_hmmsearch(&script, Path::new("x.hmm"), ">a0\nAAAAA\n").unwrap();
    assert_eq!(parse_search(&text).unwrap()[0].score, 33.0);
    std::fs::write(&script, "#!/bin/sh\nexit 0\n").unwrap();
    assert!(run_hmmsearch(&script, Path::new("x.hmm"), ">a0\nA\n")
        .unwrap_err()
        .contains("no table"));
    std::fs::write(&script, "#!/bin/sh\necho broken >&2\nexit 2\n").unwrap();
    assert!(run_hmmsearch(&script, Path::new("x.hmm"), ">a0\nA\n")
        .unwrap_err()
        .contains("broken"));
    let _ = std::fs::remove_dir_all(&dir);
}
