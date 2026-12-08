use super::*;

fn msa(rows: &[&str]) -> Msa {
    Msa {
        names: (0..rows.len()).map(|i| format!("s{i}")).collect(),
        rows: rows.iter().map(|r| r.as_bytes().to_vec()).collect(),
    }
}

fn texts(m: &Msa) -> Vec<String> {
    m.rows
        .iter()
        .map(|r| String::from_utf8(r.clone()).unwrap())
        .collect()
}

fn gaps(max_gaps: f64) -> Rules {
    Rules {
        max_gaps,
        ..Rules::NONE
    }
}

const GAPPY: [&str; 4] = ["AC-GT", "AC-GA", "A--GT", "AG-TT"];

#[test]
fn rules_that_ask_for_nothing_change_nothing_not_even_a_column_of_gaps() {
    let m = msa(&GAPPY);
    let done = trim(&m, &Rules::NONE).unwrap();
    assert_eq!(done.msa, m);
    assert_eq!(done.columns, [0, 1, 2, 3, 4]);
    assert!(done.removed.is_empty());
}

#[test]
fn a_column_with_more_gaps_than_the_share_is_dropped_and_the_share_itself_stays() {
    let m = msa(&GAPPY);
    // the gap shares of the columns are 0, 1/4, 1, 0, 0
    for (share, kept) in [
        (0.5, vec![0, 1, 3, 4]),
        (0.25, vec![0, 1, 3, 4]),
        (0.2, vec![0, 3, 4]),
        (0.0, vec![0, 3, 4]),
    ] {
        let done = trim(&m, &gaps(share)).unwrap();
        assert_eq!(done.columns, kept, "{share}");
        assert_eq!(done.msa.names, m.names);
        for (row, original) in done.msa.rows.iter().zip(&m.rows) {
            let want: Vec<u8> = kept.iter().map(|&c| original[c]).collect();
            assert_eq!(row, &want);
        }
    }
    assert_eq!(
        texts(&trim(&m, &gaps(0.2)).unwrap().msa),
        ["AGT", "AGA", "AGT", "ATT"]
    );
}

#[test]
fn a_column_less_conserved_than_asked_is_dropped_by_residues_not_by_gaps() {
    // a column of one base, one of an even mix, and one with a gap that is all the same base otherwise
    let m = msa(&["AAA", "ACA", "AGA", "ATA", "ACA", "A-A"]);
    let rules = Rules {
        min_conservation: 0.5,
        ..Rules::NONE
    };
    let done = trim(&m, &rules).unwrap();
    assert_eq!(done.columns, [0, 2]);
    // protein, with its own alphabet
    let p = msa(&["MKV", "MLV", "MQV", "MRV", "MDV", "MEV"]);
    assert_eq!(trim(&p, &rules).unwrap().columns, [0, 2]);
    let one = msa(&["ACGT"]);
    assert!(trim(&one, &rules).unwrap_err().contains("at least two"));
}

#[test]
fn at_least_a_share_of_the_columns_is_kept_the_best_dropped_ones_coming_back() {
    let m = msa(&GAPPY);
    let keep = |share| Rules {
        keep_at_least: share,
        ..gaps(0.0)
    };
    // 3 are kept by the gap rule; 0.7 of 5 is 4: the one with the fewest gaps of the two that were dropped comes back
    assert_eq!(trim(&m, &keep(0.7)).unwrap().columns, [0, 1, 3, 4]);
    assert_eq!(trim(&m, &keep(1.0)).unwrap().columns, [0, 1, 2, 3, 4]);
    assert_eq!(
        trim(&m, &keep(0.5)).unwrap().columns,
        [0, 3, 4],
        "already more than that"
    );
    // equal gaps: the more conserved comes back
    let e = msa(&["AAC", "AAA", "AAG", "AAT"]);
    let rules = Rules {
        min_conservation: 0.99,
        keep_at_least: 0.5,
        ..Rules::NONE
    };
    assert_eq!(trim(&e, &rules).unwrap().columns, [0, 1]);
    let f = msa(&["ACA", "AAA", "ACA", "AAA"]);
    // column 0 is of one base, column 1 is half and half, column 2 is of one base too: 0 and 2 stay and 1 is dropped
    assert_eq!(
        trim(
            &f,
            &Rules {
                keep_at_least: 0.0,
                ..rules
            }
        )
        .unwrap()
        .columns,
        [0, 2]
    );
    assert_eq!(
        trim(
            &f,
            &Rules {
                keep_at_least: 1.0,
                ..rules
            }
        )
        .unwrap()
        .columns,
        [0, 1, 2]
    );
}

#[test]
fn a_sequence_that_covers_too_little_goes_and_then_the_columns_only_it_had() {
    let m = msa(&["A----T", "ACGTA-", "ACGTA-"]);
    let rules = Rules {
        min_coverage: 0.5,
        ..Rules::NONE
    };
    let done = trim(&m, &rules).unwrap();
    assert_eq!(done.removed, ["s0"]);
    assert_eq!(done.msa.names, ["s1", "s2"]);
    assert_eq!(
        done.columns,
        [0, 1, 2, 3, 4],
        "column 6 had a residue only in s0"
    );
    assert_eq!(texts(&done.msa), ["ACGTA", "ACGTA"]);
    // a share that is met exactly stays
    let exact = msa(&["ACGT", "AC--"]);
    let half = Rules {
        min_coverage: 0.5,
        ..Rules::NONE
    };
    assert!(trim(&exact, &half).unwrap().removed.is_empty());
    // coverage is judged on the columns kept, not on all of them
    let judged = msa(&["ACGTAC", "AC----"]);
    let both = Rules {
        max_gaps: 0.4,
        min_coverage: 0.9,
        ..Rules::NONE
    };
    let done = trim(&judged, &both).unwrap();
    assert_eq!(done.columns, [0, 1]);
    assert!(
        done.removed.is_empty(),
        "s1 covers all of the two columns kept, though a third of all"
    );
}

#[test]
fn what_cannot_be_trimmed_is_said() {
    let m = msa(&GAPPY);
    let why = |m: &Msa, rules: &Rules| trim(m, rules).unwrap_err();
    assert!(why(&m, &gaps(1.5)).contains("share from 0 to 1"));
    assert!(why(&m, &gaps(f64::NAN)).contains("share from 0 to 1"));
    let empty = Msa {
        names: Vec::new(),
        rows: Vec::new(),
    };
    assert!(why(&empty, &Rules::NONE).contains("empty"));
    let ragged = Msa {
        names: vec!["a".into(), "b".into()],
        rows: vec![b"ACG".to_vec(), b"AC".to_vec()],
    };
    assert!(why(&ragged, &Rules::NONE).contains("same length"));
    let no_column = msa(&["A-", "-A"]);
    assert!(why(&no_column, &gaps(0.0)).contains("No column is kept"));
    let no_row = Rules {
        min_coverage: 1.0,
        ..Rules::NONE
    };
    assert!(why(&no_column, &no_row).contains("No sequence is kept"));
}

#[test]
fn a_column_of_one_residue_scores_one_and_stays_at_a_threshold_of_one() {
    let m = msa(&["ACG-T-", "ACGAT-", "ACTAT-"]);
    let rules = Rules {
        min_conservation: 1.0,
        ..Rules::NONE
    };
    // the third column is G, G, T; the last has no residue at all
    assert_eq!(trim(&m, &rules).unwrap().columns, [0, 1, 3, 4]);
}
