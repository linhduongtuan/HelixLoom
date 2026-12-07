use super::*;

fn seq(parts: &[(&str, usize)]) -> Vec<u8> {
    parts
        .iter()
        .flat_map(|&(s, n)| s.bytes().cycle().take(n).collect::<Vec<u8>>())
        .collect()
}

#[test]
fn a_run_of_n_splits_a_scaffold_into_scaftigs_and_gaps_in_order() {
    let s = seq(&[("A", 10), ("N", 5), ("C", 7), ("n", 3), ("G", 4)]);
    assert_eq!(
        parts(&s, 1),
        [
            Part::Seq { from: 0, to: 10 },
            Part::Gap { from: 10, to: 15 },
            Part::Seq { from: 15, to: 22 },
            Part::Gap { from: 22, to: 25 },
            Part::Seq { from: 25, to: 29 },
        ]
    );
    assert_eq!(parts(&s, 1).iter().map(Part::len).sum::<usize>(), s.len());
}

#[test]
fn a_run_shorter_than_the_least_gap_stays_in_the_scaftig() {
    let s = seq(&[("A", 10), ("N", 2), ("C", 7), ("N", 3), ("G", 4)]);
    assert_eq!(
        parts(&s, 3),
        [
            Part::Seq { from: 0, to: 19 },
            Part::Gap { from: 19, to: 22 },
            Part::Seq { from: 22, to: 26 },
        ]
    );
    // a least gap of 0 is read as 1
    assert_eq!(parts(&s, 0), parts(&s, 1));
    assert_eq!(parts(&s, 4).len(), 1);
}

#[test]
fn runs_at_the_ends_are_gaps_with_one_side_and_so_cannot_be_bridged() {
    let s = seq(&[("N", 4), ("A", 10), ("N", 6), ("C", 9), ("N", 2)]);
    let p = parts(&s, 1);
    assert_eq!(p.len(), 5);
    let bridged: Vec<bool> = (0..p.len()).map(|i| bridgeable(&p, i)).collect();
    assert_eq!(bridged, [false, false, true, false, false]);
}

#[test]
fn a_scaffold_with_no_gap_is_one_scaftig_and_one_of_only_n_is_one_gap() {
    assert_eq!(parts(b"ACGTACGT", 1), [Part::Seq { from: 0, to: 8 }]);
    assert_eq!(parts(b"NNNN", 1), [Part::Gap { from: 0, to: 4 }]);
    assert!(parts(b"", 1).is_empty());
    assert!(!bridgeable(&parts(b"NNNN", 1), 0));
}
