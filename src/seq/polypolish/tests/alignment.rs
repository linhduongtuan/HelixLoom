use crate::seq::polypolish::alignment::{items, text, trim, Item, Outcome, GAP};
use crate::seq::variants::sam::parse_cigar;

fn go(cigar: &str, pos: usize, read: &str, asm: &str, max: usize) -> Result<Outcome, String> {
    items(
        &parse_cigar(cigar).unwrap(),
        pos,
        read.as_bytes(),
        asm.as_bytes(),
        max,
    )
}

fn got(cigar: &str, pos: usize, read: &str, asm: &str, max: usize) -> Vec<Item> {
    match go(cigar, pos, read, asm, max).unwrap() {
        Outcome::Items(v) => v,
        other => panic!("not items: {other:?}"),
    }
}

fn item(pos: usize, sym: u8) -> Item {
    Item {
        pos,
        sym,
        ins: None,
    }
}

#[test]
fn a_perfect_alignment_gives_one_item_for_each_base() {
    let v = got("5M", 0, "ACGTA", "ACGTA", 10);
    let syms: Vec<u8> = v.iter().map(|i| i.sym).collect();
    assert_eq!(syms, [0, 1, 2, 3, 0]);
    assert_eq!(v.iter().map(|i| i.pos).collect::<Vec<_>>(), [0, 1, 2, 3, 4]);
    assert!(v.iter().all(|i| i.ins.is_none()));
}

#[test]
fn the_item_of_a_mismatch_holds_the_reads_base_and_counts_as_an_error() {
    let v = got("5M", 0, "ACCTA", "ACGTA", 1);
    assert_eq!(v[2].sym, 1);
    assert_eq!(go("5M", 0, "ACCTA", "ACGTA", 0), Ok(Outcome::TooManyErrors));
}

#[test]
fn a_read_base_over_an_n_of_the_draft_is_a_mismatch_that_still_votes() {
    // so that reads can put a base where the draft has an N
    let v = got("5M", 0, "ACAGT", "ACNGT", 1);
    assert_eq!(v[2].sym, 0);
    assert_eq!(go("5M", 0, "ACAGT", "ACNGT", 0), Ok(Outcome::TooManyErrors));
}

#[test]
fn a_gap_longer_than_the_most_errors_is_refused_whole() {
    let draft = "A".repeat(104);
    assert_eq!(
        go("2M100D2M", 0, "ACGT", &draft, 3),
        Ok(Outcome::TooManyErrors)
    );
    assert_eq!(
        go("2M100I2M", 0, &"A".repeat(104), &draft, 3),
        Ok(Outcome::TooManyErrors)
    );
}

#[test]
fn an_alignment_starts_where_the_cigar_says_in_the_draft() {
    let v = got("3M", 2, "GTA", "ACGTAC", 0);
    assert_eq!(v.iter().map(|i| i.pos).collect::<Vec<_>>(), [2, 3, 4]);
}

#[test]
fn an_inserted_base_is_put_on_the_base_before_it() {
    let v = got("3M1I2M", 0, "ACGTTA", "ACGTA", 10);
    assert_eq!(v.len(), 5);
    assert_eq!(v[2].ins.as_deref(), Some(&b"T"[..]));
    assert_eq!(text(&v[2]), b"GT");
    assert_eq!(text(&v[1]), b"C");
}

#[test]
fn a_deleted_base_gives_a_gap_at_each_base_of_the_draft_it_takes() {
    let v = got("2M2D2M", 0, "ACAC", "ACGTAC", 10);
    let syms: Vec<u8> = v.iter().map(|i| i.sym).collect();
    assert_eq!(syms, [0, 1, GAP, GAP, 0, 1]);
    assert_eq!(
        v.iter().map(|i| i.pos).collect::<Vec<_>>(),
        [0, 1, 2, 3, 4, 5]
    );
    assert_eq!(text(&v[2]), b"-");
}

#[test]
fn an_insertion_before_the_first_base_has_nothing_to_hang_on_and_is_dropped() {
    let v = got("1I3M", 0, "TACG", "ACGT", 10);
    assert_eq!(v.len(), 3);
    assert!(v.iter().all(|i| i.ins.is_none()));
    // but it is an error of the alignment
    assert_eq!(go("1I3M", 0, "TACG", "ACGT", 0), Ok(Outcome::TooManyErrors));
}

#[test]
fn a_base_that_is_not_a_base_gives_no_vote_and_is_a_mismatch() {
    let v = got("4M", 0, "ANGT", "ACGT", 1);
    assert_eq!(v.iter().map(|i| i.pos).collect::<Vec<_>>(), [0, 2, 3]);
    assert_eq!(go("4M", 0, "ANGT", "ACGT", 0), Ok(Outcome::TooManyErrors));
}

#[test]
fn an_insertion_with_an_n_takes_the_base_before_it_away() {
    let v = got("2M1I2M", 0, "ACNGT", "ACGT", 10);
    assert_eq!(v.iter().map(|i| i.pos).collect::<Vec<_>>(), [0, 2, 3]);
}

#[test]
fn a_draft_in_small_letters_is_compared_in_capitals() {
    let v = got("4M", 0, "ACGT", "acgt", 0);
    assert_eq!(v.len(), 4);
}

#[test]
fn clipped_spliced_and_padded_alignments_are_not_end_to_end() {
    for cigar in ["2S3M", "3M2S", "2H3M", "3M2H", "2M3N2M", "2M1P2M"] {
        let len: usize = parse_cigar(cigar)
            .unwrap()
            .iter()
            .filter(|(op, _)| matches!(op, 'M' | 'S'))
            .map(|c| c.1)
            .sum();
        let read = "A".repeat(len);
        let asm = "A".repeat(12);
        assert_eq!(
            go(cigar, 0, &read, &asm, 10),
            Ok(Outcome::NotEndToEnd),
            "{cigar}"
        );
    }
    assert_eq!(go("*", 0, "ACG", "ACGT", 10), Ok(Outcome::NotEndToEnd));
}

#[test]
fn the_most_errors_is_a_count_of_mismatches_and_inserted_and_deleted_bases() {
    // 11 mismatches
    let asm = "A".repeat(30);
    let read = format!("{}{}", "C".repeat(11), "A".repeat(19));
    assert_eq!(go("30M", 0, &read, &asm, 10), Ok(Outcome::TooManyErrors));
    assert!(matches!(
        go("30M", 0, &read, &asm, 11),
        Ok(Outcome::Items(_))
    ));
    // a deletion of 3 bases is 3 errors, an insertion of 2 bases is 2
    assert_eq!(
        go("4M3D4M", 0, "ACGTACGT", "ACGTTTTACGT", 2),
        Ok(Outcome::TooManyErrors)
    );
    assert!(matches!(
        go("4M3D4M", 0, "ACGTACGT", "ACGTTTTACGT", 3),
        Ok(Outcome::Items(_))
    ));
    assert_eq!(
        go("4M2I4M", 0, "ACGTGGACGT", "ACGTACGT", 1),
        Ok(Outcome::TooManyErrors)
    );
    assert!(matches!(
        go("4M2I4M", 0, "ACGTGGACGT", "ACGTACGT", 2),
        Ok(Outcome::Items(_))
    ));
}

#[test]
fn a_read_that_is_not_as_long_as_its_cigar_is_an_error() {
    assert!(go("5M", 0, "ACG", "ACGTACGT", 10).is_err());
}

#[test]
fn an_alignment_that_runs_off_the_draft_is_an_error() {
    assert!(go("5M", 3, "ACGTA", "ACGTAC", 10).is_err());
}

fn syms(v: &[Item]) -> Vec<u8> {
    v.iter().map(|i| i.sym).collect()
}

#[test]
fn trimming_takes_the_last_base_as_often_as_it_is_there_and_one_more() {
    let mut v: Vec<Item> = [0u8, 1, 3, 3, 3]
        .iter()
        .enumerate()
        .map(|(i, &s)| item(i, s))
        .collect();
    trim(&mut v);
    assert_eq!(syms(&v), [0]);
    let mut v: Vec<Item> = [0u8, 1, 2, 3]
        .iter()
        .enumerate()
        .map(|(i, &s)| item(i, s))
        .collect();
    trim(&mut v);
    assert_eq!(syms(&v), [0, 1]);
}

#[test]
fn trimming_a_whole_run_leaves_nothing_and_an_empty_alignment_stays_empty() {
    let mut v: Vec<Item> = (0..3).map(|i| item(i, 2)).collect();
    trim(&mut v);
    assert!(v.is_empty());
    trim(&mut v);
    assert!(v.is_empty());
}

#[test]
fn trimming_tells_a_base_with_an_insertion_from_the_same_base_without() {
    let with = Item {
        pos: 1,
        sym: 0,
        ins: Some(Box::from(&b"T"[..])),
    };
    let mut v = vec![item(0, 0), item(1, 0), with];
    trim(&mut v);
    // the last differs from the one before, so one item and one more go: 1 left
    assert_eq!(v.len(), 1);
}
