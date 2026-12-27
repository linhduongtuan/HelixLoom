use super::sim::{genome, other, slice};
use crate::seq::polypolish::map::all_places;
use crate::seq::variants::reads::Read;
use crate::seq::variants::sam::{REVERSE, SECONDARY, UNMAPPED};

fn read(name: &str, seq: Vec<u8>) -> Read {
    Read {
        name: name.to_string(),
        qual: Vec::new(),
        seq,
    }
}

fn target(bases: &[u8]) -> Vec<(String, Vec<u8>)> {
    vec![("chr".to_string(), bases.to_vec())]
}

/// A draft of two copies of a 300-base repeat between unique stretches of 500 bases.
fn with_repeat(second_copy_edits: &[usize]) -> Vec<u8> {
    let u = genome(1500, 41);
    let r = genome(300, 42);
    let mut second = r.clone();
    for &i in second_copy_edits {
        second[i] = other(second[i]);
    }
    let mut draft = u[..500].to_vec();
    draft.extend(&r);
    draft.extend(&u[500..1000]);
    draft.extend(&second);
    draft.extend(&u[1000..]);
    draft
}

#[test]
fn a_read_of_a_unique_place_has_one_line_there() {
    let draft = with_repeat(&[]);
    let forward = read("f", slice(&draft, 100, 100, false));
    let reverse = read("r", slice(&draft, 1700, 100, true));
    let sam = all_places(&target(&draft), &[forward, reverse], 10).unwrap();
    assert_eq!(sam.records.len(), 2);
    let (f, r) = (&sam.records[0], &sam.records[1]);
    assert_eq!((f.flag, f.pos, f.cigar.len()), (0, 100, 1));
    assert_eq!((r.flag, r.pos), (REVERSE, 1700));
    // as it lies against the draft: the reverse read's bases are the draft's
    assert_eq!(r.seq, draft[1700..1800]);
}

#[test]
fn a_read_of_a_repeat_has_a_line_for_each_copy_and_only_the_first_has_the_bases() {
    let draft = with_repeat(&[]);
    let inside = read("x", slice(&draft, 600, 100, false));
    let sam = all_places(&target(&draft), &[inside], 10).unwrap();
    assert_eq!(sam.records.len(), 2);
    let places: Vec<usize> = sam.records.iter().map(|r| r.pos).collect();
    assert!(
        places.contains(&600) && places.contains(&1400),
        "{places:?}"
    );
    let first = &sam.records[0];
    assert_eq!(first.flag & SECONDARY, 0);
    assert_eq!(first.seq.len(), 100);
    let second = &sam.records[1];
    assert_eq!(second.flag & SECONDARY, SECONDARY);
    assert!(second.seq.is_empty() && second.qual.is_empty());
}

#[test]
fn a_copy_that_differs_is_a_place_too_and_the_line_says_how_much() {
    let draft = with_repeat(&[150]);
    let inside = read("x", slice(&draft, 600, 100, false));
    // the read is as it is at 600, and the second copy (at 1300, so 1400 for the read) has an edit where the read's 51st base is
    let sam = all_places(&target(&draft), &[inside], 10).unwrap();
    assert_eq!(sam.records.len(), 2);
    let nm = |pos: usize| {
        sam.records
            .iter()
            .find(|r| r.pos == pos)
            .and_then(|r| r.tags.iter().find(|t| t.starts_with("NM:i:")).cloned())
    };
    assert_eq!(nm(600).as_deref(), Some("NM:i:0"));
    assert_eq!(nm(1400).as_deref(), Some("NM:i:1"));
}

#[test]
fn a_place_with_more_differences_than_allowed_is_left_out() {
    let edits: Vec<usize> = (100..220).step_by(8).collect(); // 15 edits under the read
    let draft = with_repeat(&edits);
    let inside = read("x", slice(&draft, 600, 100, false));
    let sam = all_places(&target(&draft), &[inside], 3).unwrap();
    assert_eq!(sam.records.len(), 1);
}

#[test]
fn a_read_with_an_indel_near_its_end_has_one_line_and_no_clipped_copy_of_it() {
    let draft = with_repeat(&[]);
    // 150 bases of a unique stretch with the 6th base of the draft's stretch missing from the read
    let mut bases = draft[1700..1705].to_vec();
    bases.extend(&draft[1706..1851]);
    let sam = all_places(&target(&draft), &[read("d", bases)], 10).unwrap();
    assert_eq!(sam.records.len(), 1, "{:?}", sam.records);
    let cigar = &sam.records[0].cigar;
    assert!(
        cigar.iter().any(|c| c.0 == 'D') && cigar.iter().all(|c| c.0 != 'S'),
        "{cigar:?}"
    );
}

#[test]
fn a_read_from_nowhere_is_one_unmapped_line() {
    let draft = with_repeat(&[]);
    let lost = read("n", genome(100, 99));
    let sam = all_places(&target(&draft), &[lost], 10).unwrap();
    assert_eq!(sam.records.len(), 1);
    assert_eq!(sam.records[0].flag & UNMAPPED, UNMAPPED);
}

#[test]
fn the_lines_of_one_read_are_together_and_in_the_order_of_the_reads() {
    let draft = with_repeat(&[]);
    let reads = vec![
        read("a", slice(&draft, 600, 100, false)),
        read("b", slice(&draft, 100, 100, true)),
        read("c", slice(&draft, 1300, 100, false)),
    ];
    let sam = all_places(&target(&draft), &reads, 10).unwrap();
    let names: Vec<&str> = sam.records.iter().map(|r| r.name.as_str()).collect();
    // a and c lie in the repeat, b does not
    assert_eq!(names, ["a", "a", "b", "c", "c"]);
}
