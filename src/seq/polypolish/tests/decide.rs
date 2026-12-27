use crate::seq::polypolish::decide::{decide, Status};
use crate::seq::polypolish::Rules;

fn entries(text: &str) -> Vec<(Vec<u8>, u32)> {
    if text.is_empty() {
        return Vec::new();
    }
    text.split(',')
        .map(|e| {
            let (seq, n) = e.rsplit_once('x').unwrap();
            (seq.as_bytes().to_vec(), n.parse().unwrap())
        })
        .collect()
}

use Status::{Changed, Kept, LowDepth, TooClose};

/// Rows of the debug table of the wiki's example (base, depth, pileup, the two thresholds, status, what the base becomes): the thresholds
/// and statuses are what the example shows, so a rounding or a comparison that is a little off shows here.
const ROWS: &[(u8, f64, &str, usize, usize, Status, &str)] = &[
    (b'G', 1.0, "Gx1", 1, 5, LowDepth, "G"),
    (b'C', 4.0, "Cx4", 1, 5, LowDepth, "C"),
    (b'A', 5.0, "Ax5", 1, 5, Kept, "A"),
    (b'G', 9.0, "Gx9", 2, 5, Kept, "G"),
    (b'C', 11.0, "Cx11", 2, 6, Kept, "C"),
    (b'T', 11.5, "Tx13", 2, 6, Kept, "T"),
    (b'C', 10.5, "-x2,Cx10", 2, 5, TooClose, "C"),
    (b'G', 11.5, "-x2,Gx11,Tx2", 2, 6, TooClose, "G"),
    (b'C', 12.5, "Cx18", 2, 6, Kept, "C"),
    (b'G', 7.5, "Gx14", 2, 5, Kept, "G"),
    (b'A', 7.0, "Ax14", 1, 5, Kept, "A"),
    (b'G', 9.5, "Cx19", 2, 5, Changed, "C"),
    (b'T', 12.5, "Tx21", 2, 6, Kept, "T"),
    (b'C', 14.0, "Cx14", 3, 7, Kept, "C"),
    (b'C', 6.0, "CTx6", 1, 5, Changed, "CT"),
    (b'T', 5.5, "Tx6", 1, 5, Kept, "T"),
    (b'A', 6.5, "Ax7,Cx1", 1, 5, TooClose, "A"),
    (b'T', 7.5, "Gx3,Tx8", 2, 5, TooClose, "T"),
    (b'A', 8.0, "-x8", 2, 5, Changed, "-"),
    (b'C', 0.0, "", 1, 5, LowDepth, "C"),
];

#[test]
fn the_rows_of_the_published_example_come_out_the_same() {
    for &(base, depth, pileup, invalid, valid, status, text) in ROWS {
        let v = decide(depth, &entries(pileup), base, &Rules::default());
        let said = format!("base {} depth {depth} pileup '{pileup}'", base as char);
        assert_eq!((v.invalid, v.valid), (invalid, valid), "{said}");
        assert_eq!(v.status, status, "{said}");
        let becomes = v.new.unwrap_or_else(|| vec![base]);
        assert_eq!(String::from_utf8_lossy(&becomes), text, "{said}");
    }
}

#[test]
fn a_depth_a_hair_under_the_least_is_the_least() {
    // 5 reads of 1/3 and the like add up to a little under 5 in floating point
    let v = decide(5.0 - 1e-12, &entries("Ax5"), b'A', &Rules::default());
    assert_eq!(v.status, Kept);
    let v = decide(4.9, &entries("Ax5"), b'A', &Rules::default());
    assert_eq!(v.status, LowDepth);
}

#[test]
fn a_draft_base_in_small_letters_is_the_same_base() {
    let v = decide(10.0, &entries("Gx10"), b'g', &Rules::default());
    assert_eq!(v.status, Kept);
    let v = decide(10.0, &entries("Tx10"), b'g', &Rules::default());
    assert_eq!(v.status, Changed);
}

#[test]
fn the_rules_move_the_thresholds() {
    let careful = Rules {
        min_depth: 15,
        fraction_invalid: 0.1,
        fraction_valid: 0.6,
        ..Rules::default()
    };
    // depth 20: 12 votes are valid by default (valid is 10) but not here (valid is 15)
    let v = decide(20.0, &entries("Ax12,Cx8"), b'A', &Rules::default());
    assert_eq!(v.status, TooClose);
    let v = decide(20.0, &entries("Ax20"), b'A', &careful);
    assert_eq!((v.invalid, v.valid, v.status), (2, 15, Kept));
    let v = decide(14.0, &entries("Ax14"), b'A', &careful);
    assert_eq!(v.status, LowDepth);
}

#[test]
fn two_valid_texts_are_left_and_so_is_none() {
    let v = decide(20.0, &entries("Ax10,Cx10"), b'A', &Rules::default());
    assert_eq!((v.status, v.new), (Status::Multiple, None));
    // all three are under the invalid threshold (2) of a depth of 10, none is valid
    let v = decide(10.0, &entries("Ax1,Cx1,Gx1"), b'A', &Rules::default());
    assert_eq!(v.status, Status::Nothing);
}

#[test]
fn the_words_of_the_debug_table() {
    let all = [
        LowDepth,
        Status::Nothing,
        Status::Multiple,
        TooClose,
        Kept,
        Changed,
    ];
    let words: Vec<&str> = all.iter().map(|s| s.word()).collect();
    assert_eq!(
        words,
        [
            "low_depth",
            "none",
            "multiple",
            "too_close",
            "kept",
            "changed"
        ]
    );
}
