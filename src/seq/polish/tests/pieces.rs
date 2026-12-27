//! The CIGAR walked into the pieces of the read that fall in each window of the target (the breaking points), on cases worked out by hand.

use crate::seq::polish::pieces::{pieces, Piece};

fn cigar(text: &str) -> Vec<(char, usize)> {
    let mut out = Vec::new();
    let mut n = 0;
    for c in text.chars() {
        match c.to_digit(10) {
            Some(d) => n = n * 10 + d as usize,
            None => {
                out.push((c, n));
                n = 0;
            }
        }
    }
    out
}

fn piece(window: usize, q: (usize, usize), t: (usize, usize)) -> Piece {
    Piece { window, q, t }
}

#[test]
fn a_match_run_is_cut_at_every_window_edge() {
    let got = pieces(0, 0, &cigar("30M"), 10, 30);
    assert_eq!(
        got,
        [
            piece(0, (0, 10), (0, 10)),
            piece(1, (10, 20), (10, 20)),
            piece(2, (20, 30), (20, 30))
        ]
    );
}

#[test]
fn an_alignment_that_starts_inside_a_window_gives_partial_first_and_last_pieces() {
    let got = pieces(7, 13, &cigar("10M"), 10, 40);
    assert_eq!(
        got,
        [piece(1, (7, 14), (13, 20)), piece(2, (14, 17), (20, 23))]
    );
}

#[test]
fn a_deletion_over_a_window_edge_is_in_neither_piece_beyond_its_bases() {
    // 5M covers t 0..5; the 2D covers t 5..7 and crosses the edge at 6; 5M covers t 7..12
    let got = pieces(0, 0, &cigar("5M2D5M"), 6, 12);
    assert_eq!(got, [piece(0, (0, 5), (0, 5)), piece(1, (5, 10), (7, 12))]);
}

#[test]
fn a_deletion_inside_a_piece_stays_in_its_span() {
    let got = pieces(0, 0, &cigar("3M2D3M"), 20, 20);
    assert_eq!(got, [piece(0, (0, 6), (0, 8))]);
}

#[test]
fn an_insertion_goes_to_the_window_of_the_next_target_base() {
    // 4M, 2I, then 4M over t 4..8 which crosses the edge at 6
    let got = pieces(0, 0, &cigar("4M2I4M"), 6, 12);
    assert_eq!(got, [piece(0, (0, 8), (0, 6)), piece(1, (8, 10), (6, 8))]);
    // an insertion exactly at the edge opens the next window's piece
    let got = pieces(0, 0, &cigar("6M2I4M"), 6, 12);
    assert_eq!(got, [piece(0, (0, 6), (0, 6)), piece(1, (6, 12), (6, 10))]);
}

#[test]
fn leading_and_trailing_deletions_and_clips_are_not_part_of_a_piece() {
    assert_eq!(
        pieces(0, 0, &cigar("3D5M"), 10, 10),
        [piece(0, (0, 5), (3, 8))]
    );
    assert_eq!(
        pieces(0, 0, &cigar("5M3D"), 10, 10),
        [piece(0, (0, 5), (0, 5))]
    );
    assert_eq!(
        pieces(2, 0, &cigar("2S5M2S"), 10, 10),
        [piece(0, (2, 7), (0, 5))]
    );
}

#[test]
fn an_insertion_after_the_last_target_base_is_kept_with_the_last_piece_and_none_is_made_past_the_target(
) {
    let got = pieces(0, 0, &cigar("10M2I"), 10, 10);
    assert_eq!(got, [piece(0, (0, 12), (0, 10))]);
}

#[test]
fn equal_and_different_columns_count_as_match_columns_and_empty_input_gives_nothing() {
    assert_eq!(
        pieces(0, 0, &cigar("3=1X3="), 10, 10),
        [piece(0, (0, 7), (0, 7))]
    );
    assert!(pieces(0, 0, &[], 10, 10).is_empty());
}
