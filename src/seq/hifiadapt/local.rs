//! Local alignment of an adapter against a stretch of a read: Smith-Waterman with affine gaps (Gotoh), and a traceback that counts what
//! a BLAST-style table needs. `crate::seq::align` is not used: it is a global alignment with free ends and gives no coordinates.
//!
//! The scores are this program's own choice (`docs/HIFIADAPT.md`): a match adds 2, a mismatch takes 3, and a gap of `g` columns
//! takes 5 + 2 `g`. Of two alignments of the same score the one found first in a fixed order is kept, so the answer is always the same.

pub const MATCH: i32 = 2;
pub const MISMATCH: i32 = -3;
pub const GAP_OPEN: i32 = 5;
pub const GAP_EXTEND: i32 = 2;

/// What is far below any score, with room for the steps that are taken from it.
const NEG: i32 = i32::MIN / 4;

/// Where a score of the table came from, in the low two bits of its byte; the next two say whether a gap goes on (from the gap
/// before it) or opens (from the table).
const FROM_STOP: u8 = 0;
const FROM_DIAGONAL: u8 = 1;
const FROM_LEFT: u8 = 2;
const FROM_ABOVE: u8 = 3;
const LEFT_GOES_ON: u8 = 4;
const ABOVE_GOES_ON: u8 = 8;

/// One local alignment. The ranges are of bases, from 0, the end not in them.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Local {
    pub target: (usize, usize),
    pub window: (usize, usize),
    pub score: i32,
    /// The columns of the alignment, the gap columns among them.
    pub columns: usize,
    pub matches: usize,
    pub mismatches: usize,
    /// The gaps, each of any length, counted once.
    pub gap_opens: usize,
}

/// The better of a gap that opens from `from_table` and one that goes on from `run`, and whether it is the second.
fn gap(from_table: i32, run: i32) -> (i32, bool) {
    let opened = from_table - GAP_OPEN - GAP_EXTEND;
    let goes_on = run - GAP_EXTEND;
    if goes_on > opened {
        (goes_on, true)
    } else {
        (opened, false)
    }
}

/// The best of 0 (the alignment starts here), the diagonal, and the two gaps, in that order of preference, with where it came from.
fn pick(diagonal: i32, left: i32, above: i32) -> (i32, u8) {
    let mut best = (0, FROM_STOP);
    for (score, from) in [
        (diagonal, FROM_DIAGONAL),
        (left, FROM_LEFT),
        (above, FROM_ABOVE),
    ] {
        if score > best.0 {
            best = (score, from);
        }
    }
    best
}

/// The table: the byte of each cell (`(target + 1) x (window + 1)`), and the best score with the cell it ends in.
fn fill(target: &[u8], window: &[u8]) -> (Vec<u8>, (i32, usize, usize)) {
    let width = window.len() + 1;
    let mut trace = vec![0u8; (target.len() + 1) * width];
    let mut row_above = vec![0i32; width];
    let mut row = vec![0i32; width];
    let mut above_run = vec![NEG; width];
    let mut best = (0, 0, 0);
    for (i, &t) in target.iter().enumerate().map(|(i, t)| (i + 1, t)) {
        let mut left_run = NEG;
        row[0] = 0;
        for (j, &w) in window.iter().enumerate().map(|(j, w)| (j + 1, w)) {
            let (above, above_on) = gap(row_above[j], above_run[j]);
            above_run[j] = above;
            let (left, left_on) = gap(row[j - 1], left_run);
            left_run = left;
            let step = if t == w { MATCH } else { MISMATCH };
            let (score, from) = pick(row_above[j - 1] + step, left, above);
            row[j] = score;
            let on =
                if left_on { LEFT_GOES_ON } else { 0 } | if above_on { ABOVE_GOES_ON } else { 0 };
            trace[i * width + j] = from | on;
            if score > best.0 {
                best = (score, i, j);
            }
        }
        std::mem::swap(&mut row, &mut row_above);
    }
    (trace, best)
}

/// Where the traceback is: on the table, or in the middle of a gap.
#[derive(Clone, Copy, PartialEq)]
enum Place {
    Table,
    Left,
    Above,
}

/// The best local alignment of `target` against `window` (both upper case: a letter is a match only with itself), or `None` when
/// they have nothing in common, or either is empty.
pub fn align(target: &[u8], window: &[u8]) -> Option<Local> {
    let (trace, (score, end_i, end_j)) = fill(target, window);
    if score <= 0 {
        return None;
    }
    let width = window.len() + 1;
    let (mut i, mut j) = (end_i, end_j);
    let mut found = Local {
        target: (0, end_i),
        window: (0, end_j),
        score,
        columns: 0,
        matches: 0,
        mismatches: 0,
        gap_opens: 0,
    };
    let mut place = Place::Table;
    while i > 0 && j > 0 {
        let cell = trace[i * width + j];
        match (place, cell & 3) {
            (Place::Table, FROM_DIAGONAL) => {
                found.columns += 1;
                if target[i - 1] == window[j - 1] {
                    found.matches += 1;
                } else {
                    found.mismatches += 1;
                }
                (i, j) = (i - 1, j - 1);
            }
            (Place::Table, FROM_LEFT) => {
                place = Place::Left;
                found.gap_opens += 1;
            }
            (Place::Table, FROM_ABOVE) => {
                place = Place::Above;
                found.gap_opens += 1;
            }
            (Place::Left, _) => {
                found.columns += 1;
                j -= 1;
                if cell & LEFT_GOES_ON == 0 {
                    place = Place::Table;
                }
            }
            (Place::Above, _) => {
                found.columns += 1;
                i -= 1;
                if cell & ABOVE_GOES_ON == 0 {
                    place = Place::Table;
                }
            }
            (Place::Table, _) => break,
        }
    }
    found.target.0 = i;
    found.window.0 = j;
    Some(found)
}
