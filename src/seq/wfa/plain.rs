//! WFA with every wavefront kept, and the alignment read back from the end: for pieces whose cost is small.

use super::both::too_big;
use super::wave::{Part, Piece, Wave, NONE};
use super::{push, Limits, Run};

/// Aligns the piece, which starts in `begin` and ends in `end`, adds the columns to `cigar` and returns the cost.
pub(super) fn align(
    piece: &Piece,
    begin: Part,
    end: Part,
    limits: &Limits,
    cigar: &mut Vec<Run>,
) -> Result<usize, String> {
    let (_, tlen) = piece.lengths();
    let k = piece.last_diagonal();
    let done = |wave: &Option<Wave>| wave.as_ref().is_some_and(|w| w.get(end, k) >= tlen);
    let mut waves = vec![Some(piece.first(begin))];
    let (mut bytes, mut scratch) = (0, Vec::new());
    while !done(&waves[waves.len() - 1]) {
        // the pieces that come here are small or cheap, and `both::align` holds the whole to `max_cost`
        let s = waves.len();
        let wave = piece.next(s, |s| waves[s].as_ref(), &mut scratch);
        bytes += wave.as_ref().map_or(0, Wave::bytes);
        if bytes > limits.max_bytes {
            return Err(too_big(limits));
        }
        waves.push(wave);
    }
    let cost = waves.len() - 1;
    for (kind, n) in way_back(piece, &waves, end).into_iter().rev() {
        push(cigar, kind, n);
    }
    Ok(cost)
}

/// The columns of the alignment that ends at the end of the piece in the last of `waves`, last column first.
fn way_back(piece: &Piece, waves: &[Option<Wave>], end: Part) -> Vec<Run> {
    let (mismatch, open, extend) = piece.steps();
    let (plen, tlen) = piece.lengths();
    let (mut s, mut k, mut h, mut part) = (waves.len() - 1, piece.last_diagonal(), tlen, end);
    let mut back = Vec::new();
    while s > 0 {
        let top = tlen.min(plen + k);
        // the offset on diagonal k from which a column of `kind` leads here: it paid `cost` and left diagonal `from` in `before`
        let way = |kind: u8, cost: usize, from: i32, before: Part| {
            let wave = s.checked_sub(cost).and_then(|s| waves[s].as_ref());
            let there = wave.map_or(NONE, |w| w.get(before, from));
            let here = if kind == b'D' { there } else { there + 1 };
            let here = if here <= top { here } else { NONE };
            (here, kind, cost, from, before)
        };
        let all = [
            way(b'X', mismatch, k, Part::M),
            way(b'D', extend, k + 1, Part::D),
            way(b'D', open, k + 1, Part::M),
            way(b'I', extend, k - 1, Part::I),
            way(b'I', open, k - 1, Part::M),
        ];
        let ways = match part {
            Part::M => &all[..],
            Part::D => &all[1..3],
            Part::I => &all[3..],
        };
        // the farthest wins, and of equals the first named (`max_by_key` keeps the last, hence backwards)
        let best = ways.iter().rev().max_by_key(|w| w.0);
        let &(from, kind, cost, diagonal, before) = best.unwrap_or(&all[0]);
        // the matches that followed the column, free of cost (there are none inside a gap, where `from` is `h`)
        push(&mut back, b'=', (h - from) as usize);
        push(&mut back, kind, 1);
        h = if kind == b'D' { from } else { from - 1 };
        (s, k, part) = (s - cost, diagonal, before);
    }
    // at cost 0 there are matches only (and nothing at all in a piece that started inside a gap, where the offset is 0 by now)
    push(&mut back, b'=', h as usize);
    back
}
