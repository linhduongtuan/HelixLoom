//! The breaking points of the paper: an overlap's CIGAR walked along the target, and cut at every edge between two windows of the target,
//! so that each window gets the piece of the read that lies in it.
//!
//! The rules at an edge are this program's own: a run of matches is cut where it crosses the edge; a deletion moves along the target
//! and starts no piece, and a piece ends at its last base (so a deletion at the start or end of a piece is not part of it); an insertion
//! belongs to the window of the next target base (an insertion exactly at an edge opens the piece of the window after it), and one after
//! the last target base stays with the last piece.

/// The part of an overlap that lies in one window.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Piece {
    pub window: usize,
    /// The bases of the read as it lies against the target (the reverse complement for the other strand), the end not included.
    pub q: (usize, usize),
    /// The bases of the target, counted from its start; the end is not included.
    pub t: (usize, usize),
}

/// The piece being made, or opened for `window` (the one made before it is put with the finished ones).
fn open<'a>(
    current: &'a mut Option<Piece>,
    done: &mut Vec<Piece>,
    window: usize,
    at: (usize, usize),
) -> &'a mut Piece {
    if current.as_ref().is_some_and(|p| p.window != window) {
        done.extend(current.take());
    }
    current.get_or_insert(Piece {
        window,
        q: (at.0, at.0),
        t: (at.1, at.1),
    })
}

/// The pieces of an alignment that begins at base `q_begin` of the read and base `t_begin` of the target (`t_len` bases), for windows of
/// `window` bases. `cigar` is runs of `M`, `=`, `X`, `I`, `D`, `N`; clips and padding are passed over.
pub fn pieces(
    q_begin: usize,
    t_begin: usize,
    cigar: &[(char, usize)],
    window: usize,
    t_len: usize,
) -> Vec<Piece> {
    let window = window.max(1);
    let (mut q, mut t) = (q_begin, t_begin);
    let (mut done, mut current): (Vec<Piece>, Option<Piece>) = (Vec::new(), None);
    for &(op, n) in cigar {
        match op {
            'M' | '=' | 'X' => {
                let mut left = n;
                while left > 0 {
                    let w = t / window;
                    let take = left.min((w + 1) * window - t);
                    let piece = open(&mut current, &mut done, w, (q, t));
                    (q, t, left) = (q + take, t + take, left - take);
                    (piece.q.1, piece.t.1) = (q, t);
                }
            }
            'I' => {
                if t < t_len {
                    let piece = open(&mut current, &mut done, t / window, (q, t));
                    q += n;
                    piece.q.1 = q;
                } else {
                    q += n;
                    if let Some(piece) = current.as_mut() {
                        piece.q.1 = q;
                    }
                }
            }
            'D' | 'N' => t += n,
            _ => {}
        }
    }
    done.extend(current);
    done
}
