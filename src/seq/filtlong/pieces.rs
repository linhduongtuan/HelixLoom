//! Cutting a read where the reference does not support it (the README's `--trim` and `--split`). A stretch of bases that no 16-mer of the
//! reference covers is **bad** when `trim` is on and it touches an end of the read, or when `split` is given and it is that many bases or
//! more; what lies between the bad stretches are the pieces (the README's child reads), which replace the read.

/// The pieces of a read of `covered.len()` bases, as ranges `(start, end)` (the end not included), in order. The read whole when neither
/// `trim` nor `split` is asked for; none for a read with no bases.
pub fn cut(covered: &[bool], trim: bool, split: Option<usize>) -> Vec<(usize, usize)> {
    let n = covered.len();
    if !trim && split.is_none() {
        return if n == 0 { Vec::new() } else { vec![(0, n)] };
    }
    let mut pieces = Vec::new();
    let mut from = 0;
    let mut at = 0;
    while at < n {
        if covered[at] {
            at += 1;
            continue;
        }
        let start = at;
        while at < n && !covered[at] {
            at += 1;
        }
        let bad = (trim && (start == 0 || at == n)) || split.is_some_and(|s| at - start >= s);
        if bad {
            if start > from {
                pieces.push((from, start));
            }
            from = at;
        }
    }
    if from < n {
        pieces.push((from, n));
    }
    pieces
}

#[cfg(test)]
mod tests;
