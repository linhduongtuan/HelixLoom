//! From one alignment to its votes: what each base of the draft it covers is given.
//!
//! Only an **end-to-end** alignment votes (no clip at either end, no splice): a clipped one usually means a structural error, a circular
//! contig's join, or a read half inside a repeat (Polypolish's wiki). A read's base gives its vote to the base of the draft it lies against;
//! a deleted base of the draft gets a `-`; bases a read has between two bases of the draft are added to the text of the base before them
//! (`CT`: a C, and a T inserted after it).
//!
//! The end of the alignment is **trimmed** before it votes, to repair errors in the length of a run of one base: every item at the end
//! that is the same as the last, and one more. This is done at the **right** end (the last base in the draft's order) only: the debug
//! table of the wiki's example has no depth at the last two bases and has depth at the first, which one end explains and two ends do not.

use crate::seq::variants::sam::Cigar;

/// The symbol of a deleted base; 0 to 3 are A, C, G and T.
pub const GAP: u8 = 4;
const LETTERS: [u8; 5] = *b"ACGT-";

/// What an alignment says at one base of the draft: the read's base (0 to 3) or `GAP`, and the bases inserted after it (letters).
#[derive(Clone, Debug, PartialEq)]
pub struct Item {
    pub pos: usize,
    pub sym: u8,
    pub ins: Option<Box<[u8]>>,
}

#[derive(Debug, PartialEq)]
pub enum Outcome {
    Items(Vec<Item>),
    /// Clipped, spliced or padded, or no CIGAR: not an end-to-end alignment.
    NotEndToEnd,
    TooManyErrors,
}

fn code(b: u8) -> Option<u8> {
    match b {
        b'A' => Some(0),
        b'C' => Some(1),
        b'G' => Some(2),
        b'T' => Some(3),
        _ => None,
    }
}

/// The text of an item: the base, `-`, or the base and what is inserted after it.
pub fn text(item: &Item) -> Vec<u8> {
    let mut out = vec![LETTERS[usize::from(item.sym)]];
    out.extend(item.ins.iter().flat_map(|i| i.iter().copied()));
    out
}

/// The items of the alignment of `read` (capitals) at `pos` (from 0) of `assembly`, or why it is not used. A read whose length is not the
/// CIGAR's, or an alignment that runs off the draft, is an error: the file is not of this draft.
pub fn items(
    cigar: &Cigar,
    pos: usize,
    read: &[u8],
    assembly: &[u8],
    max_errors: usize,
) -> Result<Outcome, String> {
    if cigar.is_empty() || cigar.iter().any(|(op, _)| !"M=XID".contains(*op)) {
        return Ok(Outcome::NotEndToEnd);
    }
    let in_read: usize = cigar
        .iter()
        .filter(|c| "M=XI".contains(c.0))
        .map(|c| c.1)
        .sum();
    let on_draft: usize = cigar
        .iter()
        .filter(|c| "M=XD".contains(c.0))
        .map(|c| c.1)
        .sum();
    if in_read != read.len() {
        return Err(format!(
            "an alignment has a CIGAR of {in_read} bases and a read of {}",
            read.len()
        ));
    }
    if pos + on_draft > assembly.len() {
        return Err(format!(
            "an alignment runs from base {} to base {}, past the end of a sequence of {} bases",
            pos + 1,
            pos + on_draft,
            assembly.len()
        ));
    }
    // before an item is made: a long gap is refused at once, and a long run of deleted bases is never expanded
    let gaps: usize = cigar
        .iter()
        .filter(|c| "ID".contains(c.0))
        .map(|c| c.1)
        .sum();
    if gaps > max_errors {
        return Ok(Outcome::TooManyErrors);
    }
    let (mut r, mut t, mut errors) = (0, pos, 0usize);
    let mut out: Vec<Item> = Vec::with_capacity(on_draft);
    for &(op, n) in cigar {
        match op {
            'D' => {
                errors += n;
                out.extend((t..t + n).map(|pos| Item {
                    pos,
                    sym: GAP,
                    ins: None,
                }));
                t += n;
            }
            'I' => {
                errors += n;
                let bases = &read[r..r + n];
                // the bases go on the base before them; with none before (the start, or a base that is no base) they are dropped
                match out.last_mut() {
                    Some(last) if last.pos + 1 == t => {
                        if bases.iter().all(|&b| code(b).is_some()) {
                            let mut joined = last.ins.take().map(Vec::from).unwrap_or_default();
                            joined.extend_from_slice(bases);
                            last.ins = Some(joined.into_boxed_slice());
                        } else {
                            out.pop();
                        }
                    }
                    _ => {}
                }
                r += n;
            }
            _ => {
                for i in 0..n {
                    let (base, draft) = (read[r + i], assembly[t + i].to_ascii_uppercase());
                    let sym = code(base);
                    if sym.is_none() || base != draft {
                        errors += 1;
                    }
                    out.extend(sym.map(|sym| Item {
                        pos: t + i,
                        sym,
                        ins: None,
                    }));
                }
                r += n;
                t += n;
            }
        }
    }
    Ok(if errors > max_errors {
        Outcome::TooManyErrors
    } else {
        Outcome::Items(out)
    })
}

/// Takes off the end of the alignment: every item that is the same as the last, and one more.
pub fn trim(items: &mut Vec<Item>) {
    let Some(last) = items.last().cloned() else {
        return;
    };
    while items
        .last()
        .is_some_and(|i| i.sym == last.sym && i.ins == last.ins)
    {
        items.pop();
    }
    items.pop();
}
