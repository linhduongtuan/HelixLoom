//! The four things `-p` writes, line for line as miniasm writes them (`main.c`, `asm.c`). A read that was trimmed is named
//! `name:first-last`, from 1.

use super::graph::Graph;
use super::input::{Hit, Read};
use super::select::Region;
use super::unitig::Unitigs;

fn sign(v: u32) -> char {
    if v & 1 == 0 {
        '+'
    } else {
        '-'
    }
}

fn named(reads: &[Read], kept: Option<&[Region]>, read: u32) -> String {
    let i = read as usize;
    match kept {
        Some(kept) => format!("{}:{}-{}", reads[i].name, kept[i].start + 1, kept[i].end),
        None => reads[i].name.clone(),
    }
}

fn add(out: &mut Vec<u8>, line: String) {
    out.extend_from_slice(line.as_bytes());
    out.push(b'\n');
}

/// `-p bed`: the kept part of every read that is kept.
pub fn bed(reads: &[Read], kept: &[Region]) -> Vec<u8> {
    let mut out = Vec::new();
    for (read, part) in reads.iter().zip(kept) {
        if !part.dropped && part.len() > 0 {
            add(
                &mut out,
                format!("{}\t{}\t{}", read.name, part.start, part.end),
            );
        }
    }
    out
}

/// `-p paf`: the overlaps between the kept parts.
pub fn paf(reads: &[Read], kept: &[Region], hits: &[Hit]) -> Vec<u8> {
    let mut out = Vec::new();
    for h in hits {
        let strand = if h.rev { '-' } else { '+' };
        add(
            &mut out,
            format!(
                "{}\t{}\t{}\t{}\t{strand}\t{}\t{}\t{}\t{}\t{}\t{}\t255",
                named(reads, Some(kept), h.q),
                kept[h.q as usize].len(),
                h.qs,
                h.qe,
                named(reads, Some(kept), h.t),
                kept[h.t as usize].len(),
                h.ts,
                h.te,
                h.matches,
                h.block
            ),
        );
    }
    out
}

/// `-p sg`: the arcs of the string graph. The `:` after the overlap, in place of `M`, is miniasm's.
pub fn sg(reads: &[Read], kept: Option<&[Region]>, g: &Graph) -> Vec<u8> {
    let mut out = Vec::new();
    for a in g.arcs() {
        add(
            &mut out,
            format!(
                "L\t{}\t{}\t{}\t{}\t{}:\tL1:i:{}",
                named(reads, kept, a.from >> 1),
                sign(a.from),
                named(reads, kept, a.to >> 1),
                sign(a.to),
                a.overlap,
                a.len
            ),
        );
    }
    out
}

/// `-p ug`: the unitigs as GFA segments (`a` lines say what each is made of), their links, and an `x` line to sum up each.
pub fn ug(reads: &[Read], kept: Option<&[Region]>, found: &Unitigs) -> Vec<u8> {
    let name = |i: usize| {
        let shape = if found.unitigs[i].ends.is_some() {
            'l'
        } else {
            'c'
        };
        format!("utg{:06}{shape}", i + 1)
    };
    let mut out = Vec::new();
    for (i, u) in found.unitigs.iter().enumerate() {
        let me = name(i);
        out.extend_from_slice(format!("S\t{me}\t").as_bytes());
        out.extend_from_slice(u.bases.as_deref().unwrap_or(b"*"));
        add(&mut out, format!("\tLN:i:{}", u.length));
        if u.ends.is_none() {
            add(&mut out, format!("L\t{me}\t+\t{me}\t+\t0M"));
            add(&mut out, format!("L\t{me}\t-\t{me}\t-\t0M"));
        }
        let mut at = 0u64;
        for &(v, len) in &u.path {
            let read = named(reads, kept, v >> 1);
            add(
                &mut out,
                format!("a\t{me}\t{at}\t{read}\t{}\t{len}", sign(v)),
            );
            at += u64::from(len);
        }
    }
    let mut degree = vec![0usize; 2 * found.unitigs.len()];
    for a in &found.links {
        degree[a.from as usize] += 1;
        add(
            &mut out,
            format!(
                "L\t{}\t{}\t{}\t{}\t{}M\tSD:i:{}",
                name((a.from >> 1) as usize),
                sign(a.from),
                name((a.to >> 1) as usize),
                sign(a.to),
                a.overlap,
                a.len
            ),
        );
    }
    for (i, u) in found.unitigs.iter().enumerate() {
        let mut line = format!("x\t{}\t{}\t{}", name(i), u.length, u.path.len());
        if let Some((first, last)) = u.ends {
            // the links into it, then those out of it
            line.push_str(&format!(
                "\t{}\t{}\t{}\t{}\t{}\t{}",
                degree[2 * i + 1],
                degree[2 * i],
                named(reads, kept, first >> 1),
                sign(first),
                named(reads, kept, last >> 1),
                sign(last)
            ));
        }
        add(&mut out, line);
    }
    out
}
