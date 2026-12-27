//! The VCF of the calls and the table of all events.

use super::{Calls, Event, Kind, Place, PASS};

const HEADER: &str = "\
##ALT=<ID=DEL,Description=\"Deletion\">
##ALT=<ID=INS,Description=\"Insertion\">
##ALT=<ID=DUP,Description=\"Duplication\">
##ALT=<ID=INV,Description=\"Reciprocal inversion\">
##FILTER=<ID=PASS,Description=\"All filters passed\">
##INFO=<ID=PRECISE,Number=0,Type=Flag,Description=\"The breakpoints are precise\">
##INFO=<ID=IMPRECISE,Number=0,Type=Flag,Description=\"The breakpoints are imprecise\">
##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"Type of structural variant\">
##INFO=<ID=SVLEN,Number=1,Type=Integer,Description=\"Length of the variant\">
##INFO=<ID=END,Number=1,Type=Integer,Description=\"Last position of the variant\">
##INFO=<ID=MATE_ID,Number=1,Type=String,Description=\"The other record of the breakend\">
##INFO=<ID=ALIGNED_POS,Number=1,Type=String,Description=\"Where the inserted bases lie on the reference\">
##INFO=<ID=BND_TYPE,Number=1,Type=String,Description=\"Kind of junction\">
##INFO=<ID=STRANDS,Number=1,Type=String,Description=\"Which side of each end is kept: + the left, - the right\">
##INFO=<ID=DETAILED_TYPE,Number=1,Type=String,Description=\"Detailed type of the variant\">
##INFO=<ID=INSLEN,Number=1,Type=Integer,Description=\"Bases of the reads between the two ends\">
##INFO=<ID=MAPQ,Number=1,Type=Integer,Description=\"Median mapping quality of the supporting reads\">
##INFO=<ID=HP,Number=1,Type=String,Description=\"Haplotypes of the two ends\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"0/1 when the sample has reads of the variant\">
##FORMAT=<ID=VAF,Number=1,Type=Float,Description=\"Share of the reads that have the variant\">
##FORMAT=<ID=hVAF,Number=3,Type=Float,Description=\"VAF in haplotypes 0 (none), 1 and 2\">
##FORMAT=<ID=DR,Number=1,Type=Integer,Description=\"Reads of the reference\">
##FORMAT=<ID=DV,Number=1,Type=Integer,Description=\"Reads of the variant\">
";

fn word(kind: Kind) -> &'static str {
    match kind {
        Kind::Bnd => "BND",
        Kind::Del => "DEL",
        Kind::Dup => "DUP",
        Kind::Inv => "INV",
        Kind::Ins => "INS",
    }
}

fn id(e: &Event) -> String {
    format!("severus_{}{}", word(e.kind), e.number)
}

fn junction_type(e: &Event) -> &'static str {
    let [a, b] = e.ends;
    match (a.contig == b.contig, a.dir, b.dir) {
        (false, ..) => "INTER_CHR",
        (_, 1, -1) => "DEL_LIKE",
        (_, -1, 1) => "DUP_LIKE",
        _ => "INV_LIKE",
    }
}

fn strand(dir: i8) -> char {
    if dir == 1 {
        '+'
    } else {
        '-'
    }
}

/// The position of a breakend as VCF has it: the base next to the junction, from 1.
fn breakend(p: Place) -> u32 {
    p.pos + u32::from(p.dir == -1)
}

/// The haplotypes of the two ends when a sample has the variant on one of them only.
fn haplotypes(e: &Event) -> Option<[u8; 2]> {
    e.samples().into_iter().find_map(|sample| {
        let of = || {
            let all = e.entries.iter();
            all.filter(move |x| x.sample == sample && !x.merged)
        };
        let one_side = |i: usize| !matches!(of().map(|x| u32::from(x.hp[i])).sum::<u32>(), 0 | 3);
        (one_side(0) || one_side(1))
            .then(|| of().find(|x| x.hp != [0, 0]).map(|x| x.hp))
            .flatten()
    })
}

/// One line of a VCF without the sample columns, and which end the line is at.
struct Line {
    contig: u32,
    pos: u32,
    id: String,
    alt: String,
    info: Vec<String>,
    end: usize,
}

/// The two records of a breakend.
fn breakends(e: &Event, targets: &[(String, usize)]) -> Vec<Line> {
    (0..2)
        .map(|i| {
            let (here, there) = (e.ends[i], e.ends[1 - i]);
            let bracket = if there.dir == 1 { ']' } else { '[' };
            let mate = format!(
                "{bracket}{}:{}{bracket}",
                targets[there.contig as usize].0,
                breakend(there)
            );
            let mut info = Vec::new();
            if here.contig == there.contig {
                info.push(format!("SVLEN={}", e.length()));
            }
            info.push(format!("MATE_ID={}_{}", id(e), 2 - i));
            info.push(format!("BND_TYPE={}", junction_type(e)));
            info.push(format!("STRANDS={}{}", strand(here.dir), strand(there.dir)));
            Line {
                contig: here.contig,
                pos: breakend(here),
                id: format!("{}_{}", id(e), i + 1),
                // the kept side of this end comes before the joint when it is the left one
                alt: match here.dir {
                    1 => format!("N{mate}"),
                    _ => format!("{mate}N"),
                },
                info,
                end: i,
            }
        })
        .collect()
}

/// The one record of a deletion, duplication or inversion, or of an insertion.
fn symbolic(e: &Event, targets: &[(String, usize)], ins_seq: bool) -> Line {
    let [a, b] = e.ends;
    let (pos, end) = e.span.unwrap_or((a.pos, b.pos));
    let length = match e.kind {
        Kind::Inv => end - pos,
        _ => e.length(),
    };
    let mut info = vec![format!("SVLEN={length}")];
    let mut alt = format!("<{}>", word(e.kind));
    match &e.insertion {
        Some(i) => {
            if ins_seq {
                let base = |&b: &u8| match b {
                    b'A' | b'C' | b'G' | b'T' => char::from(b),
                    _ => 'N',
                };
                alt = std::iter::once('N').chain(i.seq.iter().map(base)).collect();
            }
            if let Some((contig, first, last)) = i.found_at {
                let name = &targets[contig as usize].0;
                info.push(format!("ALIGNED_POS={name}:{first}-{last}"));
            }
        }
        None => {
            info.push(format!("END={end}"));
            info.push(format!("STRANDS={}{}", strand(a.dir), strand(b.dir)));
        }
    }
    match e.kind {
        Kind::Dup => info.push("DETAILED_TYPE=tandem_duplication".into()),
        Kind::Inv => info.push("DETAILED_TYPE=reciprocal_inversion".into()),
        _ => {}
    }
    Line {
        contig: a.contig,
        pos,
        id: id(e),
        alt,
        info,
        end: 0,
    }
}

/// The record of a line, with the values that are the same for both breakends and a column for each of the first `columns` samples.
fn record(e: &Event, line: Line, targets: &[(String, usize)], columns: usize) -> String {
    let precise = if e.imprecise { "IMPRECISE" } else { "PRECISE" };
    let mut info = vec![precise.to_string(), format!("SVTYPE={}", word(e.kind))];
    info.extend(line.info);
    if let Some(n) = e.between {
        info.push(format!("INSLEN={n}"));
    }
    info.push(format!("MAPQ={}", e.qual as u32));
    if let Some(mut hp) = haplotypes(e) {
        if line.end == 1 {
            hp.swap(0, 1);
        }
        info.push(format!("HP={}|{}", hp[0], hp[1]));
    }
    let mut out = format!(
        "{}\t{}\t{}\tN\t{}\t{:.1}\tPASS\t{}\tGT:VAF:hVAF:DR:DV",
        targets[line.contig as usize].0,
        line.pos,
        line.id,
        line.alt,
        e.qual,
        info.join(";")
    );
    for c in e.calls.iter().take(columns) {
        let [h0, h1, h2] = c.hvaf;
        out.push_str(&match c.dv {
            0 => format!("\t./.:0:0,0,0:{}:0", c.over[line.end]),
            dv => format!("\t0/1:{:.2}:{h0:.2},{h1:.2},{h2:.2}:{}:{dv}", c.vaf, c.dr),
        });
    }
    out.push('\n');
    out
}

/// The VCF with a column for each of `names`, which are the first samples; `somatic` keeps only the somatic calls.
pub(super) fn vcf(calls: &Calls, names: &[String], somatic: bool, ins_seq: bool) -> String {
    let mut out = format!(
        "##fileformat=VCFv4.2\n##source=helixloom {} severus\n",
        env!("CARGO_PKG_VERSION")
    );
    for (name, length) in &calls.targets {
        out.push_str(&format!("##contig=<ID={name},length={length}>\n"));
    }
    out.push_str(HEADER);
    out.push_str("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT");
    for name in names {
        out.push('\t');
        out.push_str(name);
    }
    out.push('\n');
    let mut records: Vec<(u32, u32, String)> = Vec::new();
    let written = |e: &&Event| e.filter == PASS && !e.hidden && (e.somatic || !somatic);
    for e in calls.events.iter().filter(written) {
        let lines = match e.kind {
            Kind::Bnd => breakends(e, &calls.targets),
            _ => vec![symbolic(e, &calls.targets, ins_seq)],
        };
        for line in lines {
            let at = (line.contig, line.pos);
            records.push((at.0, at.1, record(e, line, &calls.targets, names.len())));
        }
    }
    records.sort_by_key(|r| (r.0, r.1));
    records.iter().for_each(|r| out.push_str(&r.2));
    out
}

/// Every event with its filter, one line each, by place. `compared` says whether there was a control or a panel to call somatic with.
pub(super) fn table(calls: &Calls, names: &[String], compared: bool) -> String {
    let mut out =
        String::from("#chrom1\tpos1\tstrand1\tchrom2\tpos2\tstrand2\ttype\tsvlen\tid\tfilter\tset");
    for name in names {
        out.push_str(&format!("\t{name}:DV\t{name}:DR\t{name}:VAF"));
    }
    out.push('\n');
    let mut events: Vec<&Event> = calls.events.iter().collect();
    events.sort_by_key(|e| (e.ends, e.insertion.is_some(), e.length()));
    for e in events {
        let end = |p: Place| {
            let (pos, strand) = match (&e.insertion, e.kind) {
                (Some(_), _) => (p.pos, '.'),
                (None, Kind::Bnd) => (breakend(p), strand(p.dir)),
                (None, _) => (p.pos, strand(p.dir)),
            };
            format!("{}\t{pos}\t{strand}", calls.targets[p.contig as usize].0)
        };
        let kind = match e.filter {
            _ if e.insertion.is_some() => "INS",
            PASS => word(e.kind),
            _ => junction_type(e),
        };
        let id = match e.filter {
            PASS if !e.hidden => id(e),
            _ => ".".into(),
        };
        let set = match (compared, e.somatic) {
            (false, _) => ".",
            (true, true) => "somatic",
            (true, false) => "germline",
        };
        out.push_str(&format!(
            "{}\t{}\t{kind}\t{}\t{id}\t{}\t{set}",
            end(e.ends[0]),
            end(e.ends[1]),
            e.length(),
            e.filter
        ));
        for c in &e.calls {
            out.push_str(&format!("\t{}\t{}\t{:.2}", c.dv, c.dr, c.vaf));
        }
        out.push('\n');
    }
    out
}
