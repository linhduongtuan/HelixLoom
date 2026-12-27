//! Phase blocks and switch errors (`trio/phase_block.sh`, `MerToPhaseBlock.java`, `switch_error.sh`), and the hap-mers on each
//! sequence (`hap_blob.sh`, `meryl-lookup -existence` and `-bed`).

use super::trio::{gaps, HAPMERS};
use super::{g6, Assembly, Files};
use crate::seq::gfastats::stats::Lengths;
use crate::seq::kmer::{windows, Counts};
use crate::seq::par::par_map;

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Rules {
    /// A stretch of this many hap-mers of the other parent, or more, is a block of its own.
    pub num_switch: u64,
    /// So is one that spans more bases than this.
    pub short_range: u64,
    pub break_at_gaps: bool,
}

impl Default for Rules {
    /// What `phase_block.sh` passes.
    fn default() -> Self {
        Rules {
            num_switch: 100,
            short_range: 20_000,
            break_at_gaps: false,
        }
    }
}

/// A line of `sort.bed`: a hap-mer of parent `hap` (0 the mother, 1 the father) in sequence number `seq`, or a gap (`None`).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Mark {
    pub seq: usize,
    pub start: usize,
    pub end: usize,
    pub hap: Option<usize>,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Block {
    pub seq: usize,
    pub start: usize,
    pub end: usize,
    pub hap: usize,
    /// Hap-mers of the other parent inside the block, and all hap-mers of the block.
    pub switches: u64,
    pub markers: u64,
}

/// What `switch.bed` says of a hap-mer: what it did (`Same`, `Short`, `Long`, `SwitchBack`), and the parent of the block it left.
pub type Said = (Mark, &'static str, usize);

/// The state of `MerToPhaseBlock.java` between two lines.
#[derive(Default)]
struct State {
    seq: Option<usize>,
    /// None: no hap-mer since a gap ("unknown").
    hap: Option<usize>,
    start: usize,
    end: usize,
    markers: u64,
    switches: u64,
    /// The hap-mers of the other parent that are not yet a switch back or a block of their own, and where they begin and end.
    short: u64,
    short_start: usize,
    short_end: usize,
    in_short: bool,
}

impl State {
    /// A block of one hap-mer is not written.
    fn write(&self, out: &mut Vec<Block>, end: usize) {
        if let (Some(seq), Some(hap), true) = (self.seq, self.hap, self.markers > 1) {
            out.push(Block {
                seq,
                start: self.start,
                end,
                hap,
                switches: self.switches,
                markers: self.markers,
            });
        }
    }

    fn open(m: &Mark, start: usize, markers: u64) -> State {
        State {
            seq: Some(m.seq),
            hap: m.hap,
            start,
            end: m.end,
            markers,
            ..State::default()
        }
    }
}

/// The main loop of `MerToPhaseBlock.java`, line by line. A gap line must come after a hap-mer of its own sequence (`marks` sees to
/// that).
pub fn blocks(marks: &[Mark], r: &Rules) -> (Vec<Block>, Vec<Said>) {
    let (mut out, mut said) = (Vec::new(), Vec::new());
    let mut s = State::default();
    for m in marks {
        let Some(hap) = m.hap else {
            s.write(&mut out, m.start);
            s = State {
                seq: Some(m.seq),
                start: m.end,
                end: m.end,
                ..State::default()
            };
            continue;
        };
        if s.seq != Some(m.seq) {
            s.markers -= s.short;
            s.write(&mut out, s.end);
            if s.short > 0 {
                // as the source has it: the stretch left pending takes the parent of this line, and the switches of the block before
                let pending = State {
                    seq: s.seq,
                    hap: Some(hap),
                    start: s.short_start,
                    markers: s.short,
                    switches: s.switches,
                    ..State::default()
                };
                pending.write(&mut out, s.short_end);
            }
            s = State::open(m, m.start, 1);
            said.push((*m, "Same", hap));
            continue;
        }
        s.markers += 1;
        let block = s.hap.unwrap_or(hap);
        if block == hap {
            s.hap = Some(hap);
            s.end = m.end;
            let word = if s.in_short { "SwitchBack" } else { "Same" };
            if s.in_short {
                s.switches += s.short;
                s.short = 0;
                s.in_short = false;
            }
            said.push((*m, word, hap));
            continue;
        }
        s.short_end = m.end;
        s.short += 1;
        if !s.in_short {
            s.short_start = m.start;
        } else if s.short >= r.num_switch || (s.short_end - s.short_start) as u64 > r.short_range {
            s.markers -= s.short;
            s.write(&mut out, s.end);
            s = State::open(m, s.short_start, s.short);
            said.push((*m, "Long", hap));
            continue;
        }
        s.in_short = true;
        said.push((*m, "Short", block));
    }
    // at the end the pending hap-mers stay in the block, not counted as switches
    if let Some(last) = marks.last() {
        s.write(&mut out, last.end);
    }
    (out, said)
}

/// Of one sequence: its k-mers, and where the hap-mers of each parent are in it.
pub struct Scan {
    pub kmers: u64,
    pub hits: Vec<(usize, usize)>,
}

pub fn scan(assembly: &Assembly, haps: &[Counts; 2]) -> Vec<Scan> {
    par_map(&assembly.seqs, |(_, seq)| {
        let mut found = Scan {
            kmers: 0,
            hits: Vec::new(),
        };
        for (at, kmer) in windows(seq, haps[0].k).into_iter().enumerate() {
            let Some(kmer) = kmer else { continue };
            found.kmers += 1;
            if let Some(hap) = (0..2).find(|&h| haps[h].get(kmer) > 0) {
                found.hits.push((at, hap));
            }
        }
        found
    })
}

/// The lines of `sort.bed`; with `break_at_gaps`, the gaps that have a hap-mer of their sequence before them are among them.
pub fn marks(assembly: &Assembly, scans: &[Scan], k: usize, break_at_gaps: bool) -> Vec<Mark> {
    let mut out = Vec::new();
    for (seq, ((_, bases), scan)) in assembly.seqs.iter().zip(scans).enumerate() {
        let mut here: Vec<Mark> = scan
            .hits
            .iter()
            .map(|&(at, hap)| Mark {
                seq,
                start: at,
                end: at + k,
                hap: Some(hap),
            })
            .collect();
        if let (true, Some(first)) = (break_at_gaps, here.first().map(|m| m.start)) {
            let between = gaps(bases).into_iter().filter(|g| g.0 > first);
            here.extend(between.map(|(start, end)| Mark {
                seq,
                start,
                end,
                hap: None,
            }));
            here.sort_by_key(|m| m.start);
        }
        out.extend(here);
    }
    out
}

/// The switch error rate in percent, as `switch_error.sh` prints it.
fn percent(switches: u64, markers: u64) -> String {
    match markers {
        0 => "na".into(),
        _ => g6(100.0 * switches as f64 / markers as f64),
    }
}

/// The files of `phase_block.sh` and `switch_error.sh` for one assembly (and `phased_block.sizes` of `block_n_stats.sh`); gives the
/// lengths of the blocks.
pub fn write(
    assembly: &Assembly,
    scans: &[Scan],
    k: usize,
    r: &Rules,
    files: &mut Files,
) -> Vec<usize> {
    let name = &assembly.name;
    let marks = marks(assembly, scans, k, r.break_at_gaps);
    let seq = |i: usize| assembly.seqs[i].0.as_str();
    let line = |m: &Mark| {
        let label = m.hap.map_or("gap", |h| HAPMERS[h]);
        format!("{}\t{}\t{}\t{label}", seq(m.seq), m.start, m.end)
    };
    files.add(
        &format!("{name}.sort.bed"),
        marks.iter().map(|m| line(m) + "\n").collect(),
    );
    let (blocks, said) = blocks(&marks, r);
    let stem = format!("{name}.{}_{}", r.num_switch, r.short_range);
    let log = said
        .iter()
        .map(|(m, word, hap)| format!("{}\t{word}\t{}\n", line(m), HAPMERS[*hap]));
    files.add(&format!("{stem}.switch.bed"), log.collect());
    let mut bed = String::new();
    let mut counts = format!("Block\tRange\t{}\t{}\tSize\n", HAPMERS[0], HAPMERS[1]);
    let (mut switches, mut markers) = (0, 0);
    for b in &blocks {
        let (at, hap) = (seq(b.seq), HAPMERS[b.hap]);
        // Java rounds a half up
        let rate =
            (f64::from(b.switches as f32 / b.markers as f32) * 1000.0 + 0.5).floor() / 1000.0;
        bed += &format!(
            "{at}\t{}\t{}\t{hap}\t{rate:.3}\t{}\t{}\n",
            b.start, b.end, b.switches, b.markers
        );
        let (mother, father) = match b.hap {
            0 => (b.markers, b.switches),
            _ => (b.switches, b.markers),
        };
        counts += &format!(
            "{hap}\t{at}_{}_{}\t{mother}\t{father}\t{}\n",
            b.start,
            b.end,
            b.end - b.start
        );
        switches += b.switches;
        markers += b.markers;
    }
    files.add(&format!("{stem}.phased_block.bed"), bed);
    files.add(&format!("{stem}.phased_block.counts"), counts);
    let out = std::path::Path::new(files.prefix())
        .file_name()
        .map_or_else(String::new, |n| n.to_string_lossy().into_owned());
    let rate = percent(switches, markers);
    files.add(
        &format!("{stem}.switches.txt"),
        format!("{out}.{stem} switch error rate (%) (Num. switches / Total markers found): {switches}\t{markers}\t{rate}%\n"),
    );
    let lengths: Vec<usize> = blocks.iter().map(|b| b.end - b.start).collect();
    let l = Lengths::new(lengths.clone());
    // the middle columns are those of bedCalcN50.jar, which has no source: these are this program's
    files.add(
        &format!("{stem}.phased_block.stats"),
        format!(
            "{out}.{stem}\t{}\t{}\t{}\t{}\t{}\t{}\t{switches}\t{markers}\t{rate}%\n",
            l.count(),
            l.total(),
            l.smallest(),
            g6(l.mean()),
            l.nx(50, l.total() as u64).map_or(0, |n| n.0),
            l.largest(),
        ),
    );
    let mut sizes: Vec<(usize, usize)> = blocks.iter().map(|b| (b.end - b.start, b.hap)).collect();
    sizes.sort_by_key(|&(len, _)| std::cmp::Reverse(len));
    let sizes = sizes
        .iter()
        .map(|&(len, hap)| format!("block\t{}\t{len}\n", HAPMERS[hap]));
    files.add(&format!("{stem}.phased_block.sizes"), sizes.collect());
    lengths
}
