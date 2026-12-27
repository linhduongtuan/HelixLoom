//! Whole runs on made-up genomes: a draft with errors, reads with errors from both strands, and what comes out, measured against the truth.
//! The overlaps are the program's own mapper's, written as PAF with or without the CIGAR, and turned into SAM and MHAP.

use crate::seq::dna::revcom;
use crate::seq::polish::overlap::{parse, spans};
use crate::seq::polish::tests::sim::{
    edit_distance, exact_line, fasta as fasta_text, genome, of_samples, paf, paf_overlaps, samples,
    samples_flat, seq, with_errors, Rng,
};
use crate::seq::polish::{fasta, polish, Joined, Options, Seq};
use crate::seq::variants::sam::parse_cigar;

struct World {
    truth: Vec<u8>,
    draft: Vec<u8>,
    reads: Vec<Seq>,
}

/// A genome of `n` bases, a draft of it with `draft_rate` errors, and reads at `coverage` with `read_rate` errors.
fn world(n: usize, seed: u32, draft_rate: f64, coverage: usize, read_rate: f64) -> World {
    let truth = genome(n, seed);
    let mut r = Rng::new(seed + 1000);
    let draft = with_errors(&truth, draft_rate, &mut r);
    let longest = n.min(2000);
    let taken = samples_flat(
        &truth,
        coverage,
        1000.min(longest),
        longest,
        read_rate,
        &mut r,
    );
    World {
        truth,
        draft,
        reads: of_samples(&taken),
    }
}

fn run(w: &World, overlaps: &str, o: &Options) -> Vec<Joined> {
    let overlaps = parse(overlaps).unwrap();
    polish(&w.reads, &[seq("ctg", &w.draft)], &overlaps, o)
        .unwrap()
        .0
}

fn off(a: &[u8], truth: &[u8]) -> usize {
    edit_distance(a, truth)
}

/// The ends of a made-up genome have thin cover, and trimming them would show as deletions: accuracy is measured without it.
fn untrimmed() -> Options {
    Options {
        trim: false,
        ..Options::default()
    }
}

#[test]
fn polishing_a_draft_with_the_mappers_overlaps_brings_it_close_to_the_truth() {
    let w = world(6000, 21, 0.03, 30, 0.09);
    let before = off(&w.draft, &w.truth);
    let text = paf(&[seq("ctg", &w.draft)], &w.reads, true);
    let started = std::time::Instant::now();
    let out = run(&w, &text, &untrimmed());
    let seconds = started.elapsed().as_secs_f64();
    assert_eq!(out.len(), 1);
    let after = off(&out[0].bases, &w.truth);
    let (lines, short) = short_cigars(&text);
    eprintln!(
        "MEASURED draft {before} edits, polished {after} edits, of {} bases, {} of {} windows; {} reads of {} bases, {seconds:.2} s to polish; {short} of {lines} lines of the mapper's PAF have a CIGAR shorter than their columns",
        w.truth.len(),
        out[0].polished,
        out[0].windows,
        w.reads.len(),
        w.reads.iter().map(|r| r.bases.len()).sum::<usize>()
    );
    assert!(
        before > 100,
        "the draft must be bad to begin with: {before}"
    );
    assert!(after * 10 <= before, "{after} edits left of {before}");
    assert_eq!(out[0].windows, w.draft.len().div_ceil(500));
    assert!(
        out[0].polished + 2 >= out[0].windows,
        "the windows at the ends of a genome have thin cover"
    );
}

/// How many lines of a PAF there are, and how many of them have a CIGAR that runs over less than their columns say.
fn short_cigars(paf: &str) -> (usize, usize) {
    let short = |line: &&str| {
        let f: Vec<&str> = line.split('\t').collect();
        let cigar = f.iter().find_map(|t| t.strip_prefix("cg:Z:"));
        cigar.is_some_and(|c| {
            let (q, t) = spans(&parse_cigar(c).unwrap());
            q < f[3].parse::<usize>().unwrap() - f[2].parse::<usize>().unwrap()
                || t < f[8].parse::<usize>().unwrap() - f[7].parse::<usize>().unwrap()
        })
    };
    (paf.lines().count(), paf.lines().filter(short).count())
}

/// SAM from the PAF with the CIGAR: the read as it lies along the target, its ends soft-clipped.
fn sam_of(paf: &str, reads: &[Seq], draft_len: usize) -> String {
    let mut out = format!("@HD\tVN:1.6\n@SQ\tSN:ctg\tLN:{draft_len}\n");
    for line in paf.lines() {
        let f: Vec<&str> = line.split('\t').collect();
        let read = reads.iter().find(|r| r.name == f[0]).unwrap();
        let rev = f[4] == "-";
        let (qs, qe): (usize, usize) = (f[2].parse().unwrap(), f[3].parse().unwrap());
        let (lead, trail) = if rev {
            (read.bases.len() - qe, qs)
        } else {
            (qs, read.bases.len() - qe)
        };
        let cg = f.iter().find_map(|t| t.strip_prefix("cg:Z:")).unwrap();
        let bases = if rev {
            revcom(&read.bases)
        } else {
            read.bases.clone()
        };
        let tp = f.contains(&"tp:A:S");
        let flag = u32::from(rev) * 16 + u32::from(tp) * 256;
        let tpos: usize = f[7].parse().unwrap();
        out.push_str(&format!(
            "{}\t{flag}\tctg\t{}\t60\t{lead}S{cg}{trail}S\t*\t0\t0\t{}\t*\n",
            f[0],
            tpos + 1,
            String::from_utf8_lossy(&bases)
        ));
    }
    out
}

/// MHAP from a PAF: numbers for names, from 1, and the two strand flags.
fn mhap_of(paf: &str, reads: &[Seq]) -> String {
    let mut out = String::new();
    for line in paf.lines() {
        let f: Vec<&str> = line.split('\t').collect();
        if f.contains(&"tp:A:S") {
            continue;
        }
        let a = reads.iter().position(|r| r.name == f[0]).unwrap() + 1;
        let b_rc = u8::from(f[4] == "-");
        out.push_str(&format!(
            "{a} 1 0.1 50 0 {} {} {} {b_rc} {} {} {}\n",
            f[2], f[3], f[1], f[7], f[8], f[6]
        ));
    }
    out
}

#[test]
fn the_same_overlaps_as_sam_or_as_mhap_give_what_the_paf_gives() {
    let w = world(4000, 22, 0.03, 25, 0.09);
    let targets = [seq("ctg", &w.draft)];
    let o = untrimmed();
    let with_cigar = paf(&targets, &w.reads, true);
    let by_paf = fasta(&run(&w, &with_cigar, &o));
    let by_sam = fasta(&run(&w, &sam_of(&with_cigar, &w.reads, w.draft.len()), &o));
    assert_eq!(by_sam, by_paf, "SAM carries the same CIGARs");

    let without = paf(&targets, &w.reads, false);
    assert!(!without.contains("cg:Z:"));
    let by_bare_paf = fasta(&run(&w, &without, &o));
    let by_mhap = fasta(&run(&w, &mhap_of(&without, &w.reads), &o));
    assert_eq!(
        by_mhap, by_bare_paf,
        "the same places, aligned by the same aligner"
    );

    // and each of the two ways is close to the truth
    let first = |text: &str| text.lines().nth(1).unwrap().as_bytes().to_vec();
    let (a, b) = (
        off(&first(&by_paf), &w.truth),
        off(&first(&by_bare_paf), &w.truth),
    );
    eprintln!(
        "MEASURED draft {} edits; with CIGARs {a}; without, aligned by the program {b}",
        off(&w.draft, &w.truth)
    );
    assert!(
        a * 10 <= off(&w.draft, &w.truth) && b * 10 <= off(&w.draft, &w.truth),
        "{a} {b}"
    );
}

#[test]
fn errors_on_the_edges_of_windows_are_put_right_by_exact_reads_from_both_strands() {
    let truth = genome(1203, 5);
    let mut draft = truth.clone();
    for at in [0, 499, 500, 999, 1000, 1202] {
        draft[at] = if truth[at] == b'A' { b'C' } else { b'A' };
    }
    let reads: Vec<Seq> = vec![
        seq("f1", &truth),
        seq("f2", &truth),
        seq("b1", &revcom(&truth)),
        seq("b2", &revcom(&truth)),
    ];
    let mut text = String::new();
    for (name, strand) in [("f1", '+'), ("f2", '+'), ("b1", '-'), ("b2", '-')] {
        text.push_str(&exact_line(name, "ctg", 1203, strand));
    }
    let o = Options {
        // the ends of the target are trimmed by a bar of half the layers: all pass everywhere, so nothing is cut
        ..Options::default()
    };
    let out = polish(&reads, &[seq("ctg", &draft)], &parse(&text).unwrap(), &o)
        .unwrap()
        .0;
    assert_eq!(out[0].bases, truth);
    assert_eq!((out[0].windows, out[0].polished, out[0].reads), (3, 3, 4));
}

#[test]
fn the_output_is_the_same_for_any_number_of_threads() {
    let w = world(3000, 23, 0.03, 20, 0.09);
    let text = paf(&[seq("ctg", &w.draft)], &w.reads, true);
    let with = |threads| {
        run(
            &w,
            &text,
            &Options {
                threads,
                ..Options::default()
            },
        )
    };
    let one = with(1);
    assert_eq!(one, with(4));
    assert_eq!(one, with(0));
}

#[test]
fn a_target_that_no_read_overlaps_is_written_only_when_asked_and_is_not_changed() {
    let w = world(2000, 24, 0.03, 20, 0.09);
    let idle = genome(700, 99);
    let targets = vec![seq("ctg", &w.draft), seq("idle", &idle)];
    let overlaps = parse(&paf(&targets, &w.reads, true)).unwrap();
    let (kept, report) = polish(&w.reads, &targets, &overlaps, &Options::default()).unwrap();
    assert_eq!(
        kept.iter().map(|j| j.name.as_str()).collect::<Vec<_>>(),
        ["ctg"]
    );
    let own = w.draft.len().div_ceil(500);
    assert_eq!(report.windows, own + 2);
    assert!(
        report.polished + 1 >= own && report.polished <= own,
        "{} of {own}",
        report.polished
    );
    let with_u = Options {
        unpolished: true,
        ..Options::default()
    };
    let (all, _) = polish(&w.reads, &targets, &overlaps, &with_u).unwrap();
    assert_eq!(all.len(), 2);
    assert_eq!(
        (all[1].bases.clone(), all[1].polished, all[1].reads),
        (idle, 0, 0)
    );
}

#[test]
fn overlaps_of_other_files_are_refused_and_so_are_options_that_cannot_run() {
    let w = world(1500, 25, 0.03, 15, 0.09);
    let text = exact_line("nobody", "nowhere", 1000, '+');
    let e = polish(
        &w.reads,
        &[seq("ctg", &w.draft)],
        &parse(&text).unwrap(),
        &Options::default(),
    )
    .unwrap_err();
    assert!(e.contains("None of the overlaps"), "{e}");
    let bad = |o: Options| polish(&w.reads, &[seq("ctg", &w.draft)], &[], &o).unwrap_err();
    assert!(bad(Options {
        window: 0,
        ..Options::default()
    })
    .contains("window"));
    assert!(bad(Options {
        error: 1.5,
        ..Options::default()
    })
    .contains("error"));
    assert!(bad(Options {
        quality: f64::NAN,
        ..Options::default()
    })
    .contains("quality"));
    let scores = |m, x, g| Options {
        scores: crate::seq::polish::Scores {
            matched: m,
            mismatched: x,
            gap: g,
        },
        ..Options::default()
    };
    assert!(bad(scores(0, -5, -4)).contains("score"));
    assert!(bad(scores(3, 5, -4)).contains("score"));
    assert!(bad(scores(3, -5, 4)).contains("score"));
    assert!(bad(scores(3, -500, -4)).contains("score"));
}

#[test]
fn no_overlap_at_all_is_no_error_and_writes_nothing_without_dash_u() {
    let w = world(1500, 26, 0.03, 15, 0.09);
    let (kept, report) =
        polish(&w.reads, &[seq("ctg", &w.draft)], &[], &Options::default()).unwrap();
    assert!(kept.is_empty());
    assert_eq!(report.select.total, 0);
}

#[test]
fn reads_corrected_with_the_reads_that_overlap_them_come_out_nearer_their_truth() {
    let truth = genome(3000, 27);
    let mut r = Rng::new(77);
    let taken = samples(&truth, 25, 1000, 1500, 0.10, &mut r);
    let reads = of_samples(&taken);
    let text = paf_overlaps(&reads);
    let (lines, short) = short_cigars(&text);
    let overlaps = parse(&text).unwrap();
    let o = Options {
        fragment: true,
        trim: false,
        ..Options::default()
    };
    let (out, report) = polish(&reads, &reads, &overlaps, &o).unwrap();
    assert!(
        out.len() * 10 >= reads.len() * 9,
        "{} of {} reads written",
        out.len(),
        reads.len()
    );
    let (mut before, mut after, mut bases) = (0, 0, 0);
    for done in &out {
        let s = taken.iter().find(|s| s.name == done.name).unwrap();
        let mut real = truth[s.start..s.end].to_vec();
        if s.rev {
            real = revcom(&real);
        }
        before += off(&s.bases, &real);
        after += off(&done.bases, &real);
        bases += real.len();
    }
    eprintln!(
        "MEASURED {} of {} reads corrected: {before} edits in {bases} bases before ({:.2} %), {after} after ({:.2} %); {} overlaps, {} of them of a read with itself; {short} of {lines} lines of the mapper's overlaps have a CIGAR shorter than their columns",
        out.len(),
        reads.len(),
        100.0 * before as f64 / bases as f64,
        100.0 * after as f64 / bases as f64,
        report.select.total,
        report.select.same_name
    );
    assert!(after * 4 <= before, "{after} edits left of {before}");
    assert!(report.select.same_name > 0);
}

#[test]
fn the_fasta_header_has_the_name_the_length_the_reads_that_took_part_and_the_share_of_windows_polished(
) {
    let j = |name: &str, bases: &[u8], windows, polished, reads| Joined {
        name: name.to_string(),
        bases: bases.to_vec(),
        windows,
        polished,
        reads,
    };
    let text = fasta(&[j("a", b"ACGT", 4, 3, 12), j("b", b"GG", 0, 0, 0)]);
    assert_eq!(
        text,
        ">a LN:i:4 RC:i:12 XC:f:0.750000\nACGT\n>b LN:i:2 RC:i:0 XC:f:0.000000\nGG\n"
    );
    assert_eq!(fasta_text(&[("x", b"AC")]), ">x\nAC\n");
}
