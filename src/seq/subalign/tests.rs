use super::*;
use crate::seq::dna::revcom;
use crate::seq::minimap::sim::{genome, noisy, Rng};
use crate::seq::variants::sam::{cigar_text, Record, REVERSE, UNMAPPED};

fn read(name: &str, seq: &[u8]) -> Read {
    Read {
        name: name.into(),
        seq: seq.to_vec(),
        qual: Vec::new(),
    }
}

fn targets(set: &[(&str, &[u8])]) -> Vec<(String, Vec<u8>)> {
    set.iter()
        .map(|(n, s)| (n.to_string(), s.to_vec()))
        .collect()
}

#[test]
fn reads_come_out_as_sam_records_on_either_strand_or_unmapped() {
    let (a, b) = (genome(3000, 41), genome(2000, 42));
    let mut backwards = read("back", &revcom(&b[700..800]));
    backwards.qual = (0..100).map(|i| (i % 30) as u8 + 10).collect();
    let reads = [
        read("fore", &a[1000..1100]),
        backwards.clone(),
        read("lost", &genome(100, 43)),
        read("tiny", &a[..10]),
    ];
    let sam = align_reads(
        &targets(&[("a", &a), ("b", &b)]),
        &reads,
        &Options::default(),
    )
    .unwrap();
    assert_eq!(
        sam.targets,
        [("a".to_string(), 3000), ("b".to_string(), 2000)]
    );
    assert_eq!(sam.records.len(), 4);
    let first = &sam.records[0];
    assert_eq!(
        (first.target.as_deref(), first.pos, first.flag, first.mapq),
        (Some("a"), 1000, 0, 200)
    );
    assert_eq!(cigar_text(&first.cigar), "100M");
    assert_eq!(first.seq, reads[0].seq);
    assert_eq!(first.tags, ["NM:i:0", "NH:i:1"]);
    let second = &sam.records[1];
    assert_eq!(
        (second.target.as_deref(), second.pos, second.flag),
        (Some("b"), 700, REVERSE)
    );
    // as it lies against the target, with its qualities turned round
    assert_eq!(second.seq, &b[700..800]);
    let turned: Vec<u8> = backwards.qual.iter().rev().copied().collect();
    assert_eq!(second.qual, turned);
    for lost in &sam.records[2..] {
        assert_eq!((lost.flag, lost.target.as_deref()), (UNMAPPED, None));
    }
}

#[test]
fn a_read_that_lies_as_well_in_two_places_is_written_once_with_its_score_shared() {
    let (a, copy, b) = (genome(800, 44), genome(300, 45), genome(800, 46));
    let g = [&a[..], &copy, &b, &copy].concat();
    let reads = [read("twice", &copy[100..200])];
    let sam = align_reads(&targets(&[("g", &g)]), &reads, &Options::default()).unwrap();
    assert_eq!(sam.records.len(), 1);
    let r = &sam.records[0];
    // the first of the two places
    assert_eq!((r.pos, r.mapq), (900, 100));
    assert!(r.tags.contains(&"NH:i:2".to_string()), "{:?}", r.tags);
}

#[test]
fn of_two_places_with_the_same_votes_the_one_that_fits_better_wins() {
    // two copies that differ in a few bases between the subreads, where no subread reaches
    let copy = genome(300, 47);
    let mut worse = copy.clone();
    for i in [103, 123] {
        worse[i] = if worse[i] == b'A' { b'C' } else { b'A' };
    }
    let g = [&genome(500, 48)[..], &worse, &genome(500, 49), &copy].concat();
    let reads = [read("r", &copy[100..200])];
    let sam = align_reads(&targets(&[("g", &g)]), &reads, &Options::default()).unwrap();
    let r = &sam.records[0];
    assert_eq!((r.pos, r.mapq), (1400, 200), "{:?}", r.tags);
}

#[test]
fn options_that_cannot_be_used_are_refused() {
    let g = genome(100, 50);
    let refused = |o: Options, needle: &str| {
        let err = align_reads(&targets(&[("g", &g)]), &[read("r", &g)], &o).unwrap_err();
        assert!(err.contains(needle), "{err}");
    };
    refused(
        Options {
            subreads: 0,
            ..Options::default()
        },
        "-n",
    );
    refused(
        Options {
            min_votes: 0,
            ..Options::default()
        },
        "-m",
    );
    refused(
        Options {
            subreads: 4,
            min_votes: 5,
            ..Options::default()
        },
        "-m",
    );
    refused(
        Options {
            max_indel: 201,
            ..Options::default()
        },
        "-I",
    );
    assert!(align_reads(&[], &[read("r", &g)], &Options::default()).is_err());
    let err = align_reads(
        &targets(&[("a", &g), ("a", &g)]),
        &[read("r", &g)],
        &Options::default(),
    )
    .unwrap_err();
    assert!(err.contains("'a'") && err.contains("twice"), "{err}");
    let err = align_reads(
        &targets(&[("a", &g), ("b", b"")]),
        &[read("r", &g)],
        &Options::default(),
    )
    .unwrap_err();
    assert!(err.contains("'b'") && err.contains("no bases"), "{err}");
}

/// How many of `n` reads of 100 bases with the given errors are mapped, and how many of those are where they came from.
fn mapped_right(sub: f64, indel: f64, n: usize, seed: u32) -> (usize, usize) {
    let g = genome(200_000, seed);
    let mut r = Rng::new(seed + 1);
    let mut truth = Vec::new();
    let reads: Vec<Read> = (0..n)
        .map(|i| {
            let start = r.below(g.len() - 120);
            let back = i % 2 == 0;
            let mut seq = noisy(&g[start..start + 110], sub, indel, indel, &mut r);
            seq.truncate(100);
            truth.push((start, back));
            read(&format!("{i}"), &if back { revcom(&seq) } else { seq })
        })
        .collect();
    let sam = align_reads(&targets(&[("g", &g)]), &reads, &Options::default()).unwrap();
    let (mut mapped, mut right) = (0, 0);
    for (record, &(start, back)) in sam.records.iter().zip(&truth) {
        if record.flag & UNMAPPED != 0 {
            continue;
        }
        mapped += 1;
        let near = record.pos.abs_diff(start) <= 12;
        right += usize::from(near && (record.flag & REVERSE != 0) == back);
    }
    (mapped, right)
}

#[test]
fn nearly_every_read_with_few_errors_is_mapped_to_where_it_came_from() {
    let (mapped, right) = mapped_right(0.005, 0.0005, 2000, 51);
    assert!(mapped >= 1990 && right >= mapped - 2, "{mapped} {right}");
    let (mapped, right) = mapped_right(0.02, 0.002, 2000, 53);
    assert!(mapped >= 1900 && right >= mapped - 6, "{mapped} {right}");
}

/// The records of exact stretches of `g` taken from each of the places given, as reads.
fn exact(g: &[u8], places: impl Iterator<Item = usize>, length: usize) -> Vec<Record> {
    let reads: Vec<Read> = places
        .map(|at| read(&format!("{at}"), &g[at..at + length]))
        .collect();
    align_reads(&targets(&[("g", g)]), &reads, &Options::default())
        .unwrap()
        .records
}

fn tag<'a>(r: &'a Record, name: &str) -> &'a str {
    r.tags
        .iter()
        .find_map(|t| t.strip_prefix(name))
        .unwrap_or_else(|| panic!("no {name} in {:?}", r.tags))
}

#[test]
fn an_exact_read_across_a_short_repeat_has_no_gap() {
    // twenty As, and ten CAs, between stretches that are nothing like them
    for unit in [&b"A"[..], b"CA"] {
        let run = unit.repeat(20 / unit.len());
        let g = [&genome(300, 81)[..], b"G", &run, b"G", &genome(300, 82)].concat();
        for r in exact(&g, 215..300, 100) {
            assert_eq!(
                (cigar_text(&r.cigar), tag(&r, "NM:i:")),
                ("100M".into(), "0"),
                "{}",
                r.name
            );
        }
    }
}

#[test]
fn one_more_unit_in_a_short_repeat_is_one_gap_and_nothing_else() {
    let (left, right) = (genome(300, 83), genome(300, 84));
    let g = [&left[..], b"G", &b"A".repeat(18), b"G", &right].concat();
    let more = [&left[..], b"G", &b"A".repeat(19), b"G", &right].concat();
    let reads: Vec<Read> = (240..290)
        .map(|at| read(&format!("{at}"), &more[at..at + 100]))
        .collect();
    let sam = align_reads(&targets(&[("g", &g)]), &reads, &Options::default()).unwrap();
    for r in &sam.records {
        assert_eq!(tag(r, "NM:i:"), "1", "{} {}", r.name, cigar_text(&r.cigar));
        assert_eq!(r.cigar.iter().filter(|c| c.0 == 'I').count(), 1);
    }
}

#[test]
fn a_read_with_an_insertion_and_later_a_deletion_has_both() {
    let g = genome(2000, 85);
    let read_ = [&g[500..540], &genome(3, 86), &g[540..600], &g[603..650]].concat();
    let sam = align_reads(
        &targets(&[("g", &g)]),
        &[read("r", &read_)],
        &Options::default(),
    )
    .unwrap();
    let r = &sam.records[0];
    assert_eq!(r.pos, 500, "{}", cigar_text(&r.cigar));
    let ops: Vec<char> = r.cigar.iter().map(|c| c.0).collect();
    assert_eq!(ops, ['M', 'I', 'M', 'D', 'M'], "{}", cigar_text(&r.cigar));
    assert!(tag(r, "NM:i:").parse::<usize>().unwrap() <= 7);
}

#[test]
fn a_tail_that_is_not_of_the_reference_is_clipped_and_no_gap_is_made_for_it() {
    let g = genome(20_000, 87);
    let reads: Vec<Read> = (0..200)
        .map(|i| {
            let at = 100 + i * 90;
            let tail = 10 + i % 31;
            let seq = [&g[at..at + 100 - tail], &genome(tail, 1000 + i as u32)].concat();
            read(&format!("{i}"), &seq)
        })
        .collect();
    let sam = align_reads(&targets(&[("g", &g)]), &reads, &Options::default()).unwrap();
    let gapped = sam
        .records
        .iter()
        .filter(|r| r.cigar.iter().any(|c| c.0 == 'I' || c.0 == 'D'))
        .count();
    assert!(gapped <= 2, "{gapped}");
    // reads whose tail is long keep their place, clipped
    for (i, r) in sam.records.iter().enumerate().filter(|(i, _)| i % 31 > 15) {
        if r.flag & UNMAPPED != 0 {
            continue;
        }
        assert_eq!(r.pos, 100 + i * 90, "{}", cigar_text(&r.cigar));
        assert_eq!(
            r.cigar.last().map(|c| c.0),
            Some('S'),
            "{}",
            cigar_text(&r.cigar)
        );
    }
}

#[test]
fn a_copy_that_needs_gaps_does_not_win_over_an_exact_one_however_much_it_covers() {
    // R, and elsewhere R with two bases put in after its thirtieth
    let r150 = genome(150, 88);
    let paralogue = [&r150[..30], b"TT", &r150[30..]].concat();
    let g = [
        &genome(300, 89)[..],
        &r150,
        &genome(300, 90),
        &paralogue,
        &genome(300, 91),
    ]
    .concat();
    let records = exact(&g, std::iter::once(300), 150);
    let r = &records[0];
    assert_eq!(
        (r.pos, tag(r, "NM:i:"), tag(r, "NH:i:"), r.mapq),
        (300, "0", "1", 200)
    );
}

#[test]
fn every_one_of_many_copies_counts_among_the_places() {
    let unit = genome(250, 92);
    let mut g = genome(200, 93);
    let mut first = None;
    for i in 0..22 {
        first.get_or_insert(g.len());
        g.extend(&unit);
        g.extend(genome(50, 200 + i));
    }
    let reads = [read("r", &unit[40..140])];
    let sam = align_reads(&targets(&[("g", &g)]), &reads, &Options::default()).unwrap();
    let r = &sam.records[0];
    assert_eq!(
        (r.pos, tag(r, "NH:i:"), r.mapq),
        (first.unwrap() + 40, "22", 9)
    );
}

#[test]
fn places_a_few_bases_apart_in_a_tandem_repeat_are_each_a_place() {
    // thirteen copies of five bases: a read of fifty from inside them fits at four places
    let unit = b"ACGTT";
    let g = [
        &genome(100, 94)[..],
        b"G",
        &unit.repeat(13),
        b"C",
        &genome(100, 95),
    ]
    .concat();
    let reads = [read("r", &unit.repeat(10))];
    let sam = align_reads(&targets(&[("g", &g)]), &reads, &Options::default()).unwrap();
    let r = &sam.records[0];
    assert_eq!((r.pos, tag(r, "NH:i:"), r.mapq), (101, "4", 50));
}

#[test]
fn a_very_large_number_of_places_and_a_long_read_are_taken() {
    let g = genome(30_000, 96);
    let o = Options {
        subreads: usize::MAX,
        ..Options::default()
    };
    let sam = align_reads(&targets(&[("g", &g)]), &[read("r", &g[100..200])], &o).unwrap();
    assert_eq!(sam.records[0].pos, 100);
    // a long read, which is not what this is for, takes time in proportion to its length
    let long = [&g[1000..9000], &g[9004..19_000]].concat();
    let sam = align_reads(
        &targets(&[("g", &g)]),
        &[read("long", &long)],
        &Options::default(),
    )
    .unwrap();
    let r = &sam.records[0];
    assert_eq!(
        (r.pos, tag(r, "NM:i:")),
        (1000, "4"),
        "{}",
        cigar_text(&r.cigar)
    );
}

#[test]
fn a_perfect_read_that_starts_or_ends_in_a_homopolymer_or_a_short_repeat_is_perfect() {
    // the run of As begins at a base that is two more than a multiple of three, so that the stretch at its beginning is not indexed
    let g = [
        &genome(1001, 101)[..],
        &b"A".repeat(17),
        b"G",
        &genome(300, 102),
    ]
    .concat();
    // the read begins in the run, one base before it, in the middle of it, and ends at its end and one base past
    for (at, len) in [(1001, 100), (1000, 100), (1005, 100), (960, 58), (950, 69)] {
        let records = exact(&g, std::iter::once(at), len);
        let r = &records[0];
        assert_eq!(
            (r.pos, cigar_text(&r.cigar), tag(r, "NM:i:")),
            (at, format!("{len}M"), "0"),
            "{at}"
        );
    }
    let repeat = [
        &genome(1001, 103)[..],
        &b"AC".repeat(9),
        b"G",
        &genome(300, 104),
    ]
    .concat();
    for at in 1001..1010 {
        let records = exact(&repeat, std::iter::once(at), 100);
        assert_eq!(cigar_text(&records[0].cigar), "100M", "{at}");
    }
}

#[test]
fn a_larger_longest_indel_does_not_turn_a_perfect_read_into_a_long_insertion() {
    // the same 18 bases twice, 22 bases apart
    let unit = genome(18, 105);
    let g = [
        &genome(1000, 106)[..],
        &unit,
        &genome(22, 107),
        &unit,
        &genome(600, 108),
    ]
    .concat();
    let o = Options {
        max_indel: 40,
        ..Options::default()
    };
    let reads = [read("r", &g[1000..1100])];
    let sam = align_reads(&targets(&[("g", &g)]), &reads, &o).unwrap();
    let r = &sam.records[0];
    assert_eq!((r.pos, cigar_text(&r.cigar)), (1000, "100M".to_string()));
}

#[test]
fn a_character_that_is_no_letter_is_refused_in_the_reference_and_in_a_read() {
    let g = genome(500, 109);
    let spaced = [&g[..100], b" ", &g[100..]].concat();
    let err = align_reads(
        &targets(&[("g", &spaced)]),
        &[read("r", &g[..100])],
        &Options::default(),
    )
    .unwrap_err();
    assert!(err.contains("'g'") && err.contains("not a letter"), "{err}");
    let bad = [&g[..40], b"\t", &g[40..100]].concat();
    let err = align_reads(
        &targets(&[("g", &g)]),
        &[read("odd", &bad)],
        &Options::default(),
    )
    .unwrap_err();
    assert!(
        err.contains("'odd'") && err.contains("not a letter"),
        "{err}"
    );
}

#[test]
fn a_read_too_long_for_a_wide_band_is_aligned_without_gaps() {
    // 20,100 bases against a band of 400 diagonals are over the 8 million cells that one alignment may take: only each diagonal alone is tried
    let g = genome(30_000, 111);
    let long = [&g[1000..11_000], &g[11_003..21_103]].concat();
    let cigar = |max_indel| {
        let o = Options {
            max_indel,
            ..Options::default()
        };
        let sam = align_reads(&targets(&[("g", &g)]), &[read("r", &long)], &o).unwrap();
        cigar_text(&sam.records[0].cigar)
    };
    assert!(cigar(5).contains("3D"), "{}", cigar(5));
    let wide = cigar(200);
    assert!(!wide.contains('D') && wide.contains('S'), "{wide}");
}

#[test]
fn the_defaults_are_the_papers_and_this_programs() {
    assert_eq!(
        Options::default(),
        Options {
            subreads: 10,
            min_votes: 3,
            max_indel: 5,
            most_repeats: 24
        }
    );
}

#[test]
fn a_letter_n_in_the_reference_is_never_a_match_not_even_for_an_n_in_the_read() {
    let mut g = genome(500, 130);
    g[250] = b'N';
    let records = exact(&g, std::iter::once(200), 100);
    let r = &records[0];
    assert_eq!(
        (cigar_text(&r.cigar), tag(r, "NM:i:")),
        ("100M".into(), "1")
    );
}

#[test]
fn a_tail_that_runs_past_the_end_of_the_target_is_clipped_not_put_in_as_an_insertion() {
    // the read ends with the last two bases of the target again: 26 matches and 2 inserted and 2 more would score less than 28 and a clip
    let g = genome(400, 120);
    let long = [&g[372..], &g[398..]].concat();
    let sam = align_reads(
        &targets(&[("g", &g)]),
        &[read("r", &long)],
        &Options::default(),
    )
    .unwrap();
    let r = &sam.records[0];
    assert_eq!((r.pos, cigar_text(&r.cigar)), (372, "28M2S".to_string()));
}

#[test]
fn of_ends_that_score_the_same_the_longer_is_taken() {
    // after a hundred bases that match: two that match, one that does not, four that do (the same score as after the two), then five that
    // match nothing
    let g = genome(600, 131);
    let other = |b: u8| match b {
        b'A' => b'C',
        b'C' => b'G',
        b'G' => b'T',
        _ => b'A',
    };
    let mut long = g[200..300].to_vec();
    for (i, b) in g[300..307].iter().enumerate() {
        long.push(if i == 2 { other(*b) } else { *b });
    }
    long.extend(g[307..312].iter().map(|b| other(*b)));
    let sam = align_reads(
        &targets(&[("g", &g)]),
        &[read("r", &long)],
        &Options::default(),
    )
    .unwrap();
    let r = &sam.records[0];
    assert_eq!((r.pos, cigar_text(&r.cigar)), (200, "107M5S".to_string()));
}

#[test]
fn bases_that_occur_more_often_than_f_allows_are_not_looked_up() {
    // every stretch of the unit occurs three times
    let unit = genome(100, 140);
    let mut g = genome(100, 141);
    for i in 0..3 {
        g.extend(&unit);
        g.extend(genome(60, 150 + i));
    }
    let mapped = |most_repeats| {
        let o = Options {
            most_repeats,
            ..Options::default()
        };
        let sam = align_reads(&targets(&[("g", &g)]), &[read("r", &unit)], &o).unwrap();
        sam.records[0].mapped()
    };
    assert!(mapped(3));
    assert!(!mapped(2));
}

#[test]
fn a_hundred_and_fifty_copies_are_a_hundred_and_fifty_places() {
    let unit = genome(250, 161);
    let mut g = genome(200, 162);
    let first = g.len();
    for i in 0..150 {
        g.extend(&unit);
        g.extend(genome(30, 300 + i));
    }
    let o = Options {
        most_repeats: 1000,
        ..Options::default()
    };
    let sam = align_reads(&targets(&[("g", &g)]), &[read("r", &unit[40..140])], &o).unwrap();
    let r = &sam.records[0];
    assert_eq!((r.pos, tag(r, "NH:i:"), r.mapq), (first + 40, "150", 1));
}

#[test]
fn the_qualities_of_a_read_on_the_other_strand_stay_with_their_bases() {
    let g = genome(1000, 160);
    let mut seq = g[300..400].to_vec();
    // a mismatch at the eleventh base, which has the lowest quality
    seq[10] = if seq[10] == b'A' { b'C' } else { b'A' };
    let mut qual = vec![40u8; 100];
    qual[10] = 2;
    let forward = Read {
        name: "f".into(),
        seq: seq.clone(),
        qual: qual.clone(),
    };
    let back = Read {
        name: "b".into(),
        seq: revcom(&seq),
        qual: qual.iter().rev().copied().collect(),
    };
    let sam = align_reads(
        &targets(&[("g", &g)]),
        &[forward, back],
        &Options::default(),
    )
    .unwrap();
    let (f, b) = (&sam.records[0], &sam.records[1]);
    assert_eq!((f.flag & REVERSE, b.flag & REVERSE), (0, REVERSE));
    assert_eq!(f.mapq, b.mapq);
}

/// A reference of two copies of a stretch of 100 bases, each edited as asked and between flanks of its own, and the stretch as a read:
/// where each copy begins, and what the votes and the bases covered of each come to.
struct Pair {
    reference: Vec<u8>,
    read: Vec<u8>,
    at: [usize; 2],
    votes: [usize; 2],
    covered: [usize; 2],
}

fn pair(seed: u32, first: &dyn Fn(&[u8]) -> Vec<u8>, second: &dyn Fn(&[u8]) -> Vec<u8>) -> Pair {
    let unit = genome(100, 1000 + seed);
    let one = first(&unit);
    // the flanks differ in length with the seed, so that the copies begin at every phase of the index (every third base)
    let (left, between) = (300 + seed as usize % 3, 300 + seed as usize / 3 % 3);
    let at = [left, left + one.len() + between];
    let reference = [
        &genome(left, 2000 + seed)[..],
        &one,
        &genome(between, 3000 + seed),
        &second(&unit),
        &genome(300, 4000 + seed),
    ]
    .concat();
    let index = Index::build(vec![("g".to_string(), reference.clone())], 24).unwrap();
    let found = candidates(&index, &unit, &Rules::default());
    let told = |place: usize| {
        found
            .iter()
            .find(|c| c.anchors[0].location.abs_diff(place as i64) <= 10)
            .map_or((0, 0), |c| (c.votes, c.covered))
    };
    let (a, b) = (told(at[0]), told(at[1]));
    Pair {
        reference,
        read: unit,
        at,
        votes: [a.0, b.0],
        covered: [a.1, b.1],
    }
}

/// The stretch with the base at each place changed.
fn change(at: &[usize]) -> impl Fn(&[u8]) -> Vec<u8> {
    let at = at.to_vec();
    move |unit| {
        let mut v = unit.to_vec();
        for &i in &at {
            v[i] = if v[i] == b'A' { b'C' } else { b'A' };
        }
        v
    }
}

fn placed(p: &Pair) -> Record {
    let sam = align_reads(
        &targets(&[("g", &p.reference)]),
        &[read("r", &p.read)],
        &Options::default(),
    )
    .unwrap();
    sam.records[0].clone()
}

#[test]
fn the_place_with_more_votes_is_taken_though_another_scores_a_little_better() {
    // the first copy differs at the third and seventh bases and the second in the middle: the first has two differences, and loses only the
    // first place (9 votes against 8)
    let mut tried = 0;
    for seed in 0..300 {
        let p = pair(seed, &change(&[2, 6]), &change(&[50]));
        if p.votes[0] != p.votes[1] + 1 {
            continue;
        }
        tried += 1;
        assert_eq!(placed(&p).pos, p.at[0], "seed {seed}");
    }
    assert!(tried >= 3, "{tried}");
}

#[test]
fn of_places_that_tie_the_one_the_subreads_cover_more_of_is_taken() {
    let (mut first, mut second) = (0, 0);
    for (a, b) in [(20, 70), (70, 20), (5, 90), (90, 5)] {
        for seed in 0..80 {
            let p = pair(seed, &change(&[a]), &change(&[b]));
            if p.votes[0] != p.votes[1] || p.covered[0] == p.covered[1] {
                continue;
            }
            let larger = usize::from(p.covered[1] > p.covered[0]);
            assert_eq!(placed(&p).pos, p.at[larger], "{a} {b} seed {seed}");
            if larger == 0 {
                first += 1;
            } else {
                second += 1;
            }
        }
    }
    assert!(first >= 2 && second >= 2, "{first} {second}");
}

#[test]
fn of_places_with_the_same_score_the_one_with_fewer_differences_is_taken() {
    // the first copy has a base the read has not (a deletion costs the score nothing); the second is exact
    let extra = |u: &[u8]| {
        let different = match u[98] {
            b'A' => b'C',
            b'C' => b'G',
            b'G' => b'T',
            _ => b'A',
        };
        [&u[..98], &[different], &u[98..]].concat()
    };
    let mut tried = 0;
    for seed in 0..100 {
        let p = pair(seed, &extra, &|u: &[u8]| u.to_vec());
        if p.votes[0] != p.votes[1] {
            continue;
        }
        tried += 1;
        let r = placed(&p);
        assert_eq!((r.pos, tag(&r, "NM:i:")), (p.at[1], "0"), "seed {seed}");
    }
    assert!(tried >= 10, "{tried}");
}

#[test]
fn a_gap_in_a_repeat_is_put_at_its_left_end() {
    // ten copies of a unit between stretches of their own; the read has 8, 9, 11 or 12 copies, from 40 bases before the repeat to 40 after
    let (left, right) = (genome(300, 170), genome(300, 171));
    let make =
        |run: usize, unit: &[u8]| [&left[..], b"G", &unit.repeat(run), b"T", &right].concat();
    for (unit, runs) in [
        (&b"A"[..], [(9, "1D"), (11, "1I"), (8, "2D"), (12, "2I")]),
        (b"CA", [(9, "2D"), (11, "2I"), (8, "4D"), (12, "4I")]),
    ] {
        let reference = make(10, unit);
        for (run, gap) in runs {
            let r = make(run, unit);
            let seq = r[261..261 + 40 + run * unit.len() + 1 + 40].to_vec();
            let sam = align_reads(
                &targets(&[("g", &reference)]),
                &[read("r", &seq)],
                &Options::default(),
            )
            .unwrap();
            let cigar = cigar_text(&sam.records[0].cigar);
            // forty bases, then the gap, then the rest
            assert!(
                cigar.starts_with(&format!("40M{gap}")),
                "{} {run}: {cigar}",
                String::from_utf8_lossy(unit)
            );
        }
    }
}

#[test]
fn bases_that_are_n_in_both_the_read_and_the_reference_are_clipped_like_other_mismatches() {
    // the read ends with the five N of the reference: each costs as a mismatch, so they are clipped, not aligned
    let mut g = genome(500, 172);
    g[260..265].fill(b'N');
    let sam = align_reads(
        &targets(&[("g", &g)]),
        &[read("r", &g[200..265])],
        &Options::default(),
    )
    .unwrap();
    let r = &sam.records[0];
    assert_eq!((r.pos, cigar_text(&r.cigar)), (200, "60M5S".to_string()));
}
