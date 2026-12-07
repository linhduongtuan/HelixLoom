use super::*;
use crate::seq::minimap::sim::genome;

fn read(seq: &[u8], q: u8) -> FastqRead {
    FastqRead {
        name: "r".into(),
        seq: seq.to_vec(),
        qual: vec![q; seq.len()],
    }
}

fn no_adapters() -> Options {
    Options {
        adapters: Vec::new(),
        ..Options::default()
    }
}

#[test]
fn the_counts_of_a_few_reads_are_exact() {
    // 100 of A (Q40), 100 of GC (Q20), 150 of ACGT (Q10), 200 of T with 20 N (Q30)
    let mut last = vec![b'T'; 180];
    last.extend([b'N'; 20]);
    let reads = vec![
        read(&[b'A'; 100], 40),
        read(&b"GC".repeat(50), 20),
        read(&b"ACGT".repeat(40)[..150], 10),
        read(&last, 30),
    ];
    let q = analyze(&reads, &no_adapters());
    assert_eq!((q.reads, q.bases), (4, 550));
    assert_eq!((q.min_length, q.max_length), (100, 200));
    assert_eq!((q.mean_length, q.median_length, q.n50), (137.5, 125.0, 150));
    // G or C: 100 + the C and G among 150 bases of ACGT (75) = 175 of 550
    assert!((q.gc_percent - 100.0 * 175.0 / 550.0).abs() < 1e-9);
    assert!((q.n_percent - 100.0 * 20.0 / 550.0).abs() < 1e-9);
    let mean = (100.0 * 40.0 + 100.0 * 20.0 + 150.0 * 10.0 + 200.0 * 30.0) / 550.0;
    assert!(q.has_quality && (q.mean_quality - mean).abs() < 1e-9);
    // at or over 20: the first two reads and the last; at or over 30: the first and the last
    assert!((q.q20_percent - 100.0 * 400.0 / 550.0).abs() < 1e-9);
    assert!((q.q30_percent - 100.0 * 300.0 / 550.0).abs() < 1e-9);
}

#[test]
fn n50_and_the_median_are_what_their_words_say() {
    assert_eq!(n50(&[200, 150, 100, 100]), 150);
    assert_eq!(n50(&[100]), 100);
    assert_eq!(n50(&[60, 30, 30, 30, 30]), 30);
    assert_eq!(n50(&[90, 30, 30, 30]), 90);
    // 4 of the 7 bases are half or more of them: 3 alone are not
    assert_eq!(n50(&[3, 2, 2]), 2);
    assert_eq!(n50(&[]), 0);
    assert_eq!(median(&[1, 2, 3]), 2.0);
    assert_eq!(median(&[1, 2, 3, 10]), 2.5);
    assert_eq!(median(&[]), 0.0);
}

#[test]
fn the_length_histogram_covers_every_read_in_bins_that_meet() {
    let lengths: Vec<usize> = (0..200).map(|i| 1000 + i * 5).collect();
    let h = length_histogram(&lengths, 20);
    assert_eq!(h.iter().map(|b| b.count).sum::<usize>(), 200);
    assert!(h.len() <= 20 && h.len() >= 19);
    assert_eq!(h[0].from, 1000);
    assert!(h.windows(2).all(|w| w[0].to == w[1].from));
    assert!(h.last().unwrap().to > 1995);
    // few lengths: one bin for each length, even those no read has
    let few = length_histogram(&[10, 12, 12, 15], 20);
    assert_eq!(
        few.iter()
            .map(|b| (b.from, b.to, b.count))
            .collect::<Vec<_>>(),
        [
            (10, 11, 1),
            (11, 12, 0),
            (12, 13, 2),
            (13, 14, 0),
            (14, 15, 0),
            (15, 16, 1)
        ]
    );
    // one length is one bin
    assert_eq!(
        length_histogram(&[7, 7, 7], 20),
        [Bin {
            from: 7,
            to: 8,
            count: 3
        }]
    );
    assert!(length_histogram(&[], 20).is_empty());
}

#[test]
fn the_mean_quality_of_each_read_is_counted_in_a_histogram_rounded_to_whole_numbers() {
    let mut mixed = vec![10u8; 50];
    mixed.extend(vec![11u8; 50]);
    let reads = vec![
        read(&[b'A'; 100], 10),
        read(&[b'A'; 100], 10),
        read(&[b'A'; 100], 30),
        FastqRead {
            name: "m".into(),
            seq: vec![b'A'; 100],
            qual: mixed,
        },
    ];
    let q = analyze(&reads, &no_adapters());
    assert_eq!(q.quality_histogram.len(), 31);
    assert_eq!(
        (
            q.quality_histogram[10],
            q.quality_histogram[11],
            q.quality_histogram[30]
        ),
        (2, 1, 1)
    );
    assert_eq!(q.quality_histogram.iter().sum::<usize>(), 4);
}

#[test]
fn short_reads_have_a_bin_to_each_position_and_the_quality_and_bases_are_of_that_position() {
    // ten reads of 10 bases: A then C then G then T repeated, quality 40 at the first position and 20 at the rest
    let seq = b"ACGTACGTAC";
    let mut qual = vec![20u8; 10];
    qual[0] = 40;
    let reads: Vec<FastqRead> = (0..10)
        .map(|_| FastqRead {
            name: "r".into(),
            seq: seq.to_vec(),
            qual: qual.clone(),
        })
        .collect();
    let q = analyze(&reads, &no_adapters());
    assert_eq!(q.positions.len(), 10);
    assert_eq!((q.positions[0].from, q.positions[0].to), (0, 1));
    assert_eq!((q.positions[9].from, q.positions[9].to), (9, 10));
    assert_eq!(
        (q.positions[0].quality, q.positions[1].quality),
        (Some(40.0), Some(20.0))
    );
    assert_eq!(q.positions[0].content, [100.0, 0.0, 0.0, 0.0, 0.0]);
    assert_eq!(q.positions[2].content, [0.0, 0.0, 100.0, 0.0, 0.0]);
    assert!(q.positions.iter().all(|p| p.bases == 10));
}

#[test]
fn a_long_read_is_binned_along_its_length_and_the_last_bin_ends_with_it() {
    let g = genome(1005, 3);
    let q = analyze(&[read(&g, 20)], &no_adapters());
    assert!(
        q.positions.len() <= 100 && q.positions.len() >= 90,
        "{}",
        q.positions.len()
    );
    assert_eq!(q.positions[0].from, 0);
    assert_eq!(q.positions.last().unwrap().to, 1005);
    assert!(q.positions.windows(2).all(|w| w[0].to == w[1].from));
    assert_eq!(q.positions.iter().map(|p| p.bases).sum::<u64>(), 1005);
    // shorter reads reach only the first bins: the base counts of the bins fall
    let reads = vec![read(&genome(1000, 4), 20), read(&genome(100, 5), 20)];
    let q = analyze(&reads, &no_adapters());
    assert_eq!(
        (q.positions[0].bases, q.positions.last().unwrap().bases),
        (20, 10)
    );
    // the bins can be asked for fewer
    let few = analyze(
        &[read(&genome(1000, 6), 20)],
        &Options {
            position_bins: 10,
            ..no_adapters()
        },
    );
    assert_eq!(few.positions.len(), 10);
}

#[test]
fn reads_of_fasta_have_no_quality_and_a_length_that_does_not_match_means_none() {
    let fasta = FastqRead {
        name: "a".into(),
        seq: genome(100, 7),
        qual: Vec::new(),
    };
    let q = analyze(std::slice::from_ref(&fasta), &no_adapters());
    assert!(!q.has_quality);
    assert_eq!(
        (q.mean_quality, q.q20_percent, q.q30_percent),
        (0.0, 0.0, 0.0)
    );
    assert!(q.quality_histogram.is_empty());
    assert!(q.positions.iter().all(|p| p.quality.is_none()));
    // a read with one fewer quality than bases is counted for its bases but not its quality
    let odd = FastqRead {
        name: "o".into(),
        seq: genome(100, 8),
        qual: vec![30; 99],
    };
    let q = analyze(&[fasta, odd, read(&genome(100, 9), 30)], &no_adapters());
    assert!(q.has_quality);
    assert_eq!((q.reads, q.bases), (3, 300));
    assert_eq!(q.quality_histogram.iter().sum::<usize>(), 1);
    assert_eq!(q.mean_quality, 30.0);
}

#[test]
fn an_adapter_is_found_in_the_reads_that_have_it_and_counted() {
    let truseq = &default_adapters()[0].seq;
    let mut with = genome(80, 10);
    with.extend_from_slice(&truseq[..25]);
    let mut at_start = truseq[..30].to_vec();
    at_start.extend(genome(70, 11));
    let reads = vec![
        read(&with, 30),
        read(&at_start, 30),
        read(&genome(105, 12), 30),
        read(&genome(105, 13), 30),
    ];
    let q = analyze(&reads, &Options::default());
    assert_eq!(q.adapters.len(), 4);
    assert_eq!(
        (
            q.adapters[0].name.as_str(),
            q.adapters[0].reads,
            q.adapters[0].percent
        ),
        ("Illumina TruSeq read 1", 2, 50.0)
    );
    // the second Illumina adapter shares only its first 13 bases with the first, which is too little for it to be found
    assert_eq!(
        (
            q.adapters[1].reads,
            q.adapters[2].reads,
            q.adapters[3].reads
        ),
        (0, 0, 0)
    );
}

#[test]
fn in_a_long_read_only_the_ends_are_searched_for_an_adapter() {
    let truseq = default_adapters()[0].seq.clone();
    let middle = [&genome(600, 14)[..], &truseq, &genome(600, 15)].concat();
    let end = [&genome(1200, 16)[..], &truseq[..30]].concat();
    // a read may begin up to four bases inside an adapter, as fastp allows
    let start = [&truseq[2..], &genome(1200, 17)[..]].concat();
    let q = analyze(
        &[read(&middle, 30), read(&end, 30), read(&start, 30)],
        &Options::default(),
    );
    assert_eq!(q.adapters[0].reads, 2);
    // the first five bases of the adapter at the 146th to 150th base of a long read are at no end of it
    let mut inside = genome(2000, 18);
    inside[145..150].copy_from_slice(&truseq[..5]);
    let q = analyze(&[read(&inside, 30)], &Options::default());
    assert_eq!(q.adapters[0].reads, 0);
    // and a whole adapter that begins before the 150th base and ends after it is at the start
    let mut across = genome(2000, 19);
    across[140..140 + truseq.len()].copy_from_slice(&truseq);
    assert_eq!(
        analyze(&[read(&across, 30)], &Options::default()).adapters[0].reads,
        1
    );
}

#[test]
fn the_last_length_bin_ends_with_the_longest_read_and_positions_no_quality_reaches_have_none() {
    let lengths: Vec<usize> = (1..=101).collect();
    let h = length_histogram(&lengths, 20);
    assert_eq!(h.last().unwrap().to, 102);
    let fasta = FastqRead {
        name: "long".into(),
        seq: genome(200, 20),
        qual: Vec::new(),
    };
    let q = analyze(&[read(&genome(100, 21), 30), fasta], &no_adapters());
    assert_eq!(q.positions[0].quality, Some(30.0));
    assert_eq!(q.positions.last().unwrap().quality, None);
    assert!(report::text(&q).lines().last().unwrap().contains(" - "));
    assert!(report::json(&q).contains("\"quality\":null"));
    // the line of the quality stops where the qualities do
    let page = html::page(&q, "t");
    let line = page
        .split("<polyline")
        .find(|part| part.contains("mean quality</title>"))
        .unwrap();
    let points = line.split('"').nth(1).unwrap().split(' ').count();
    assert_eq!(
        points,
        q.positions.iter().filter(|p| p.quality.is_some()).count()
    );
}

#[test]
fn adapters_can_be_chosen_and_there_may_be_none() {
    let mine = Adapter {
        name: "mine".into(),
        seq: b"GGGGCCCCAAAATTTT".to_vec(),
    };
    let mut seq = genome(100, 18);
    seq.extend_from_slice(&mine.seq);
    let o = Options {
        adapters: vec![mine],
        ..Options::default()
    };
    let q = analyze(&[read(&seq, 30), read(&genome(116, 19), 30)], &o);
    assert_eq!(
        (
            q.adapters.len(),
            q.adapters[0].name.as_str(),
            q.adapters[0].reads
        ),
        (1, "mine", 1)
    );
    assert!(analyze(&[read(&seq, 30)], &no_adapters())
        .adapters
        .is_empty());
    assert_eq!(default_adapters().len(), 4);
}

#[test]
fn reads_with_the_bases_of_one_before_them_are_duplicates() {
    let a = genome(100, 20);
    let reads = vec![
        read(&a, 30),
        read(&a, 20),
        read(&a.to_ascii_lowercase(), 10),
        read(&genome(100, 21), 30),
        read(&a[..99], 30),
    ];
    let q = analyze(&reads, &no_adapters());
    assert_eq!(q.duplicate_reads, 2);
    assert!((q.duplicate_percent - 40.0).abs() < 1e-9);
    assert_ne!(fingerprint(&a), fingerprint(&a[..99]));
    assert_eq!(fingerprint(b"acgt"), fingerprint(b"ACGT"));
    // the other strand is another sequence
    assert_ne!(fingerprint(&a), fingerprint(&crate::seq::dna::revcom(&a)));
}

#[test]
fn no_reads_give_a_report_of_zeros() {
    let q = analyze(&[], &Options::default());
    assert_eq!(
        (q.reads, q.bases, q.min_length, q.max_length, q.n50),
        (0, 0, 0, 0, 0)
    );
    assert_eq!(
        (q.mean_length, q.median_length, q.gc_percent),
        (0.0, 0.0, 0.0)
    );
    assert!(q.length_histogram.is_empty() && q.positions.is_empty() && !q.has_quality);
    assert!(q.adapters.iter().all(|a| a.reads == 0 && a.percent == 0.0));
    // an empty read among others counts as a read with no bases
    let q = analyze(&[read(b"", 30), read(&genome(50, 22), 30)], &no_adapters());
    assert_eq!((q.reads, q.bases, q.min_length), (2, 50, 0));
}

#[test]
fn the_defaults_are_the_choices_the_module_states() {
    let o = Options::default();
    assert_eq!(
        (o.length_bins, o.position_bins, o.adapters.len()),
        (20, 100, 4)
    );
}

#[test]
fn a_whole_adapter_that_starts_150_bases_into_a_long_read_is_not_at_an_end_of_it() {
    let adapter = default_adapters()[0].seq.clone();
    let counted = |at: usize| {
        let mut seq = genome(600, 61);
        seq[at..at + adapter.len()].copy_from_slice(&adapter);
        analyze(&[read(&seq, 30)], &Options::default()).adapters[0].reads
    };
    assert_eq!((counted(149), counted(150)), (1, 0));
}

#[test]
fn a_u_is_counted_as_a_t() {
    let q = analyze(&[read(b"UUUU", 30)], &no_adapters());
    assert_eq!(q.positions[0].content, [0.0, 0.0, 0.0, 100.0, 0.0]);
}
