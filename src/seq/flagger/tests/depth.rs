//! The coverage of alignments against what was counted by hand.

use super::sim::Folder;
use crate::seq::flagger::cov::Series;
use crate::seq::flagger::depth::{from_file, Counting, Coverage, Pileup};
use crate::seq::variants::bam;
use crate::seq::variants::sam::parse;

/// A SAM line of a read whose bases are all A, with the number of bases that its CIGAR needs.
fn line(name: &str, flag: u16, target: &str, pos: usize, cigar: &str) -> String {
    let mut length = 0;
    let mut number = 0;
    for c in cigar.chars() {
        match c.to_digit(10) {
            Some(d) => number = number * 10 + d as usize,
            None => {
                if "MIS=X".contains(c) {
                    length += number;
                }
                number = 0;
            }
        }
    }
    let (seq, qual) = if length == 0 {
        ("*".to_string(), "*".to_string())
    } else {
        ("A".repeat(length), "I".repeat(length))
    };
    format!("{name}\t{flag}\t{target}\t{pos}\t60\t{cigar}\t*\t0\t0\t{seq}\t{qual}\n")
}

const HEADER: &str =
    "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c1\tLN:20\n@SQ\tSN:c2\tLN:10\n@SQ\tSN:c3\tLN:8\n";

/// Worked out by hand. On c1 (20 bases): r1 covers 1-10; r2 covers 6-8 and 11-14 (two bases deleted between); r3 covers 15-20 (its 2
/// clipped bases and its 3 inserted bases are not on c1); r4 is a secondary at 1-5; r5 did not map. On c2 (10 bases): r6 covers 3-7 on
/// the other strand; r7 is a supplementary alignment at 5-7. c3 has no read.
fn records() -> String {
    [
        line("r1", 0, "c1", 1, "10M"),
        line("r2", 0, "c1", 6, "3M2D4M"),
        line("r3", 0, "c1", 15, "2S4M3I2M"),
        line("r4", 256, "c1", 1, "5M"),
        "r5\t4\t*\t0\t0\t*\t*\t0\t0\tAAAA\tIIII\n".to_string(),
        line("r6", 16, "c2", 3, "5M"),
        line("r7", 2048, "c2", 5, "3M"),
    ]
    .concat()
}

fn how(count_secondary: bool, want_cov: bool) -> Counting {
    Counting {
        window_len: 1,
        want_cov,
        count_secondary,
    }
}

fn from_sam(text: &str, how: Counting) -> Result<Coverage, String> {
    let mut pile = Pileup::new(how);
    let targets = bam::each_text(text, |t, r| pile.add(t, &r))?;
    pile.finish(&targets)
}

fn means_of(c: &Coverage) -> Vec<Vec<f64>> {
    c.series.iter().map(|s: &Series| s.means.clone()).collect()
}

fn c1_without_the_secondary() -> Vec<f64> {
    // positions 1 to 20
    [1, 1, 1, 1, 1, 2, 2, 2, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]
        .map(f64::from)
        .to_vec()
}

const C2: [f64; 10] = [0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0, 0.0, 0.0, 0.0];

#[test]
fn the_coverage_of_a_small_sam_is_the_one_counted_by_hand() {
    let c = from_sam(&format!("{HEADER}{}", records()), how(false, true)).unwrap();
    assert_eq!(
        means_of(&c),
        [c1_without_the_secondary(), C2.to_vec(), vec![0.0; 8]]
    );
    assert_eq!(
        c.series.iter().map(|s| s.name.as_str()).collect::<Vec<_>>(),
        ["c1", "c2", "c3"]
    );
    // the file the documents show, with the zero coverage of c3 as a run
    let want = ">c1 20\n1\t5\t1\n6\t8\t2\n9\t20\t1\n>c2 10\n1\t2\t0\n3\t4\t1\n5\t7\t2\n8\t10\t0\n>c3 8\n1\t8\t0\n";
    assert_eq!(c.cov_text.as_deref(), Some(want));
    // counted: r1, r2, r3, r6, r7 (r4 is secondary, r5 unmapped); bases: 10 + 7 + 6 + 5 + 3
    assert_eq!(
        (
            c.tally.counted,
            c.tally.secondary,
            c.tally.unmapped,
            c.tally.bases
        ),
        (5, 1, 1, 31)
    );
}

#[test]
fn a_secondary_alignment_is_counted_only_when_asked() {
    let c = from_sam(&format!("{HEADER}{}", records()), how(true, false)).unwrap();
    let mut c1 = c1_without_the_secondary();
    for x in &mut c1[..5] {
        *x += 1.0;
    }
    assert_eq!(means_of(&c)[0], c1);
    assert_eq!((c.tally.counted, c.tally.secondary), (6, 0));
    assert!(c.cov_text.is_none());
}

#[test]
fn windows_are_made_from_the_same_coverage() {
    let c = from_sam(
        &format!("{HEADER}{}", records()),
        Counting {
            window_len: 5,
            want_cov: false,
            count_secondary: false,
        },
    )
    .unwrap();
    // c1 in windows of 5: 1-5 -> 1; 6-10 -> (2+2+2+1+1)/5; 11-15, 16-20 -> 1
    assert_eq!(means_of(&c)[0], [1.0, 1.6, 1.0, 1.0]);
    // c2 in windows of 5: 1-5 -> (0+0+1+1+2)/5; 6-10 -> (2+2+0+0+0)/5
    assert_eq!(means_of(&c)[1], [0.8, 0.8]);
    assert_eq!(means_of(&c)[2], [0.0]);
}

#[test]
fn a_bam_file_gives_what_the_sam_does_and_reads_come_in_any_order_within_a_target() {
    let sam = parse(&format!("{HEADER}{}", records())).unwrap();
    let folder = Folder::new("depthbam");
    let path = folder.put("a.bam", bam::testing::bam(&sam.targets, &sam.records));
    let c = from_file(&path, how(false, true)).unwrap();
    let by_sam = from_sam(&format!("{HEADER}{}", records()), how(false, true)).unwrap();
    assert_eq!(means_of(&c), means_of(&by_sam));
    assert_eq!(c.cov_text, by_sam.cov_text);
    // the reads of c1 turned round: r3, r2, r1 (then the secondary), the same coverage
    let mut shuffled = sam.records.clone();
    shuffled.swap(0, 2);
    let path = folder.put("b.bam", bam::testing::bam(&sam.targets, &shuffled));
    assert_eq!(
        means_of(&from_file(&path, how(false, false)).unwrap()),
        means_of(&by_sam)
    );
}

#[test]
fn a_file_with_a_header_and_no_alignments_is_all_zero() {
    let c = from_sam(HEADER, how(false, true)).unwrap();
    assert_eq!(
        c.cov_text.as_deref(),
        Some(">c1 20\n1\t20\t0\n>c2 10\n1\t10\t0\n>c3 8\n1\t8\t0\n")
    );
    assert_eq!(c.tally.counted, 0);
}

#[test]
fn alignments_that_are_not_together_by_target_are_refused_not_held_in_memory() {
    let text = format!(
        "{HEADER}{}{}{}",
        line("a", 0, "c1", 1, "5M"),
        line("b", 0, "c2", 1, "5M"),
        line("c", 0, "c1", 7, "5M")
    );
    let err = from_sam(&text, how(false, false)).err().unwrap();
    assert!(err.contains("c1") && err.contains("sort"), "{err}");
}

#[test]
fn an_alignment_past_the_end_of_its_target_a_missing_header_and_an_unknown_target_are_refused() {
    let past = format!("{HEADER}{}", line("long", 0, "c3", 5, "6M"));
    let err = from_sam(&past, how(false, false)).err().unwrap();
    assert!(
        err.contains("long") && err.contains("c3") && err.contains("past"),
        "{err}"
    );
    // a deletion that runs off the end is past it too
    let deleted = format!("{HEADER}{}", line("del", 0, "c3", 5, "2M5D"));
    assert!(from_sam(&deleted, how(false, false))
        .err()
        .unwrap()
        .contains("past"));
    // no @SQ lines: the lengths are not known
    let bare = line("r", 0, "c1", 1, "5M");
    let err = from_sam(&bare, how(false, false)).err().unwrap();
    assert!(err.contains("@SQ"), "{err}");
    let err = from_sam("", how(false, false)).err().unwrap();
    assert!(err.contains("@SQ"), "{err}");
    // a target that the header does not hold
    let err = from_sam(
        &format!("{HEADER}{}", line("x", 0, "zz", 1, "5M")),
        how(false, false),
    )
    .err()
    .unwrap();
    assert!(err.contains("zz"), "{err}");
}

#[test]
fn a_bam_file_that_is_cut_short_is_refused() {
    let sam = parse(&format!("{HEADER}{}", records())).unwrap();
    let bytes = bam::testing::bam(&sam.targets, &sam.records);
    let folder = Folder::new("depthcut");
    let path = folder.put("cut.bam", &bytes[..bytes.len() - 20]);
    let err = from_file(&path, how(false, false)).err().unwrap();
    assert!(err.contains("cut.bam"), "{err}");
}

#[test]
fn a_cigar_of_only_inserted_and_clipped_bases_covers_nothing() {
    let text = format!("{HEADER}{}", line("s", 0, "c1", 3, "4S3I"));
    let c = from_sam(&text, how(false, false)).unwrap();
    assert_eq!(means_of(&c)[0], vec![0.0; 20]);
}

#[test]
fn equal_and_mismatch_bases_count_and_a_skipped_stretch_moves_on_without_covering() {
    // bases 1 to 5 are 3= and 2X, 6 to 9 are skipped (4N), 10 to 12 are 3M
    let text = format!("{HEADER}{}", line("e", 0, "c1", 1, "3=2X4N3M"));
    let c = from_sam(&text, how(false, true)).unwrap();
    let mut want = vec![0.0; 20];
    for i in (0..5).chain(9..12) {
        want[i] = 1.0;
    }
    assert_eq!(means_of(&c)[0], want);
    assert_eq!(c.tally.bases, 8);
    // an alignment may end on the last base of its target, and one may be of that one base
    let text = format!(
        "{HEADER}{}{}",
        line("whole", 0, "c3", 1, "8M"),
        line("last", 0, "c3", 8, "1M")
    );
    let c = from_sam(&text, how(false, false)).unwrap();
    assert_eq!(means_of(&c)[2], [1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 2.0]);
}

#[test]
fn duplicates_and_reads_that_failed_the_checks_are_counted_and_every_base_is_covered() {
    // the flags 1024 (duplicate) and 512 (failed the checks) are not looked at, as `docs/FLAGGER.md` says
    let text = format!(
        "{HEADER}{}{}",
        line("dup", 1024, "c3", 1, "4M"),
        line("bad", 512, "c3", 3, "4M")
    );
    let c = from_sam(&text, how(false, false)).unwrap();
    assert_eq!(means_of(&c)[2], [1.0, 1.0, 2.0, 2.0, 1.0, 1.0, 0.0, 0.0]);
    assert_eq!((c.tally.counted, c.tally.secondary), (2, 0));
    // alignments cover every base: nothing is "in no run"
    assert!(c.series.iter().all(|s| s.uncovered == 0));
}

#[test]
fn a_header_that_claims_more_than_sam_and_bam_allow_is_refused_and_not_allocated_for() {
    // with a window as long as a number can be, a target of that many bases is one window: the array for it was `size + 1` long, which
    // overflowed (a panic), and one of 4 terabytes was asked of the allocator, which the system then killed the run for
    for (length, window_len) in [
        (usize::MAX, usize::MAX),
        (4_000_000_000_000, 100_000_000_000),
    ] {
        let text = format!("@SQ\tSN:c\tLN:{length}\n{}", line("r", 0, "c", 1, "5M"));
        let how = Counting {
            window_len,
            want_cov: false,
            count_secondary: false,
        };
        let err = from_sam(&text, how).err().unwrap();
        assert!(
            err.contains("2147483647") && err.contains("header"),
            "{err}"
        );
    }
    // the longest target that is allowed is not refused for its length (a header only: no array is made for a target with no reads)
    let text = "@SQ\tSN:c\tLN:2147483647\n";
    let how = Counting {
        window_len: usize::MAX,
        want_cov: false,
        count_secondary: false,
    };
    assert!(from_sam(text, how).is_ok());
}
