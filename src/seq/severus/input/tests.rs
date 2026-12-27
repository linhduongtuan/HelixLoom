use super::*;

/// The files of the samples, as `call` reads them.
fn read(paths: &[String], o: &Options) -> Result<(Targets, Data), String> {
    let files: Vec<Source> = paths.iter().map(|p| Source::File(p)).collect();
    super::read(&files, o)
}

fn folder(name: &str) -> std::path::PathBuf {
    let dir = std::env::temp_dir().join(format!(
        "helixloom-severus-input-{name}-{}",
        std::process::id()
    ));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

fn put(dir: &std::path::Path, name: &str, text: &str) -> String {
    let path = dir.join(name);
    std::fs::write(&path, text).unwrap();
    path.to_string_lossy().into_owned()
}

const HEADER: &str = "@SQ\tSN:c1\tLN:100000\n";

/// A record of read `r` at c1:1001 with the flag, CIGAR, bases and tags.
fn line(flag: u16, cigar: &str, seq: &str, tags: &str) -> String {
    format!("r\t{flag}\tc1\t1001\t60\t{cigar}\t*\t0\t0\t{seq}\t*\t{tags}\n")
}

fn data(records: &str) -> Data {
    // tests run side by side: each call has a folder of its own
    static CALLS: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
    let n = CALLS.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
    let dir = folder(&format!("data{n}"));
    let path = put(&dir, "a.sam", &format!("{HEADER}{records}"));
    let data = read(&[path], &Options::default()).unwrap().1;
    let _ = std::fs::remove_dir_all(&dir);
    data
}

#[test]
fn a_cigar_is_cut_at_large_deletions_and_reads_are_counted_as_sequenced() {
    let d = data(&line(
        16 + 2048,
        "100H700M39D10M40D800M200S",
        "*",
        "NM:i:94\tHP:i:2",
    ));
    let pieces: Vec<[u32; 4]> = d
        .pieces
        .iter()
        .map(|p| [p.start, p.end, p.from, p.to])
        .collect();
    // a read of 1810 bases on the reverse strand: the 40-base deletion cuts it, the 39-base one does not, and the pieces are in the
    // order of the read
    assert_eq!(pieces, [[1789, 2589, 200, 1000], [1000, 1749, 1000, 1710]]);
    assert_eq!((d.pieces[0].clip5, d.pieces[0].read_len), (200, 1810));
    // 15 mismatches (94 less the 79 bases deleted) in 1510 aligned bases
    assert_eq!((d.rows[0].mm, d.rows[0].aligned), (9, 1510));
    assert_eq!((d.rows[0].start, d.rows[0].end), (1000, 2589));
    // the haplotype of a supplementary record is not given to its pieces
    assert_eq!((d.rows[0].hp, d.pieces[0].hp), (2, 0));
}

#[test]
fn a_short_piece_is_folded_into_the_one_before_it() {
    let d = data(&line(0, "2000M100D500M100D2000M", "*", "NM:i:200"));
    let pieces: Vec<[u32; 3]> = d.pieces.iter().map(|p| [p.start, p.end, p.reach]).collect();
    assert_eq!(pieces, [[1000, 3000, 3500], [3700, 5700, 5700]]);
}

#[test]
fn a_read_in_one_piece_without_a_long_clip_keeps_no_piece() {
    let d = data(&line(0, "500S2000M", "*", "NM:i:0"));
    assert!(d.pieces.is_empty());
    assert_eq!(d.rows.len(), 1);
    let d = data(&line(0, "501S2000M", "*", "NM:i:0"));
    assert_eq!(d.pieces.len(), 1);
    assert!(!d.rows[0].split);
}

#[test]
fn insertions_that_the_aligner_cut_in_two_are_joined_in_the_order_of_the_reference() {
    let bases = "A".repeat(100) + &"C".repeat(60) + &"G".repeat(10) + &"T".repeat(70);
    let bases = bases + &"A".repeat(100);
    for flag in [0, 16] {
        let d = data(&line(flag, "100M60I10M70I100M", &bases, "NM:i:130"));
        assert_eq!(d.inserted.len(), 1);
        let i = &d.inserted[0];
        assert_eq!((i.pos, i.len), (1105, 130));
        assert_eq!(i.seq, ("C".repeat(60) + &"T".repeat(70)).as_bytes());
    }
    // hard clips are not among the bases of the record
    let bases = "A".repeat(100) + &"C".repeat(60) + &"A".repeat(100);
    let d = data(&line(2048, "50H100M60I100M", &bases, "NM:i:60"));
    assert_eq!(d.inserted[0].seq, "C".repeat(60).as_bytes());
}

#[test]
fn unmapped_records_are_passed_over_and_secondary_ones_need_no_nm() {
    let records = line(4, "*", "*", "") + &line(256, "100M", "*", "tp:A:S");
    let d = data(&records);
    assert!(d.rows.is_empty() && d.pieces.is_empty());
    assert_eq!(d.secondary.len(), 1);
}

#[test]
fn input_that_cannot_be_used_is_refused_with_its_file_and_record() {
    let dir = folder("bad");
    let good = put(
        &dir,
        "good.sam",
        &format!("{HEADER}{}", line(0, "100M", "*", "NM:i:0")),
    );
    for (name, text, said) in [
        (
            "no-nm",
            format!("{HEADER}{}", line(0, "100M", "*", "AS:i:5")),
            "record 1 (read r): it has no NM tag",
        ),
        (
            "minus",
            format!("{HEADER}{}", line(0, "100M", "*", "NM:i:-1")),
            "it has no NM tag",
        ),
        (
            "no-sq",
            line(0, "100M", "*", "NM:i:0"),
            "@SQ lines are needed",
        ),
        ("empty", String::new(), "@SQ lines are needed"),
        (
            "past",
            format!("{HEADER}{}", line(0, "99001M", "*", "NM:i:0")),
            "it ends past the end of its target",
        ),
        (
            "huge",
            format!("{HEADER}{}", line(0, "3000000000S1M", "*", "NM:i:0")),
            "is longer than",
        ),
        (
            "long",
            "@SQ\tSN:c1\tLN:3000000000\n".to_string(),
            "which is not from 1 to",
        ),
        ("twice", format!("{HEADER}{HEADER}"), "is there twice"),
    ] {
        let path = put(&dir, &format!("{name}.sam"), &text);
        let error = read(std::slice::from_ref(&path), &Options::default()).unwrap_err();
        assert!(
            error.starts_with(&path) && error.contains(said),
            "{name}: {error}"
        );
    }
    let other = put(&dir, "other.sam", "@SQ\tSN:c1\tLN:5\n");
    let error = read(&[good, other.clone()], &Options::default()).unwrap_err();
    assert!(
        error.starts_with(&other) && error.contains("not those of the first file"),
        "{error}"
    );
    let _ = std::fs::remove_dir_all(&dir);
}
