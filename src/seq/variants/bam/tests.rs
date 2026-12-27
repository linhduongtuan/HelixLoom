use super::super::sam::{self, Record, Sam};
use super::testing::{bam, packed, plain};
use super::*;

fn folder(name: &str) -> std::path::PathBuf {
    let dir = std::env::temp_dir().join(format!("helixloom-bam-{name}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

fn put(dir: &std::path::Path, name: &str, bytes: &[u8]) -> String {
    let path = dir.join(name);
    std::fs::write(&path, bytes).unwrap();
    path.to_str().unwrap().to_string()
}

fn record(name: &str, flag: u16, target: &str, pos: usize, cigar: &str, seq: &str) -> Record {
    Record {
        name: name.into(),
        flag,
        target: (!target.is_empty()).then(|| target.to_string()),
        pos,
        mapq: 37,
        cigar: sam::parse_cigar(cigar).unwrap(),
        seq: seq.bytes().collect(),
        qual: (0..seq.len() as u8).collect(),
        tags: Vec::new(),
    }
}

fn examples() -> Sam {
    let mut tagged = record("tagged", 2048 + 16, "b", 41, "2H3S2M1I1M2D1M", "ACGTNACG");
    tagged.tags = [
        "NM:i:-3",
        "tp:A:P",
        "dv:f:0.25",
        "SA:Z:a,1,+,4M,60,0;",
        "ZB:B:c,-1,2",
        "ZS:B:S,65535",
        "ZI:B:I,4000000000",
    ]
    .map(String::from)
    .to_vec();
    let mut bare = record("odd", 0, "a", 0, "5M", "ACGTA");
    bare.qual.clear();
    let mut none = record("lost", 4, "", 0, "*", "GG");
    none.mapq = 0;
    Sam {
        targets: vec![("a".into(), 100), ("b".into(), 5000)],
        records: vec![tagged, bare, none, record("empty", 256, "b", 9, "4M", "")],
    }
}

#[test]
fn a_bam_file_gives_the_records_that_its_sam_gives() {
    let dir = folder("same");
    let it = examples();
    let text = put(&dir, "a.sam", sam::write(&it).as_bytes());
    let binary = put(&dir, "a.bam", &bam(&it.targets, &it.records));
    assert_eq!(load(&text).unwrap(), it);
    assert_eq!(load(&binary).unwrap(), it);
    // one reading says which of the two a file is
    assert!(matches!(content(&binary), Ok(Content::Alignments(s)) if s == it));
    assert!(matches!(content(&text), Ok(Content::Other(b)) if b == sam::write(&it).into_bytes()));
    // blocks that end in the middle of the header, of a number and of a record
    let split = put(
        &dir,
        "split.bam",
        &packed(&plain(&it.targets, &it.records), 7),
    );
    assert_eq!(load(&split).unwrap(), it);
    // gzipped SAM is read as SAM
    let gz = put(&dir, "a.sam.gz", &packed(sam::write(&it).as_bytes(), 100));
    assert_eq!(load(&gz).unwrap(), it);
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn a_record_typed_byte_by_byte_after_the_specification_is_read() {
    let mut bytes = b"BAM\x01".to_vec();
    bytes.extend([0, 0, 0, 0]); // no text
    bytes.extend([1, 0, 0, 0]); // one target
    bytes.extend([2, 0, 0, 0, b'x', 0, 0xe8, 3, 0, 0]); // x, 1000 long
    #[rustfmt::skip]
    let block: [u8; 52] = [
        0, 0, 0, 0,             // target 0
        6, 0, 0, 0,             // position 7, from 0
        3, 60,                  // name of 3 bytes, mapping quality 60
        0x49, 0x12,             // bin
        2, 0,                   // two CIGAR runs
        0x10, 0,                // flag 16
        3, 0, 0, 0,             // three bases
        0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0, 0, 0, 0, // no mate
        b'r', b'1', 0,
        0x10, 0, 0, 0,          // 1M
        0x24, 0, 0, 0,          // 2S
        0x12, 0x40,             // A, C, G
        30, 31, 32,
        b'N', b'M', b'C', 4,    // NM as one byte
    ];
    bytes.extend((block.len() as u32).to_le_bytes());
    bytes.extend(block);
    let dir = folder("typed");
    let got = load(&put(&dir, "t.bam", &packed(&bytes, 1000))).unwrap();
    assert_eq!(got.targets, [("x".to_string(), 1000)]);
    let mut want = record("r1", 16, "x", 6, "1M2S", "ACG");
    want.mapq = 60;
    want.qual = vec![30, 31, 32];
    want.tags = vec!["NM:i:4".into()];
    assert_eq!(got.records, [want]);
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn a_cigar_too_long_for_its_place_is_taken_from_the_tag() {
    let cigar: String = "1M1I".repeat(33_000);
    let it = vec![record("long", 0, "a", 0, &cigar, &"A".repeat(66_000))];
    let targets = vec![("a".to_string(), 100_000)];
    let dir = folder("long");
    let mut written = it.clone();
    written[0].qual = vec![20; 66_000];
    let got = load(&put(&dir, "l.bam", &bam(&targets, &written))).unwrap();
    assert_eq!(got.records, written);
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn a_file_cut_short_or_wrong_inside_is_refused() {
    let dir = folder("cut");
    let it = examples();
    let whole = bam(&it.targets, &it.records);
    let why = |name: &str, bytes: &[u8]| load(&put(&dir, name, bytes)).unwrap_err();
    // cut at the end of a block: everything before unpacks
    let said = why("end.bam", &whole[..whole.len() - 28]);
    assert!(said.contains("cut short"), "{said}");
    let said = why(
        "middle.bam",
        &packed(&plain(&it.targets, &it.records)[..200], 1000),
    );
    assert!(
        said.contains("middle of a record") || said.contains("shorter"),
        "{said}"
    );
    let mut wrong = it.records[1].clone();
    wrong.cigar = vec![('M', 4)];
    let said = why("cigar.bam", &bam(&it.targets, &[wrong]));
    assert!(said.contains("CIGAR"), "{said}");
    let mut bytes = plain(&it.targets, &it.records[1..2]);
    // behind the header and the length of the record
    let at = plain(&it.targets, &[]).len() + 4;
    bytes[at] = 9; // the number of the target
    let said = why("target.bam", &packed(&bytes, 1000));
    assert!(said.contains("does not hold"), "{said}");
    // a SAM line that names a target the header does not hold
    let said = why(
        "t.sam",
        b"@SQ\tSN:a\tLN:9\nr\t0\tz\t1\t0\t1M\t*\t0\t0\tA\t*\n",
    );
    assert!(said.contains("no @SQ line"), "{said}");
    let _ = std::fs::remove_dir_all(&dir);
}

/// `/dev/fd/N` of an open file: as `/dev/stdin` redirected from a file, opening it on a Mac gives the same place in the file, so that
/// what a first reading takes is gone for a second.
#[cfg(unix)]
fn as_stdin(file: &std::fs::File) -> String {
    use std::os::fd::AsRawFd;
    format!("/dev/fd/{}", file.as_raw_fd())
}

#[cfg(unix)]
#[test]
fn a_file_given_as_standard_input_is_read_from_its_start_and_once() {
    let dir = folder("stdin");
    let mut it = examples();
    it.records = (0..4000)
        .map(|i| record(&format!("read{}", i * 7919), 0, "a", i % 90, "5M", "ACGTA"))
        .collect();
    let bytes = bam(&it.targets, &it.records);
    // more than a first look at the file takes in
    assert!(bytes.len() > 16 * 1024, "{}", bytes.len());
    let file = std::fs::File::open(put(&dir, "a.bam", &bytes)).unwrap();
    assert_eq!(load(&as_stdin(&file)).unwrap(), it);
    let _ = std::fs::remove_dir_all(&dir);
}

#[cfg(unix)]
#[test]
fn a_bam_cut_short_is_refused_when_it_comes_through_a_pipe_too() {
    let dir = folder("pipe");
    let it = examples();
    let whole = bam(&it.targets, &it.records);
    let through = |name: &str, bytes: Vec<u8>| {
        let pipe = dir.join(name).to_str().unwrap().to_string();
        let made = std::process::Command::new("mkfifo").arg(&pipe).status();
        assert!(made.unwrap().success());
        let to = pipe.clone();
        let writer = std::thread::spawn(move || std::fs::write(to, bytes));
        let got = load(&pipe);
        let _ = writer.join();
        got
    };
    assert_eq!(through("whole", whole.clone()).unwrap(), it);
    // cut at the end of a block: everything before unpacks
    let said = through("cut", whole[..whole.len() - END_BLOCK.len()].to_vec()).unwrap_err();
    assert!(said.contains("cut short"), "{said}");
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn a_target_may_be_named_by_a_header_line_further_down() {
    // two SAM files joined: `sam::parse` takes it, and so does this
    let line = |name, target| format!("{name}\t0\t{target}\t1\t60\t1M\t*\t0\t0\tA\t*\n");
    let text = format!(
        "@SQ\tSN:a\tLN:9\n{}@SQ\tSN:b\tLN:9\n{}{}",
        line("r1", "a"),
        line("r2", "b"),
        line("r3", "b")
    );
    let mut seen = 0;
    let targets = each_text(&text, |_, _| {
        seen += 1;
        Ok(())
    })
    .unwrap();
    assert_eq!((seen, targets.len()), (3, 2));
    let wrong = text + &line("r4", "c");
    let said = each_text(&wrong, |_, _| Ok(())).unwrap_err();
    assert!(
        said.contains("r4") && said.contains("no @SQ line"),
        "{said}"
    );
}

#[test]
fn a_tag_cg_of_another_kind_is_a_tag_like_any_other() {
    let mut odd = record("odd", 0, "a", 0, "3S5N", "ACG");
    odd.tags = vec!["CG:B:c,1,2".into(), "NM:i:0".into()];
    let targets = vec![("a".to_string(), 100)];
    let dir = folder("cg");
    let got = load(&put(
        &dir,
        "c.bam",
        &bam(&targets, std::slice::from_ref(&odd)),
    ));
    assert_eq!(got.unwrap().records, [odd]);
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn a_header_that_claims_more_text_than_there_is_is_refused() {
    // a gigabyte claimed by a file of a few bytes: nothing is set aside for it
    let mut bytes = b"BAM\x01".to_vec();
    bytes.extend((1u32 << 30).to_le_bytes());
    bytes.extend(b"@HD");
    let dir = folder("header");
    let said = load(&put(&dir, "h.bam", &packed(&bytes, 1000))).unwrap_err();
    assert!(said.contains("middle of its header"), "{said}");
    let _ = std::fs::remove_dir_all(&dir);
}

#[cfg(unix)]
#[test]
fn a_pipe_that_gives_one_byte_first_is_still_known_to_be_packed() {
    use std::io::Write as _;
    let dir = folder("onebyte");
    let it = examples();
    let whole = bam(&it.targets, &it.records);
    let pipe = dir.join("slow").to_str().unwrap().to_string();
    let made = std::process::Command::new("mkfifo").arg(&pipe).status();
    assert!(made.unwrap().success());
    let to = pipe.clone();
    let writer = std::thread::spawn(move || {
        let mut f = std::fs::OpenOptions::new().write(true).open(to).unwrap();
        f.write_all(&whole[..1]).unwrap();
        std::thread::sleep(std::time::Duration::from_millis(300));
        let _ = f.write_all(&whole[1..]);
    });
    let got = load(&pipe);
    let _ = writer.join();
    let _ = std::fs::remove_dir_all(&dir);
    assert_eq!(got, Ok(it));
}

#[test]
fn a_byte_order_mark_is_passed_over_in_a_file_as_in_memory() {
    let dir = folder("bom");
    let it = examples();
    let text = format!("\u{feff}{}", sam::write(&it).replace('\n', "\r\n"));
    assert!(each_text(&text, |_, _| Ok(())).is_ok());
    let got = load(&put(&dir, "bom.sam", text.as_bytes()));
    let _ = std::fs::remove_dir_all(&dir);
    assert_eq!(got, Ok(it));
}

#[test]
fn a_bam_of_nothing_is_refused_and_every_cut_and_damage_of_one_is_survived() {
    let dir = folder("odd");
    let it = examples();
    let whole = bam(&it.targets, &it.records);
    // what a failed run of another program leaves, and a file of the end block alone
    for (name, bytes) in [("none.bam", Vec::new()), ("end.bam", END_BLOCK.to_vec())] {
        let said = load(&put(&dir, name, &bytes)).unwrap_err();
        assert!(said.contains("holds nothing"), "{name}: {said}");
    }
    // every cut of a whole file is refused
    for n in 1..whole.len() {
        let got = load(&put(&dir, "cut.bam", &whole[..n]));
        assert!(got.is_err(), "cut at {n} of {} is taken", whole.len());
    }
    // no single damaged byte of the unpacked data makes the reader panic
    let base = plain(&it.targets, &it.records);
    for at in 4..base.len() {
        for value in [0u8, 1, 0x7f, 0x80, 0xff] {
            let mut bad = base.clone();
            bad[at] = value;
            let _ = load(&put(&dir, "bad.bam", &packed(&bad, 60_000)));
        }
    }
    let _ = std::fs::remove_dir_all(&dir);
}
