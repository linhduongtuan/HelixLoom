use super::*;
use std::io::{BufRead, Write};

fn packed(text: &str) -> Vec<u8> {
    let mut out = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
    out.write_all(text.as_bytes()).unwrap();
    out.finish().unwrap()
}

#[test]
fn packed_and_plain_text_come_out_the_same_and_every_member_is_read() {
    let two = [packed("@a\nACGT\n"), packed("+\nIIII\n")].concat();
    assert_eq!(unpacked(two.clone()).unwrap(), b"@a\nACGT\n+\nIIII\n");
    assert_eq!(unpacked(b">a\nACGT\n".to_vec()).unwrap(), b">a\nACGT\n");
    assert_eq!(unpacked(Vec::new()).unwrap(), b"");
}

#[test]
fn a_file_cut_short_gives_an_error_and_not_a_part() {
    let whole = packed(&"ACGTTGCA".repeat(200));
    let cut = whole[..whole.len() - 6].to_vec();
    let why = unpacked(cut.clone()).unwrap_err().to_string();
    assert!(why.contains("gzip"), "{why}");
}

#[test]
fn a_file_is_known_by_its_bytes_and_not_by_its_name() {
    let dir = std::env::temp_dir().join(format!("helixloom-gzip-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join("reads.fastq");
    std::fs::write(&path, packed(">a\nAC\n")).unwrap();
    assert_eq!(read_to_string(&path).unwrap(), ">a\nAC\n");
    std::fs::write(&path, [0xffu8, 0xfe, 0x00]).unwrap();
    assert_eq!(
        read_to_string(&path).unwrap_err().kind(),
        ErrorKind::InvalidData
    );
    std::fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn a_reader_unpacks_what_is_packed_and_leaves_the_rest() {
    let two = [packed("one\ntwo\n"), packed("three\n")].concat();
    for bytes in [two, b"one\ntwo\nthree\n".to_vec()] {
        let lines: Vec<String> = reader(&bytes[..])
            .unwrap()
            .lines()
            .map(|l| l.unwrap())
            .collect();
        assert_eq!(lines, ["one", "two", "three"]);
    }
    let cut = packed(&"ACGT\n".repeat(500));
    let read: std::io::Result<Vec<String>> =
        reader(&cut[..cut.len() - 6]).unwrap().lines().collect();
    assert!(read.is_err());
}

#[test]
fn no_more_than_the_limit_is_unpacked() {
    let dir = std::env::temp_dir().join(format!("helixloom-gzip-within-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let text = "ACGT".repeat(250);
    for bytes in [packed(&text), text.clone().into_bytes()] {
        let path = dir.join("t");
        std::fs::write(&path, &bytes).unwrap();
        assert_eq!(
            read_to_string_within(&path, 1000).unwrap().as_deref(),
            Some(text.as_str())
        );
        assert_eq!(read_to_string_within(&path, 999).unwrap(), None);
    }
    let whole = packed(&text);
    std::fs::write(dir.join("cut"), &whole[..whole.len() - 6]).unwrap();
    assert!(read_to_string_within(dir.join("cut"), 5000).is_err());
    std::fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn a_last_gz_is_taken_off_a_name_and_nothing_else() {
    for (name, without) in [
        ("a/x.fa.gz", "a/x.fa"),
        ("x.FASTQ.GZ", "x.FASTQ"),
        ("x.fa", "x.fa"),
        ("x.gz", "x"),
        ("gz", "gz"),
    ] {
        assert_eq!(without_gz(Path::new(name)), Path::new(without), "{name}");
    }
}
