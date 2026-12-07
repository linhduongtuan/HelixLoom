use super::*;

fn all(text: &str) -> Result<Vec<Record>, String> {
    Input::Bytes(text.as_bytes().to_vec()).records()?.collect()
}

#[test]
fn fastq_records_keep_header_bases_and_qualities_as_written() {
    let got = all("@r1 sample=a\nACGTN\n+\n!5+IJ\n\n@r2\nacgu\n+r2\n~~~~\n").unwrap();
    assert_eq!(got.len(), 2);
    assert_eq!(got[0].header, "r1 sample=a");
    assert_eq!(got[0].id(), "r1");
    assert_eq!(
        (got[0].seq.as_slice(), got[0].qual.as_deref()),
        (&b"ACGTN"[..], Some(&b"!5+IJ"[..]))
    );
    // small letters and a U stay as they are: what is written back is what was read
    assert_eq!(got[1].seq, b"acgu");
}

#[test]
fn fasta_records_may_run_over_lines_and_have_no_qualities() {
    let got = all(">a first\nACGT\nAC GT\n\n>b\n>c\nTT\n").unwrap();
    let told: Vec<(&str, &[u8], bool)> = got
        .iter()
        .map(|r| (r.header.as_str(), r.seq.as_slice(), r.qual.is_some()))
        .collect();
    assert_eq!(
        told,
        [
            ("a first", &b"ACGTACGT"[..], false),
            ("b", &b""[..], false),
            ("c", &b"TT"[..], false)
        ]
    );
}

#[test]
fn windows_line_ends_and_a_missing_last_newline_are_taken() {
    let got = all("@r\r\nACG\r\n+\r\nIII").unwrap();
    assert_eq!(
        (got[0].seq.as_slice(), got[0].qual.as_deref()),
        (&b"ACG"[..], Some(&b"III"[..]))
    );
    assert_eq!(all(">x\r\nAC\r\nGT").unwrap()[0].seq, b"ACGT");
}

#[test]
fn nothing_at_all_is_no_reads_and_not_an_error() {
    assert!(all("").unwrap().is_empty());
    assert!(all("\n\n  \n").unwrap().is_empty());
}

#[test]
fn faults_are_named_with_their_record_and_stop_the_reading() {
    for (text, needle) in [
        ("@r\nACGT\n+\nIII\n", "differ in length"),
        ("@r\nACGT\n", "cut short"),
        ("@r\nACGT\n+\n", "cut short"),
        ("@r\nACGT\nX\nIIII\n", "does not begin with +"),
        ("@r\nAC\n+\nI\u{7f}\n", "not Phred+33"),
        ("@r\nAC\n+\nI \n", "not Phred+33"),
        ("@r\nAC\n+\nII\n@r2\nAC\n", "record 2: it is cut short"),
        (
            "@r\nAC\n+\nII\nr2\nAC\n+\nII\n",
            "record 2: it does not begin with @",
        ),
        ("hello\n", "neither FASTA nor FASTQ"),
    ] {
        let err = all(text).unwrap_err();
        assert!(err.contains(needle), "{text:?}: {err}");
    }
    // after a fault nothing more is given
    let bytes = b"@a\nAC\n+\nII\n@b\nAC\n+\nI\n@c\nAC\n+\nII\n".to_vec();
    let input = Input::Bytes(bytes);
    let mut records = input.records().unwrap();
    assert!(records.next().unwrap().is_ok());
    assert!(records.next().unwrap().is_err());
    assert!(records.next().is_none());
}

fn packed(text: &str) -> Vec<u8> {
    use std::io::Write;
    let mut e = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
    e.write_all(text.as_bytes()).unwrap();
    e.finish().unwrap()
}

#[test]
fn reads_packed_with_gzip_are_unpacked_on_the_way_member_after_member() {
    let two = [packed("@a\nAC\n+\nII\n"), packed("@b\nGT\n+\nII\n")].concat();
    let got: Vec<Record> = Input::Bytes(two)
        .records()
        .unwrap()
        .collect::<Result<_, _>>()
        .unwrap();
    assert_eq!(got.iter().map(|r| r.id()).collect::<Vec<_>>(), ["a", "b"]);
    // cut short, it is an error: at the opening or at the record where it ends
    let whole = packed(&"@r\nACGT\n+\nIIII\n".repeat(300));
    let cut = Input::Bytes(whole[..whole.len() - 6].to_vec());
    let outcome = cut
        .records()
        .and_then(|r| r.collect::<Result<Vec<Record>, String>>());
    assert!(outcome.unwrap_err().contains("Could not read"));
}

#[test]
fn a_byte_order_mark_is_passed_over() {
    let got = all("\u{feff}@r1\nAC\n+\nII\n").unwrap();
    assert_eq!(
        (got[0].header.as_str(), got[0].seq.as_slice()),
        ("r1", &b"AC"[..])
    );
    let got = all("\u{feff}\n>r2\nGT\n").unwrap();
    assert_eq!(got[0].header, "r2");
}

#[test]
fn bytes_that_are_not_text_are_named_as_that() {
    let err = Input::Bytes(b"@r\n\xff\xfeAC\n+\nIIII\n".to_vec())
        .records()
        .unwrap()
        .next()
        .unwrap()
        .unwrap_err();
    assert!(
        err.contains("near record 1") && err.contains("not text"),
        "{err}"
    );
}

#[test]
fn a_file_is_read_from_its_path_again_and_again() {
    let dir =
        std::env::temp_dir().join(format!("helixloom-filtlong-records-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join("r.fastq");
    std::fs::write(&path, "@a\nAC\n+\nII\n@b\nGT\n+\nII\n").unwrap();
    let input = Input::Path(path.to_string_lossy().into_owned());
    for _ in 0..2 {
        assert_eq!(input.records().unwrap().count(), 2);
    }
    let missing = Input::Path(dir.join("none.fastq").to_string_lossy().into_owned());
    assert!(missing.records().err().unwrap().contains("Could not read"));
}

#[test]
fn only_a_whole_byte_order_mark_or_gzip_magic_counts() {
    // two of the three bytes of a mark, or the first byte of the magic, are neither
    // (what follows would be a good file if the third byte were passed over with the other two)
    let half_mark = Input::Bytes([&[0xEF, 0xBB, b'x'][..], b"@r\nAC\n+\nII\n"].concat())
        .records()
        .err()
        .unwrap();
    assert!(half_mark.contains("neither FASTA nor FASTQ"), "{half_mark}");
    let half_magic = Input::Bytes(vec![0x1f, b'@', b'r', b'\n'])
        .records()
        .err()
        .unwrap();
    assert!(
        half_magic.contains("neither FASTA nor FASTQ"),
        "{half_magic}"
    );
}

#[test]
fn a_line_of_spaces_between_fastq_records_is_a_blank_line() {
    let got = all("@a\nAC\n+\nII\n   \n\t\n@b\nGT\n+\nII\n").unwrap();
    assert_eq!(
        got.iter().map(|r| r.header.as_str()).collect::<Vec<_>>(),
        ["a", "b"]
    );
}
