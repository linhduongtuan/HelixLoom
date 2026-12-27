//! The kinds of input: FASTQ and FASTA, each packed with gzip or not, and PacBio BAM, and what goes into the filtered FASTQ.

use super::super::index::SMRTBELL;
use super::support::*;
use crate::seq::variants::bam::testing::bam;
use crate::seq::variants::sam::Record;

/// The first six reads: three are clean, three have an adapter.
fn six() -> Vec<Sim> {
    simulate(6)
}

fn names_of(reads: &[Sim], planted: bool) -> Vec<String> {
    reads
        .iter()
        .filter(|r| (r.plant != Plant::Clean) == planted)
        .map(|r| r.name.clone())
        .collect()
}

/// Runs the command on one file and gives the blocklist and the filtered reads.
fn outcome(dir: &std::path::Path, name: &str, bytes: &[u8]) -> (Vec<String>, String) {
    let input = put(dir, name, bytes);
    let out = dir.join("out");
    go(&["-p", "r", "-o", s(&out), &input]).unwrap();
    let block = text(&out, "r.blocklist")
        .lines()
        .map(String::from)
        .collect();
    (block, gunzip(&out.join("r.filt.fastq.gz")))
}

#[test]
fn fastq_plain_or_packed_gives_the_same_blocklist_and_the_clean_reads_as_they_were() {
    let dir = folder("fq");
    let reads = six();
    let fastq = fastq_of(&reads);
    let clean: Vec<Sim> = reads
        .iter()
        .filter(|r| r.plant == Plant::Clean)
        .cloned()
        .collect();
    // two members one after the other are one file, as bgzip writes them
    let (a, b) = fastq.as_bytes().split_at(fastq.len() / 2);
    let joined = [gz(a), gz(b)].concat();
    for (name, bytes) in [
        ("a.fastq", fastq.clone().into_bytes()),
        ("b.fq.gz", gz(fastq.as_bytes())),
        ("c.fastq.gz", joined),
        ("d.txt", fastq.clone().into_bytes()),
    ] {
        let (block, kept) = outcome(&dir, name, &bytes);
        assert_eq!(block, names_of(&reads, true), "{name}");
        assert_eq!(kept, fastq_of(&clean), "{name}");
    }
}

#[test]
fn fasta_plain_or_packed_comes_out_as_fastq_with_one_quality_at_every_base() {
    let dir = folder("fa");
    let reads = six();
    let kept: String = reads
        .iter()
        .filter(|r| r.plant == Plant::Clean)
        .map(|r| fastq_record(&r.name, &r.seq, &vec![b'I'; r.seq.len()]))
        .collect();
    // the lines of a FASTA record may be of any length
    let wrapped: String = reads
        .iter()
        .map(|r| {
            let lines: Vec<String> = r
                .seq
                .chunks(60)
                .map(|c| String::from_utf8_lossy(c).into_owned())
                .collect();
            format!(">{}\n{}\n\n", r.name, lines.join("\n"))
        })
        .collect();
    for (name, bytes) in [
        ("a.fasta", fasta_of(&reads).into_bytes()),
        ("b.fa.gz", gz(fasta_of(&reads).as_bytes())),
        ("c.fna", wrapped.into_bytes()),
    ] {
        let (block, out) = outcome(&dir, name, &bytes);
        assert_eq!(block, names_of(&reads, true), "{name}");
        assert_eq!(out, kept, "{name}");
    }
}

#[test]
fn what_a_fastq_record_holds_goes_through_as_it_was() {
    let dir = folder("fq-exact");
    // lower case, N, a comment in the header, a name on the + line, Windows line ends, the whole range of qualities
    let seq = b"acgtnNACGTRYacgtacgtacgtacgtac".to_vec();
    let qual: Vec<u8> = (0..seq.len()).map(|i| b'!' + (i * 3) as u8 % 94).collect();
    let record = format!(
        "@read/1 runid=abc sample=x\r\n{}\r\n+read/1 runid=abc\r\n{}\r\n",
        String::from_utf8_lossy(&seq),
        String::from_utf8_lossy(&qual)
    );
    let (block, kept) = outcome(&dir, "odd.fastq", record.as_bytes());
    assert!(block.is_empty());
    let expected = format!(
        "@read/1 runid=abc sample=x\n{}\n+\n{}\n",
        String::from_utf8_lossy(&seq),
        String::from_utf8_lossy(&qual)
    );
    assert_eq!(kept, expected);
}

fn unaligned(name: &str, seq: &[u8], qual: &[u8]) -> Record {
    Record {
        name: name.to_string(),
        flag: 4,
        target: None,
        pos: 0,
        mapq: 0,
        cigar: Vec::new(),
        seq: seq.to_vec(),
        qual: qual.to_vec(),
        tags: Vec::new(),
    }
}

fn bam_of(reads: &[Sim], with_quality: bool) -> Vec<u8> {
    let records: Vec<Record> = reads
        .iter()
        .map(|r| {
            let phred: Vec<u8> = r.qual.iter().map(|q| q - 33).collect();
            unaligned(&r.name, &r.seq, if with_quality { &phred } else { &[] })
        })
        .collect();
    bam(&[], &records)
}

#[test]
fn a_pacbio_bam_is_read_with_its_qualities_in_the_orientation_it_has() {
    let dir = folder("bam");
    let reads = six();
    let clean: Vec<Sim> = reads
        .iter()
        .filter(|r| r.plant == Plant::Clean)
        .cloned()
        .collect();
    // the name of the file does not matter: the first bytes tell
    for name in ["a.bam", "b.dat"] {
        let (block, kept) = outcome(&dir, name, &bam_of(&reads, true));
        assert_eq!(block, names_of(&reads, true), "{name}");
        assert_eq!(kept, fastq_of(&clean), "{name}");
    }
}

#[test]
fn a_bam_without_qualities_is_written_with_the_quality_i_and_one_above_93_is_cut_to_the_tilde() {
    let dir = folder("bam-qual");
    let reads = six();
    let (block, kept) = outcome(&dir, "none.bam", &bam_of(&reads, false));
    assert_eq!(block, names_of(&reads, true));
    let clean_ones: Vec<&Sim> = reads.iter().filter(|r| r.plant == Plant::Clean).collect();
    let expected: String = clean_ones
        .iter()
        .map(|r| fastq_record(&r.name, &r.seq, &vec![b'I'; r.seq.len()]))
        .collect();
    assert_eq!(kept, expected);
    let high = bam(
        &[],
        &[unaligned("high", b"ACGTAC", &[0, 1, 40, 93, 94, 200])],
    );
    let (_, kept) = outcome(&dir, "high.bam", &high);
    assert_eq!(kept, "@high\nACGTAC\n+\n!\"I~~~\n");
}

#[test]
fn a_bam_with_no_records_or_with_a_read_of_no_bases_is_no_trouble() {
    let dir = folder("bam-edge");
    let (block, kept) = outcome(&dir, "no.bam", &bam(&[], &[]));
    assert!(block.is_empty() && kept.is_empty());
    let (block, kept) = outcome(&dir, "zero.bam", &bam(&[], &[unaligned("z", b"", b"")]));
    assert!(block.is_empty());
    assert_eq!(kept, "@z\n\n+\n\n");
}

#[test]
fn a_bam_cut_short_or_that_is_not_one_is_an_error_and_nothing_is_written() {
    let dir = folder("bam-bad");
    let whole = bam_of(&six(), true);
    let out = dir.join("out");
    // the records as they are with no BGZF round them: not a BAM file
    let raw = unpacked(std::path::Path::new(&put(&dir, "whole.bam", &whole)));
    for (name, bytes) in [
        ("raw.bam", raw),
        ("end.bam", whole[..whole.len() - 28].to_vec()),
        ("half.bam", whole[..whole.len() / 2].to_vec()),
        ("text.bam", b"hello\n".to_vec()),
    ] {
        let input = put(&dir, name, &bytes);
        let e = go(&["-o", s(&out), &input]).unwrap_err();
        assert_eq!(e.code(), 1, "{name}: {e:?}");
        assert!(e.message().contains(name), "{e:?}");
        assert!(!out.exists() || listing(&out).is_empty(), "{name}");
    }
}

#[test]
fn a_read_whose_adapter_is_the_whole_read_and_a_mixed_bam_are_judged_read_by_read() {
    let dir = folder("bam-mixed");
    let only = Sim {
        seq: SMRTBELL.to_vec(),
        qual: vec![b'5'; 45],
        ..simulated(0, Plant::Five)
    };
    let reads = vec![simulated(1, Plant::Clean), only, simulated(2, Plant::Clean)];
    let (block, kept) = outcome(&dir, "mixed.bam", &bam_of(&reads, true));
    assert_eq!(block, [reads[1].name.clone()]);
    assert_eq!(kept, fastq_of(&[reads[0].clone(), reads[2].clone()]));
}

/// The bytes of a file that holds `gz` unpacked.
fn unpacked(path: &std::path::Path) -> Vec<u8> {
    let mut out = Vec::new();
    let bytes = std::fs::read(path).unwrap();
    std::io::Read::read_to_end(&mut flate2::read::MultiGzDecoder::new(&bytes[..]), &mut out)
        .unwrap();
    out
}

#[test]
fn a_header_that_is_not_utf8_comes_out_as_it_went_in_and_so_does_a_name_on_the_blocklist() {
    let dir = folder("latin1");
    let with = simulated(1, Plant::Inside).seq;
    let clean = clean_bases(0);
    let mut input = Vec::new();
    for (header, seq) in [
        (b"caf\xe9/1 comment \xff\xfe".to_vec(), &clean),
        (b"bad\xe9name sample\xe9".to_vec(), &with),
    ] {
        input.extend(
            [
                b"@".to_vec(),
                header,
                b"\n".to_vec(),
                seq.clone(),
                b"\n+\n".to_vec(),
            ]
            .concat(),
        );
        input.extend(vec![b'5'; seq.len()]);
        input.push(b'\n');
    }
    let path = put(&dir, "latin1.fastq", &input);
    let out = dir.join("out");
    go(&["-o", s(&out), &path]).unwrap();
    // the read that was kept has the bytes of its header, and the one that was removed is on the blocklist under its name's bytes
    let kept = unpacked(&out.join("latin1.filt.fastq.gz"));
    assert!(
        kept.starts_with(b"@caf\xe9/1 comment \xff\xfe\n"),
        "{:?}",
        String::from_utf8_lossy(&kept[..40])
    );
    assert_eq!(
        std::fs::read(out.join("latin1.blocklist")).unwrap(),
        b"bad\xe9name\n"
    );
    let table = std::fs::read(out.join("latin1.contaminant.blastout")).unwrap();
    assert!(table.starts_with(b"bad\xe9name\tSMRTbell_blunt_adapter\t"));
    // the same in FASTA, where a name has no other place
    let fasta = [b">caf\xe9 x\n".to_vec(), clean, b"\n".to_vec()].concat();
    let path = put(&dir, "latin1.fa", &fasta);
    go(&["-o", s(&out), &path]).unwrap();
    assert!(unpacked(&out.join("latin1.filt.fastq.gz")).starts_with(b"@caf\xe9 x\n"));
}
