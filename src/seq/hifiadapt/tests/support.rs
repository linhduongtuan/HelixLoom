//! What the tests share: a place to put files, reads simulated like HiFi reads with adapters planted at known places, and the files
//! as the formats write them.

use super::super::cli::{run_inner, Failure};
use super::super::index::SMRTBELL;
use crate::seq::dna::revcom;
use crate::seq::minimap::sim::{genome, noisy, Rng};
use std::io::Write;
use std::path::{Path, PathBuf};

pub fn words(list: &[&str]) -> Vec<String> {
    list.iter().map(|s| (*s).to_string()).collect()
}

/// A folder of its own, empty.
pub fn folder(name: &str) -> PathBuf {
    let dir =
        std::env::temp_dir().join(format!("helixloom-hifiadapt-{name}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

/// Writes the file and gives its path as text.
pub fn put(dir: &Path, name: &str, bytes: &[u8]) -> String {
    let path = dir.join(name);
    if let Some(up) = path.parent() {
        std::fs::create_dir_all(up).unwrap();
    }
    std::fs::write(&path, bytes).unwrap();
    path.to_string_lossy().into_owned()
}

pub fn gz(bytes: &[u8]) -> Vec<u8> {
    let mut packer = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::fast());
    packer.write_all(bytes).unwrap();
    packer.finish().unwrap()
}

pub fn gunzip(path: &Path) -> String {
    let bytes = std::fs::read(path).unwrap();
    let mut text = Vec::new();
    std::io::Read::read_to_end(
        &mut flate2::read::MultiGzDecoder::new(&bytes[..]),
        &mut text,
    )
    .unwrap();
    String::from_utf8(text).unwrap()
}

pub fn text(dir: &Path, name: &str) -> String {
    std::fs::read_to_string(dir.join(name)).unwrap_or_else(|e| panic!("{name}: {e}"))
}

/// The names of the files in a folder (and the folders), sorted.
pub fn listing(dir: &Path) -> Vec<String> {
    let mut names: Vec<String> = std::fs::read_dir(dir)
        .unwrap()
        .map(|e| e.unwrap().file_name().to_string_lossy().into_owned())
        .collect();
    names.sort();
    names
}

/// One line of the statistics file, by its name.
pub fn stat(stats: &str, key: &str) -> String {
    let line = stats.lines().find(|l| l.split('\t').next() == Some(key));
    line.unwrap_or_else(|| panic!("no {key} in {stats}"))
        .split('\t')
        .nth(1)
        .unwrap()
        .to_string()
}

/// What is put in a read.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Plant {
    Clean,
    /// The adapter before the first base.
    Five,
    /// After the last.
    Three,
    Inside,
    Reverse,
    ReverseInside,
    /// One base of the middle of the adapter is another (1 in 45, which is 2.2 %).
    OneError,
    ReverseOneError,
}

#[derive(Clone, Debug)]
pub struct Sim {
    pub name: String,
    pub seq: Vec<u8>,
    pub qual: Vec<u8>,
    pub plant: Plant,
    /// The bases of the read (from 0) where the adapter begins, and whether it was put as its reverse complement.
    pub at: Option<(usize, bool)>,
}

/// The adapter with the base `at` changed.
pub fn changed(seq: &[u8], at: usize) -> Vec<u8> {
    let mut out = seq.to_vec();
    out[at] = if out[at] == b'A' { b'C' } else { b'A' };
    out
}

/// A read of random bases with the errors of HiFi reads, about 0.1 %, of 5 to 20 kb.
pub fn clean_bases(i: usize) -> Vec<u8> {
    let length = 5000 + (i * 7919) % 15001;
    let seed = 1000 + i as u32;
    noisy(
        &genome(length, seed),
        0.0006,
        0.0002,
        0.0002,
        &mut Rng::new(seed + 7),
    )
}

/// `bases` with `piece` put in at `place`.
pub fn put_in(bases: &[u8], piece: &[u8], place: usize) -> Vec<u8> {
    [&bases[..place], piece, &bases[place..]].concat()
}

/// The pattern of what is planted, repeated: seven in twelve reads get an adapter.
pub const PATTERN: [Plant; 12] = [
    Plant::Clean,
    Plant::Five,
    Plant::Clean,
    Plant::Three,
    Plant::Clean,
    Plant::Inside,
    Plant::Clean,
    Plant::Reverse,
    Plant::ReverseInside,
    Plant::OneError,
    Plant::ReverseOneError,
    Plant::Clean,
];

pub fn simulate(count: usize) -> Vec<Sim> {
    (0..count)
        .map(|i| simulated(i, PATTERN[i % PATTERN.len()]))
        .collect()
}

pub fn simulated(i: usize, plant: Plant) -> Sim {
    let bases = clean_bases(i);
    let middle = bases.len() / 2 + i;
    let adapter = SMRTBELL.to_vec();
    let (piece, reverse) = match plant {
        Plant::Clean => (Vec::new(), false),
        Plant::Five | Plant::Three | Plant::Inside => (adapter, false),
        Plant::Reverse | Plant::ReverseInside => (revcom(&adapter), true),
        Plant::OneError => (changed(&adapter, 22), false),
        Plant::ReverseOneError => (revcom(&changed(&adapter, 22)), true),
    };
    let place = match plant {
        Plant::Clean => 0,
        Plant::Five | Plant::Reverse => 0,
        Plant::Three => bases.len(),
        _ => middle,
    };
    let seq = put_in(&bases, &piece, place);
    let qual = (0..seq.len())
        .map(|k| b'+' + ((k + i) % 40) as u8)
        .collect();
    let at = (plant != Plant::Clean).then_some((place, reverse));
    Sim {
        name: format!("m64011_220101/{}/ccs", 4000 + i),
        seq,
        qual,
        plant,
        at,
    }
}

pub fn fastq_record(name: &str, seq: &[u8], qual: &[u8]) -> String {
    format!(
        "@{name}\n{}\n+\n{}\n",
        String::from_utf8_lossy(seq),
        String::from_utf8_lossy(qual)
    )
}

pub fn fastq_of(reads: &[Sim]) -> String {
    reads
        .iter()
        .map(|r| fastq_record(&r.name, &r.seq, &r.qual))
        .collect()
}

pub fn fasta_of(reads: &[Sim]) -> String {
    let record = |r: &Sim| format!(">{}\n{}\n", r.name, String::from_utf8_lossy(&r.seq));
    reads.iter().map(record).collect()
}

/// The command, as `run_inner` takes it.
pub fn go(args: &[&str]) -> Result<Vec<String>, Failure> {
    run_inner(&words(args))
}

pub fn s(path: &Path) -> &str {
    path.to_str().unwrap()
}
