//! The adapters, and the index of their k-mers (the seeds) that finds the places of a read worth aligning. Each adapter is searched as it
//! is written and as its reverse complement (one that is its own reverse complement once).

use crate::seq::dna::revcom;
use crate::seq::gzip;
use crate::seq::io::parse_fasta;
use std::collections::HashMap;

/// The length of a seed: a run of this many bases that an adapter and a read share exactly.
pub const SEED: usize = 11;

/// The longest adapter that is taken: the aligner fills a table as long as the adapter and a little longer than it is wide.
pub const MAX_ADAPTER: usize = 1000;

/// The PacBio SMRTbell blunt adapter (45 bases), written here as the author of this code knew it. It was **not** checked against the
/// database of HiFiAdapterFilt nor against UniVec NGB00972.1, neither of which was fetched or read.
pub const SMRTBELL: &[u8] = b"ATCTCTCTCAACAACAACAACGGAGGAGGAGGAAAAGAGAGAGAT";
pub const SMRTBELL_NAME: &str = "SMRTbell_blunt_adapter";

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Adapter {
    pub name: String,
    /// Upper case A, C, G and T.
    pub seq: Vec<u8>,
}

/// The adapters that are searched when `--adapters` is not given.
pub fn built_in() -> Vec<Adapter> {
    vec![Adapter {
        name: SMRTBELL_NAME.to_string(),
        seq: SMRTBELL.to_vec(),
    }]
}

/// The adapters of a FASTA file's text (letters only are taken from the sequence lines; a record with none is passed over). They are
/// checked: A, C, G, T (U is read as T), at least `SEED` bases and at most `MAX_ADAPTER`, and at least one.
pub fn parse_adapters(text: &str, path: &str) -> Result<Vec<Adapter>, String> {
    let docs = parse_fasta(text);
    if docs.is_empty() {
        return Err(format!("{path} holds no FASTA record with bases."));
    }
    docs.into_iter()
        .map(|d| {
            let seq = d.seq.to_ascii_uppercase().into_iter();
            let seq: Vec<u8> = seq.map(|b| if b == b'U' { b'T' } else { b }).collect();
            if let Some(&bad) = seq.iter().find(|b| !b"ACGT".contains(b)) {
                return Err(format!(
                    "{path}: the adapter {} holds the letter {}: only A, C, G, T and U are taken.",
                    d.name,
                    char::from(bad)
                ));
            }
            if !(SEED..=MAX_ADAPTER).contains(&seq.len()) {
                return Err(format!(
                    "{path}: the adapter {} is {} bases; from {SEED} to {MAX_ADAPTER} are taken.",
                    d.name,
                    seq.len()
                ));
            }
            Ok(Adapter { name: d.name, seq })
        })
        .collect()
}

/// The adapters of a file (packed with gzip or not).
pub fn load_adapters(path: &str) -> Result<Vec<Adapter>, String> {
    let text = gzip::read_to_string(path).map_err(|e| format!("Could not read {path}: {e}"))?;
    parse_adapters(&text, path)
}

/// What a place in a read is searched against: an adapter, on its strand.
pub struct Target {
    pub name: String,
    /// The adapter as written, or its reverse complement.
    pub seq: Vec<u8>,
    pub reverse: bool,
}

pub struct Index {
    pub targets: Vec<Target>,
    /// For each k-mer (two bits a base) the targets and places in them where it stands.
    seeds: HashMap<u32, Vec<(u32, u32)>>,
    /// One bit for each possible k-mer, set when `seeds` has it: a table of 512 KB that a read is tested against cheaply.
    present: Vec<u64>,
}

/// The two bits of a base, or `None` for any letter that is not A, C, G or T (either case).
fn base_code(b: u8) -> Option<u32> {
    match b {
        b'A' | b'a' => Some(0),
        b'C' | b'c' => Some(1),
        b'G' | b'g' => Some(2),
        b'T' | b't' => Some(3),
        _ => None,
    }
}

/// Calls `with(place, code)` for every k-mer of `seq` that holds no letter but A, C, G and T.
pub fn for_each_kmer(seq: &[u8], mut with: impl FnMut(usize, u32)) {
    let mask = (1u32 << (2 * SEED)) - 1;
    let (mut code, mut valid) = (0u32, 0usize);
    for (i, &b) in seq.iter().enumerate() {
        match base_code(b) {
            Some(c) => {
                code = (code << 2 | c) & mask;
                valid += 1;
                if valid >= SEED {
                    with(i + 1 - SEED, code);
                }
            }
            None => valid = 0,
        }
    }
}

impl Index {
    pub fn new(adapters: &[Adapter]) -> Index {
        let mut targets = Vec::new();
        for a in adapters {
            let reverse = revcom(&a.seq);
            targets.push(Target {
                name: a.name.clone(),
                seq: a.seq.clone(),
                reverse: false,
            });
            // an adapter that reads the same on both strands is one place, not two
            if reverse != a.seq {
                targets.push(Target {
                    name: a.name.clone(),
                    seq: reverse,
                    reverse: true,
                });
            }
        }
        let mut seeds: HashMap<u32, Vec<(u32, u32)>> = HashMap::new();
        let mut present = vec![0u64; 1 << (2 * SEED - 6)];
        for (t, target) in targets.iter().enumerate() {
            for_each_kmer(&target.seq, |place, code| {
                seeds
                    .entry(code)
                    .or_default()
                    .push((t as u32, place as u32));
                present[(code >> 6) as usize] |= 1 << (code & 63);
            });
        }
        Index {
            targets,
            seeds,
            present,
        }
    }

    /// The places of a k-mer in the targets, as `(target, place)`.
    pub fn seeds_of(&self, code: u32) -> &[(u32, u32)] {
        if self.present[(code >> 6) as usize] >> (code & 63) & 1 == 0 {
            return &[];
        }
        self.seeds.get(&code).map_or(&[], Vec::as_slice)
    }

    pub fn longest(&self) -> usize {
        self.targets.iter().map(|t| t.seq.len()).max().unwrap_or(0)
    }
}

/// Whether every alignment that passes the thresholds holds a seed, so that no place that could pass is missed. An alignment of
/// `columns` columns with at most `e` columns that are not matches has `e + 1` stretches of matches at most, one of them at least
/// `ceil((columns - e) / (e + 1))` long; it must be `SEED` or more, for every length the alignment may have.
pub fn seeding_is_complete(min_length: usize, min_identity: f64, longest: usize) -> bool {
    let most = (2 * longest).max(min_length);
    (min_length..=most).all(|columns| {
        let errors = ((100.0 - min_identity) * columns as f64 / 100.0 + 1e-9).floor() as usize;
        columns.saturating_sub(errors).div_ceil(errors + 1) >= SEED
    })
}
