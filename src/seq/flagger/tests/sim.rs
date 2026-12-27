//! Coverage made from a known truth, and files for the tests.

use crate::seq::flagger::cov::{contig_text, Run};
use crate::seq::flagger::{COL, DUP, ERR, HAP};
use crate::seq::minimap::sim::Rng;
use std::path::PathBuf;

/// A stretch of the truth: a state, and for Col the multiple of the haploid coverage (2, 3, ...).
#[derive(Clone, Copy)]
pub struct Block {
    pub state: usize,
    pub len: usize,
    pub multiple: usize,
}

pub fn hap(len: usize) -> Block {
    Block {
        state: HAP,
        len,
        multiple: 1,
    }
}

pub fn err(len: usize) -> Block {
    Block {
        state: ERR,
        len,
        multiple: 1,
    }
}

pub fn dup(len: usize) -> Block {
    Block {
        state: DUP,
        len,
        multiple: 1,
    }
}

pub fn col(len: usize, multiple: usize) -> Block {
    Block {
        state: COL,
        len,
        multiple,
    }
}

/// How the coverage of a base varies around the mean of its state.
#[derive(Clone, Copy)]
pub enum Noise {
    /// Gaussian with variance `dispersion` times the mean: what the model says.
    Gaussian(f64),
    /// Gaussian with variance `m + m^2 / r` (the negative binomial's): more spread than the model's, and not in proportion to the mean.
    Over(f64),
}

pub struct Draw(Rng);

impl Draw {
    pub fn new(seed: u32) -> Draw {
        Draw(Rng::new(seed))
    }

    fn uniform(&mut self) -> f64 {
        (f64::from(self.0.next()) + 0.5) / 4_294_967_296.0
    }

    /// Box and Muller.
    pub fn normal(&mut self) -> f64 {
        let (a, b) = (self.uniform(), self.uniform());
        (-2.0 * a.ln()).sqrt() * (2.0 * std::f64::consts::PI * b).cos()
    }
}

/// The coverage of each base and the true state of each base.
pub fn simulate(
    blocks: &[Block],
    hap_mean: f64,
    err_mean: f64,
    noise: Noise,
    seed: u32,
) -> (Vec<u32>, Vec<usize>) {
    let mut draw = Draw::new(seed);
    let (mut coverage, mut states) = (Vec::new(), Vec::new());
    for b in blocks {
        let mean = match b.state {
            ERR => err_mean,
            DUP => hap_mean / 2.0,
            HAP => hap_mean,
            _ => hap_mean * b.multiple as f64,
        };
        let var = match noise {
            Noise::Gaussian(d) => d * mean,
            Noise::Over(r) => mean + mean * mean / r,
        };
        for _ in 0..b.len {
            let x = mean + var.sqrt() * draw.normal();
            coverage.push(x.round().max(0.0) as u32);
            states.push(b.state);
        }
    }
    (coverage, states)
}

/// The runs of equal coverage.
pub fn runs_of(coverage: &[u32]) -> Vec<Run> {
    let mut runs: Vec<Run> = Vec::new();
    for (i, &depth) in coverage.iter().enumerate() {
        match runs.last_mut() {
            Some(r) if r.depth == depth => r.end = i + 1,
            _ => runs.push(Run {
                start: i,
                end: i + 1,
                depth,
            }),
        }
    }
    runs
}

pub fn cov_text(name: &str, coverage: &[u32]) -> String {
    contig_text(name, coverage.len(), &runs_of(coverage))
}

/// A folder for the files of one test, removed when the test ends.
pub struct Folder(PathBuf);

impl Folder {
    pub fn new(name: &str) -> Folder {
        let dir =
            std::env::temp_dir().join(format!("helixloom-flagger-{name}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        Folder(dir)
    }

    pub fn path(&self, name: &str) -> String {
        self.0.join(name).to_string_lossy().into_owned()
    }

    pub fn put(&self, name: &str, bytes: impl AsRef<[u8]>) -> String {
        let path = self.0.join(name);
        std::fs::create_dir_all(path.parent().unwrap()).unwrap();
        std::fs::write(&path, bytes).unwrap();
        path.to_string_lossy().into_owned()
    }

    pub fn read(&self, name: &str) -> String {
        std::fs::read_to_string(self.0.join(name)).unwrap()
    }

    pub fn has(&self, name: &str) -> bool {
        self.0.join(name).exists()
    }
}

impl Drop for Folder {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

pub fn gzip(text: &str) -> Vec<u8> {
    use std::io::Write as _;
    let mut packed = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
    packed.write_all(text.as_bytes()).unwrap();
    packed.finish().unwrap()
}
