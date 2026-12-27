//! The four files of a run, written as the reads go by and put in their places only when the whole run has been done: each is made
//! beside its place under a name of its own (`PATH.PID.tmp`, never a file that is there already), and when a run fails no file is left.
//! The same as `crate::seq::gfastats::cli::put`, which takes whole files and so cannot be used for reads that are not held.

use flate2::write::GzEncoder;
use flate2::Compression;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;

/// Files made and not yet put in their places, as `(temporary name, place)`. What is left when this is dropped is taken away.
#[derive(Default)]
pub struct Staging {
    pending: Vec<(String, String)>,
}

impl Staging {
    /// A new file for `path`, empty, with its folder made.
    pub fn create(&mut self, path: &str) -> Result<File, String> {
        let bad = |e: std::io::Error| format!("Could not write {path}: {e}");
        if let Some(folder) = Path::new(path)
            .parent()
            .filter(|f| !f.as_os_str().is_empty())
        {
            std::fs::create_dir_all(folder).map_err(bad)?;
        }
        let temp = format!("{path}.{}.tmp", std::process::id());
        let file = File::create_new(&temp).map_err(|e| match e.kind() {
            std::io::ErrorKind::AlreadyExists => {
                format!("Could not write {path}: {temp} is there already.")
            }
            _ => bad(e),
        })?;
        self.pending.push((temp, path.to_string()));
        Ok(file)
    }

    /// Puts every file in its place (one that is there already is replaced). A file that cannot be put ends it; the files it has not
    /// reached are taken away when this is dropped.
    pub fn commit(&mut self) -> Result<(), String> {
        while !self.pending.is_empty() {
            let (temp, path) = self.pending.remove(0);
            if let Err(e) = std::fs::rename(&temp, &path) {
                let _ = std::fs::remove_file(&temp);
                return Err(format!("Could not write {path}: {e}"));
            }
        }
        Ok(())
    }
}

impl Drop for Staging {
    fn drop(&mut self) {
        for (temp, _) in self.pending.drain(..) {
            let _ = std::fs::remove_file(temp);
        }
    }
}

/// The places of the four files of one input.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Places {
    pub blast: String,
    pub block: String,
    pub fastq: String,
    pub stats: String,
}

impl Places {
    /// `{folder}/{prefix}.contaminant.blastout` and the three others.
    pub fn new(folder: &str, prefix: &str) -> Places {
        let place = |ending: &str| {
            let path = Path::new(folder).join(format!("{prefix}.{ending}"));
            path.to_string_lossy().into_owned()
        };
        Places {
            blast: place("contaminant.blastout"),
            block: place("blocklist"),
            fastq: place("filt.fastq.gz"),
            stats: place("stats"),
        }
    }

    pub fn all(&self) -> [&str; 4] {
        [&self.blast, &self.block, &self.fastq, &self.stats]
    }
}

/// The four files of one input, open.
pub struct Outputs {
    pub blast: BufWriter<File>,
    pub block: BufWriter<File>,
    pub fastq: GzEncoder<BufWriter<File>>,
    stats: File,
}

impl Outputs {
    pub fn open(staging: &mut Staging, places: &Places) -> Result<Outputs, String> {
        // the quickest of the levels of gzip: the compressing is done by one thread while the others wait
        let level = Compression::fast();
        Ok(Outputs {
            blast: BufWriter::new(staging.create(&places.blast)?),
            block: BufWriter::new(staging.create(&places.block)?),
            fastq: GzEncoder::new(BufWriter::new(staging.create(&places.fastq)?), level),
            stats: staging.create(&places.stats)?,
        })
    }

    /// Writes what is held, ends the gzip data, and writes the statistics.
    pub fn finish(mut self, stats: &str, places: &Places) -> Result<(), String> {
        let bad = |path: &str| {
            let path = path.to_string();
            move |e: std::io::Error| format!("Could not write {path}: {e}")
        };
        self.blast.flush().map_err(bad(&places.blast))?;
        self.block.flush().map_err(bad(&places.block))?;
        let mut packed = self.fastq.finish().map_err(bad(&places.fastq))?;
        packed.flush().map_err(bad(&places.fastq))?;
        self.stats
            .write_all(stats.as_bytes())
            .map_err(bad(&places.stats))
    }
}
