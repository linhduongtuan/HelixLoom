//! A package of one run of a pipeline, to hand on or to keep (`helixloom pipeline run --crate DIR`, roadmap 2.1): an **RO-Crate 1.3**
//! that says it follows the **Process Run Crate 0.6** profile (<https://www.researchobject.org/>), written from the two specifications.
//!
//! The folder holds the input files byte for byte, the pipeline file, the files its steps are set to read besides their input, the outputs, the log
//! of the run and `ro-crate-metadata.json`, which gives every file's size and SHA-256 and the versions of the programs, and records the
//! run as one `CreateAction`.
//!
//! The files the run reads are summed before it starts and again when the package is written: one that changed in between is a fault, as
//! the package would not hold what was run. The metadata file is written last, so that a folder with one is whole.

use super::{accepted_files, Kind, Pipeline, Report, Status, Step, StepReport};
use crate::connect::utc_date;
use crate::pipeline::asm::AsmStep;
use crate::pipeline::tools::{self, short_version};
use crate::pipeline::Available;
use crate::update::json::Json;
use crate::update::sha256;
use std::collections::HashSet;
use std::io::Write as _;
use std::path::{Component, Path, PathBuf};
use web_time::{SystemTime, UNIX_EPOCH};

pub(super) const METADATA: &str = "ro-crate-metadata.json";
pub(super) const CRATE: &str = "https://w3id.org/ro/crate/1.3";
pub(super) const PROCESS: &str = "https://w3id.org/ro/wfrun/process/0.6";
const CONTEXT: [&str; 2] = [
    "https://w3id.org/ro/crate/1.3/context",
    "https://w3id.org/ro/terms/workflow-run/context",
];
/// Failed steps that the record of the run names; the rest are counted (the log has them all).
const MOST_NAMED: usize = 10;

/// A file that the run reads, as it was before it.
struct Kept {
    source: PathBuf,
    /// Its place in the package, with `/` between folders.
    to: String,
    sha256: String,
    size: usize,
    what: String,
}

/// A package being made: opened before the run, written after it.
pub struct Package {
    dir: PathBuf,
    files: Vec<Kept>,
    /// The input folder and what it takes, to see that no file came or went while the run was on.
    listed: Option<(PathBuf, Kind, Vec<PathBuf>)>,
    started: u64,
}

fn now() -> u64 {
    SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .map_or(0, |d| d.as_secs())
}

/// A time as ISO 8601 writes it, in UTC.
fn utc(seconds: u64) -> String {
    format!(
        "{}T{:02}:{:02}:{:02}Z",
        utc_date(seconds),
        seconds / 3600 % 24,
        seconds / 60 % 60,
        seconds % 60
    )
}

fn read(path: &Path) -> Result<Vec<u8>, String> {
    std::fs::read(path).map_err(|e| format!("Could not read {}: {e}", path.display()))
}

fn keep(source: &Path, folder: &str, what: String) -> Result<Kept, String> {
    let name = source.file_name().and_then(|n| n.to_str()).ok_or_else(|| {
        format!(
            "{} has a name that cannot be written in a crate (not UTF-8): rename it.",
            source.display()
        )
    })?;
    let bytes = read(source)?;
    Ok(Kept {
        source: source.to_path_buf(),
        to: format!("{folder}/{name}"),
        sha256: sha256::hex(&bytes),
        size: bytes.len(),
        what,
    })
}

/// The bytes of a file kept before the run, when they are still the same.
fn still(kept: &Kept) -> Result<Vec<u8>, String> {
    let bytes = read(&kept.source)?;
    if sha256::hex(&bytes) != kept.sha256 {
        return Err(format!(
            "{} changed while the pipeline ran, so the package would not hold what was run. Run it again.",
            kept.source.display()
        ));
    }
    Ok(bytes)
}

/// No two places of the package may be one when capital letters are not told apart: that is how macOS and Windows keep files, and a package
/// is to be handed on.
fn distinct<'a>(places: impl Iterator<Item = &'a str>) -> Result<(), String> {
    let mut seen = HashSet::new();
    for place in places {
        if !seen.insert(place.to_lowercase()) {
            return Err(format!(
                "{place} and another file of the package differ only in their capital letters, so a computer that does not tell them apart (macOS, Windows) would keep one of them: rename one."
            ));
        }
    }
    Ok(())
}

fn listing(folder: &Path, kind: Kind) -> Result<Vec<PathBuf>, String> {
    let mut files = accepted_files(folder, kind)
        .map_err(|e| format!("Could not read {}: {e}", folder.display()))?;
    files.sort();
    Ok(files)
}

/// A path as the computer sees it, though some of it is not made yet: a link is followed as far as the path is there, and `..` goes to the
/// folder that holds the one before it.
fn resolved(path: &Path) -> Result<PathBuf, String> {
    let whole = std::path::absolute(path).map_err(|e| format!("{}: {e}", path.display()))?;
    let mut at = PathBuf::new();
    for part in whole.components() {
        match part {
            Component::ParentDir => {
                at.pop();
            }
            Component::CurDir => {}
            Component::Normal(name) => {
                at.push(name);
                if let Ok(real) = at.canonicalize() {
                    at = real;
                }
            }
            other => at.push(other.as_os_str()),
        }
    }
    Ok(at)
}

/// The folders and files that a run writes besides the package may not be in it: a file there would come before the package and be
/// written over, or be in it and not in its metadata. Compared as the places they lead to, `..` and links followed as far as they are there.
pub fn keep_apart(dir: &Path, others: &[(&str, Option<&Path>)]) -> Result<(), String> {
    let dir_at = resolved(dir)?;
    for (option, path) in others {
        if let Some(path) = path {
            if resolved(path)?.starts_with(&dir_at) {
                return Err(format!(
                    "{option} {} is in the folder of the package, {}: write it somewhere else.",
                    path.display(),
                    dir.display()
                ));
            }
        }
    }
    Ok(())
}

impl Package {
    /// A package to be made in `dir`, which must not exist or be an empty folder, of a run of the pipeline of the file `pipeline`.
    pub fn open(dir: &Path, pipeline: &Path) -> Result<Package, String> {
        let empty = match std::fs::read_dir(dir) {
            Ok(mut entries) => entries.next().is_none(),
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => true,
            Err(_) => false,
        };
        if !empty {
            return Err(format!(
                "{} is not an empty folder: --crate writes a new package, never over what is there.",
                dir.display()
            ));
        }
        Ok(Package {
            dir: dir.to_path_buf(),
            files: vec![keep(pipeline, "pipeline", "the pipeline file".into())?],
            listed: None,
            started: now(),
        })
    }

    /// Sum the input: the file, or the files of the folder that the pipeline reads. Before they are read to be run.
    pub fn input(&mut self, input: &Path, kind: Kind) -> Result<(), String> {
        let files = if input.is_dir() {
            let files = listing(input, kind)?;
            self.listed = Some((input.to_path_buf(), kind, files.clone()));
            files
        } else {
            vec![input.to_path_buf()]
        };
        for file in files {
            self.files
                .push(keep(&file, "inputs", "an input of the run".into())?);
        }
        Ok(())
    }

    /// Sum the files that steps are set to read besides their input, for the inputs called `names`. One that is not there is passed over:
    /// its step fails, and the log says why. A step that never runs, as one before it failed, still has its files here.
    pub fn sides(&mut self, p: &Pipeline, names: &[&str]) -> Result<(), String> {
        for (k, step) in p.steps.iter().take(p.per_file()).enumerate() {
            for name in names {
                let side = match step {
                    Step::Seq(s) => s.side_file(name),
                    Step::Asm(a) => a.side_file(name),
                    _ => Ok(None),
                };
                let Ok(Some(path)) = side else { continue };
                let what = format!(
                    "named by step {} ({}) to be read besides its input",
                    k + 1,
                    step.name()
                );
                // a setting that names a folder keeps its files under folder/: a run again looks there, and not at the one file that
                // a folder with a file for one input only would seem to be
                let folder = match step.side_setting() {
                    Some(setting) if Path::new(&setting).is_dir() => {
                        format!("side/step{}/folder", k + 1)
                    }
                    _ => format!("side/step{}", k + 1),
                };
                let kept = keep(&path, &folder, what)?;
                if !self.files.iter().any(|f| f.to == kept.to) {
                    self.files.push(kept);
                }
            }
        }
        // found out now, not when the run is over
        let outputs: Vec<String> = names.iter().map(|n| format!("outputs/{n}")).collect();
        distinct(
            self.files
                .iter()
                .map(|k| k.to.as_str())
                .chain(outputs.iter().map(String::as_str)),
        )
    }

    /// Write the package of the run that ended with `report`.
    pub fn write(self, p: &Pipeline, report: &Report, available: &Available) -> Result<(), String> {
        let ended = now();
        // everything is looked at before anything is written
        if let Some((folder, kind, before)) = &self.listed {
            if listing(folder, *kind)? != *before {
                return Err(format!(
                    "The files of {} changed while the pipeline ran, so the package would not hold what was run. Run it again.",
                    folder.display()
                ));
            }
        }
        for kept in &self.files {
            still(kept)?;
        }

        // what the run made, and where it goes
        let mut made = made(p, report);
        let log = format!("{}\n{}\n", report.lines().join("\n"), report.summary());
        made.push((
            "run.log".into(),
            log,
            "every step of the run, one to a line",
        ));
        distinct(
            self.files
                .iter()
                .map(|k| k.to.as_str())
                .chain(made.iter().map(|m| m.0.as_str())),
        )?;

        let mut parts = Vec::new();
        let (mut object, mut result) = (Vec::new(), Vec::new());
        for kept in &self.files {
            let bytes = still(kept)?;
            put(&self.dir, &kept.to, &bytes)?;
            parts.push(file_entity(&kept.to, kept.size, &kept.sha256, &kept.what));
            object.push(reference(&uri(&kept.to)));
        }
        for (to, text, what) in made {
            put(&self.dir, &to, text.as_bytes())?;
            let sum = sha256::hex(text.as_bytes());
            parts.push(file_entity(&to, text.len(), &sum, what));
            result.push(reference(&uri(&to)));
        }

        let record = Record {
            pipeline: p,
            report,
            programs: called(p, available),
            started: self.started,
            ended,
        };
        let text = record.metadata(parts, object, result).to_text();
        put(&self.dir, METADATA, text.as_bytes())
    }
}

/// The files that a run makes, as (place in the package, text, what it is): the answer of each input, and that of the steps done once on
/// all of them. (The log is not among them: it says how long each step took.)
pub(super) fn made(p: &Pipeline, report: &Report) -> Vec<(String, String, &'static str)> {
    let mut made = Vec::new();
    for item in &report.items {
        if let Some(value) = &item.output {
            let to = format!("outputs/{}.{}", item.name, value.extension());
            made.push((to, value.as_text().into_owned(), "an output of the run"));
        }
    }
    // the answer of the steps that are done once on everything (without them, it is the output of the only input)
    if let (true, Some(value)) = (p.per_file() < p.steps.len(), &report.output) {
        let to = format!("result.{}", value.extension());
        made.push((
            to,
            value.as_text().into_owned(),
            "the answer of the whole run",
        ));
    }
    made
}

/// Writes a new file of the package; one that is there already is never written over.
fn put(dir: &Path, to: &str, bytes: &[u8]) -> Result<(), String> {
    let path = dir.join(to);
    let failed = |e: std::io::Error| {
        format!(
            "Could not write {} (the package is not whole): {e}",
            path.display()
        )
    };
    if let Some(parent) = path.parent() {
        std::fs::create_dir_all(parent).map_err(failed)?;
    }
    std::fs::OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(&path)
        .and_then(|mut file| file.write_all(bytes))
        .map_err(failed)
}

/// The programs besides this one that the pipeline names and that were found installed: (name, version). A step that did not run, as
/// one before it failed, still names its program.
pub(super) fn called(p: &Pipeline, available: &Available) -> Vec<(&'static str, String)> {
    let asked = |program: &tools::Program, wanted: fn(&Step) -> bool| {
        p.steps
            .iter()
            .any(wanted)
            .then(|| tools::detect(program))
            .flatten()
    };
    let found = [
        ("MAFFT", available.mafft.clone()),
        ("IQ-TREE", available.iqtree.clone()),
        (
            "Flye",
            asked(&tools::FLYE, |s| {
                matches!(s, Step::Asm(AsmStep::Flye { .. }))
            }),
        ),
        (
            "Medaka",
            asked(&tools::MEDAKA, |s| {
                matches!(s, Step::Asm(AsmStep::Medaka { .. }))
            }),
        ),
    ];
    found
        .into_iter()
        .filter_map(|(name, installed)| {
            let line = installed?.version;
            let short = short_version(&line);
            let version = if short.is_empty() { &line } else { short };
            Some((name, version.to_string()))
        })
        .collect()
}

fn text(value: impl Into<String>) -> Json {
    Json::String(value.into())
}

fn object_of<const N: usize>(fields: [(&str, Json); N]) -> Json {
    Json::Object(fields.map(|(k, v)| (k.to_string(), v)).into())
}

fn reference(id: &str) -> Json {
    object_of([("@id", text(id))])
}

/// A relative path as the `@id` of a file: what a URI does not take is written `%XX`; letters beyond ASCII stay.
pub(super) fn uri(path: &str) -> String {
    let mut out = String::new();
    for c in path.chars() {
        let plain = c.is_ascii_alphanumeric() || "-._~/!$&'()*+,;=:@".contains(c);
        if plain || (!c.is_ascii() && !c.is_control()) {
            out.push(c);
        } else {
            for byte in c.to_string().bytes() {
                out.push_str(&format!("%{byte:02X}"));
            }
        }
    }
    out
}

/// The kind of a file, where there is a registered name for it; the formats of sequences have none and are plain text.
fn media_type(path: &str) -> &'static str {
    let ending = path.rsplit('.').next().unwrap_or("").to_ascii_lowercase();
    match ending.as_str() {
        "gz" => "application/gzip",
        "html" => "text/html",
        "json" => "application/json",
        "tsv" => "text/tab-separated-values",
        _ => "text/plain",
    }
}

fn file_entity(to: &str, size: usize, sum: &str, what: &str) -> Json {
    object_of([
        ("@id", text(uri(to))),
        ("@type", text("File")),
        ("name", text(to.rsplit('/').next().unwrap_or(to))),
        ("description", text(what)),
        ("contentSize", text(size.to_string())),
        ("sha256", text(sum)),
        ("encodingFormat", text(media_type(to))),
    ])
}

/// What is said of the run itself.
struct Record<'a> {
    pipeline: &'a Pipeline,
    report: &'a Report,
    programs: Vec<(&'static str, String)>,
    started: u64,
    ended: u64,
}

impl Record<'_> {
    /// The metadata file: `parts` describe the files, `object` and `result` refer to what the run read and made.
    fn metadata(&self, parts: Vec<Json>, object: Vec<Json>, result: Vec<Json>) -> Json {
        let name = match self.pipeline.name.as_str() {
            "" => "a pipeline without a name",
            name => name,
        };
        let id_of = |part: &Json| part.get("@id").and_then(Json::as_str).map(reference);
        let has_part: Vec<Json> = parts.iter().filter_map(id_of).collect();
        let seed = format!(
            "{}{name}{}",
            self.started,
            Json::Array(parts.clone()).to_text()
        );
        let run = format!("#run-{}", &sha256::hex(seed.as_bytes())[..16]);

        let mut action = vec![
            ("@id", text(run.as_str())),
            ("@type", text("CreateAction")),
            ("name", text(format!("A run of the pipeline: {name}"))),
            ("description", text(self.report.summary())),
            ("startTime", text(utc(self.started))),
            ("endTime", text(utc(self.ended))),
            ("instrument", reference("#helixloom")),
            ("object", Json::Array(object)),
            ("result", Json::Array(result)),
        ];
        let failed = self.failed();
        let status = if failed.is_empty() {
            "http://schema.org/CompletedActionStatus"
        } else {
            let mut why = failed[..failed.len().min(MOST_NAMED)].join("; ");
            if failed.len() > MOST_NAMED {
                why += &format!("; and {} more", failed.len() - MOST_NAMED);
            }
            why += " (what went wrong is in run.log)";
            action.push(("error", text(why)));
            "http://schema.org/FailedActionStatus"
        };
        action.push(("actionStatus", reference(status)));

        let mut graph = vec![
            object_of([
                ("@id", text(METADATA)),
                ("@type", text("CreativeWork")),
                ("conformsTo", reference(CRATE)),
                ("about", reference("./")),
            ]),
            object_of([
                ("@id", text("./")),
                ("@type", text("Dataset")),
                ("name", text(format!("A run of the pipeline: {name}"))),
                (
                    "description",
                    text("The input files, the pipeline file, the files its steps name, the outputs and the log of one run of a HelixLoom pipeline. No licence is stated."),
                ),
                ("datePublished", text(utc(self.ended))),
                ("conformsTo", reference(PROCESS)),
                ("hasPart", Json::Array(has_part)),
                ("mentions", reference(&run)),
            ]),
            object_of([
                ("@id", text(PROCESS)),
                ("@type", text("CreativeWork")),
                ("name", text("Process Run Crate")),
                ("version", text("0.6")),
            ]),
        ];
        graph.extend(parts);
        graph.push(Json::Object(
            action
                .into_iter()
                .map(|(k, v)| (k.to_string(), v))
                .collect(),
        ));
        graph.extend(self.software());
        object_of([
            (
                "@context",
                Json::Array(CONTEXT.iter().map(|&c| text(c)).collect()),
            ),
            ("@graph", Json::Array(graph)),
        ])
    }

    /// The steps that failed, by their input and name only: the reasons name folders of this computer, and are in the log.
    fn failed(&self) -> Vec<String> {
        let one = |who: &str, r: &StepReport| {
            matches!(r.status, Status::Failed(_))
                .then(|| format!("{who}: {} failed", r.step.name()))
        };
        let items = self
            .report
            .items
            .iter()
            .flat_map(|i| i.steps.iter().filter_map(|r| one(&i.name, r)));
        let gathered = self.report.gathered.iter().filter_map(|r| one("all", r));
        items.chain(gathered).collect()
    }

    /// This program, and the programs it called as what it needed.
    fn software(&self) -> Vec<Json> {
        let id = |name: &str| format!("#{}", name.to_ascii_lowercase());
        let mut this = vec![
            ("@id".to_string(), text("#helixloom")),
            ("@type".to_string(), text("SoftwareApplication")),
            ("name".to_string(), text("HelixLoom")),
            (
                "softwareVersion".to_string(),
                text(env!("CARGO_PKG_VERSION")),
            ),
        ];
        if !self.programs.is_empty() {
            let needs = self
                .programs
                .iter()
                .map(|(n, _)| reference(&id(n)))
                .collect();
            this.push(("softwareRequirements".to_string(), Json::Array(needs)));
        }
        let others = self.programs.iter().map(|(name, version)| {
            object_of([
                ("@id", text(id(name))),
                ("@type", text("SoftwareApplication")),
                ("name", text(*name)),
                ("softwareVersion", text(version.as_str())),
            ])
        });
        std::iter::once(Json::Object(this)).chain(others).collect()
    }
}

#[cfg(test)]
pub(crate) mod tests;
