//! Running a package of a run again (`helixloom pipeline reproduce DIR`, roadmap 2.1): the package that `pipeline run --crate` wrote is read
//! back, checked against its own sizes and SHA-256 sums, the pipeline is run again on the inputs it holds with the files its steps read taken
//! from it, and every output is compared with the sum that the package gives for it.
//!
//! A package may come from anyone, so nothing in it is believed: a place it names must be a plain relative path to a plain file inside the
//! folder (no `..`, no link), every file in the folder must be listed, and a file named in a setting of the pipeline is looked for in the
//! package only, never on this computer.

use super::rocrate::{called, made, METADATA, PROCESS};
use super::{available_for, read_file, read_folder, run, Pipeline};
use crate::update::json::{self, Json};
use crate::update::sha256;
use std::collections::{BTreeSet, HashMap};
use std::path::{Component, Path, PathBuf};

/// Places and differences that a message names; the rest are counted.
const MOST_NAMED: usize = 10;
const FAILED: &str = "http://schema.org/FailedActionStatus";

/// A file of the package, as its metadata describes it, and as it was found.
struct Listed {
    /// Its place in the package, with `/` between folders.
    to: String,
    sum: String,
}

/// The `@id`s that a field refers to, one or many.
fn refers<'a>(entity: &'a Json, key: &str) -> Vec<&'a str> {
    let id = |r: &'a Json| r.get("@id").and_then(Json::as_str);
    match entity.get(key) {
        Some(Json::Array(many)) => many.iter().filter_map(id).collect(),
        Some(one) => id(one).into_iter().collect(),
        None => Vec::new(),
    }
}

/// An `@id` as a path: what `%XX` writes is put back.
fn unuri(id: &str) -> Result<String, String> {
    let bad = || format!("{id} is not a name that a package writes.");
    let bytes = id.as_bytes();
    let (mut out, mut i) = (Vec::with_capacity(bytes.len()), 0);
    while i < bytes.len() {
        if bytes[i] == b'%' {
            let hex = id.get(i + 1..i + 3).ok_or_else(bad)?;
            if !hex.bytes().all(|b| b.is_ascii_hexdigit()) {
                return Err(bad());
            }
            out.push(u8::from_str_radix(hex, 16).map_err(|_| bad())?);
            i += 3;
        } else {
            out.push(bytes[i]);
            i += 1;
        }
    }
    String::from_utf8(out).map_err(|_| bad())
}

/// A place in the package as a path inside it: folders and a name, none of them empty, `.`, `..`, a drive or a root.
fn inside(place: &str) -> Result<PathBuf, String> {
    let mut path = PathBuf::new();
    for piece in place.split('/') {
        let mut parts = Path::new(piece).components();
        match (parts.next(), parts.next()) {
            (Some(Component::Normal(name)), None) if name == std::ffi::OsStr::new(piece) => {
                path.push(name);
            }
            _ => return Err(format!("{place} is not a place inside the package.")),
        }
    }
    Ok(path)
}

/// The path of a plain file of the package: no link on the way, and a file at the end.
fn plain_file(dir: &Path, place: &Path) -> Result<PathBuf, String> {
    // as the package names it, on every system
    let shown = text_of(place)?;
    let parts: Vec<Component> = place.components().collect();
    let mut path = dir.to_path_buf();
    for (k, part) in parts.iter().enumerate() {
        path.push(part);
        let kind = std::fs::symlink_metadata(&path)
            .map_err(|e| format!("{shown}: {e}"))?
            .file_type();
        let wanted = if k + 1 == parts.len() {
            kind.is_file()
        } else {
            kind.is_dir()
        };
        // a link is neither a file nor a folder, as `symlink_metadata` tells it
        if !wanted {
            return Err(format!(
                "{shown} is a link, or not a file: a package holds plain files only."
            ));
        }
    }
    Ok(path)
}

/// A place in the package as text, with `/` between folders; a name that is not UTF-8 is not one that a package writes (it could not be told
/// from another that looks the same).
fn text_of(place: &Path) -> Result<String, String> {
    let names: Option<Vec<&str>> = place.components().map(|c| c.as_os_str().to_str()).collect();
    names.map(|names| names.join("/")).ok_or_else(|| {
        format!(
            "{} has a name that is not UTF-8: a package does not write that.",
            place.display()
        )
    })
}

/// Every file under `at` (a link counts as a file, and is never followed), as places in the package.
fn walk(dir: &Path, at: &Path, found: &mut BTreeSet<String>) -> Result<(), String> {
    let fault = |e: std::io::Error| format!("Could not read {}: {e}", at.display());
    for entry in std::fs::read_dir(at).map_err(fault)? {
        let entry = entry.map_err(fault)?;
        let path = entry.path();
        if entry.file_type().map_err(fault)?.is_dir() {
            walk(dir, &path, found)?;
        } else {
            found.insert(text_of(path.strip_prefix(dir).unwrap_or(&path))?);
        }
    }
    Ok(())
}

/// One file named by `hasPart`, at the place `to`: its entity, and whether the file there is the size and has the sum that the entity gives.
fn check_file(dir: &Path, id: &str, to: String, entity: Option<&Json>) -> Result<Listed, String> {
    let entity = entity.ok_or_else(|| format!("{id} is listed but not described."))?;
    let path = plain_file(dir, &inside(&to)?)?;
    let said = |key: &str| entity.get(key).and_then(Json::as_str);
    let (Some(size), Some(sum)) = (
        said("contentSize").and_then(|s| s.parse::<u64>().ok()),
        said("sha256"),
    ) else {
        return Err(format!("{to} has no size or no SHA-256 in the metadata."));
    };
    let not_as_written = || format!("{to} is not as it was written (its size or SHA-256 differs).");
    // the size first: a file that is larger than it was said to be is not read
    let len = std::fs::symlink_metadata(&path).map_err(|e| format!("Could not read {to}: {e}"))?;
    if len.len() != size {
        return Err(not_as_written());
    }
    let bytes = std::fs::read(&path).map_err(|e| format!("Could not read {to}: {e}"))?;
    if bytes.len() as u64 != size || sha256::hex(&bytes) != sum {
        return Err(not_as_written());
    }
    Ok(Listed {
        to,
        sum: sum.to_string(),
    })
}

/// What a message says of `problems`: the first ones, then how many more.
fn named(problems: &[String]) -> String {
    let mut text: Vec<String> = problems
        .iter()
        .take(MOST_NAMED)
        .map(|p| format!("  - {p}"))
        .collect();
    if problems.len() > MOST_NAMED {
        text.push(format!("  - and {} more", problems.len() - MOST_NAMED));
    }
    text.join("\n")
}

/// A package, read and checked.
struct Opened {
    listed: Vec<Listed>,
    /// What the package says of the programs: (name, version), HelixLoom itself apart.
    programs: Vec<(String, String)>,
    version: String,
    name: String,
    ended: String,
    failed: bool,
}

fn open(dir: &Path) -> Result<Opened, String> {
    let no_metadata = |e: String| {
        format!(
            "{} has no {METADATA} that can be read ({e}): it is not a package written by `pipeline run --crate`.",
            dir.display()
        )
    };
    let path = plain_file(dir, Path::new(METADATA)).map_err(no_metadata)?;
    let text = std::fs::read_to_string(&path).map_err(|e| no_metadata(e.to_string()))?;
    let metadata = json::parse(&text).map_err(|e| format!("{}: {e}", path.display()))?;
    let graph = metadata
        .get("@graph")
        .and_then(Json::as_array)
        .ok_or_else(|| format!("{} has no @graph.", path.display()))?;
    // the first entity of each @id, found once
    let mut index: HashMap<&str, &Json> = HashMap::new();
    for e in graph {
        if let Some(id) = e.get("@id").and_then(Json::as_str) {
            index.entry(id).or_insert(e);
        }
    }
    let entity = |id: &str| index.get(id).copied();
    let root = entity("./").filter(|r| refers(r, "conformsTo").contains(&PROCESS));
    let Some(root) = root else {
        return Err(format!(
            "{} is not a Process Run Crate ({PROCESS}): this reads the packages of `pipeline run --crate` only.",
            dir.display()
        ));
    };

    let mut problems = Vec::new();
    let (mut listed, mut seen) = (Vec::new(), BTreeSet::new());
    for id in refers(root, "hasPart") {
        // a place is looked at once, however its name is spelled: a file is not read again for each spelling
        let to = match unuri(id) {
            Ok(to) if seen.insert(to.clone()) => to,
            Ok(to) => {
                problems.push(format!("{to} is listed twice."));
                continue;
            }
            Err(why) => {
                problems.push(why);
                continue;
            }
        };
        match check_file(dir, id, to, entity(id)) {
            Ok(file) => listed.push(file),
            Err(why) => problems.push(why),
        }
    }
    if listed.is_empty() && problems.is_empty() {
        problems.push("the package lists no file.".to_string());
    }
    let mut found = BTreeSet::new();
    walk(dir, dir, &mut found)?;
    for place in found {
        if place != METADATA && !seen.contains(&place) {
            problems.push(format!("{place} is in the folder but not in the metadata."));
        }
    }
    if !problems.is_empty() {
        return Err(format!(
            "{} is not the package that was written:\n{}",
            dir.display(),
            named(&problems)
        ));
    }

    let action = refers(root, "mentions").first().and_then(|id| entity(id));
    let failed = action.is_some_and(|a| refers(a, "actionStatus").contains(&FAILED));
    let said = |e: &Json, key: &str| e.get(key).and_then(Json::as_str).map(str::to_string);
    let programs = graph
        .iter()
        .filter(|e| e.get("@type").and_then(Json::as_str) == Some("SoftwareApplication"))
        .filter(|e| e.get("@id").and_then(Json::as_str) != Some("#helixloom"))
        .filter_map(|e| Some((said(e, "name")?, said(e, "softwareVersion")?)))
        .collect();
    Ok(Opened {
        listed,
        programs,
        version: entity("#helixloom")
            .and_then(|e| said(e, "softwareVersion"))
            .unwrap_or_default(),
        name: said(root, "name").unwrap_or_default(),
        ended: said(root, "datePublished").unwrap_or_default(),
        failed,
    })
}

impl Opened {
    /// The pipeline of the package, with every file that a step is set to read taken from the package: the folder `side/stepN/folder/` if
    /// the setting named a folder (the step then looks there for the file of each input), else the one file in `side/stepN/`.
    fn pipeline(&self, dir: &Path) -> Result<Pipeline, String> {
        let mut files = self.listed.iter().filter(|f| f.to.starts_with("pipeline/"));
        let (Some(file), None) = (files.next(), files.next()) else {
            return Err("The package should hold one pipeline file, under pipeline/.".to_string());
        };
        let text = std::fs::read_to_string(dir.join(&file.to))
            .map_err(|e| format!("Could not read {}: {e}", file.to))?;
        let p = Pipeline::parse(&text).map_err(|why| format!("{}: {why}", file.to))?;
        let mut steps = Vec::with_capacity(p.steps.len());
        for (k, step) in p.steps.iter().enumerate() {
            let side = format!("side/step{}", k + 1);
            let in_folder = format!("{side}/folder/");
            let first = |start: &str| self.listed.iter().find(|f| f.to.starts_with(start));
            // (where nothing was kept, a place that is not there: the step fails, as it did)
            let path = if first(&in_folder).is_some() {
                dir.join(&side).join("folder")
            } else {
                first(&format!("{side}/"))
                    .map_or_else(|| dir.join(&side), |file| dir.join(&file.to))
            };
            steps.push(step.with_side(&path.to_string_lossy())?);
        }
        Ok(Pipeline {
            name: p.name,
            input: p.input,
            steps,
        })
    }
}

/// What differs in the programs: what the package says was used, against what is found here.
fn program_notes(was: &[(String, String)], now: &[(&str, String)]) -> Vec<String> {
    let mut notes = Vec::new();
    for (name, version) in was {
        match now.iter().find(|(n, _)| n == name) {
            Some((_, here)) if here == version => {}
            Some((_, here)) => notes.push(format!(
                "{name} was {version} when the package was made, and is {here} here."
            )),
            None => notes.push(format!(
                "{name} was {version} when the package was made, and is not found here."
            )),
        }
    }
    notes
}

/// Run the package of `dir` again; what it says, and whether every output is the same as the package's. With `out_dir`, what this run
/// made is written there (over what is there).
pub fn reproduce(dir: &Path, out_dir: Option<&Path>) -> Result<(String, bool), String> {
    let package = open(dir)?;
    let p = package.pipeline(dir)?;
    let inputs = dir.join("inputs");
    let items = match read_folder(&inputs, p.input) {
        Ok(items) => items,
        Err(_)
            if package
                .listed
                .iter()
                .filter(|f| f.to.starts_with("inputs/"))
                .count()
                == 1 =>
        {
            let one = package.listed.iter().find(|f| f.to.starts_with("inputs/"));
            vec![read_file(
                &dir.join(one.map_or("", |f| f.to.as_str())),
                p.input,
            )?]
        }
        Err(why) => return Err(why),
    };
    let available = available_for(&p);
    let report = run(&p, items, None, &available)?;
    let now = made(&p, &report);

    let was: Vec<&Listed> = package
        .listed
        .iter()
        .filter(|f| f.to.starts_with("outputs/") || f.to.starts_with("result."))
        .collect();
    let mut text = format!(
        "{}: {} ended {}, made with HelixLoom {}; {} files, each as it was written.\n{}\n",
        dir.display(),
        if package.name.is_empty() {
            "a run"
        } else {
            &package.name
        },
        package.ended,
        if package.version.is_empty() {
            "?"
        } else {
            &package.version
        },
        package.listed.len(),
        report.summary()
    );
    let mut differences = Vec::new();
    for (to, body, _) in &now {
        let sum = sha256::hex(body.as_bytes());
        match was.iter().find(|f| &f.to == to) {
            Some(f) if f.sum == sum => {}
            Some(_) => differences.push(format!("{to}: DIFFERENT from the package's.")),
            None => differences.push(format!("{to}: made by this run, and not in the package.")),
        }
    }
    for f in &was {
        if !now.iter().any(|(to, _, _)| *to == f.to) {
            differences.push(format!(
                "{}: in the package, and not made by this run.",
                f.to
            ));
        }
    }
    if package.failed != (report.failed() > 0) {
        differences.push(format!(
            "the package says the run {}, and this run {}.",
            if package.failed {
                "failed"
            } else {
                "did not fail"
            },
            if report.failed() > 0 {
                "failed"
            } else {
                "did not"
            }
        ));
    }
    let programs = called(&p, &available);
    let here: Vec<(&str, String)> = programs.iter().map(|(n, v)| (*n, v.clone())).collect();
    let mut notes = program_notes(&package.programs, &here);
    if !package.version.is_empty() && package.version != env!("CARGO_PKG_VERSION") {
        notes.push(format!(
            "HelixLoom was {} when the package was made, and is {} here.",
            package.version,
            env!("CARGO_PKG_VERSION")
        ));
    }
    if let Some(out) = out_dir {
        for (to, body, _) in &now {
            let path = out.join(inside(to)?);
            if let Some(parent) = path.parent() {
                std::fs::create_dir_all(parent)
                    .map_err(|e| format!("Could not make {}: {e}", parent.display()))?;
            }
            std::fs::write(&path, body)
                .map_err(|e| format!("Could not write {}: {e}", path.display()))?;
        }
        text.push_str(&format!(
            "Wrote the {} outputs of this run to {}.\n",
            now.len(),
            out.display()
        ));
    }
    for line in named(&differences).lines() {
        text.push_str(line);
        text.push('\n');
    }
    for note in &notes {
        text.push_str(&format!("Note: {note}\n"));
    }
    let same = differences.is_empty();
    text.push_str(&if same {
        format!(
            "Reproduced: all {} outputs are the same as the package's (SHA-256).\n",
            now.len()
        )
    } else {
        format!(
            "Not reproduced: {} difference{}.{}\n",
            differences.len(),
            if differences.len() == 1 { "" } else { "s" },
            if notes.is_empty() {
                ""
            } else {
                " The notes may say why."
            }
        )
    });
    Ok((text, same))
}

#[cfg(test)]
mod tests;
