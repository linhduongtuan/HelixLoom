//! `helixloom pipeline`: run a pipeline file on a folder with no window, and with no server.

mod server;

use super::export::{source_of, write_folder, Programs};
use super::reproduce::reproduce;
use super::rocrate::{keep_apart, Package};
use super::{available_for, read_file, read_folder, run, Cache, Pipeline, Report, Status};
use crate::pipeline::asm;
use crate::seq::filtlong::units::parse_size;
use std::path::{Path, PathBuf};
use std::time::{Duration, SystemTime};

pub const USAGE: &str = "\
helixloom pipeline: pipelines as files of steps (`docs/PIPELINES.md`)

  helixloom pipeline run PIPELINE INPUT [--cache DIR] [--out FILE] [--out-dir DIR] [--crate DIR] [--server HOST:PORT [--token-file FILE]]
      run the pipeline on the files of the folder INPUT (or on one file); with --cache, a step whose input and
      settings have not changed is not run again, so a run that stopped is resumed by running it again; with --server the files are sent
      to a workstation (`helixloom serve`) that runs it, keeps the answers of the steps in its own cache and sends the report back
  helixloom pipeline export PIPELINE INPUT [--out-dir DIR] [--mafft NAME] [--iqtree NAME] [--helixloom NAME]
      write the pipeline as a Snakefile and a main.nf (Nextflow) into DIR (default: workflow) that run it on the files of the
      folder INPUT using the command-line programs for its steps
  helixloom pipeline check PIPELINE
      read the file and say what it does
  helixloom pipeline example [unaligned|gfa|plasmid|plasmid-short|plasmid-long|nanopore-plasmid|minion-reads|plasmid-check|
                              nanopore-checked]
      print a pipeline file for aligned loci, unaligned loci, a folder of GFA graphs, or one of the assembly routes (`docs/ROUTES.md`)
  helixloom pipeline reproduce CRATE [--out-dir DIR]
      run the pipeline of a package that `run --crate` wrote again, on the inputs and the files it holds, and say whether every output
      is the same (SHA-256) as the package's; the package is checked against its own sums first, and exits 1 if it is not as written or
      an output differs
  helixloom pipeline clear-cache DIR
      forget what a cache holds
  helixloom pipeline prune-cache DIR [--max-size SIZE] [--older-than DAYS]
      forget the answers that were last used (made, or found again) more than DAYS days ago, then the least recently used until the
      cache is no bigger than SIZE (for example 500m, 2g); other files in the folder are left alone

--out FILE       write a single result (such as a species tree or one graph's summary) to FILE
--out-dir DIR    write each input's result (tree, alignment, graph summary, reads, sequences, SAM, VCF or report) to DIR, named after
                 the input
--crate DIR      write a package of the run (an RO-Crate) into DIR, a new or empty folder: the inputs, the pipeline file, the files
                 its steps read, the outputs, the log, checksums and program versions
--server ADDRESS run on the workstation at ADDRESS (HOST or HOST:PORT) instead of here; the token is in the file of --token-file, or in
                 HELIXLOOM_TOKEN (never on the command line); not with --cache or --crate, and not for a step that reads a file named in
                 its settings (`ref=`, `reads=`, `genes=`, `long=`), which runs here only
";

struct Run {
    pipeline: PathBuf,
    input: PathBuf,
    cache: Option<PathBuf>,
    out: Option<PathBuf>,
    out_dir: Option<PathBuf>,
    crate_dir: Option<PathBuf>,
    /// The workstation to run on, and the file that holds its token.
    server: Option<String>,
    token_file: Option<PathBuf>,
}

fn parse_run(args: &[String]) -> Result<Run, String> {
    let mut positional = Vec::new();
    let (mut cache, mut out, mut out_dir, mut crate_dir) = (None, None, None, None);
    let (mut server, mut token_file) = (None, None);
    let mut it = args.iter();
    while let Some(arg) = it.next() {
        let mut value = |name: &str| {
            it.next()
                .map(PathBuf::from)
                .ok_or(format!("{name} needs a value"))
        };
        match arg.as_str() {
            "--cache" => cache = Some(value("--cache")?),
            "--out" => out = Some(value("--out")?),
            "--out-dir" => out_dir = Some(value("--out-dir")?),
            "--crate" => crate_dir = Some(value("--crate")?),
            "--server" => server = Some(value("--server")?.to_string_lossy().into_owned()),
            "--token-file" => token_file = Some(value("--token-file")?),
            flag if flag.starts_with("--") => return Err(format!("There is no option {flag}.")),
            _ => positional.push(PathBuf::from(arg)),
        }
    }
    if server.is_none() && token_file.is_some() {
        return Err("--token-file is for a run with --server.".into());
    }
    if server.is_some() {
        if cache.is_some() {
            return Err("--cache is for a run here: a workstation keeps the answers of the steps in a cache of its own.".into());
        }
        if crate_dir.is_some() {
            return Err("--crate is for a run here: a package names the programs that ran, and a workstation's are not known here.".into());
        }
    }
    match positional.as_slice() {
        [pipeline, input] => Ok(Run {
            pipeline: pipeline.clone(),
            input: input.clone(),
            cache,
            out,
            out_dir,
            crate_dir,
            server,
            token_file,
        }),
        _ => Err("run needs a pipeline file and an input folder (or file).".into()),
    }
}

/// What `prune-cache` is asked: the folder, the most it may hold, and how long an answer may go unused.
fn parse_prune(args: &[String]) -> Result<(PathBuf, Option<u64>, Option<Duration>), String> {
    let (mut positional, mut max_size, mut older) = (Vec::new(), None, None);
    let mut it = args.iter();
    while let Some(arg) = it.next() {
        let mut value = |name: &str| it.next().cloned().ok_or(format!("{name} needs a value"));
        match arg.as_str() {
            "--max-size" => max_size = Some(parse_size(&value("--max-size")?)?),
            "--older-than" => older = Some(parse_days(&value("--older-than")?)?),
            flag if flag.starts_with("--") => return Err(format!("There is no option {flag}.")),
            _ => positional.push(PathBuf::from(arg)),
        }
    }
    let [dir] = positional.as_slice() else {
        return Err("prune-cache needs the folder of one cache.".into());
    };
    if max_size.is_none() && older.is_none() {
        return Err("prune-cache needs a limit: --max-size or --older-than (or both).".into());
    }
    if !dir.is_dir() {
        return Err(format!("{} is not a folder.", dir.display()));
    }
    Ok((dir.clone(), max_size, older))
}

/// Days, as a number that is above 0 and not absurd, as a time.
fn parse_days(text: &str) -> Result<Duration, String> {
    let days = text.parse::<f64>().unwrap_or(f64::NAN);
    if !(days > 0.0 && days <= 100_000.0) {
        return Err(format!(
            "--older-than wants a number of days above 0 (and not above 100,000), not '{text}'."
        ));
    }
    Ok(Duration::from_secs_f64(days * 86_400.0))
}

/// A number of answers, in words.
fn answers(n: usize) -> String {
    format!("{n} answer{}", if n == 1 { "" } else { "s" })
}

/// A number of bytes as people read it (a thousand to the kilo, as `--max-size` takes it).
fn bytes(n: u64) -> String {
    match n {
        0..=999 => format!("{n} bytes"),
        1_000..=999_949 => format!("{:.1} kB", n as f64 / 1e3),
        999_950..=999_949_999 => format!("{:.1} MB", n as f64 / 1e6),
        _ => format!("{:.1} GB", n as f64 / 1e9),
    }
}

/// What `reproduce` is asked: the package, and where to write what the new run made.
fn parse_reproduce(args: &[String]) -> Result<(PathBuf, Option<PathBuf>), String> {
    let (mut positional, mut out_dir) = (Vec::new(), None);
    let mut it = args.iter();
    while let Some(arg) = it.next() {
        match arg.as_str() {
            "--out-dir" => {
                out_dir = Some(PathBuf::from(
                    it.next().ok_or("--out-dir needs a value".to_string())?,
                ))
            }
            flag if flag.starts_with("--") => return Err(format!("There is no option {flag}.")),
            _ => positional.push(PathBuf::from(arg)),
        }
    }
    match positional.as_slice() {
        [package] => Ok((package.clone(), out_dir)),
        _ => Err("reproduce needs the folder of one package.".into()),
    }
}

/// What `export` is asked: the pipeline, the folder it will read, where to write the workflows and what the programs are called.
struct Export {
    pipeline: PathBuf,
    input: PathBuf,
    out_dir: PathBuf,
    programs: Programs,
}

fn parse_export(args: &[String]) -> Result<Export, String> {
    let mut positional = Vec::new();
    let mut out_dir = PathBuf::from("workflow");
    let mut programs = Programs::default();
    let mut it = args.iter();
    while let Some(arg) = it.next() {
        let mut value = |name: &str| it.next().cloned().ok_or(format!("{name} needs a value"));
        match arg.as_str() {
            "--out-dir" => out_dir = PathBuf::from(value("--out-dir")?),
            "--mafft" => programs.mafft = value("--mafft")?,
            "--iqtree" => programs.iqtree = value("--iqtree")?,
            "--helixloom" => programs.helixloom = value("--helixloom")?,
            flag if flag.starts_with("--") => return Err(format!("There is no option {flag}.")),
            _ => positional.push(PathBuf::from(arg)),
        }
    }
    match positional.as_slice() {
        [pipeline, input] => Ok(Export {
            pipeline: pipeline.clone(),
            input: input.clone(),
            out_dir,
            programs,
        }),
        _ => Err("export needs a pipeline file and the folder of the files it will run on.".into()),
    }
}

fn load(path: &Path) -> Result<Pipeline, String> {
    let text = std::fs::read_to_string(path)
        .map_err(|e| format!("Could not read {}: {e}", path.display()))?;
    Pipeline::parse(&text).map_err(|why| format!("{}: {why}", path.display()))
}

fn describe(p: &Pipeline) -> String {
    let mut text = format!("{}\ninput: {}\n", p.name, p.input.word());
    for (k, step) in p.steps.iter().enumerate() {
        let settings: Vec<String> = step
            .params()
            .iter()
            .map(|(k, v)| format!("{k}={v}"))
            .collect();
        text.push_str(&format!(
            "  {}. {} {}  ({} to {})\n",
            k + 1,
            step.name(),
            settings.join(" "),
            step.takes().word(),
            step.gives().word()
        ));
    }
    if let Some(split) = p.split_text() {
        text.push_str(&split);
        text.push('\n');
    }
    text
}

/// The extension a value is written with.
fn write_to(path: &Path, text: &str) -> Result<(), String> {
    std::fs::write(path, text).map_err(|e| format!("Could not write {}: {e}", path.display()))
}

fn outputs(r: &Run, report: &Report) -> Result<Vec<String>, String> {
    let mut said = Vec::new();
    if let (Some(path), Some(value)) = (&r.out, &report.output) {
        write_to(path, &value.to_text())?;
        said.push(format!("Wrote {} to {}.", value.describe(), path.display()));
    } else if let Some(path) = &r.out {
        said.push(format!(
            "Nothing to write to {}: the run gave no single answer.",
            path.display()
        ));
    }
    if let Some(dir) = &r.out_dir {
        std::fs::create_dir_all(dir)
            .map_err(|e| format!("Could not make {}: {e}", dir.display()))?;
        let mut n = 0;
        for item in &report.items {
            if let Some(value) = &item.output {
                write_to(
                    &dir.join(format!("{}.{}", item.name, value.extension())),
                    &value.to_text(),
                )?;
                n += 1;
            }
        }
        said.push(format!("Wrote {n} files to {}.", dir.display()));
    }
    Ok(said)
}

/// What the command says, and whether everything worked.
fn work(args: &[String]) -> Result<(String, bool), String> {
    let Some(command) = args.first() else {
        return Ok((USAGE.to_string(), true));
    };
    let rest = &args[1..];
    match command.as_str() {
        "check" => {
            let [path] = rest else {
                return Err("check needs a pipeline file.".into());
            };
            let p = load(Path::new(path))?;
            let ends = p.check()?;
            Ok((
                format!("{}ends with {}.\n", describe(&p), ends.word()),
                true,
            ))
        }
        "example" => {
            let p = match rest {
                [] => Pipeline::loci_to_species(),
                [word] if word == "unaligned" => Pipeline::unaligned_loci_to_species(),
                [word] if word == "gfa" => Pipeline::inspect_graphs(),
                [word] => asm::routes::named(word).ok_or_else(|| {
                    let routes: Vec<&str> = asm::routes::NAMES.iter().map(|n| n.0).collect();
                    format!(
                        "Use pipeline example, pipeline example unaligned, pipeline example gfa, or pipeline example with one of {}.",
                        routes.join(", ")
                    )
                })?,
                _ => return Err("pipeline example takes one name, or none.".into()),
            };
            Ok((p.to_text(), true))
        }
        "export" => {
            let e = parse_export(rest)?;
            let p = load(&e.pipeline)?;
            p.check()?;
            if !e.input.is_dir() {
                return Err(format!(
                    "{} is not a folder: a workflow reads the files of a folder.",
                    e.input.display()
                ));
            }
            let source = source_of(&e.input, p.input)?;
            let written = write_folder(&e.out_dir, &p, &source, &e.programs)?;
            let names: Vec<String> = written.iter().map(|w| w.display().to_string()).collect();
            Ok((
                format!(
                    "Wrote {} for the files *.{} of {}.\nRun it with `snakemake --cores 4` or `nextflow run main.nf` in {}.\n",
                    names.join(" and "),
                    source.ext,
                    source.folder,
                    e.out_dir.display()
                ),
                true,
            ))
        }
        "reproduce" => {
            let (package, out_dir) = parse_reproduce(rest)?;
            keep_apart(&package, &[("--out-dir", out_dir.as_deref())])?;
            reproduce(&package, out_dir.as_deref())
        }
        "prune-cache" => {
            let (dir, max_size, older) = parse_prune(rest)?;
            let done = Cache::open(&dir)?.prune(max_size, older, SystemTime::now())?;
            Ok((
                format!(
                    "Removed {} ({}); {} kept ({}).\n",
                    answers(done.removed),
                    bytes(done.removed_bytes),
                    answers(done.kept),
                    bytes(done.kept_bytes)
                ),
                true,
            ))
        }
        "clear-cache" => {
            let [dir] = rest else {
                return Err("clear-cache needs the cache folder.".into());
            };
            let n = Cache::open(Path::new(dir))?.clear()?;
            Ok((format!("Forgot {n} answers.\n"), true))
        }
        "run" => {
            let r = parse_run(rest)?;
            let p = load(&r.pipeline)?;
            if r.server.is_some() {
                server::keep_here_what_reads_files(&p)?;
            }
            // opened, and the input summed, before anything of the run is read: the package holds what was run
            let mut package = match &r.crate_dir {
                Some(dir) => {
                    keep_apart(
                        dir,
                        &[
                            ("--out", r.out.as_deref()),
                            ("--out-dir", r.out_dir.as_deref()),
                            ("--cache", r.cache.as_deref()),
                        ],
                    )?;
                    let mut package = Package::open(dir, &r.pipeline)?;
                    package.input(&r.input, p.input)?;
                    Some(package)
                }
                None => None,
            };
            let items = if r.input.is_dir() {
                read_folder(&r.input, p.input)?
            } else {
                vec![read_file(&r.input, p.input)?]
            };
            if let Some(package) = &mut package {
                let names: Vec<&str> = items.iter().map(|(name, _)| name.as_str()).collect();
                package.sides(&p, &names)?;
            }
            let available = available_for(&p);
            let report = match &r.server {
                Some(address) => server::run_there(address, r.token_file.as_deref(), &p, items)?,
                None => {
                    let cache = r.cache.as_deref().map(Cache::open).transpose()?;
                    run(&p, items, cache.as_ref(), &available)?
                }
            };
            let mut text = report.lines().join("\n");
            text.push('\n');
            if let Some(address) = &r.server {
                // as it was reached: host:port, whatever way it was typed
                let reached = crate::remote::client::parse_address(address)?;
                text.push_str(&format!("Ran on the workstation {reached}.\n"));
            }
            // the package first: what --out and --out-dir write, in the input folder maybe, did not change the files while the run was on
            let packed = package.map(|package| package.write(&p, &report, &available));
            let said = outputs(&r, &report);
            packed.transpose()?;
            for line in said? {
                text.push_str(&line);
                text.push('\n');
            }
            if let Some(dir) = &r.crate_dir {
                text.push_str(&format!(
                    "Wrote a package of the run (RO-Crate) to {}.\n",
                    dir.display()
                ));
            }
            text.push_str(&report.summary());
            text.push('\n');
            let ok = !report
                .items
                .iter()
                .flat_map(|i| i.steps.iter())
                .chain(report.gathered.iter())
                .any(|s| matches!(s.status, Status::Failed(_)));
            Ok((text, ok))
        }
        other => Err(format!(
            "There is no pipeline command called {other}. `helixloom pipeline` lists them."
        )),
    }
}

/// Run the command; the exit code: 0 when every step worked, 1 when one failed or the command could not run.
pub fn main(args: &[String]) -> i32 {
    if args.iter().any(|a| a == "-h" || a == "--help") {
        print!("{USAGE}");
        return 0;
    }
    match work(args) {
        Ok((text, ok)) => {
            print!("{text}");
            i32::from(!ok)
        }
        Err(why) => {
            eprintln!("{why}");
            1
        }
    }
}

#[cfg(test)]
mod tests;
