//! `helixloom gfastats`: read an assembly, change it as asked, and write numbers, coordinates or the assembly itself.

use super::edit::{self, Order};
use super::read::{self, Filters};
use super::stats::{self, Of, Table};
use super::write::{self, Format, Layout};
use super::Assembly;
use crate::seq::gzip;
use std::io::{Read as _, Write as _};
use std::path::Path;

pub const USAGE: &str = "\
Usage: helixloom gfastats INPUT [GENOME_SIZE] [NAME[:START-END]] [options]

  Statistics, conversion and editing of an assembly, after gfastats (Formenti et al., Bioinformatics 2022); see docs/GFASTATS.md for what
  differs. INPUT is FASTA, FASTQ, GFA 1 or GFA 2, compressed with gzip or not; `-` reads standard input. With no option the summary is
  written. GENOME_SIZE adds NG50 and its kin; NAME takes one sequence (START-END as in BED: from 0, the end not included).

  -o, --out-format WHAT    fasta, fastq, gfa or gfa2 (add .gz to compress) to standard output, or the name of a file with such an ending;
                           after INPUT several may follow. With a file, the summary is written too
  -b, --out-coord a|s|c|g  where the scaffolds lie in AGP (a), or the scaffolds (s), contigs (c) or gaps (g) in BED
  -s, --out-size s|c|g     the names and lengths of the scaffolds, contigs or gaps
  --path-report            a row to a path
  --segment-report         a row to a segment (--out-sequence adds its bases and qualities)
  --nstar-report           N10 to N100 and L10 to L100
  --stats                  the summary, beside any of the above
  -t, --tabular            tab-separated summary
  --out-bubbles            list the bubbles of the graph in the summary
  -k, --swiss-army-knife FILE
                           instructions that change the assembly (JOIN, SPLIT, EXCISE, REMOVE, EXCLUDE, ERASE, RVCP, INVERT, RESIZE, MASK,
                           CLEAVE, RENAME, COMMENT)
  -a, --agp-to-path FILE   make the paths those of an AGP file
  -i, --include-bed FILE   keep only these (a name, or name start end)
  -e, --exclude-bed FILE   leave these out
  --homopolymer-compress N runs of one base longer than N become one base
  --discover-paths         a path for every segment of a graph that has none, along its jumps
  --discover-terminal-overlaps [N]
                           add links for ends that share N bases or more (default 1000)
  --remove-terminal-gaps   take the gaps off the ends of the paths
  --sort ascending|descending|largest|smallest|FILE
                           the order of the paths: by name, by length, or as a file lists them
  --line-length N          bases to a line of FASTA (default: all on one)
  --no-sequence            GFA without the bases
  -j, --threads N          accepted and not used
  -h, --help               this text
";

#[derive(Default)]
struct Args {
    input: Option<String>,
    genome: Option<u64>,
    region: Option<String>,
    outputs: Vec<String>,
    coordinates: Option<Of>,
    sizes: Option<Of>,
    path_report: bool,
    segment_report: bool,
    nstar: bool,
    stats: bool,
    tabular: bool,
    bubbles: bool,
    instructions: Option<String>,
    agp: Option<String>,
    include: Vec<String>,
    exclude: Vec<String>,
    compress: Option<usize>,
    discover_paths: bool,
    overlaps: Option<usize>,
    remove_terminal_gaps: bool,
    sort: Option<String>,
    line: usize,
    no_sequence: bool,
    out_sequence: bool,
}

fn number<T: std::str::FromStr>(flag: &str, value: &str) -> Result<T, String> {
    value
        .parse()
        .map_err(|_| format!("{flag} needs a number, not {value}."))
}

fn of(flag: &str, value: &str) -> Result<Of, String> {
    match value {
        "a" if matches!(flag, "-b" | "--out-coord") => Ok(Of::Agp),
        "s" => Ok(Of::Scaffolds),
        "c" => Ok(Of::Contigs),
        "g" => Ok(Of::Gaps),
        _ => Err(format!("{flag} does not take '{value}'.")),
    }
}

fn positional(a: &mut Args, value: &str) -> Result<(), String> {
    if a.input.is_none() {
        a.input = Some(value.to_string());
    } else if let (None, Ok(n)) = (a.genome, value.parse::<u64>()) {
        if n == 0 {
            return Err("The genome size is a number of bases above 0.".into());
        }
        a.genome = Some(n);
    } else if a.region.is_none() {
        a.region = Some(value.to_string());
    } else {
        return Err(format!("{value}: one argument too many."));
    }
    Ok(())
}

fn parse(args: &[String]) -> Result<Args, String> {
    let mut a = Args::default();
    let mut it = args.iter().peekable();
    while let Some(arg) = it.next() {
        let (flag, mut inline) = match arg.split_once('=') {
            Some((flag, value)) if flag.starts_with("--") => (flag, Some(value.to_string())),
            _ => (arg.as_str(), None),
        };
        macro_rules! value {
            () => {
                inline
                    .take()
                    .or_else(|| it.next().cloned())
                    .ok_or_else(|| format!("{flag} needs a value."))?
            };
        }
        match flag {
            "-o" | "--out-format" => {
                a.outputs.push(value!());
                // more may follow, but only once the input is named: it is never taken for a file to write
                while a.input.is_some() {
                    match it.next_if(|v| !v.starts_with('-') && v.parse::<u64>().is_err()) {
                        Some(v) => a.outputs.push(v.clone()),
                        None => break,
                    }
                }
            }
            "-b" | "--out-coord" => a.coordinates = Some(of(flag, &value!())?),
            "-s" | "--out-size" => a.sizes = Some(of(flag, &value!())?),
            "--path-report" => a.path_report = true,
            "--segment-report" => a.segment_report = true,
            "--nstar-report" => a.nstar = true,
            "--stats" => a.stats = true,
            "-t" | "--tabular" => a.tabular = true,
            "--out-bubbles" => a.bubbles = true,
            "-k" | "--swiss-army-knife" => a.instructions = Some(value!()),
            "-a" | "--agp-to-path" => a.agp = Some(value!()),
            "-i" | "--include-bed" => a.include.push(value!()),
            "-e" | "--exclude-bed" => a.exclude.push(value!()),
            "-f" | "--input-sequence" => a.input = Some(value!()),
            "--homopolymer-compress" => a.compress = Some(number(flag, &value!())?),
            "--discover-paths" => a.discover_paths = true,
            "--discover-terminal-overlaps" => {
                let given = inline
                    .take()
                    .or_else(|| it.next_if(|v| v.parse::<usize>().is_ok()).cloned());
                a.overlaps = Some(match given {
                    Some(v) => number(flag, &v)?,
                    None => 1000,
                });
            }
            "--remove-terminal-gaps" => a.remove_terminal_gaps = true,
            "--sort" => a.sort = Some(value!()),
            "--line-length" => a.line = number(flag, &value!())?,
            "--no-sequence" => a.no_sequence = true,
            "--out-sequence" => a.out_sequence = true,
            "-j" | "--threads" => {
                number::<usize>(flag, &value!())?;
            }
            "-" => positional(&mut a, "-")?,
            other if other.starts_with('-') => {
                return Err(format!(
                    "{other} is not an option (`helixloom gfastats --help`)."
                ))
            }
            _ => positional(&mut a, arg)?,
        }
        if inline.is_some() {
            return Err(format!("{flag} takes no value."));
        }
    }
    if a.compress == Some(0) {
        return Err("--homopolymer-compress needs a length of 1 or more.".into());
    }
    if a.overlaps == Some(0) {
        return Err("--discover-terminal-overlaps needs a length of 1 or more.".into());
    }
    if a.overlaps.is_some_and(|n| n > edit::MOST_OVERLAP) {
        return Err(format!(
            "--discover-terminal-overlaps looks for at most {} bases.",
            edit::MOST_OVERLAP
        ));
    }
    Ok(a)
}

fn file(path: &str) -> Result<String, String> {
    gzip::read_to_string(path).map_err(|e| format!("Could not read {path}: {e}"))
}

fn load(path: &str) -> Result<String, String> {
    if path != "-" {
        return file(path);
    }
    let mut all = Vec::new();
    std::io::stdin()
        .read_to_end(&mut all)
        .and_then(|_| gzip::unpacked(all))
        .and_then(|bytes| {
            String::from_utf8(bytes).map_err(|e| std::io::Error::other(e.utf8_error()))
        })
        .map_err(|e| format!("Could not read standard input: {e}"))
}

fn filters(a: &Args) -> Result<Filters, String> {
    let mut f = Filters {
        compress: a.compress,
        ..Filters::default()
    };
    let mut include = read::Regions::new();
    for path in &a.include {
        read::regions(&file(path)?, &mut include)?;
    }
    if let Some(r) = &a.region {
        // NAME:START-END, or the whole of it as a name
        let parts = r.rsplit_once(':').and_then(|(name, range)| {
            let (s, e) = range.split_once('-')?;
            (s.parse::<usize>().is_ok() && e.parse::<usize>().is_ok())
                .then(|| format!("{name} {s} {e}"))
        });
        read::regions(parts.as_deref().unwrap_or(r), &mut include)?;
    }
    if !a.include.is_empty() || a.region.is_some() {
        f.include = Some(include);
    }
    for path in &a.exclude {
        read::regions(&file(path)?, &mut f.exclude)?;
    }
    Ok(f)
}

/// Where an output goes and in what form: `(file or none, format, gzip)`.
fn target(spec: &str) -> Result<(Option<&str>, Format, bool), String> {
    let (stem, zipped) = match spec.strip_suffix(".gz") {
        Some(s) => (s, true),
        None => (spec, false),
    };
    if let Some(f) = Format::named(stem) {
        return Ok((None, f, zipped));
    }
    stem.rsplit_once('.')
        .and_then(|(_, ext)| Format::named(ext))
        .map(|f| (Some(spec), f, zipped))
        .ok_or_else(|| {
            format!("{spec}: an output is fasta, fastq, gfa or gfa2, or a file with such an ending (.gz may follow).")
        })
}

fn pack(text: String, zipped: bool) -> Result<Vec<u8>, String> {
    if !zipped {
        return Ok(text.into_bytes());
    }
    let mut out = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
    out.write_all(text.as_bytes())
        .and_then(|()| out.finish())
        .map_err(|e| format!("Could not compress the output: {e}"))
}

/// Whether two paths name one file: when both are there, the same one; when neither is, the same folder and name, cases apart, since
/// some disks do not tell cases apart.
pub(crate) fn same_file(a: &str, b: &str) -> bool {
    let place = |p: &str| {
        let p = Path::new(p);
        let folder = p.parent().filter(|f| !f.as_os_str().is_empty());
        let folder = folder.unwrap_or(Path::new("."));
        let folder = std::fs::canonicalize(folder).unwrap_or_else(|_| folder.to_path_buf());
        let name = folder.join(p.file_name().unwrap_or_default());
        name.to_string_lossy().to_lowercase()
    };
    match (std::fs::canonicalize(a), std::fs::canonicalize(b)) {
        (Ok(x), Ok(y)) => x == y,
        (Err(_), Err(_)) => place(a) == place(b),
        _ => false,
    }
}

/// An output may not be a file that the run reads, nor anything that is not a plain file.
fn may_write(path: &str, input: &str, a: &Args) -> Result<(), String> {
    if same_file(path, input) {
        return Err(format!("{path} is the input: it is not written over."));
    }
    let mut also = a
        .include
        .iter()
        .chain(&a.exclude)
        .chain(&a.instructions)
        .chain(&a.agp)
        .chain(&a.sort);
    if also.any(|read| same_file(path, read)) {
        return Err(format!(
            "{path} is read by this run: it is not written over."
        ));
    }
    can_be_put(path)
}

/// Whether an output could be put at `path`: it has a name, and what is there, if anything, is a plain file.
pub(crate) fn can_be_put(path: &str) -> Result<(), String> {
    if path.is_empty() {
        return Err("Could not write a file with an empty name.".into());
    }
    if std::fs::metadata(path).is_ok_and(|m| !m.is_file()) {
        return Err(format!("Could not write {path}: it is not a plain file."));
    }
    Ok(())
}

/// Writes every file beside its place, and only when all are there puts each in its place: when one cannot be written beside its
/// place, no file is touched (one that is locked in its place is only found out at its turn). Another name of a file that is replaced
/// (a hard link) keeps what it had.
pub(crate) fn put(files: &[(&str, Vec<u8>)]) -> Result<(), String> {
    // an empty name or a place that holds a folder would only be found out when the files before it had taken theirs
    files.iter().try_for_each(|(path, _)| can_be_put(path))?;
    let mut made = Vec::new();
    let done = beside(files, &mut made).and_then(|()| {
        made.iter().try_for_each(|(temp, path)| {
            std::fs::rename(temp, path).map_err(|e| format!("Could not write {path}: {e}"))
        })
    });
    if done.is_err() {
        for (temp, _) in &made {
            // the ones already renamed are not there any more
            let _ = std::fs::remove_file(temp);
        }
    }
    done
}

/// The first half of [`put`]; `made` takes `(temporary file, where it goes)` for every file this run has made.
fn beside<'a>(
    files: &[(&'a str, Vec<u8>)],
    made: &mut Vec<(String, &'a str)>,
) -> Result<(), String> {
    for (i, (path, bytes)) in files.iter().enumerate() {
        // the very same output asked for twice is written once
        if files[..i].iter().any(|(p, b)| p == path && b == bytes) {
            continue;
        }
        let bad = |e: std::io::Error| format!("Could not write {path}: {e}");
        // one name for one file, so that the disk itself tells of two names that are one to it (case, accents)
        let temp = format!("{path}.{}.tmp", std::process::id());
        // never a file that is there already
        let mut file = std::fs::File::create_new(&temp).map_err(|e| match e.kind() {
            std::io::ErrorKind::AlreadyExists => format!(
                "Could not write {path}: another output is the same file, or {temp} is there already."
            ),
            _ => bad(e),
        })?;
        made.push((temp, path));
        file.write_all(bytes).map_err(bad)?;
    }
    Ok(())
}

/// A table as `label: value` lines under a heading, or tab-separated without it.
pub fn table(t: &Table, tabular: bool, heading: &str) -> String {
    let mut out = String::new();
    if !tabular {
        out.push_str(heading);
    }
    for (label, value) in t {
        out.push_str(label);
        out.push_str(if tabular { "\t" } else { ": " });
        out.push_str(value);
        out.push('\n');
    }
    out
}

fn order(spec: &str) -> Result<Option<Order>, String> {
    Ok(match spec {
        "none" => None,
        "ascending" => Some(Order::Ascending),
        "descending" => Some(Order::Descending),
        "largest" => Some(Order::Largest),
        "smallest" => Some(Order::Smallest),
        list => Some(Order::Listed(
            file(list)?
                .lines()
                .map(|l| l.trim().to_string())
                .filter(|l| !l.is_empty())
                .collect(),
        )),
    })
}

/// The changes asked for, in the order they are made; gives what to warn about.
fn change(asm: &mut Assembly, a: &Args) -> Result<Vec<String>, String> {
    let mut warnings = Vec::new();
    if a.discover_paths {
        edit::discover_paths(asm);
    }
    if let Some(path) = &a.agp {
        warnings = edit::from_agp(asm, &file(path)?)?;
    }
    if let Some(path) = &a.instructions {
        edit::instructions(asm, &file(path)?)?;
    }
    if a.remove_terminal_gaps {
        edit::remove_terminal_gaps(asm);
    }
    if let Some(shortest) = a.overlaps {
        let n = edit::discover_overlaps(asm, shortest);
        warnings.push(format!("{n} terminal overlaps found"));
    }
    if let Some(o) = a.sort.as_deref().map(order).transpose()?.flatten() {
        edit::sort(asm, &o);
    }
    Ok(warnings)
}

/// What goes to standard output, and what to say beside it.
fn run_inner(args: &[String]) -> Result<(Vec<u8>, Vec<String>), String> {
    let a = parse(args)?;
    let input = a
        .input
        .as_deref()
        .ok_or("Name the assembly to read (`helixloom gfastats --help`).")?;
    let targets = a
        .outputs
        .iter()
        .map(|o| target(o))
        .collect::<Result<Vec<_>, _>>()?;
    for path in targets.iter().filter_map(|t| t.0) {
        may_write(path, input, &a)?;
    }
    let mut asm = read::parse(&load(input)?, &filters(&a)?)?;
    let warnings = change(&mut asm, &a)?;
    let layout = Layout {
        line: a.line,
        sequences: !a.no_sequence,
    };
    let mut out = Vec::new();
    // everything is made before the first file is written: an error leaves none behind
    let mut files = Vec::new();
    for (path, format, zipped) in &targets {
        let bytes = pack(write::write(&asm, *format, layout)?, *zipped)?;
        match path {
            Some(p) => files.push((*p, bytes)),
            None => out.extend(bytes),
        }
    }
    let to_stdout = targets.iter().any(|t| t.0.is_none());
    let mut said = String::new();
    if let Some(of) = a.coordinates {
        said.push_str(&stats::coordinates(&asm, of));
    }
    if let Some(of) = a.sizes {
        said.push_str(&stats::sizes(&asm, of));
    }
    if a.path_report {
        said.push_str(&stats::path_report(&asm));
    }
    if a.segment_report {
        said.push_str(&stats::segment_report(&asm, a.out_sequence));
    }
    if a.nstar {
        said.push_str(&table(&stats::nstar(&asm, a.genome), a.tabular, ""));
    }
    // a report with no rows is still a report: the summary does not take its place
    let reports = a.coordinates.is_some()
        || a.sizes.is_some()
        || a.path_report
        || a.segment_report
        || a.nstar;
    let nothing_else = !reports && !to_stdout;
    if a.stats || nothing_else {
        said.push_str(&table(
            &stats::summary(&asm, a.genome, a.bubbles),
            a.tabular,
            "+++Assembly summary+++\n",
        ));
    }
    out.extend(said.into_bytes());
    put(&files)?;
    Ok((out, warnings))
}

pub fn run(args: &[String]) -> i32 {
    if args.is_empty() || args.iter().any(|a| a == "-h" || a == "--help") {
        print!("{USAGE}");
        return 0;
    }
    match run_inner(args) {
        Ok((out, warnings)) => {
            for w in warnings {
                eprintln!("{w}");
            }
            match std::io::stdout().write_all(&out) {
                Ok(()) => 0,
                // a reader that stopped reading is not a failure
                Err(e) if e.kind() == std::io::ErrorKind::BrokenPipe => 0,
                Err(e) => {
                    eprintln!("error: could not write: {e}");
                    1
                }
            }
        }
        Err(e) => {
            eprintln!("error: {e}");
            1
        }
    }
}

#[cfg(test)]
mod tests;
