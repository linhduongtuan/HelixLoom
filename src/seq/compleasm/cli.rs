//! `helixloom compleasm`: how complete a genome assembly is, by the genes a BUSCO lineage expects (see the module above).

use super::lineage::{Lineage, Odb};
use super::report;
use super::run::{run as run_lineage, Options};
use crate::pipeline::tools;
use crate::seq::gfastats::cli::{put, same_file};
use crate::seq::gzip;
use crate::seq::spliced::index::{memory, word_length};
use crate::seq::spliced::{Genome, Params};
use std::path::{Path, PathBuf};

pub const USAGE: &str = "\
Usage: helixloom compleasm --lineage DIR [options] GENOME

  How complete a genome assembly is: for each gene of a BUSCO lineage (the single-copy genes that nearly all of its species have),
  whether the assembly has it whole once (S), in several copies (D), in part (F), in parts at different places (I) or not at all
  (M), by the method of compleasm (Huang and Li, Bioinformatics 2023; Apache-2.0, whose source was read for the rules). The
  reference proteins of the lineage are aligned to the assembly across introns by this program's own aligner (not miniprot), each
  alignment is checked by the gene's profile with HMMER's `hmmsearch` (a program of its own, which must be installed), and each
  gene is called (docs/COMPLEASM.md). GENOME is FASTA (gzip is read). The lineage is a folder from busco-data.ezlab.org (the
  one whose files are `scores_cutoff`, `refseq_db.faa.gz` and `hmms/`); nothing is downloaded.

  --lineage DIR      the lineage dataset's folder (required); its name ends in _odb10, _odb12 or _odb12.2
  --odb RELEASE      odb10, odb12 or odb12.2, when the folder's name does not say (it changes how a gene's length is judged)
  --out DIR          write the files here (default compleasm_out): summary.txt, and in a folder of the lineage's name full_table.tsv,
                     full_table_busco_format.tsv and detected_genes.gff
  --retrocopy        call a gene Retrocopy (R) when one copy has introns and another has none, instead of counting it as duplicated
  --max-intron N     the longest intron looked for, in bases (default 100000)
  --hmmsearch PATH   the `hmmsearch` program (default: the one found on the PATH or in Homebrew's folders)
  -h, --help         this text

  The summary goes to the standard output, what was done to the standard error.
";

struct Args {
    genome: String,
    lineage: String,
    odb: Option<Odb>,
    out: String,
    retrocopy: bool,
    max_intron: usize,
    hmmsearch: Option<String>,
}

fn parse(args: &[String]) -> Result<Args, String> {
    let mut a = Args {
        genome: String::new(),
        lineage: String::new(),
        odb: None,
        out: "compleasm_out".into(),
        retrocopy: false,
        max_intron: Params::default().max_intron,
        hmmsearch: None,
    };
    let mut files = Vec::new();
    let mut it = args.iter();
    let mut options_end = false;
    while let Some(arg) = it.next() {
        // `--` ends the options, so that a genome named like one can be given
        if arg == "--" && !options_end {
            options_end = true;
            continue;
        }
        if options_end || !arg.starts_with('-') {
            files.push(arg.clone());
            continue;
        }
        let (flag, inline) = match arg.split_once('=') {
            Some((flag, value)) => (flag, Some(value.to_string())),
            None => (arg.as_str(), None),
        };
        let mut value = || {
            inline
                .clone()
                .or_else(|| it.next().cloned())
                .ok_or_else(|| format!("{flag} needs a value."))
        };
        match flag {
            "--lineage" | "-l" => a.lineage = value()?,
            "--out" | "-o" => a.out = value()?,
            "--hmmsearch" => a.hmmsearch = Some(value()?),
            "--retrocopy" => {
                if inline.is_some() {
                    return Err("--retrocopy takes no value.".into());
                }
                a.retrocopy = true;
            }
            "--odb" => {
                let given = value()?;
                a.odb = Some(
                    Odb::parse(&given)
                        .ok_or(format!("--odb is odb10, odb12 or odb12.2, not {given}."))?,
                );
            }
            "--max-intron" => {
                let given = value()?;
                a.max_intron = given
                    .parse::<usize>()
                    .ok()
                    .filter(|n| (100..=10_000_000).contains(n))
                    .ok_or(format!(
                        "--max-intron is a number of bases from 100 to 10000000, not {given}."
                    ))?;
            }
            _ => {
                return Err(format!(
                    "{flag} is not an option (`helixloom compleasm --help`)."
                ))
            }
        }
    }
    if a.lineage.is_empty() {
        return Err("Name the lineage dataset with --lineage DIR.".into());
    }
    match <[String; 1]>::try_from(files) {
        Ok([genome]) => a.genome = genome,
        Err(files) => {
            return Err(match files.len() {
                0 => "Name the genome to check.".into(),
                _ => "Name one genome.".into(),
            })
        }
    }
    Ok(a)
}

/// `hmmsearch`: the one that was named, or the one that is found; or how to get it.
fn find_hmmsearch(named: &Option<String>) -> Result<PathBuf, String> {
    if let Some(path) = named {
        if !Path::new(path).is_file() {
            return Err(format!("{path} is not a file."));
        }
        // the program is started from another folder: its place is given in full
        return std::path::absolute(path)
            .ok()
            .filter(|p| tools::can_run(p))
            .ok_or(format!(
                "{path} cannot be run (is it marked as a program?)."
            ));
    }
    tools::locate(&["hmmsearch"]).ok_or_else(|| {
        format!(
            "hmmsearch (HMMER 3) was not found. Install it ({}) or name it with --hmmsearch PATH.",
            tools::install_ways(&tools::HMMSCAN).join(" or ")
        )
    })
}

/// A size in bytes as gigabytes or megabytes.
fn size(bytes: usize) -> String {
    if bytes >= 1 << 30 {
        format!("{:.1} GB", bytes as f64 / f64::from(1u32 << 30))
    } else {
        format!("{} MB", bytes >> 20)
    }
}

fn run_inner(args: &[String]) -> Result<(String, Vec<String>), String> {
    let a = parse(args)?;
    let lineage = Lineage::open(Path::new(&a.lineage), a.odb)?;
    let hmmsearch = find_hmmsearch(&a.hmmsearch)?;
    if let Some(gene) = lineage
        .scores
        .keys()
        .find(|g| !lineage.profile(g).is_file())
    {
        return Err(format!(
            "The profile of {gene} is not there: {} is not a whole lineage dataset.",
            lineage.profile(gene).display()
        ));
    }
    let text =
        gzip::read_to_string(&a.genome).map_err(|e| format!("Could not read {}: {e}", a.genome))?;
    let genome = Genome::from_fasta(&text)?;
    drop(text);
    let out = Path::new(&a.out);
    let folder = out.join(&lineage.name);
    let names = [
        out.join("summary.txt"),
        folder.join("full_table.tsv"),
        folder.join("full_table_busco_format.tsv"),
        folder.join("detected_genes.gff"),
    ];
    let paths: Vec<&str> = names
        .iter()
        .map(|p| {
            p.to_str()
                .ok_or_else(|| format!("The path {} is not text.", p.display()))
        })
        .collect::<Result<_, _>>()?;
    // the output folder is made before the work, so that one that cannot be made is found out at once
    std::fs::create_dir_all(&folder)
        .map_err(|e| format!("Could not make {}: {e}", folder.display()))?;
    // looked at once the folder is there: until then a path through it and out again (`new/..`) leads nowhere
    if let Some(path) = paths.iter().find(|p| same_file(p, &a.genome)) {
        return Err(format!("{path} is the genome: it is not written over."));
    }
    // a report's place that holds a folder or the like would only be found out after the work
    let taken = |p: &&&str| std::fs::metadata(p).is_ok_and(|m| !m.is_file());
    if let Some(path) = paths.iter().find(taken) {
        return Err(format!("Could not write {path}: it is not a plain file."));
    }
    let k = word_length(genome.bases());
    // said at once: the work takes long on a big genome
    eprintln!(
        "{} contigs, {} bases; lineage {} ({:?}, {} genes).",
        genome.seqs.len(),
        genome.bases(),
        lineage.name,
        lineage.odb,
        lineage.scores.len()
    );
    eprintln!(
        "Indexing the six frames with words of {k}: about {} of memory for the index.",
        size(memory(genome.bases(), k))
    );
    let mut said = Vec::new();
    if lineage.lengths.is_empty() {
        said.push(
            "Warning: the lineage has no lengths_cutoff file, so a gene counts as whole when 80 % of its profile is covered."
                .into(),
        );
    }
    let options = Options {
        retrocopy: a.retrocopy,
        params: Params {
            max_intron: a.max_intron,
            ..Params::default()
        },
    };
    let outcome = run_lineage(&genome, &lineage, &options, &|gene, fasta| {
        super::hmm::run_hmmsearch(&hmmsearch, &lineage.profile(gene), fasta)
    })?;
    said.push(format!("{} reference proteins aligned.", outcome.proteins));
    if outcome.mean_identity.is_some_and(|i| i <= 0.5) {
        said.push(
            "Warning: the best alignments are no more than half identical on average; the lineage may be too distant for this genome."
                .into(),
        );
    }

    let summary = report::summary(&lineage.name, lineage.odb, &outcome.genes, a.retrocopy);
    put(&[
        (paths[0], summary.clone().into_bytes()),
        (paths[1], report::full_table(&outcome.genes).into_bytes()),
        (
            paths[2],
            report::busco_table(&lineage.name, &outcome.genes).into_bytes(),
        ),
        (paths[3], report::gff(&outcome.genes).into_bytes()),
    ])?;
    said.push(format!("Written to {}.", a.out));
    Ok((summary, said))
}

pub fn run(args: &[String]) -> i32 {
    use std::io::Write as _;
    if args.is_empty() || args.iter().any(|a| a == "-h" || a == "--help") {
        print!("{USAGE}");
        return 0;
    }
    match run_inner(args) {
        Ok((shown, said)) => {
            for line in said {
                eprintln!("{line}");
            }
            match std::io::stdout().write_all(shown.as_bytes()) {
                Ok(()) => 0,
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
