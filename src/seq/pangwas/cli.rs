//! `helixloom pangwas`: the genes that go with traits.

use super::{analyse, check, input, output, upgma_tree, Filter, Options, Phylogeny};
use crate::seq::newick::NwTree;
use std::collections::HashSet;
use std::path::Path;

pub const USAGE: &str = "\
Usage: helixloom pangwas -g GENES.csv -t TRAITS.csv [options]

  The genes that go with each trait, after Scoary (Brynildsrud et al., Genome Biology 2016), written from its paper and README
  (docs/PANGWAS.md): Fisher's exact test, Bonferroni and Benjamini-Hochberg, pairwise comparisons on a tree and permutations. GENES is a
  presence/absence table such as Roary's gene_presence_absence.csv; TRAITS has the isolates as rows and the traits as columns, with 1, 0
  and NA. A table of results is written for each trait. Scoary was not run, and the results have not been compared with its.

  -g, --genes FILE            the gene table
  -t, --traits FILE           the trait table
  -o, --outdir DIR            where to write TRAIT.results.csv (default .)
  -s, --start_col N           the first column of the gene table that is an isolate (default 15, Roary's; Panaroo 4; Rtab 2)
  --delimiter C               between the fields of the tables and of the results (default ,; `tab` for a tab)
  -c, --correction F...       what a gene must pass: I Fisher's p value (default), B Bonferroni, BH Benjamini-Hochberg, PW the best
                              pairwise p value, EPW the best and the worst, P the permutations' p value
  -p, --p_value_cutoff P...   the cut-off, one for all of -c or one for each (default 0.05; 1 reports every gene)
  -e, --permute N             permute the trait N times for each gene that passes
  --seed N                    the seed of the permutations (default 1)
  -m, --max_hits N            report only the N best genes of each trait
  --collapse                  join genes that are in the same isolates
  --no_pairwise               no comparisons on a tree
  -n, --newicktree FILE       the tree (default: UPGMA of the genes in which isolates differ)
  -u, --upgma_tree            write that UPGMA tree to upgma.nwk
  -r, --restrict_to FILE      analyse only the isolates named in FILE (separated by commas)
  -h, --help                  this text
";

struct Args {
    genes: String,
    traits: String,
    outdir: String,
    tree: Option<String>,
    write_tree: bool,
    start: usize,
    delimiter: char,
    restrict: Option<String>,
    options: Options,
}

fn number<T: std::str::FromStr>(flag: &str, value: &str) -> Result<T, String> {
    value
        .parse()
        .map_err(|_| format!("{flag} needs a whole number, not {value}."))
}

fn filter(name: &str) -> Result<Filter, String> {
    Ok(match name {
        "I" => Filter::Individual,
        "B" => Filter::Bonferroni,
        "BH" => Filter::Benjamini,
        "PW" => Filter::BestPairwise,
        "EPW" => Filter::EntirePairwise,
        "P" => Filter::Empirical,
        other => return Err(format!("-c takes I, B, BH, PW, EPW and P, not {other}.")),
    })
}

fn cutoff(value: &str) -> Result<f64, String> {
    value
        .parse::<f64>()
        .ok()
        .filter(|p| (0.0..=1.0).contains(p))
        .ok_or_else(|| format!("-p needs numbers between 0 and 1, not {value}."))
}

fn delimiter(value: &str) -> Result<char, String> {
    let mut chars = value.chars();
    match (value, chars.next(), chars.next()) {
        ("tab" | "\\t", _, _) => Ok('\t'),
        (_, Some(c), None) if !"\"\r\n".contains(c) => Ok(c),
        _ => Err("--delimiter needs one character other than a quote or an end of line.".into()),
    }
}

/// The filters of `-c`, each with its cut-off from `-p`.
fn cuts(filters: &[Filter], values: &[f64]) -> Result<Vec<(Filter, f64)>, String> {
    let filters = match filters {
        [] => &[Filter::Individual],
        some => some,
    };
    let values = match values {
        [] => &[0.05],
        some => some,
    };
    if values.len() != 1 && values.len() != filters.len() {
        return Err("Give -p one value for all the filters of -c, or one for each.".into());
    }
    Ok(filters
        .iter()
        .zip(values.iter().cycle())
        .map(|(&f, &p)| (f, p))
        .collect())
}

fn parse(args: &[String]) -> Result<Args, String> {
    let mut a = Args {
        genes: String::new(),
        traits: String::new(),
        outdir: ".".into(),
        tree: None,
        write_tree: false,
        start: 15,
        delimiter: ',',
        restrict: None,
        options: Options::default(),
    };
    let (mut filters, mut values) = (Vec::new(), Vec::new());
    let mut it = args.iter().peekable();
    while let Some(flag) = it.next() {
        let mut value = || {
            it.next()
                .cloned()
                .ok_or_else(|| format!("{flag} needs a value."))
        };
        match flag.as_str() {
            "-g" | "--genes" => a.genes = value()?,
            "-t" | "--traits" => a.traits = value()?,
            "-o" | "--outdir" => a.outdir = value()?,
            "-n" | "--newicktree" => a.tree = Some(value()?),
            "-u" | "--upgma_tree" => a.write_tree = true,
            "-s" | "--start_col" => a.start = number(flag, &value()?)?,
            "--delimiter" => a.delimiter = delimiter(&value()?)?,
            "-r" | "--restrict_to" => a.restrict = Some(value()?),
            "-e" | "--permute" => a.options.permutations = number(flag, &value()?)?,
            "-m" | "--max_hits" => a.options.max_hits = Some(number(flag, &value()?)?),
            "--seed" => a.options.seed = number(flag, &value()?)?,
            "--collapse" => a.options.collapse = true,
            "--no_pairwise" => a.options.pairwise = false,
            // these two take every value up to the next option
            "-c" | "--correction" | "-p" | "--p_value_cutoff" => {
                let mut given = 0;
                while let Some(v) = it.next_if(|v| !v.starts_with('-')) {
                    if matches!(flag.as_str(), "-c" | "--correction") {
                        filters.push(filter(v)?);
                    } else {
                        values.push(cutoff(v)?);
                    }
                    given += 1;
                }
                if given == 0 {
                    return Err(format!("{flag} needs a value."));
                }
            }
            other => {
                return Err(format!(
                    "{other} is not an option (`helixloom pangwas --help`)."
                ))
            }
        }
    }
    a.options.cuts = cuts(&filters, &values)?;
    if a.genes.is_empty() {
        return Err("Name the gene presence/absence table with -g.".into());
    }
    if a.traits.is_empty() {
        return Err("Name the trait table with -t.".into());
    }
    if a.start < 2 {
        return Err("-s must be at least 2: the first column names the genes.".into());
    }
    if a.options.max_hits == Some(0) {
        return Err("-m must be at least 1.".into());
    }
    check(&a.options)?;
    Ok(a)
}

fn read(path: &str) -> Result<String, String> {
    crate::seq::gzip::read_to_string(path).map_err(|e| format!("Could not read {path}: {e}"))
}

fn write(path: &Path, text: &str) -> Result<(), String> {
    std::fs::write(path, text).map_err(|e| format!("Could not write {}: {e}", path.display()))
}

/// The isolates of the matrix that the file at `path` names, in the order of the matrix.
fn restricted(path: &str, isolates: &[String]) -> Result<Vec<usize>, String> {
    let wanted: HashSet<String> = input::isolate_list(&read(path)?).into_iter().collect();
    let known: HashSet<&str> = isolates.iter().map(String::as_str).collect();
    if let Some(unknown) = wanted.iter().filter(|n| !known.contains(n.as_str())).min() {
        return Err(format!(
            "{path}: the isolate '{unknown}' is not in the gene table."
        ));
    }
    let kept: Vec<usize> = (0..isolates.len())
        .filter(|&i| wanted.contains(&isolates[i]))
        .collect();
    if kept.len() < 2 {
        return Err(format!("{path} names fewer than two isolates."));
    }
    Ok(kept)
}

/// Reads, analyses and writes; the answer is what to tell the user.
fn run_inner(args: &[String]) -> Result<String, String> {
    let a = parse(args)?;
    let in_file = |path: &str, why: String| format!("{path}: {why}");
    let mut matrix =
        input::matrix(&read(&a.genes)?, a.delimiter, a.start).map_err(|e| in_file(&a.genes, e))?;
    let mut traits = input::traits(&read(&a.traits)?, a.delimiter, &matrix.isolates)
        .map_err(|e| in_file(&a.traits, e))?;
    if let Some(path) = &a.restrict {
        let kept = restricted(path, &matrix.isolates)?;
        matrix = matrix.keep(&kept);
        traits = traits.iter().map(|t| t.keep(&kept)).collect();
    }
    // the tree of the genes is made only when it is used or asked for
    let from_genes = if a.write_tree || (a.options.pairwise && a.tree.is_none()) {
        Some(upgma_tree(&matrix)?)
    } else {
        None
    };
    let tree = match (&a.tree, a.options.pairwise) {
        (_, false) => None,
        (Some(path), true) => {
            let trees = NwTree::parse_all(&read(path)?).map_err(|e| in_file(path, e))?;
            let node = trees[0].to_node();
            Some(Phylogeny::new(&node, &matrix.isolates).map_err(|e| in_file(path, e))?)
        }
        (None, true) => from_genes
            .as_ref()
            .map(|node| Phylogeny::new(node, &matrix.isolates))
            .transpose()?,
    };
    let outdir = Path::new(&a.outdir);
    std::fs::create_dir_all(outdir)
        .map_err(|e| format!("Could not make the folder {}: {e}", a.outdir))?;
    if let (true, Some(node)) = (a.write_tree, &from_genes) {
        write(
            &outdir.join("upgma.nwk"),
            &format!("{}\n", node.newick_exact()),
        )?;
    }
    let (mut log, mut names, mut written) = (String::new(), HashSet::new(), 0);
    for t in &traits {
        let report = match analyse(&matrix, t, tree.as_ref(), &a.options) {
            Ok(report) => report,
            Err(why) => {
                log += &format!("{why}\n");
                continue;
            }
        };
        // names that differ only in capitals are the same file on some computers
        let plain = output::file_name(&t.name);
        let mut name = plain.clone();
        let mut again = 1;
        while !names.insert(name.to_ascii_lowercase()) {
            again += 1;
            name = format!("{plain}_{again}");
        }
        let path = outdir.join(format!("{name}.results.csv"));
        write(&path, &output::table(&report.hits, a.delimiter))?;
        written += 1;
        log += &format!(
            "Trait '{}': {} isolates ({} with it), {} genes tested, {} reported in {}.\n",
            report.name,
            report.isolates,
            report.positive,
            report.tested,
            report.hits.len(),
            path.display()
        );
    }
    if written == 0 {
        return Err(format!("No trait could be tested.\n{}", log.trim_end()));
    }
    Ok(log)
}

pub fn run(args: &[String]) -> i32 {
    if args.is_empty() || args.iter().any(|a| a == "-h" || a == "--help") {
        print!("{USAGE}");
        return 0;
    }
    match run_inner(args) {
        Ok(log) => {
            eprint!("{log}");
            0
        }
        Err(why) => {
            eprintln!("{why}");
            1
        }
    }
}

#[cfg(test)]
mod tests;
