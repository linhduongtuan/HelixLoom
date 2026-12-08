//! `helixloom ancestral`: the sequences of the inner nodes of a tree by maximum likelihood (see the module above).

use super::{newick_with_names, reconstruct, Reconstruction};
use crate::seq::alnstats::is_protein;
use crate::seq::gfastats::cli::{can_be_put, put, same_file};
use crate::seq::gzip;
use crate::seq::likelihood::{fit_tree, ml_tree, Fit};
use crate::seq::msa::Msa;
use crate::seq::newick::NwTree;
use crate::seq::tree::Node;
use std::fmt::Write as _;
use std::io::Write as _;

pub const USAGE: &str = "\
Usage: helixloom ancestral [options] ALIGNMENT

  The sequence of each inner node of a tree: for every column, the probability of A, C, G and T given the alignment, the tree and a
  substitution model, after Yang, Kumar and Nei (Genetics 1995), written from that paper (docs/ANCESTRAL.md). ALIGNMENT is aligned DNA
  as FASTA (gzip is read), all rows the same length. Without --tree the maximum-likelihood tree of the alignment is found first (as `tree` does).
  The inner nodes are named Node1, Node2, ... in the order the tree is read from its root; their sequences are written as FASTA to
  the standard output, the model and the tree to the standard error. A column where no sequence has a base is `-`.

  --tree FILE            a Newick tree whose tips are the sequences, each once: its shape is kept, its branch lengths and the
                         model are fitted again
  --min-probability P    write N where the most probable base has less than this probability, 0 to 1 (default 0: always the best)
  --out FILE             write the sequences here instead
  --tree-out FILE        write the tree, with the names of the inner nodes and the lengths used, as Newick
  --probabilities FILE   write the probability of each base at each inner node and column, tab-separated (large for a big alignment)
  -h, --help             this text
";

struct Args {
    alignment: String,
    tree: Option<String>,
    least: f64,
    out: Option<String>,
    tree_out: Option<String>,
    probabilities: Option<String>,
}

fn parse(args: &[String]) -> Result<Args, String> {
    let mut a = Args {
        alignment: String::new(),
        tree: None,
        least: 0.0,
        out: None,
        tree_out: None,
        probabilities: None,
    };
    let mut files = Vec::new();
    let mut it = args.iter();
    while let Some(arg) = it.next() {
        if !arg.starts_with('-') {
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
            "--tree" => a.tree = Some(value()?),
            "--out" => a.out = Some(value()?),
            "--tree-out" => a.tree_out = Some(value()?),
            "--probabilities" => a.probabilities = Some(value()?),
            "--min-probability" => {
                let given = value()?;
                a.least = given
                    .parse::<f64>()
                    .ok()
                    .filter(|p| (0.0..=1.0).contains(p))
                    .ok_or(format!(
                        "--min-probability is a number from 0 to 1, not {given}."
                    ))?;
            }
            _ => {
                return Err(format!(
                    "{flag} is not an option (`helixloom ancestral --help`)."
                ))
            }
        }
    }
    match <[String; 1]>::try_from(files) {
        Ok([alignment]) => a.alignment = alignment,
        Err(files) => {
            return Err(match files.len() {
                0 => "Name the alignment to reconstruct from.".into(),
                _ => "Name one alignment.".into(),
            })
        }
    }
    Ok(a)
}

/// The first tree of Newick text; more than one is refused rather than one of them chosen.
fn read_tree(text: &str) -> Result<Node, String> {
    // a length that is not written stays no number, for the fit to start where it starts without one
    let mut trees = NwTree::parse_all_raw(text)?;
    if trees.len() > 1 {
        return Err(format!(
            "The tree file holds {} trees: name a file of one.",
            trees.len()
        ));
    }
    Ok(trees.remove(0).to_node())
}

fn read(path: &str) -> Result<String, String> {
    gzip::read_to_string(path).map_err(|e| format!("Could not read {path}: {e}"))
}

/// The sequences of the inner nodes as FASTA.
fn fasta(found: &Reconstruction, least: f64) -> String {
    let mut out = String::new();
    for (k, ancestor) in found.ancestors.iter().enumerate() {
        let _ = writeln!(
            out,
            ">{}\n{}",
            ancestor.name,
            String::from_utf8_lossy(&found.sequence(k, least))
        );
    }
    out
}

/// One line for each inner node and each column that has a base: the node, the column (from 1) and the probabilities of A, C, G, T.
fn table(found: &Reconstruction) -> String {
    let mut out = String::from("node\tcolumn\tA\tC\tG\tT\n");
    for (k, ancestor) in found.ancestors.iter().enumerate() {
        for column in 0..found.columns() {
            if let Some(p) = found.probabilities(k, column) {
                let _ = writeln!(
                    out,
                    "{}\t{}\t{:.5}\t{:.5}\t{:.5}\t{:.5}",
                    ancestor.name,
                    column + 1,
                    p[0],
                    p[1],
                    p[2],
                    p[3]
                );
            }
        }
    }
    out
}

/// An output may not be a file that this run reads, nor another output.
fn may_write(a: &Args) -> Result<(), String> {
    let reads = std::iter::once(&a.alignment).chain(&a.tree);
    let writes: Vec<&String> = [&a.out, &a.tree_out, &a.probabilities]
        .into_iter()
        .flatten()
        .collect();
    for (i, path) in writes.iter().enumerate() {
        if reads.clone().any(|read| same_file(path, read)) {
            return Err(format!(
                "{path} is read by this run: it is not written over."
            ));
        }
        if writes[..i].iter().any(|before| same_file(path, before)) {
            return Err(format!("{path} is asked for twice."));
        }
        // now, not after a search for a tree
        can_be_put(path)?;
    }
    Ok(())
}

fn run_inner(args: &[String]) -> Result<(String, Vec<String>), String> {
    let a = parse(args)?;
    may_write(&a)?;
    let msa = Msa::from_fasta(&read(&a.alignment)?)?;
    if is_protein(&msa.rows) {
        return Err("This alignment looks like protein: the reconstruction is for DNA.".into());
    }
    let (tree, model): (Node, Fit) = match &a.tree {
        Some(path) => fit_tree(&msa, &read_tree(&read(path)?)?)?,
        None => {
            let found = ml_tree(&msa)?;
            (found.tree, found.best)
        }
    };
    let found = reconstruct(&msa, &tree, &model)?;
    let said = vec![
        format!("Model {}.", model.describe()),
        format!(
            "{} inner nodes, {} columns.",
            found.ancestors.len(),
            found.columns()
        ),
        format!("Tree: {}", newick_with_names(&found.tree)),
    ];
    let text = fasta(&found, a.least);
    let mut written = Vec::new();
    let mut shown = String::new();
    match &a.out {
        Some(path) => written.push((path.as_str(), text.into_bytes())),
        None => shown = text,
    }
    if let Some(path) = &a.tree_out {
        written.push((
            path.as_str(),
            format!("{}\n", newick_with_names(&found.tree)).into_bytes(),
        ));
    }
    if let Some(path) = &a.probabilities {
        written.push((path.as_str(), table(&found).into_bytes()));
    }
    put(&written)?;
    Ok((shown, said))
}

pub fn run(args: &[String]) -> i32 {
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
