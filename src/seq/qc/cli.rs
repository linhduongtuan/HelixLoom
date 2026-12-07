//! `helixloom qc`: a quality report on reads.

use super::{analyze, html, report, Adapter, Options};
use crate::seq::fastq::FastqRead;
use crate::seq::variants::reads;

pub const USAGE: &str = "\
Usage: helixloom qc [options] READS...

  A quality report on reads (FASTQ or FASTA, packed with gzip or not; docs/QC.md), in the manner of fastp's: the length and the mean quality of the
  reads, the quality and the bases by position, the adapters found, and the exact duplicates. Reads of FASTA have no quality.

  --format F          html (default; one page, no script), text, tsv or json
  -o, --output FILE   write the report here (the standard output when left out)
  --title TEXT        the title of the page (default: Read quality report)
  --adapter SEQ       look for this adapter (bases A, C, G, T; NAME=SEQ to name it); give it again for more; the Illumina and Nextera
                      adapters are looked for when none is given
  --length_bins N     the bins of the length distribution (default 20)
  -h, --help          this text
";

struct Args {
    files: Vec<String>,
    format: String,
    output: Option<String>,
    title: String,
    options: Options,
}

fn parse_adapter(text: &str) -> Result<Adapter, String> {
    let (name, seq) = text.split_once('=').unwrap_or((text, text));
    let seq: Vec<u8> = seq.bytes().map(|b| b.to_ascii_uppercase()).collect();
    if name.chars().any(char::is_control) {
        return Err("--adapter wants a name without tabs or line breaks.".into());
    }
    if seq.len() < 4 || !seq.iter().all(|b| b"ACGTN".contains(b)) {
        return Err(format!(
            "--adapter wants at least four bases of A, C, G, T (NAME=SEQ to name it), not {text}."
        ));
    }
    Ok(Adapter {
        name: name.to_string(),
        seq,
    })
}

fn parse(args: &[String]) -> Result<Args, String> {
    let mut o = Options::default();
    let (mut format, mut output, mut title) =
        ("html".to_string(), None, "Read quality report".to_string());
    let (mut files, mut adapters) = (Vec::new(), Vec::new());
    let mut it = args.iter();
    while let Some(flag) = it.next() {
        let mut value = || {
            it.next()
                .cloned()
                .ok_or_else(|| format!("{flag} needs a value."))
        };
        match flag.as_str() {
            "--format" => {
                format = value()?;
                if !["html", "text", "tsv", "json"].contains(&format.as_str()) {
                    return Err(format!(
                        "--format is html, text, tsv or json, not {format}."
                    ));
                }
            }
            "-o" | "--output" => output = Some(value()?),
            "--title" => title = value()?,
            "--adapter" => adapters.push(parse_adapter(&value()?)?),
            "--length_bins" => {
                let v = value()?;
                o.length_bins = v
                    .parse()
                    .ok()
                    .filter(|&n| n >= 1)
                    .ok_or_else(|| format!("--length_bins needs a number from 1, not {v}."))?;
            }
            other if other.starts_with('-') && other.len() > 1 => {
                return Err(format!("{other} is not an option (`helixloom qc --help`)."))
            }
            path => files.push(path.to_string()),
        }
    }
    if files.is_empty() {
        return Err("Name the READS.".into());
    }
    if !adapters.is_empty() {
        o.adapters = adapters;
    }
    Ok(Args {
        files,
        format,
        output,
        title,
        options: o,
    })
}

/// The report of the reads in the files, in the form asked for.
pub fn run_inner(args: &[String]) -> Result<String, String> {
    let a = parse(args)?;
    let loaded = reads::load_files(&a.files)?;
    let fastq: Vec<FastqRead> = loaded
        .into_iter()
        .map(|r| FastqRead {
            name: r.name,
            seq: r.seq,
            qual: r.qual,
        })
        .collect();
    let q = analyze(&fastq, &a.options);
    let body = match a.format.as_str() {
        "text" => report::text(&q),
        "tsv" => report::tsv(&q),
        "json" => report::json(&q),
        _ => html::page(&q, &a.title),
    };
    match &a.output {
        Some(path) => {
            std::fs::write(path, &body).map_err(|e| format!("Could not write {path}: {e}"))?
        }
        None => print!("{body}"),
    }
    Ok(body)
}

pub fn run(args: &[String]) -> i32 {
    if args.is_empty() || args.iter().any(|a| a == "-h" || a == "--help") {
        print!("{USAGE}");
        return 0;
    }
    match run_inner(args) {
        Ok(_) => 0,
        Err(why) => {
            eprintln!("{why}");
            1
        }
    }
}

#[cfg(test)]
mod tests;
