//! `helixloom gapclose`: close the gaps of scaffolds with long reads.

use super::{close_gaps, Options, ReadType, Summary};
use crate::pipeline::steps::read_fasta;
use crate::seq::variants::reads;

pub const USAGE: &str = "\
Usage: helixloom gapclose --scaff SCAFFOLDS.fa --reads LONGREADS.fastq --output PREFIX [options]

  Close the gaps (runs of N) of scaffolds with long reads, after TGS-GapCloser (Xu et al., GigaScience 2020), written from its paper and
  README (docs/GAPCLOSE.md). The scaffolds are FASTA; the reads are FASTA or FASTQ (packed with gzip or not), held in memory. A read that is aligned to
  the 2 kb at each side of a gap is a candidate for it; the candidates are scored by the paper's formula and the best fills the gap. Written:
    PREFIX.scaff_seq          the scaffolds after the gaps are filled
    PREFIX.gap_fill_details   each scaffold's segments: S (from the input), N (a gap left), F (filled from reads)
  TGS-GapCloser was not run, and no agreement with it is claimed.

  --scaff FILE        the scaffolds
  --reads FILE        the long reads (give it again for more files)
  --output PREFIX     the prefix of the two files
  --tgstype ont|pb    the kind of read (default ont); it sets the defaults below
  --min_idy X         the lowest identity of a read's alignment to a flank, 0 to 1 (0.3 for ont, 0.2 for pb)
  --min_match N       the fewest matching bases of that alignment (300 for ont, 200 for pb)
  --max_candidate N   the candidates of a gap that are kept (default 10)
  --min_nread N       the fewest reads that bridge a gap, for it to be closed (default 1)
  --max_nread N       the most reads that bridge a gap: a gap with more is left (default -1, no limit)
  --g_check           refuse a read that makes a gap shorter than its N run
  --correct           correct the candidates of a gap with each other before the choice
  --flank N           the length of the end of a scaftig that the reads are aligned to (default 2000)
  --min_gap N         the fewest N in a run that make a gap (default 1)
  --qs_a X --qs_b X   the weights of length and of identity in the score (default 1 and 6)
  -h, --help          this text
";

struct Args {
    scaff: String,
    reads: Vec<String>,
    output: String,
    options: Options,
}

fn number<T: std::str::FromStr>(flag: &str, value: &str) -> Result<T, String> {
    value
        .parse()
        .map_err(|_| format!("{flag} needs a number, not {value}."))
}

fn parse(args: &[String]) -> Result<Args, String> {
    let (mut scaff, mut output) = (None, None);
    let mut files = Vec::new();
    let mut read_type = ReadType::Ont;
    let mut set: Vec<(String, String)> = Vec::new();
    let mut g_check = false;
    let mut correct = false;
    let mut it = args.iter();
    while let Some(arg) = it.next() {
        let (flag, mut inline) = match arg.split_once('=') {
            Some((flag, value)) if flag.starts_with("--") => (flag, Some(value.to_string())),
            _ => (arg.as_str(), None),
        };
        if inline.is_some() && matches!(flag, "--g_check" | "--correct") {
            return Err(format!("{flag} takes no value."));
        }
        let mut value = || {
            inline
                .take()
                .or_else(|| it.next().cloned())
                .ok_or_else(|| format!("{flag} needs a value."))
        };
        match flag {
            "--scaff" => scaff = Some(value()?),
            "--reads" => files.push(value()?),
            "--output" => output = Some(value()?),
            "--tgstype" => {
                read_type = match value()?.as_str() {
                    "ont" => ReadType::Ont,
                    "pb" => ReadType::Pb,
                    other => return Err(format!("--tgstype is ont or pb, not {other}.")),
                }
            }
            "--min_idy" | "--min_match" | "--max_candidate" | "--min_nread" | "--max_nread"
            | "--flank" | "--min_gap" | "--qs_a" | "--qs_b" => {
                set.push((flag.to_string(), value()?))
            }
            "--g_check" => g_check = true,
            "--correct" => correct = true,
            other => {
                return Err(format!(
                    "{other} is not an option (`helixloom gapclose --help`)."
                ))
            }
        }
    }
    let scaff = scaff.ok_or("Name the scaffolds with --scaff.")?;
    let output = output.ok_or("Name the prefix of the files to write with --output.")?;
    if files.is_empty() {
        return Err("Name the long reads with --reads.".into());
    }
    let mut o = Options::for_type(read_type);
    o.g_check = g_check;
    o.correct = correct;
    for (flag, v) in &set {
        match flag.as_str() {
            "--min_idy" => o.min_idy = number(flag, v)?,
            "--min_match" => o.min_match = number(flag, v)?,
            "--max_candidate" => o.max_candidate = number(flag, v)?,
            "--min_nread" => o.min_nread = number(flag, v)?,
            "--max_nread" => {
                let n: i64 = number(flag, v)?;
                if n < -1 {
                    return Err(format!(
                        "{flag} is -1 (no limit) or a number of reads, not {v}."
                    ));
                }
                o.max_nread = usize::try_from(n).ok();
            }
            "--flank" => o.flank = number(flag, v)?,
            "--min_gap" => o.min_gap = number(flag, v)?,
            "--qs_a" => o.qs_a = number(flag, v)?,
            _ => o.qs_b = number(flag, v)?,
        }
    }
    Ok(Args {
        scaff,
        reads: files,
        output,
        options: o,
    })
}

fn fasta(rows: &[(String, Vec<u8>)]) -> String {
    let mut out = String::new();
    for (name, seq) in rows {
        out.push('>');
        out.push_str(name);
        out.push('\n');
        for line in seq.chunks(80) {
            out.push_str(&String::from_utf8_lossy(line));
            out.push('\n');
        }
    }
    out
}

/// What was done, in a line.
pub fn tell(s: &Summary) -> String {
    let left: Vec<String> = [
        (s.no_read, "no read bridges them"),
        (s.too_few, "too few reads"),
        (s.too_many, "too many reads"),
        (s.rejected, "no candidate accepted"),
    ]
    .iter()
    .filter(|d| d.0 > 0)
    .map(|d| format!("{} ({})", d.0, d.1))
    .collect();
    format!(
        "{} scaffolds, {} gaps with a scaftig on each side: {} closed ({} bases put in for {} N){}.\n",
        s.scaffolds,
        s.gaps,
        s.closed,
        s.filled,
        s.removed_n,
        if left.is_empty() {
            String::new()
        } else {
            format!("; left: {}", left.join(", "))
        }
    )
}

fn run_inner(args: &[String]) -> Result<String, String> {
    let a = parse(args)?;
    let text = crate::seq::gzip::read_to_string(&a.scaff)
        .map_err(|e| format!("Could not read {}: {e}", a.scaff))?;
    let scaffolds = read_fasta(&text);
    if scaffolds.is_empty() {
        return Err(format!(
            "{} holds no sequences (it should be FASTA).",
            a.scaff
        ));
    }
    let long = reads::load_files(&a.reads)?;
    let closed = close_gaps(&scaffolds, &long, &a.options)?;
    let (seq_path, details_path) = (
        format!("{}.scaff_seq", a.output),
        format!("{}.gap_fill_details", a.output),
    );
    std::fs::write(&seq_path, fasta(&closed.scaffolds))
        .map_err(|e| format!("Could not write {seq_path}: {e}"))?;
    std::fs::write(&details_path, &closed.details)
        .map_err(|e| format!("Could not write {details_path}: {e}"))?;
    Ok(tell(&closed.summary))
}

pub fn run(args: &[String]) -> i32 {
    if args.is_empty() || args.iter().any(|a| a == "-h" || a == "--help") {
        print!("{USAGE}");
        return 0;
    }
    match run_inner(args) {
        Ok(log) => {
            let _ = std::io::Write::write_all(&mut std::io::stderr(), log.as_bytes());
            0
        }
        Err(why) => {
            let _ =
                std::io::Write::write_all(&mut std::io::stderr(), format!("{why}\n").as_bytes());
            1
        }
    }
}

#[cfg(test)]
mod tests;
