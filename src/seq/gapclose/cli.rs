//! `helixloom gapclose`: close the gaps of scaffolds with long reads.

use super::ngs::{self, ShortReads};
use super::{close_gaps, Closed, Options, ReadType, Summary};
use crate::pipeline::steps::read_fasta;
use crate::seq::variants::reads;

/// Rounds of polishing with short reads unless `--p_round` says otherwise (the README's own default for Pilon is 3; see `docs/GAPCLOSE.md`).
const ROUNDS: usize = 3;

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
  --ngs FILE          short reads (FASTA or FASTQ) that polish the filled bases after the gaps are closed, with this program's own
                      polypolish (docs/POLYPOLISH.md); reads in no pair, give it again for more files. Only filled bases change
  --ngs_1 FILE --ngs_2 FILE   short reads in pairs: the first and the second reads (both are needed); the insert size is checked
  --p_round N         the most rounds of polishing with the short reads (default 3; a round that changes nothing ends them)
  -h, --help          this text

  TGS-GapCloser's --pilon, --java, --samtools, --racon, --pilon_mem, --r_round and --ne name programs that are not used here: they are refused.
";

struct Args {
    scaff: String,
    reads: Vec<String>,
    output: String,
    options: Options,
    ngs: NgsFiles,
}

/// The files of short reads, and the rounds of polishing.
#[derive(Debug, Default, PartialEq, Eq)]
struct NgsFiles {
    unpaired: Vec<String>,
    first: Option<String>,
    second: Option<String>,
    rounds: Option<usize>,
}

impl NgsFiles {
    fn any(&self) -> bool {
        !self.unpaired.is_empty() || self.first.is_some()
    }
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
    let mut ngs = NgsFiles::default();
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
            "--ngs" => ngs.unpaired.push(value()?),
            "--ngs_1" | "--ngs_2" => {
                let slot = if flag == "--ngs_1" {
                    &mut ngs.first
                } else {
                    &mut ngs.second
                };
                if slot.is_some() {
                    return Err(format!(
                        "{flag} is given once: a pair of files is one --ngs_1 and one --ngs_2 (more reads in no pair go with --ngs, which can be repeated)."
                    ));
                }
                *slot = Some(value()?);
            }
            "--p_round" => {
                let n: usize = number(flag, &value()?)?;
                if n == 0 {
                    return Err("--p_round must be at least 1.".into());
                }
                ngs.rounds = Some(n);
            }
            "--pilon" | "--java" | "--samtools" | "--racon" | "--pilon_mem" | "--r_round"
            | "--ne" => {
                return Err(format!(
                    "{flag} is an option of TGS-GapCloser for a program it calls (Pilon, Racon, Java, samtools): none is called here. Short reads are given with --ngs, or --ngs_1 and --ngs_2, and polish with this program's own polypolish; the candidates are corrected with each other only with --correct."
                ))
            }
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
    if ngs.first.is_some() != ngs.second.is_some() {
        return Err(
            "--ngs_1 and --ngs_2 go together: the first and the second reads of the pairs.".into(),
        );
    }
    if ngs.rounds.is_some() && !ngs.any() {
        return Err("--p_round is for polishing with short reads: give them with --ngs, or --ngs_1 and --ngs_2.".into());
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
        ngs,
    })
}

/// The short reads of the files given, loaded before the long work begins so that a file that cannot be read is told at once; `None`
/// when there are none.
fn short_reads(f: &NgsFiles) -> Result<Option<ShortReads>, String> {
    if !f.any() {
        return Ok(None);
    }
    let mut short = ShortReads::default();
    if let (Some(first), Some(second)) = (&f.first, &f.second) {
        short.first = reads::load_files(&[first])?;
        short.second = reads::load_files(&[second])?;
    }
    if !f.unpaired.is_empty() {
        short.unpaired = reads::load_files(&f.unpaired)?;
    }
    Ok(Some(short))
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
    let polished = s.polished.map_or_else(String::new, |p| {
        if p.rounds == 0 {
            return "No gap was filled, so the short reads were not used.\n".into();
        }
        format!(
            "Polished with short reads in {} round{}: {} changes to the filled bases ({} substitutions, {} insertions, {} deletions).\n",
            p.rounds,
            if p.rounds == 1 { "" } else { "s" },
            p.changed(),
            p.substitutions,
            p.insertions,
            p.deletions
        )
    });
    format!(
        "{} scaffolds, {} gaps with a scaftig on each side: {} closed ({} bases put in for {} N){}.\n{polished}",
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
    let short = short_reads(&a.ngs)?;
    let long = reads::load_files(&a.reads)?;
    let mut closed = close_gaps(&scaffolds, &long, &a.options)?;
    let mut notes = String::new();
    if let Some(short) = short {
        match ngs::polish(closed.clone(), &short, a.ngs.rounds.unwrap_or(ROUNDS)) {
            Ok((polished, said)) => {
                closed = polished;
                notes = said.iter().map(|l| format!("{l}\n")).collect();
            }
            // the long work is done and is the main product: keep it, and say what did not happen
            Err(why) => {
                write_closed(&a.output, &closed)?;
                return Err(format!(
                    "The gaps are closed and written without polishing, because the short reads could not be used: {why}"
                ));
            }
        }
    }
    write_closed(&a.output, &closed)?;
    Ok(tell(&closed.summary) + &notes)
}

fn write_closed(output: &str, closed: &Closed) -> Result<(), String> {
    let (seq_path, details_path) = (
        format!("{output}.scaff_seq"),
        format!("{output}.gap_fill_details"),
    );
    std::fs::write(&seq_path, fasta(&closed.scaffolds))
        .map_err(|e| format!("Could not write {seq_path}: {e}"))?;
    std::fs::write(&details_path, &closed.details)
        .map_err(|e| format!("Could not write {details_path}: {e}"))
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
