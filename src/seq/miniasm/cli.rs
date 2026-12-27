//! `helixloom miniasm`: the command line of miniasm, read as its `getopt` reads it (see the module above).

use super::{assemble, Options, Output};
use crate::seq::gfastats::cli::{can_be_put, put, same_file};
use crate::seq::gzip;
use std::io::{BufRead, BufReader, Write as _};

pub const USAGE: &str = "\
Usage: helixloom miniasm [options] OVERLAPS.paf > assembly.gfa

  Assemble noisy long reads from the overlaps between them, a port of miniasm 0.3 (github.com/lh3/miniasm, MIT; Li, Bioinformatics
  2016; docs/MINIASM.md), written anew from its source and not compared with a run of it. OVERLAPS is PAF, packed with gzip or not, or
  - for the standard input, as `helixloom map -x ava-ont reads.fq` or `minimap2 -x ava-ont` writes it. The answer is the graph of
  unitigs in GFA. There is no consensus step: a unitig is pieces of reads, about as wrong as the reads.

  -f FILE        the reads (FASTA, or FASTQ of four lines a record; gzip or not), for the bases of unitigs; without it they are *
  -o FILE        write here and not to the standard output. (miniasm's -o is --min-ovlp here.)
  -p KIND        what to write: ug (unitig graph, default), sg (read graph), paf (overlaps between kept reads), bed (kept parts)
  Reads and overlaps
  -R             first read the PAF once to leave out reads far inside much longer ones (a file, not a stream; -c2 goes well with it)
  -m N           the fewest matching bases of an overlap [100]
  -i F           overlaps with a smaller share of matching bases do not count as cover [0.05]
  -s N           the least span of an overlap on both reads [2000]
  -c N           the fewest reads that must cover what is kept of a read [3]
  --min-ovlp N   the shortest overlap that joins two reads [the value of -s]
  -h N           the longest unmatched end of an overlap [1000]
  -I F           the least share of an overlap and its unmatched ends that is matched [0.8]
  -1, -2         leave out the first or the second pass of choosing reads
  -b             the PAF has every overlap from both sides already
  Graph
  -g N           how much longer a path of two may be than the arc it explains (transitive reduction) [1000]
  -d N           pop bubbles up to this length [50000]
  -e N           cut dead ends of up to this many reads [4]
  -n N           rounds of cutting short overlaps [3]
  -r F[,F]       the highest and lowest share of the best overlap that a round asks for [0.7,0.5]
  -F F           that share in the cut at the end [0.8]
  -S N           stop after step N of miniasm's main.c (2 to 11)
  -V             the version
  --help         this text (-h alone also)
";

const VERSION: &str = "helixloom miniasm, a port of miniasm 0.3-r179";

pub struct Args {
    pub options: Options,
    pub want: Output,
    pub input: String,
    pub reads: Option<String>,
    pub out: Option<String>,
}

/// Sets the option `-flag`, which has a value.
fn set(a: &mut Args, flag: char, value: String) -> Result<(), String> {
    let whole = || {
        let n = value.parse::<u32>().ok().filter(|&n| n <= i32::MAX as u32);
        n.ok_or(format!(
            "-{flag} is a whole number from 0 to {}, not {value}.",
            i32::MAX
        ))
    };
    let share = |text: &str| {
        let x = text.parse::<f32>().ok();
        x.filter(|x| (0.0..=1.0).contains(x))
            .ok_or(format!("-{flag} is a number from 0 to 1, not {text}."))
    };
    let o = &mut a.options;
    match flag {
        'm' => o.min_match = whole()?,
        's' => o.min_span = whole()?,
        'h' => o.max_hang = whole()?,
        'g' => o.gap_fuzz = whole()?,
        'd' => o.bubble_dist = whole()?,
        'e' => o.max_tip = whole()?,
        'S' => o.stage = whole()?,
        'c' => {
            o.min_cover = whole()?;
            if o.min_cover == 0 {
                return Err("-c is 1 or more: with 0 miniasm keeps no read.".into());
            }
        }
        'n' => {
            o.rounds = whole()?;
            if o.rounds > 1000 {
                return Err(format!("-n is at most 1000 rounds, not {value}."));
            }
        }
        'i' => o.min_identity = share(&value)?,
        'I' => o.int_frac = share(&value)?,
        'F' => o.final_drop = share(&value)?,
        'r' => match value.split_once(',') {
            Some((max, min)) => (o.max_drop, o.min_drop) = (share(max)?, share(min)?),
            None => o.max_drop = share(&value)?,
        },
        'f' => a.reads = Some(value),
        'p' => {
            a.want = match value.as_str() {
                "ug" => Output::Ug,
                "sg" => Output::Sg,
                "paf" => Output::Paf,
                "bed" => Output::Bed,
                _ => return Err(format!("-p is bed, paf, sg or ug, not {value}.")),
            }
        }
        // a command line of miniasm's must not quietly make a file called 1000
        'o' if !value.is_empty() && value.bytes().all(|b| b.is_ascii_digit()) => {
            return Err(format!(
                "-o names the output file here; for miniasm's -o, the least overlap, write --min-ovlp {value}. (A file of that \
                 name is ./{value}.)"
            ))
        }
        'o' => a.out = Some(value),
        _ => return Err(format!("-{flag} is not an option.")),
    }
    Ok(())
}

pub fn parse(args: &[String]) -> Result<Args, String> {
    let mut a = Args {
        options: Options::default(),
        want: Output::Ug,
        input: String::new(),
        reads: None,
        out: None,
    };
    let unknown = |what: &str| format!("{what} is not an option (`helixloom miniasm --help`).");
    let mut inputs = Vec::new();
    let mut rest = args.iter();
    while let Some(arg) = rest.next() {
        // the end of the options, as getopt has it
        if arg == "--" {
            inputs.extend(rest.by_ref().cloned());
            break;
        }
        let mut next = |flag: &str| rest.next().cloned().ok_or(format!("{flag} needs a value."));
        if arg.starts_with("--") {
            let (flag, inline) = match arg.split_once('=') {
                Some((flag, value)) => (flag, Some(value.to_string())),
                None => (arg.as_str(), None),
            };
            if flag != "--min-ovlp" {
                return Err(unknown(flag));
            }
            let value = inline.map_or_else(|| next(flag), Ok)?;
            let n = value.parse().ok().filter(|&n: &u32| n <= i32::MAX as u32);
            a.options.min_overlap =
                Some(n.ok_or(format!("--min-ovlp is a whole number, not {value}."))?);
            continue;
        }
        let Some(letters) = arg.strip_prefix('-').filter(|l| !l.is_empty()) else {
            inputs.push(arg.clone());
            continue;
        };
        // several flags may share a dash, and a value may follow its flag in the same word: -12, -Rc2
        for (at, flag) in letters.char_indices() {
            match flag {
                '1' => a.options.skip_first = true,
                '2' => a.options.skip_second = true,
                'R' => a.options.prefilter = true,
                'b' => a.options.both_given = true,
                'B' => a.options.both_given = false,
                _ if "msicohIgdefnrFpS".contains(flag) => {
                    let attached = &letters[at + flag.len_utf8()..];
                    let value = match attached {
                        "" => next(&format!("-{flag}"))?,
                        _ => attached.to_string(),
                    };
                    set(&mut a, flag, value)?;
                    break;
                }
                _ => return Err(unknown(&format!("-{flag}"))),
            }
        }
    }
    a.input = match inputs.len() {
        0 => return Err("Name the PAF file of overlaps (- for the standard input).".into()),
        1 => inputs.remove(0),
        n => return Err(format!("Give one PAF file, not {n}.")),
    };
    if a.options.prefilter && a.input == "-" {
        return Err("-R reads the PAF twice: it cannot come from the standard input.".into());
    }
    if a.reads.as_deref() == Some("-") {
        return Err("-f names a file: the reads are not taken from the standard input.".into());
    }
    if matches!(a.want, Output::Bed | Output::Paf) && !a.options.selects() {
        return Err("-p bed and -p paf need a pass of read selection (not -12 or -S 1).".into());
    }
    Ok(a)
}

fn open(path: &str) -> Result<Box<dyn BufRead>, String> {
    let bad = |e: std::io::Error| format!("Could not read {path}: {e}");
    let inner: Box<dyn BufRead> = match path {
        "-" => Box::new(std::io::stdin().lock()),
        _ => Box::new(BufReader::with_capacity(
            1 << 20,
            std::fs::File::open(path).map_err(bad)?,
        )),
    };
    gzip::reader(inner).map_err(bad)
}

/// What goes to the standard output, and what the run says.
pub fn run_inner(args: &[String]) -> Result<(Vec<u8>, Vec<String>), String> {
    let a = parse(args)?;
    if let Some(out) = &a.out {
        let read = [Some(&a.input).filter(|p| *p != "-"), a.reads.as_ref()];
        if read.into_iter().flatten().any(|p| same_file(out, p)) {
            return Err(format!(
                "{out} is read by this run: it is not written over."
            ));
        }
        can_be_put(out)?;
    }
    if a.options.prefilter && !std::fs::metadata(&a.input).is_ok_and(|m| m.is_file()) {
        return Err(format!(
            "-R reads the PAF twice: {} must be a plain file that is there.",
            a.input
        ));
    }
    // ponytail: all reads are held at once (miniasm streams them); stream them if read sets outgrow memory
    let bases = match &a.reads {
        Some(path) if a.want == Output::Ug => {
            Some(crate::seq::variants::reads::load_files(&[path.as_str()])?)
        }
        _ => None,
    };
    let done = assemble(&mut || open(&a.input), bases, &a.options, a.want)?;
    match &a.out {
        Some(path) => {
            put(&[(path.as_str(), done.text)])?;
            Ok((Vec::new(), done.notes))
        }
        None => Ok((done.text, done.notes)),
    }
}

pub fn run(args: &[String]) -> i32 {
    // miniasm's -h is the longest unmatched end and has a value, so it is help only on its own
    if args.is_empty() || args == ["-h"] || args.iter().any(|a| a == "--help") {
        print!("{USAGE}");
        return 0;
    }
    if args.iter().any(|a| a == "-V") {
        println!("{VERSION}");
        return 0;
    }
    match run_inner(args) {
        Ok((shown, said)) => {
            for line in said {
                eprintln!("{line}");
            }
            match std::io::stdout().write_all(&shown) {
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
