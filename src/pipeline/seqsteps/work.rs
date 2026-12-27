//! The work of the steps of `seqsteps`: each is the library of a command of this program, given what flows to it and the file of its side
//! setting.

use super::SeqStep;
use crate::pipeline::flow::{Document, Value};
use crate::seq::fastq::{parse_fastq, to_fastq, FastqRead};
use crate::seq::filtlong::{self, kmers::KmerSet, records::Input};
use crate::seq::gapclose;
use crate::seq::minimap::{Named, Options as MapOptions};
use crate::seq::msa::Msa;
use crate::seq::qc;
use crate::seq::severus;
use crate::seq::trim;
use crate::seq::variants::call::Params;
use crate::seq::variants::mapped::map_to_sam;
use crate::seq::variants::pileup::Filter;
use crate::seq::variants::reads::{from_fastq, load_files, Read};
use crate::seq::variants::sam;
use crate::seq::verify::{self, report, Report};
use std::path::Path;

pub fn run(step: &SeqStep, input: &Value, side: Option<&Path>) -> Result<(Value, String), String> {
    match (step, input) {
        (SeqStep::Qc { format }, Value::Reads(reads)) => qc_report(reads, format),
        (SeqStep::TrimAlignment { .. }, Value::Alignment(rows)) => trim_step(step, rows),
        (SeqStep::Severus { .. }, Value::Sam(sam)) => severus_step(step, sam, side),
        (SeqStep::Filtlong { .. }, Value::Reads(reads)) => filtlong_step(step, reads, side),
        (SeqStep::Map { .. }, Value::Reads(reads)) => map_step(reads, &need(side, step)?),
        (
            SeqStep::Variants {
                min_depth,
                min_quality,
                ..
            },
            Value::Reads(reads),
        ) => variants_step(reads, &need(side, step)?, *min_depth, min_quality),
        (SeqStep::Verify { .. }, Value::Reads(reads)) => {
            let found: Vec<Read> = reads.iter().cloned().map(from_fastq).collect();
            verify_step(step, &need(side, step)?, |expected, o| {
                verify::verify(expected, &found, o)
            })
        }
        (SeqStep::VerifyAssembly { .. }, Value::Sequences(rows)) => {
            verify_step(step, &need(side, step)?, |expected, o| {
                verify::verify_sequences(expected, rows, o)
            })
        }
        (SeqStep::Gapclose { .. }, Value::Sequences(rows)) => {
            gapclose_step(step, rows, &need(side, step)?)
        }
        (step, input) => Err(format!(
            "{} cannot take {}",
            step.name(),
            input.kind().word()
        )),
    }
}

fn severus_step(
    step: &SeqStep,
    sam: &str,
    control: Option<&Path>,
) -> Result<(Value, String), String> {
    let SeqStep::Severus {
        calls,
        min_support,
        min_sv_size,
        min_reference_flank,
        vaf_thr,
        ..
    } = step
    else {
        return Err("not a severus step".into());
    };
    let o = severus::Options {
        min_support: *min_support,
        min_sv_size: *min_sv_size,
        flank: *min_reference_flank,
        vaf_thr: vaf_thr.parse().map_err(|e| format!("{vaf_thr}: {e}"))?,
        ..severus::Options::default()
    };
    let control = control
        .map(|p| {
            p.to_str()
                .ok_or_else(|| format!("{} is not a name that can be read", p.display()))
        })
        .transpose()?;
    let (vcf, said) = severus::cli::from_sam(sam, control, calls == "somatic", &o)?;
    Ok((Value::Vcf(vcf), said.join("; ")))
}

fn trim_step(step: &SeqStep, rows: &[Named]) -> Result<(Value, String), String> {
    let (names, aligned) = rows.iter().cloned().unzip();
    let msa = Msa {
        names,
        rows: aligned,
    };
    let done = trim::trim(&msa, &super::trim_rules(step)?)?;
    let mut note = format!(
        "{} of {} columns, {} of {} sequences kept",
        done.columns.len(),
        msa.columns(),
        done.msa.rows.len(),
        msa.rows.len()
    );
    if !done.removed.is_empty() {
        note += &format!("; taken out: {}", done.removed.join(", "));
    }
    let kept = done.msa.names.into_iter().zip(done.msa.rows).collect();
    Ok((Value::Alignment(kept), note))
}

fn need(side: Option<&Path>, step: &SeqStep) -> Result<std::path::PathBuf, String> {
    side.map(Path::to_path_buf).ok_or_else(|| {
        format!(
            "{} has no file to read (its ref= or reads= setting)",
            step.name()
        )
    })
}

fn text_of(path: &Path) -> String {
    path.to_string_lossy().into_owned()
}

fn qc_report(reads: &[FastqRead], format: &str) -> Result<(Value, String), String> {
    let q = qc::analyze(reads, &qc::Options::default());
    let (ext, text) = match format {
        "text" => ("txt", qc::report::text(&q)),
        "tsv" => ("tsv", qc::report::tsv(&q)),
        "json" => ("json", qc::report::json(&q)),
        _ => ("html", qc::html::page(&q, "Read quality report")),
    };
    let quality = if q.has_quality {
        format!(", mean quality {:.1}", q.mean_quality)
    } else {
        String::new()
    };
    let note = format!("{} reads, {} bases{quality}", q.reads, q.bases);
    Ok((Value::Report(Document::new(ext, text)), note))
}

fn filtlong_step(
    step: &SeqStep,
    reads: &[FastqRead],
    side: Option<&Path>,
) -> Result<(Value, String), String> {
    let o = super::filtlong_options(step)?;
    let reference = side
        .map(|p| KmerSet::from_assembly(Input::Path(text_of(p)).records()?))
        .transpose()?;
    let input = Input::Bytes(to_fastq(reads).into_bytes());
    let mut out = Vec::new();
    let s = filtlong::filter(&input, reference.as_ref(), &o, &mut out, None)?;
    if s.kept == 0 {
        return Err(format!(
            "filtlong kept none of the {} reads: relax its settings",
            s.reads
        ));
    }
    let text =
        String::from_utf8(out).map_err(|e| format!("filtlong wrote what is not text: {e}"))?;
    let kept = parse_fastq(&text)?;
    let note = format!(
        "{} of {} reads, {} of {} bases kept",
        s.kept, s.reads, s.kept_bases, s.bases
    );
    Ok((Value::Reads(kept), note))
}

fn targets(path: &Path) -> Result<Vec<Named>, String> {
    // one file, named whole: a comma in the name does not make it two
    crate::seq::variants::cli::targets_of(load_files(&[text_of(path)])?)
}

fn mapping() -> MapOptions {
    MapOptions {
        cigar: true,
        ..MapOptions::default()
    }
}

fn map_step(reads: &[FastqRead], reference: &Path) -> Result<(Value, String), String> {
    let found: Vec<Read> = reads.iter().cloned().map(from_fastq).collect();
    // this SAM is for steps that look for what changed: a read that goes elsewhere partway has a record for each part
    let o = MapOptions {
        split: true,
        ..mapping()
    };
    let s = map_to_sam(&targets(reference)?, &found, &o)?;
    let mapped = s
        .records
        .iter()
        .filter(|r| r.mapped() && r.flag & (sam::SECONDARY | sam::SUPPLEMENTARY) == 0)
        .count();
    Ok((
        Value::Sam(sam::write(&s)),
        format!("{} reads, {mapped} mapped", reads.len()),
    ))
}

fn variants_step(
    reads: &[FastqRead],
    reference: &Path,
    min_depth: usize,
    min_quality: &str,
) -> Result<(Value, String), String> {
    let found: Vec<Read> = reads.iter().cloned().map(from_fastq).collect();
    let params = Params {
        min_depth,
        min_quality: min_quality
            .parse()
            .map_err(|_| format!("{min_quality} is not a number"))?,
        ..Params::default()
    };
    let (vcf, said) = crate::seq::variants::call_reads(
        &targets(reference)?,
        &found,
        &mapping(),
        &Filter::default(),
        &params,
        "sample",
    )?;
    Ok((Value::Vcf(vcf), said.trim().replace('\n', "; ")))
}

/// The note that says how a verification went.
fn verdict(r: &Report) -> String {
    if r.pass {
        let identity: f64 =
            r.targets.iter().map(|t| t.identity).sum::<f64>() / r.targets.len().max(1) as f64;
        format!(
            "PASS: {} sequences verified, identity {:.3} %",
            r.targets.len(),
            100.0 * identity
        )
    } else {
        let why = r
            .targets
            .iter()
            .find(|t| !t.pass)
            .and_then(|t| t.reasons.first().map(|w| format!("{}: {w}", t.name)));
        format!("FAIL: {}", why.unwrap_or_else(|| "see the report".into()))
    }
}

fn verify_step(
    step: &SeqStep,
    reference: &Path,
    verify: impl FnOnce(&[Named], &verify::Options) -> Result<Report, String>,
) -> Result<(Value, String), String> {
    let (circular, min_depth, min_coverage, max_differences, end_margin, format, on_fail) =
        match step {
            SeqStep::Verify {
                circular,
                min_depth,
                min_coverage,
                max_differences,
                end_margin,
                format,
                on_fail,
                ..
            } => (
                circular,
                *min_depth,
                min_coverage,
                *max_differences,
                *end_margin,
                format,
                on_fail,
            ),
            SeqStep::VerifyAssembly {
                circular,
                min_coverage,
                max_differences,
                end_margin,
                format,
                on_fail,
                ..
            } => (
                circular,
                1,
                min_coverage,
                *max_differences,
                *end_margin,
                format,
                on_fail,
            ),
            _ => return Err("not a verify step".into()),
        };
    let o = verify::Options {
        min_depth,
        min_coverage: min_coverage
            .parse::<f64>()
            .map_err(|_| format!("{min_coverage} is not a number"))?
            / 100.0,
        max_differences,
        circular: circular == "yes",
        end_margin,
        ..verify::Options::default()
    };
    let r = verify(&targets(reference)?, &o)?;
    let note = verdict(&r);
    if on_fail == "stop" && !r.pass {
        return Err(note);
    }
    let (ext, text) = match format.as_str() {
        "tsv" => ("tsv", report::tsv(&r)),
        "json" => ("json", report::json(&r)),
        _ => ("txt", report::text(&r)),
    };
    Ok((Value::Report(Document::new(ext, text)), note))
}

fn gapclose_step(
    step: &SeqStep,
    rows: &[Named],
    long_reads: &Path,
) -> Result<(Value, String), String> {
    let o = super::gapclose_options(step)?;
    let long = load_files(&[text_of(long_reads)])?;
    let closed = gapclose::close_gaps(rows, &long, &o)?;
    Ok((
        Value::Sequences(closed.scaffolds),
        gapclose::cli::tell(&closed.summary).trim().to_string(),
    ))
}
