use super::*;
use crate::pipeline::flow::{key, read_folder, run, Cache, Document, Pipeline, Status, Step};
use crate::pipeline::Available;
use crate::seq::fastq::{to_fastq, FastqRead};
use crate::seq::minimap::sim::{genome, read, Rng};
use crate::seq::variants::reads::Read;
use crate::seq::variants::sim::{covering, plain, plant};
use std::path::Path;
use std::sync::atomic::{AtomicU32, Ordering};

static NEXT: AtomicU32 = AtomicU32::new(0);

/// A folder of its own for one test, removed when the test ends.
struct Folder(PathBuf);

impl Folder {
    fn new() -> Folder {
        let path = std::env::temp_dir().join(format!(
            "helixloom-seqsteps-{}-{}",
            std::process::id(),
            NEXT.fetch_add(1, Ordering::Relaxed)
        ));
        std::fs::create_dir_all(&path).unwrap();
        Folder(path)
    }

    /// A file of one FASTA record.
    fn fasta(&self, name: &str, seq: &[u8]) -> String {
        let path = self.0.join(name);
        let text = format!(">p1\n{}\n", String::from_utf8_lossy(seq));
        std::fs::write(&path, text).unwrap();
        path.to_string_lossy().into_owned()
    }
}

impl Drop for Folder {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

fn fastq(reads: Vec<Read>) -> Value {
    Value::Reads(
        reads
            .into_iter()
            .map(|r| FastqRead {
                name: r.name,
                seq: r.seq,
                qual: r.qual,
            })
            .collect(),
    )
}

fn count(v: &Value) -> usize {
    let Value::Reads(reads) = v else { panic!() };
    reads.len()
}

fn pipeline(input: &str, steps: &str) -> Pipeline {
    Pipeline::parse(&format!(
        "helixloom-pipeline 1\nname: t\ninput: {input}\n{steps}\n"
    ))
    .unwrap()
}

/// The answer of a run on one input, and the note of its last step.
fn answer(p: &Pipeline, name: &str, input: Value) -> Result<(Value, String), String> {
    let r = run(p, vec![(name.into(), input)], None, &Available::default())?;
    let last = r.items[0].steps.last().unwrap();
    match (&last.status, r.output.clone()) {
        (Status::Failed(why), _) => Err(why.clone()),
        (_, Some(v)) => Ok((v, last.note.clone())),
        _ => Err("no answer".into()),
    }
}

fn report(v: &Value) -> &Document {
    match v {
        Value::Report(d) => d,
        other => panic!("not a report: {}", other.describe()),
    }
}

fn parsed(line: &str) -> Result<Pipeline, String> {
    Pipeline::parse(&format!(
        "helixloom-pipeline 1\nname: t\ninput: reads\n{line}\n"
    ))
}

#[test]
fn every_step_is_written_with_all_its_settings_and_read_back_the_same() {
    for (input, line) in [
        ("reads", "step qc"),
        ("reads", "step filtlong"),
        (
            "reads",
            "step filtlong min-length=1kb max-length=2m min-mean-q=80 min-window-q=50 target-bases=1.5g keep-percent=90 \
             window-size=100 length-weight=2 mean-q-weight=0 window-q-weight=0.5 ref=a.fa trim=yes split=500",
        ),
        ("reads", "step map ref=a.fa"),
        (
            "alignment",
            "step trim-alignment max-gaps=0.5 min-conservation=0.1 min-coverage=0.2 keep-at-least=0.3",
        ),
        ("reads", "step variants ref=a.fa min-depth=3 min-quality=15.5"),
        ("sam", "step severus"),
        (
            "sam",
            "step severus control=n.bam calls=somatic min-support=5 min-sv-size=30 min-reference-flank=100 vaf-thr=0.2",
        ),
        (
            "reads",
            "step verify ref=a.fa circular=yes min-depth=2 min-coverage=95 max-differences=1 end-margin=0 format=json on-fail=stop",
        ),
        (
            "sequences",
            "step verify-assembly ref=a.fa circular=yes min-coverage=99.5 max-differences=2 end-margin=5 format=tsv on-fail=stop",
        ),
        (
            "sequences",
            "step gapclose reads=r.fq tgstype=pb min-idy=0.5 min-match=100 max-candidate=3 min-nread=2 max-nread=9 correct=yes g-check=yes",
        ),
    ] {
        let first = pipeline(input, line);
        let again = Pipeline::parse(&first.to_text()).unwrap();
        assert_eq!(first, again, "{line}");
        // every setting that the line gives is kept as it was given
        let written = first.to_text();
        for word in line.split_whitespace().skip(2) {
            assert!(written.contains(word), "{word} is not in {written}");
        }
    }
}

#[test]
fn a_setting_that_does_not_fit_is_refused_by_name() {
    for (line, needle) in [
        ("step map", "map needs ref="),
        ("step severus calls=somatic", "needs control="),
        ("step severus control=n calls=best", "calls is all, somatic"),
        (
            "step severus min-support=0",
            "min-support must be at least 1",
        ),
        ("step severus vaf-thr=2", "vaf-thr is a share"),
        (
            "step severus min-sv-size=-1",
            "min-sv-size must be a number",
        ),
        ("step severus ref=a.fa", "no setting called ref"),
        ("step trim-alignment", "needs a rule"),
        ("step trim-alignment keep-at-least=0.5", "needs a rule"),
        (
            "step trim-alignment max-gaps=2",
            "max-gaps is a share from 0 to 1",
        ),
        (
            "step trim-alignment min-coverage=-1",
            "min-coverage is a share",
        ),
        ("step variants", "variants needs ref="),
        ("step verify", "verify needs ref="),
        ("step verify-assembly", "verify-assembly needs ref="),
        ("step gapclose", "gapclose needs reads="),
        ("step filtlong trim=yes", "need ref="),
        ("step filtlong split=100", "need ref="),
        ("step qc format=pdf", "format is html, text, tsv, json"),
        ("step qc ref=a.fa", "no setting called ref"),
        ("step filtlong min-length=long", "min-length"),
        ("step filtlong min-mean-q=101", "min-mean-q"),
        ("step filtlong keep-percent=0", "keep-percent"),
        ("step filtlong window-size=0", "window-size"),
        ("step filtlong length-weight=none", "length-weight"),
        ("step filtlong mean-q-weight=-1", "mean-q-weight"),
        ("step variants ref=a.fa min-depth=0", "min-depth"),
        ("step variants ref=a.fa min-quality=none", "min-quality"),
        ("step verify ref=a.fa min-coverage=0", "min-coverage"),
        ("step verify ref=a.fa min-coverage=101", "min-coverage"),
        ("step verify ref=a.fa circular=maybe", "circular"),
        ("step verify ref=a.fa format=html", "format"),
        ("step verify ref=a.fa on-fail=cry", "on-fail"),
        (
            "step verify-assembly ref=a.fa min-depth=2",
            "no setting called min-depth",
        ),
        ("step gapclose reads=r tgstype=hifi", "tgstype"),
        ("step gapclose reads=r min-idy=2", "min-idy"),
        ("step gapclose reads=r min-match=1.5", "min-match"),
        ("step gapclose reads=r max-nread=all", "max-nread"),
        ("step gapclose reads=r max-nread=-2", "max-nread is -1"),
        // what the command behind a step refuses, named as the setting is
        ("step gapclose reads=r min-match=1e3", "min-match"),
        (
            "step gapclose reads=r max-candidate=0",
            "gapclose: max-candidate",
        ),
        ("step gapclose reads=r min-nread=0", "gapclose: min-nread"),
        (
            "step gapclose reads=r min-nread=5 max-nread=2",
            "max-nread is less than min-nread",
        ),
        ("step filtlong target-bases=0", "filtlong: target-bases"),
        ("step filtlong ref=a.fa split=0", "filtlong: split"),
        (
            "step filtlong min-length=2kb max-length=1kb",
            "max-length is less than min-length",
        ),
        (
            "step filtlong length-weight=0 mean-q-weight=0",
            "length-weight and mean-q-weight",
        ),
    ] {
        let why = parsed(line).err().unwrap_or_default();
        assert!(why.contains(needle), "{line}: {why}");
    }
    let why = parsed("step nothing").err().unwrap();
    for name in [
        "qc",
        "filtlong",
        "map",
        "variants",
        "verify",
        "verify-assembly",
        "gapclose",
        "trim-alignment",
        "severus",
    ] {
        assert!(why.contains(name), "{why}");
    }
}

#[test]
fn what_each_step_takes_and_gives_is_checked_when_the_pipeline_is_read() {
    let p = pipeline("reads", "step filtlong\nstep qc");
    assert_eq!(p.check().unwrap(), Kind::Report);
    assert_eq!(
        pipeline("reads", "step map ref=a.fa").check().unwrap(),
        Kind::Sam
    );
    assert_eq!(
        pipeline("reads", "step variants ref=a.fa").check().unwrap(),
        Kind::Vcf
    );
    assert_eq!(
        pipeline(
            "sequences",
            "step gapclose reads=r\nstep verify-assembly ref=a.fa"
        )
        .check()
        .unwrap(),
        Kind::Report
    );
    let why = parsed("step qc\nstep qc").err().unwrap();
    assert!(why.contains("takes reads, but report"), "{why}");
}

#[test]
fn a_report_that_was_kept_gets_the_same_ending_again() {
    for (ext, text) in [
        ("html", "<!doctype html>\n<html></html>\n"),
        ("json", "{\"reads\":1}\n"),
        ("tsv", "metric\tvalue\nreads\t1\n"),
        ("tsv", "target\tlength\np\t1\n"),
        ("txt", "Sequence verification: PASS\n"),
    ] {
        let v = Value::from_text(Kind::Report, text).unwrap();
        assert_eq!(report(&v).ext, ext, "{text}");
        assert_eq!(v.to_text(), text);
        assert_eq!(v.describe(), format!("a {ext} report"));
    }
    let sam = Value::from_text(Kind::Sam, "@HD\tVN:1.6\nr\t0\nq\t4\n").unwrap();
    assert_eq!(sam.describe(), "2 alignment records");
    let vcf = Value::from_text(Kind::Vcf, "##x\n#CHROM\np\t1\n").unwrap();
    assert_eq!(vcf.describe(), "1 variants");
}

#[test]
fn qc_writes_a_page_or_the_form_that_is_asked_for() {
    let reads = fastq(covering(&genome(2000, 3), 20, 300, 0.01, 30, 4));
    let count = count(&reads);
    let (v, note) = answer(&pipeline("reads", "step qc"), "a", reads.clone()).unwrap();
    assert_eq!(report(&v).ext, "html");
    assert!(report(&v).text.starts_with("<!doctype html"));
    assert!(note.starts_with(&format!("{count} reads, ")), "{note}");
    assert!(note.contains("mean quality 30.0"), "{note}");
    for (format, ext) in [("text", "txt"), ("tsv", "tsv"), ("json", "json")] {
        let p = pipeline("reads", &format!("step qc format={format}"));
        let (v, _) = answer(&p, "a", reads.clone()).unwrap();
        assert_eq!(report(&v).ext, ext);
        // what is kept in a cache is read back with the same ending
        let again = Value::from_text(Kind::Report, &v.to_text()).unwrap();
        assert_eq!(again, v, "{format}");
    }
}

#[test]
fn filtlong_keeps_the_reads_that_pass_its_settings() {
    let g = genome(5000, 5);
    let mut r = Rng::new(6);
    let reads: Vec<Read> = [200usize, 1500, 3000]
        .iter()
        .enumerate()
        .map(|(k, &len)| Read {
            name: format!("r{k}"),
            seq: read(&g, 0, len, false, 0.0, &mut r),
            qual: vec![30; len],
        })
        .collect();
    let p = pipeline("reads", "step filtlong min-length=1kb");
    let (v, note) = answer(&p, "a", fastq(reads.clone())).unwrap();
    let Value::Reads(kept) = v else { panic!() };
    assert_eq!(
        kept.iter().map(|r| r.name.as_str()).collect::<Vec<_>>(),
        ["r1", "r2"]
    );
    assert_eq!(note, "2 of 3 reads, 4500 of 4700 bases kept");
    // nothing for the next step to work on: the step fails rather than hand on an empty file
    let p = pipeline("reads", "step filtlong min-length=10kb\nstep qc");
    let why = answer(&p, "a", fastq(reads)).unwrap_err();
    assert!(why.contains("kept none of the 3 reads"), "{why}");
}

#[test]
fn a_comma_in_the_name_of_the_reference_does_not_make_it_two_files() {
    let dir = Folder::new();
    let g = genome(3000, 7);
    let path = dir.fasta("a,b.fa", &g);
    let p = pipeline("reads", &format!("step map ref={path}"));
    let one = Read {
        name: "r".into(),
        seq: g[200..1800].to_vec(),
        qual: vec![30; 1600],
    };
    let (v, note) = answer(&p, "a", fastq(vec![one])).unwrap();
    let Value::Sam(text) = v else { panic!() };
    assert!(text.contains("SN:p1"), "{text}");
    assert_eq!(note, "1 reads, 1 mapped");
}

#[test]
fn the_note_of_a_step_on_reads_is_not_read_as_the_name_of_a_program() {
    let p = pipeline("reads", "step qc");
    let one = Read {
        name: "r".into(),
        seq: genome(500, 8),
        qual: vec![30; 500],
    };
    let r = run(
        &p,
        vec![("a".into(), fastq(vec![one]))],
        None,
        &Available::default(),
    )
    .unwrap();
    let step = &r.items[0].steps[0];
    assert!(!step.note.is_empty());
    assert_eq!(step.program(), None);
}

#[test]
fn map_and_variants_use_the_reference_of_the_setting() {
    let dir = Folder::new();
    let reference = genome(3000, 7);
    let at = plain(&reference, 1500);
    let sample = plant(&reference, &[at], &[], &[]);
    let path = dir.fasta("ref.fa", &reference);
    let reads = fastq(covering(&sample, 60, 600, 0.0, 30, 8));
    let n = count(&reads);
    let p = pipeline("reads", &format!("step map ref={path}"));
    let (v, note) = answer(&p, "a", reads.clone()).unwrap();
    let Value::Sam(sam) = &v else { panic!() };
    assert!(sam.contains("@SQ\tSN:p1\tLN:3000"), "{}", &sam[..200]);
    assert_eq!(note, format!("{n} reads, {n} mapped"));
    // no position has a hundred reads, so there is nothing to call when a hundred are asked
    let p = pipeline("reads", &format!("step variants ref={path} min-depth=100"));
    let (Value::Vcf(none), _) = answer(&p, "a", reads.clone()).unwrap() else {
        panic!()
    };
    assert!(none.lines().all(|l| l.starts_with('#')), "{none}");
    let p = pipeline("reads", &format!("step variants ref={path}"));
    let (v, _) = answer(&p, "a", reads).unwrap();
    let Value::Vcf(vcf) = &v else { panic!() };
    let rows: Vec<&str> = vcf.lines().filter(|l| !l.starts_with('#')).collect();
    assert_eq!(rows.len(), 1, "{vcf}");
    assert!(rows[0].starts_with(&format!("p1\t{}\t", at + 1)), "{vcf}");
}

#[test]
fn the_map_step_writes_a_record_for_each_part_of_a_read_that_goes_elsewhere() {
    let dir = Folder::new();
    let g = genome(20_000, 41);
    let path = dir.fasta("ref.fa", &g);
    let turned = crate::seq::dna::revcom(&g[4000..8000]);
    let seq = [&g[2000..4000], &turned, &g[8000..9500]].concat();
    let one = Read {
        name: "x".into(),
        qual: vec![30; seq.len()],
        seq,
    };
    let p = pipeline("reads", &format!("step map ref={path}"));
    let (v, _) = answer(&p, "a", fastq(vec![one])).unwrap();
    let Value::Sam(sam) = v else { panic!() };
    let parts = sam
        .lines()
        .filter_map(|l| l.split('\t').nth(1)?.parse::<u16>().ok())
        .filter(|flag| flag & 2048 != 0)
        .count();
    assert_eq!(parts, 2, "{} lines", sam.lines().count());
}

#[test]
fn verify_says_pass_or_fail_and_stops_the_pipeline_only_when_told_to() {
    let dir = Folder::new();
    let expected = genome(2500, 9);
    let path = dir.fasta("expected.fa", &expected);
    let good = fastq(covering(&expected, 60, 600, 0.01, 30, 10));
    let at = plain(&expected, 1200);
    let bad = fastq(covering(
        &plant(&expected, &[at], &[], &[]),
        60,
        600,
        0.01,
        30,
        11,
    ));
    let p = pipeline("reads", &format!("step verify ref={path}"));
    let (v, note) = answer(&p, "a", good.clone()).unwrap();
    assert!(note.starts_with("PASS: 1 sequences verified"), "{note}");
    assert_eq!(report(&v).ext, "txt");
    let (v, note) = answer(&p, "a", bad.clone()).unwrap();
    assert!(note.starts_with("FAIL: p1: "), "{note}");
    assert!(report(&v).text.contains("FAIL"));
    // one difference is allowed
    let p = pipeline(
        "reads",
        &format!("step verify ref={path} max-differences=1"),
    );
    assert!(answer(&p, "a", bad.clone()).unwrap().1.starts_with("PASS"));
    let p = pipeline(
        "reads",
        &format!("step verify ref={path} on-fail=stop format=tsv"),
    );
    let why = answer(&p, "a", bad).err().unwrap();
    assert!(why.starts_with("FAIL: p1: "), "{why}");
    let (v, _) = answer(&p, "a", good).unwrap();
    assert_eq!(report(&v).ext, "tsv");
}

#[test]
fn an_assembly_is_verified_as_a_sequence_that_starts_anywhere() {
    let dir = Folder::new();
    let expected = genome(2000, 12);
    let path = dir.fasta("expected.fa", &expected);
    let mut turned = expected[700..].to_vec();
    turned.extend_from_slice(&expected[..700]);
    let input = Value::Sequences(vec![("contig".into(), turned.clone())]);
    let p = pipeline(
        "sequences",
        &format!("step verify-assembly ref={path} circular=yes"),
    );
    let (_, note) = answer(&p, "a", input).unwrap();
    assert!(note.starts_with("PASS"), "{note}");
    turned[300] = if turned[300] == b'A' { b'C' } else { b'A' };
    let input = Value::Sequences(vec![("contig".into(), turned)]);
    let (_, note) = answer(&p, "a", input).unwrap();
    assert!(note.starts_with("FAIL"), "{note}");
}

#[test]
fn gapclose_fills_a_gap_with_the_long_reads_of_the_setting() {
    let dir = Folder::new();
    let g = genome(12000, 13);
    let mut r = Rng::new(14);
    let long: Vec<FastqRead> = (0..6)
        .map(|k| {
            let seq = read(&g, 1000 + k * 50, 9000, k % 2 == 1, 0.0, &mut r);
            FastqRead {
                name: format!("l{k}"),
                qual: vec![30; seq.len()],
                seq,
            }
        })
        .collect();
    let reads = dir.0.join("long.fq");
    std::fs::write(&reads, to_fastq(&long)).unwrap();
    let mut scaffold = g.clone();
    scaffold[5000..5600].fill(b'N');
    let input = Value::Sequences(vec![("s1".into(), scaffold)]);
    let p = pipeline(
        "sequences",
        &format!("step gapclose reads={}", reads.display()),
    );
    let (v, note) = answer(&p, "a", input).unwrap();
    let Value::Sequences(rows) = v else { panic!() };
    assert!(note.contains("1 closed"), "{note}");
    assert!(rows[0].1 == g, "the gap is not filled with what was there");
}

#[test]
fn a_folder_gives_each_input_the_file_of_its_own_name() {
    let dir = Folder::new();
    let (inputs, refs) = (dir.0.join("in"), dir.0.join("refs"));
    std::fs::create_dir_all(&inputs).unwrap();
    std::fs::create_dir_all(&refs).unwrap();
    for (name, seed) in [("one", 20), ("two", 30)] {
        let g = genome(1500, seed);
        std::fs::write(
            refs.join(format!("{name}.fa")),
            format!(">{name}\n{}\n", String::from_utf8_lossy(&g)),
        )
        .unwrap();
        let Value::Reads(reads) = fastq(covering(&g, 30, 500, 0.0, 30, seed + 1)) else {
            panic!()
        };
        std::fs::write(inputs.join(format!("{name}.fastq")), to_fastq(&reads)).unwrap();
    }
    let p = pipeline("reads", &format!("step verify ref={}", refs.display()));
    let items = read_folder(&inputs, Kind::Reads).unwrap();
    let r = run(&p, items, None, &Available::default()).unwrap();
    let notes: Vec<&str> = r.items.iter().map(|i| i.steps[0].note.as_str()).collect();
    assert!(notes.iter().all(|n| n.starts_with("PASS")), "{notes:?}");
    // an input that has no file of its name says so
    let items = vec![(
        "three".to_string(),
        fastq(covering(&genome(900, 1), 5, 300, 0.0, 30, 2)),
    )];
    let r = run(&p, items, None, &Available::default()).unwrap();
    let Status::Failed(why) = &r.items[0].steps[0].status else {
        panic!("{:?}", r.items[0].steps[0].status)
    };
    assert!(why.contains("no file called three"), "{why}");
}

#[test]
fn an_answer_is_kept_until_the_reference_file_changes() {
    let dir = Folder::new();
    let expected = genome(1500, 40);
    let path = dir.fasta("expected.fa", &expected);
    let reads = fastq(covering(&expected, 30, 500, 0.0, 30, 41));
    let p = pipeline("reads", &format!("step verify ref={path} format=json"));
    let cache = Cache::open(&dir.0.join("cache")).unwrap();
    let go = |reads: &Value| {
        run(
            &p,
            vec![("a".into(), reads.clone())],
            Some(&cache),
            &Available::default(),
        )
        .unwrap()
    };
    let first = go(&reads);
    assert_eq!((first.ran(), first.cached()), (1, 0));
    let second = go(&reads);
    assert_eq!((second.ran(), second.cached()), (0, 1));
    assert_eq!(second.output, first.output);
    assert_eq!(report(second.output.as_ref().unwrap()).ext, "json");
    dir.fasta("expected.fa", &genome(1500, 99));
    let third = go(&reads);
    assert_eq!((third.ran(), third.cached()), (1, 0));
    assert!(third.items[0].steps[0].note.starts_with("FAIL"));
    // the settings are part of the key
    let Step::Seq(step) = &p.steps[0] else {
        panic!()
    };
    let before = key(&p.steps[0], &step.context("a"), &reads);
    let other = pipeline("reads", &format!("step verify ref={path}"));
    assert_ne!(before, key(&other.steps[0], &step.context("a"), &reads));
    assert!(Path::new(&path).is_file());
}

fn step(name: &str, settings: &[(&str, &str)]) -> SeqStep {
    let params: Vec<(String, String)> = settings
        .iter()
        .map(|&(k, v)| (k.into(), v.into()))
        .collect();
    SeqStep::parse(name, &params).unwrap().unwrap()
}

#[test]
fn every_setting_of_filtlong_and_of_gapclose_reaches_the_command_behind_the_step() {
    let s = step(
        "filtlong",
        &[
            ("min-length", "1kb"),
            ("max-length", "2kb"),
            ("min-mean-q", "80"),
            ("min-window-q", "70"),
            ("target-bases", "5kb"),
            ("keep-percent", "90"),
            ("window-size", "100"),
            ("length-weight", "2"),
            ("mean-q-weight", "3"),
            ("window-q-weight", "4"),
            ("ref", "a.fa"),
            ("trim", "yes"),
            ("split", "500"),
        ],
    );
    assert_eq!(
        filtlong_options(&s).unwrap(),
        filtlong::Options {
            target_bases: Some(5000),
            keep_percent: Some(90.0),
            min_length: Some(1000),
            max_length: Some(2000),
            min_mean_q: Some(80.0),
            min_window_q: Some(70.0),
            weights: filtlong::score::Weights {
                length: 2.0,
                mean_q: 3.0,
                window_q: 4.0,
            },
            window_size: 100,
            trim: true,
            split: Some(500),
        }
    );
    let s = step(
        "gapclose",
        &[
            ("reads", "r.fq"),
            ("tgstype", "pb"),
            ("min-idy", "0.5"),
            ("min-match", "250"),
            ("max-candidate", "7"),
            ("min-nread", "2"),
            ("max-nread", "9"),
            ("correct", "yes"),
            ("g-check", "yes"),
        ],
    );
    assert_eq!(
        gapclose_options(&s).unwrap(),
        gapclose::Options {
            min_idy: 0.5,
            min_match: 250,
            max_candidate: 7,
            min_nread: 2,
            max_nread: Some(9),
            correct: true,
            g_check: true,
            ..gapclose::Options::for_type(ReadType::Pb)
        }
    );
}

#[test]
fn the_least_coverage_of_a_verify_step_is_a_percentage() {
    let dir = Folder::new();
    let expected = genome(2500, 15);
    let path = dir.fasta("expected.fa", &expected);
    // reads of the first half only
    let half = fastq(covering(&expected[..1300], 40, 500, 0.0, 30, 16));
    let said = |share: &str| {
        let p = pipeline(
            "reads",
            &format!("step verify ref={path} min-coverage={share}"),
        );
        answer(&p, "a", half.clone()).unwrap().1
    };
    assert!(said("30").starts_with("PASS"), "{}", said("30"));
    assert!(said("99").starts_with("FAIL"), "{}", said("99"));
}

#[test]
fn trim_alignment_drops_gappy_columns_and_the_sequences_that_cover_too_little() {
    let p = pipeline(
        "alignment",
        "step trim-alignment max-gaps=0.5 min-coverage=0.5",
    );
    let rows = |all: &[(&str, &str)]| {
        let rows = all
            .iter()
            .map(|(n, s)| (n.to_string(), s.as_bytes().to_vec()));
        Value::Alignment(rows.collect())
    };
    let given = rows(&[
        ("a", "ACGT-A"),
        ("b", "ACGT-A"),
        ("c", "ACGTCA"),
        ("d", "A-----"),
    ]);
    let (kept, note) = answer(&p, "gene", given).unwrap();
    // the fifth column has a gap in three of four; then d has a residue in one of the five columns left
    assert_eq!(
        kept,
        rows(&[("a", "ACGTA"), ("b", "ACGTA"), ("c", "ACGTA")])
    );
    assert_eq!(note, "5 of 6 columns, 3 of 4 sequences kept; taken out: d");
}

/// SAM of four reads of the reference and, when `deleted`, four that skip 3000 bases of it in their CIGAR.
fn alignments(deleted: bool) -> String {
    let mut out = String::from("@SQ\tSN:c1\tLN:100000\n");
    for i in 0..4 {
        out += &format!("ref{i}\t0\tc1\t24001\t60\t15000M\t*\t0\t0\t*\t*\tNM:i:0\n");
        if deleted {
            out +=
                &format!("var{i}\t0\tc1\t25001\t60\t5000M3000D5000M\t*\t0\t0\t*\t*\tNM:i:3000\n");
        }
    }
    out
}

#[test]
fn severus_calls_the_variants_of_a_sam_and_keeps_those_that_the_control_lacks() {
    let dir = Folder::new();
    let normal = |name: &str, deleted| {
        let path = dir.0.join(name);
        std::fs::write(&path, alignments(deleted)).unwrap();
        path.to_string_lossy().into_owned()
    };
    let (without, with) = (normal("without.sam", false), normal("with.sam", true));
    let run_with = |settings: &str| {
        let p = pipeline("sam", &format!("step severus {settings}"));
        answer(&p, "a", Value::Sam(alignments(true))).unwrap()
    };
    let records = |v: &Value| -> Vec<String> {
        let Value::Vcf(text) = v else { panic!() };
        let data = text.lines().filter(|l| !l.starts_with("##"));
        data.map(str::to_string).collect()
    };
    let (alone, note) = run_with("");
    assert!(records(&alone)[0].ends_with("\tFORMAT\tsample"), "{note}");
    assert!(records(&alone)[1].contains("SVTYPE=DEL;SVLEN=3000;END=33000"));
    assert!(note.contains("1 calls: 1 DEL"), "{note}");

    let (both, _) = run_with(&format!("control={without}"));
    assert!(records(&both)[0].ends_with("\tsample\tcontrol"));
    assert_eq!(records(&both).len(), 2);

    // the control has the deletion too: it is a call of the pair, and not a somatic one
    let (all, _) = run_with(&format!("control={with}"));
    assert_eq!(records(&all).len(), 2);
    let (somatic, note) = run_with(&format!("control={with} calls=somatic"));
    assert_eq!(records(&somatic).len(), 1, "{note}");
    assert!(records(&somatic)[0].ends_with("\tFORMAT\tsample"));

    // the settings reach the caller: more reads are asked for than there are
    let (none, _) = run_with("min-support=5");
    assert_eq!(records(&none).len(), 1);
}
