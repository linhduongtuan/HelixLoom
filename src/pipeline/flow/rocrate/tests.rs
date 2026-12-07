use super::*;
use crate::pipeline::flow::tests::locus;
use crate::pipeline::flow::{available_for, read_folder, run, ItemReport, Value};
use crate::pipeline::tools::Installed;
use crate::update::json;
use std::sync::atomic::{AtomicU32, Ordering};

static NEXT: AtomicU32 = AtomicU32::new(0);

pub(crate) struct Folder(pub(crate) PathBuf);

impl Folder {
    pub(crate) fn new() -> Folder {
        let path = std::env::temp_dir().join(format!(
            "helixloom-rocrate-test-{}-{}",
            std::process::id(),
            NEXT.fetch_add(1, Ordering::Relaxed)
        ));
        std::fs::create_dir_all(&path).expect("a folder");
        Folder(path)
    }

    pub(crate) fn at(&self, name: &str) -> PathBuf {
        self.0.join(name)
    }

    pub(crate) fn write(&self, name: &str, bytes: impl AsRef<[u8]>) {
        let path = self.at(name);
        std::fs::create_dir_all(path.parent().unwrap()).expect("a folder");
        std::fs::write(path, bytes).expect("a file");
    }
}

impl Drop for Folder {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

/// What the command does with `--crate`: run `p` (written to p.txt) on the folder `input` of `f` and package it into `crate`.
pub(crate) fn packaged(f: &Folder, p: &Pipeline, input: &str) -> (Report, Json) {
    f.write("p.txt", p.to_text());
    let mut package = Package::open(&f.at("crate"), &f.at("p.txt")).unwrap();
    package.input(&f.at(input), p.input).unwrap();
    let items = read_folder(&f.at(input), p.input).unwrap();
    let names: Vec<&str> = items.iter().map(|(n, _)| n.as_str()).collect();
    package.sides(p, &names).unwrap();
    let available = available_for(p);
    let report = run(p, items, None, &available).unwrap();
    package.write(p, &report, &available).unwrap();
    let text = std::fs::read_to_string(f.at("crate").join(METADATA)).unwrap();
    (report, json::parse(&text).expect("the metadata is JSON"))
}

fn graph(metadata: &Json) -> &[Json] {
    metadata.get("@graph").and_then(Json::as_array).unwrap()
}

fn entity<'a>(metadata: &'a Json, id: &str) -> &'a Json {
    graph(metadata)
        .iter()
        .find(|e| e.get("@id").and_then(Json::as_str) == Some(id))
        .unwrap_or_else(|| panic!("no entity {id}"))
}

fn said<'a>(entity: &'a Json, key: &str) -> &'a str {
    entity
        .get(key)
        .and_then(Json::as_str)
        .unwrap_or_else(|| panic!("no {key} in {entity:?}"))
}

/// The `@id`s that `key` of `entity` refers to, one or many.
fn refers(entity: &Json, key: &str) -> Vec<String> {
    let value = entity
        .get(key)
        .unwrap_or_else(|| panic!("no {key} in {entity:?}"));
    let all = value
        .as_array()
        .map_or_else(|| vec![value], |a| a.iter().collect());
    all.iter().map(|r| said(r, "@id").to_string()).collect()
}

fn action(metadata: &Json) -> &Json {
    let run = refers(entity(metadata, "./"), "mentions");
    entity(metadata, &run[0])
}

fn decode(id: &str) -> String {
    let bytes = id.as_bytes();
    let (mut out, mut i) = (Vec::new(), 0);
    while i < bytes.len() {
        if bytes[i] == b'%' {
            out.push(u8::from_str_radix(&id[i + 1..i + 3], 16).unwrap());
            i += 3;
        } else {
            out.push(bytes[i]);
            i += 1;
        }
    }
    String::from_utf8(out).unwrap()
}

/// Every file of the package, as paths from its top with `/`.
pub(crate) fn files_in(dir: &Path) -> Vec<String> {
    let mut all = Vec::new();
    let mut folders = vec![dir.to_path_buf()];
    while let Some(folder) = folders.pop() {
        for entry in std::fs::read_dir(&folder).unwrap() {
            let path = entry.unwrap().path();
            if path.is_dir() {
                folders.push(path);
            } else {
                let relative = path.strip_prefix(dir).unwrap();
                all.push(relative.to_string_lossy().replace('\\', "/"));
            }
        }
    }
    all.sort();
    all
}

/// Every file is listed, with the size and the sum of what is there.
fn check_files(f: &Folder, metadata: &Json) {
    let dir = f.at("crate");
    let listed = refers(entity(metadata, "./"), "hasPart");
    let mut there = files_in(&dir);
    there.retain(|name| name != METADATA);
    let mut named: Vec<String> = listed.iter().map(|id| decode(id)).collect();
    named.sort();
    assert_eq!(named, there);
    for id in listed {
        let e = entity(metadata, &id);
        let bytes = std::fs::read(dir.join(decode(&id))).unwrap();
        assert_eq!(said(e, "@type"), "File");
        assert_eq!(said(e, "contentSize"), bytes.len().to_string(), "{id}");
        assert_eq!(said(e, "sha256"), sha256::hex(&bytes), "{id}");
    }
}

pub(crate) fn loci(f: &Folder, n: u64) {
    for k in 1..=n {
        let text = Value::Alignment(locus(k * 17, 150)).to_text();
        f.write(&format!("loci/gene{k}.fasta"), text);
    }
}

#[test]
fn a_package_holds_what_was_run_with_its_sums_as_the_profile_asks() {
    let f = Folder::new();
    loci(&f, 3);
    f.write("loci/notes.md", "not an input");
    let p = Pipeline::loci_to_species();
    let (report, metadata) = packaged(&f, &p, "loci");
    assert_eq!(report.failed(), 0);

    let context = metadata.get("@context").and_then(Json::as_array).unwrap();
    assert_eq!(context[0].as_str(), Some(CONTEXT[0]));
    let descriptor = entity(&metadata, METADATA);
    assert_eq!(said(descriptor, "@type"), "CreativeWork");
    assert_eq!(refers(descriptor, "conformsTo"), [CRATE]);
    assert_eq!(refers(descriptor, "about"), ["./"]);
    let root = entity(&metadata, "./");
    assert_eq!(said(root, "@type"), "Dataset");
    assert_eq!(refers(root, "conformsTo"), [PROCESS]);
    assert_eq!(said(entity(&metadata, PROCESS), "version"), "0.6");
    let published = said(root, "datePublished");
    assert!(
        published.len() == 20 && published.starts_with("20") && published.ends_with('Z'),
        "{published}"
    );
    check_files(&f, &metadata);
    assert_eq!(
        files_in(&f.at("crate")),
        [
            "inputs/gene1.fasta",
            "inputs/gene2.fasta",
            "inputs/gene3.fasta",
            "outputs/gene1.tre",
            "outputs/gene2.tre",
            "outputs/gene3.tre",
            "pipeline/p.txt",
            "result.tre",
            "ro-crate-metadata.json",
            "run.log",
        ]
    );
    for name in ["gene1", "gene2", "gene3"] {
        assert_eq!(
            std::fs::read(f.at(&format!("crate/inputs/{name}.fasta"))).unwrap(),
            std::fs::read(f.at(&format!("loci/{name}.fasta"))).unwrap()
        );
    }
    let species = std::fs::read_to_string(f.at("crate/result.tre")).unwrap();
    assert_eq!(species, report.output.as_ref().unwrap().to_text());
    let log = std::fs::read_to_string(f.at("crate/run.log")).unwrap();
    assert!(log.contains("gene2: tree: ran") && log.contains("all: species: ran"));

    let run = action(&metadata);
    assert_eq!(said(run, "@type"), "CreateAction");
    assert_eq!(refers(run, "instrument"), ["#helixloom"]);
    assert_eq!(
        refers(run, "actionStatus"),
        ["http://schema.org/CompletedActionStatus"]
    );
    assert!(run.get("error").is_none());
    assert_eq!(said(run, "description"), report.summary());
    assert!(said(run, "startTime") <= said(run, "endTime"));
    assert_eq!(
        refers(run, "object"),
        [
            "pipeline/p.txt",
            "inputs/gene1.fasta",
            "inputs/gene2.fasta",
            "inputs/gene3.fasta"
        ]
    );
    assert_eq!(
        refers(run, "result"),
        [
            "outputs/gene1.tre",
            "outputs/gene2.tre",
            "outputs/gene3.tre",
            "result.tre",
            "run.log"
        ]
    );
    let program = entity(&metadata, "#helixloom");
    assert_eq!(said(program, "@type"), "SoftwareApplication");
    assert_eq!(said(program, "softwareVersion"), env!("CARGO_PKG_VERSION"));
    assert!(program.get("softwareRequirements").is_none());
    // no folder of this computer is named in the record
    let text = std::fs::read_to_string(f.at("crate").join(METADATA)).unwrap();
    assert!(
        !text.contains(&f.0.to_string_lossy().into_owned()),
        "{text}"
    );
}

#[test]
fn a_failed_step_is_said_and_names_are_written_as_a_uri_takes_them() {
    let f = Folder::new();
    f.write("g/good one #1.gfa", "S\ta\tACGT\n");
    f.write("g/bad.gfa", "S\ta\n");
    let p = Pipeline::inspect_graphs();
    let (report, metadata) = packaged(&f, &p, "g");
    assert_eq!(report.failed(), 1);
    check_files(&f, &metadata);
    let run = action(&metadata);
    assert_eq!(
        refers(run, "actionStatus"),
        ["http://schema.org/FailedActionStatus"]
    );
    assert!(
        said(run, "error").starts_with("bad: gfa-inspect failed (what went wrong is in run.log)")
    );
    assert!(!said(run, "error").contains("good one"));
    assert_eq!(
        refers(run, "result"),
        ["outputs/good%20one%20%231.tsv", "run.log"]
    );
    let input = entity(&metadata, "inputs/good%20one%20%231.gfa");
    assert_eq!(said(input, "name"), "good one #1.gfa");
    // one step for each input: no answer of the whole run
    assert!(!f.at("crate/result.tsv").exists());
}

#[test]
fn many_failed_steps_are_counted_past_the_first_ten() {
    let f = Folder::new();
    for k in 10..23 {
        f.write(&format!("g/bad{k}.gfa"), "S\ta\n");
    }
    let (_, metadata) = packaged(&f, &Pipeline::inspect_graphs(), "g");
    let why = said(action(&metadata), "error");
    assert!(why.contains("bad19: ") && !why.contains("bad20: "), "{why}");
    assert!(
        why.ends_with("; and 3 more (what went wrong is in run.log)"),
        "{why}"
    );
}

#[test]
fn files_that_steps_read_and_packed_inputs_are_kept_as_they_are() {
    let f = Folder::new();
    let genome = "ACGTTGCAAGGCTTACGGATCCGATTACAGGCATGCAATTGGCCATAGCTAGCTAGGACT";
    let mut packed = Vec::new();
    {
        let mut gz = flate2::write::GzEncoder::new(&mut packed, flate2::Compression::default());
        gz.write_all(format!(">c\n{genome}\n").as_bytes()).unwrap();
        gz.finish().unwrap();
    }
    f.write("asm/a.fasta.gz", &packed);
    f.write("asm/b.fasta", format!(">c\n{genome}\n"));
    f.write("refs/a.fa", format!(">r\n{genome}\n"));
    f.write("refs/b.fa", format!(">r\n{genome}\n"));
    f.write("refs/unused.fa", ">r\nACGT\n");
    let p = Pipeline::parse(&format!(
        "helixloom-pipeline 1\ninput: sequences\nstep verify-assembly ref={}\n",
        f.at("refs").display()
    ))
    .unwrap();
    let (report, metadata) = packaged(&f, &p, "asm");
    assert_eq!(report.failed(), 0, "{:?}", report.lines());
    check_files(&f, &metadata);
    assert_eq!(
        std::fs::read(f.at("crate/inputs/a.fasta.gz")).unwrap(),
        packed
    );
    assert_eq!(
        said(entity(&metadata, "inputs/a.fasta.gz"), "encodingFormat"),
        "application/gzip"
    );
    let side = entity(&metadata, "side/step1/folder/a.fa");
    assert_eq!(
        said(side, "description"),
        "named by step 1 (verify-assembly) to be read besides its input"
    );
    let object = refers(action(&metadata), "object");
    assert!(
        object.contains(&"side/step1/folder/b.fa".to_string()),
        "{object:?}"
    );
    assert!(!f.at("crate/side/step1/folder/unused.fa").exists());
    // a pipeline without a name
    assert_eq!(
        said(entity(&metadata, "./"), "name"),
        "A run of the pipeline: a pipeline without a name"
    );
}

#[test]
fn one_file_named_by_many_inputs_is_kept_once_and_a_missing_one_is_left_to_its_step() {
    let f = Folder::new();
    f.write("asm/a.fasta", ">c\nACGTACGTACGTAC\n");
    f.write("asm/b.fasta", ">c\nACGTACGTACGTAC\n");
    f.write("r.fa", ">r\nACGTACGTACGTAC\n");
    let text = format!(
        "helixloom-pipeline 1\ninput: sequences\nstep verify-assembly ref={}\n",
        f.at("r.fa").display()
    );
    let p = Pipeline::parse(&text).unwrap();
    f.write("p.txt", p.to_text());
    let mut package = Package::open(&f.at("crate"), &f.at("p.txt")).unwrap();
    package.sides(&p, &["a", "b"]).unwrap();
    let kept: Vec<&str> = package.files.iter().map(|k| k.to.as_str()).collect();
    assert_eq!(kept, ["pipeline/p.txt", "side/step1/r.fa"]);
    // a folder with no file for an input: nothing to keep, and the run says why it fails
    std::fs::create_dir(f.at("none")).unwrap();
    let missing = Pipeline::parse(&text.replace("r.fa", "none")).unwrap();
    let mut package = Package::open(&f.at("crate"), &f.at("p.txt")).unwrap();
    package.sides(&missing, &["a"]).unwrap();
    assert_eq!(package.files.len(), 1);
}

#[test]
fn what_changes_while_the_run_is_on_is_a_fault_and_nothing_is_written() {
    let f = Folder::new();
    loci(&f, 2);
    let p = Pipeline::loci_to_species();
    f.write("p.txt", p.to_text());
    let opened = || {
        let mut package = Package::open(&f.at("crate"), &f.at("p.txt")).unwrap();
        package.input(&f.at("loci"), p.input).unwrap();
        package
    };
    let write = |package: Package| {
        package
            .write(&p, &Report::default(), &Available::default())
            .unwrap_err()
    };
    let package = opened();
    f.write("loci/gene2.fasta", ">a\nACGT\n");
    assert!(write(package).contains("gene2.fasta changed while the pipeline ran"));
    let package = opened();
    f.write("loci/gene3.fasta", ">a\nACGT\n");
    assert!(write(package).contains("loci changed while the pipeline ran"));
    let package = opened();
    f.write("p.txt", "other");
    assert!(write(package).contains("p.txt changed while"));
    assert!(!f.at("crate").exists());
}

#[test]
fn a_package_is_never_written_over_what_is_there() {
    let f = Folder::new();
    f.write("p.txt", "x");
    f.write("full/a", "a");
    for taken in ["full", "p.txt"] {
        let why = Package::open(&f.at(taken), &f.at("p.txt"))
            .map(|_| ())
            .unwrap_err();
        assert!(why.contains("is not an empty folder"), "{why}");
    }
    std::fs::create_dir(f.at("empty")).unwrap();
    assert!(Package::open(&f.at("empty"), &f.at("p.txt")).is_ok());
    assert!(Package::open(&f.at("new"), &f.at("none")).is_err());
    put(&f.at("empty"), "d/x", b"first").unwrap();
    let why = put(&f.at("empty"), "d/x", b"second").unwrap_err();
    assert!(why.contains("the package is not whole"), "{why}");
    assert_eq!(std::fs::read(f.at("empty/d/x")).unwrap(), b"first");
}

#[test]
fn the_programs_that_were_called_are_listed_as_what_was_needed() {
    let installed = |version: &str| {
        Some(Installed {
            path: PathBuf::from("/nowhere"),
            version: version.to_string(),
        })
    };
    let available = Available {
        mafft: installed("v7.526 (2024/Apr/26)"),
        iqtree: installed("a version with no number"),
        primer3: None,
    };
    let p = Pipeline::loci_to_species();
    let programs = called(&p, &available);
    assert_eq!(
        programs,
        [
            ("MAFFT", "v7.526".to_string()),
            ("IQ-TREE", "a version with no number".to_string())
        ]
    );
    let record = Record {
        pipeline: &p,
        report: &Report::default(),
        programs,
        started: 0,
        ended: 0,
    };
    let metadata = record.metadata(Vec::new(), Vec::new(), Vec::new());
    assert_eq!(
        refers(entity(&metadata, "#helixloom"), "softwareRequirements"),
        ["#mafft", "#iq-tree"]
    );
    assert_eq!(
        said(entity(&metadata, "#mafft"), "softwareVersion"),
        "v7.526"
    );
    assert_eq!(said(entity(&metadata, "#iq-tree"), "name"), "IQ-TREE");
}

#[test]
fn times_and_names_are_written_as_the_standards_say() {
    assert_eq!(utc(0), "1970-01-01T00:00:00Z");
    assert_eq!(utc(1_700_000_000), "2023-11-14T22:13:20Z");
    assert_eq!(
        uri("outputs/a b%c#d?[e].tre"),
        "outputs/a%20b%25c%23d%3F%5Be%5D.tre"
    );
    assert_eq!(uri("inputs/é_(1).fa"), "inputs/é_(1).fa");
    assert_eq!(uri("a\nb"), "a%0Ab");
    // a control character beyond ASCII is written out, too
    assert_eq!(uri("a\u{85}b"), "a%C2%85b");
}

#[test]
fn json_that_is_written_reads_back() {
    let value = Json::Object(vec![
        ("a \"b\"".into(), text("c\\d\ne\tf\r\u{1}é")),
        (
            "list".into(),
            Json::Array(vec![Json::Number(1.5), Json::Bool(false), Json::Null]),
        ),
        ("none".into(), Json::Array(Vec::new())),
        ("empty".into(), Json::Object(Vec::new())),
    ]);
    let written = value.to_text();
    assert_eq!(json::parse(&written), Ok(value));
    assert!(
        written.contains("\"none\": [],\n  \"empty\": {}\n}\n"),
        "{written}"
    );
    assert_eq!(Json::Number(f64::NAN).to_text(), "null\n");
}

#[test]
fn a_failure_names_no_folder_of_this_computer_but_the_log_says_why() {
    let f = Folder::new();
    f.write("asm/a.fasta", ">c\nACGTACGTACGTAC\n");
    f.write("asm/b.fasta", ">c\nACGTACGTACGTAC\n");
    f.write("refs/a.fa", ">r\nACGTACGTACGTAC\n");
    let p = Pipeline::parse(&format!(
        "helixloom-pipeline 1\ninput: sequences\nstep verify-assembly ref={}\n",
        f.at("refs").display()
    ))
    .unwrap();
    let (report, metadata) = packaged(&f, &p, "asm");
    assert_eq!(report.failed(), 1);
    let folder = f.0.to_string_lossy().into_owned();
    let text = std::fs::read_to_string(f.at("crate").join(METADATA)).unwrap();
    assert!(!text.contains(&folder), "{text}");
    assert_eq!(
        said(action(&metadata), "error"),
        "b: verify-assembly failed (what went wrong is in run.log)"
    );
    let log = std::fs::read_to_string(f.at("crate/run.log")).unwrap();
    assert!(
        log.contains("b: verify-assembly: FAILED: ") && log.contains(&folder),
        "{log}"
    );
}

#[test]
fn names_that_differ_only_in_capital_letters_are_refused_before_anything_is_written() {
    let f = Folder::new();
    f.write("p.txt", "x");
    let p = Pipeline::loci_to_species();
    // inputs of one run (found out before the run, when the names are known)
    let mut package = Package::open(&f.at("crate"), &f.at("p.txt")).unwrap();
    let why = package.sides(&p, &["a", "A"]).unwrap_err();
    assert!(
        why.contains("differ only in their capital letters"),
        "{why}"
    );
    package.sides(&p, &["a", "b"]).unwrap();
    // places of one package (found out again before the first file is written)
    f.write("side/a.fa", ">r\nACGT\n");
    let mut package = Package::open(&f.at("crate"), &f.at("p.txt")).unwrap();
    for name in ["a.fa", "A.fa"] {
        let mut kept = keep(&f.at("side/a.fa"), "side/step1", String::new()).unwrap();
        kept.to = format!("side/step1/{name}");
        package.files.push(kept);
    }
    let why = package
        .write(&p, &Report::default(), &Available::default())
        .unwrap_err();
    assert!(
        why.contains("differ only in their capital letters"),
        "{why}"
    );
    assert!(!f.at("crate").exists());
    assert!(distinct(["a/B", "a/b2"].into_iter()).is_ok());
    assert!(distinct(["run.log", "RUN.LOG"].into_iter()).is_err());
}

#[test]
fn what_is_written_besides_the_package_is_kept_out_of_it() {
    let f = Folder::new();
    let crate_dir = f.at("run");
    let apart = |path: &Path| keep_apart(&crate_dir, &[("--out", Some(path))]);
    assert!(apart(&f.at("run/x.tre")).is_err());
    assert!(apart(&f.at("run")).is_err());
    assert!(apart(&f.at("run/a/b")).unwrap_err().contains("--out"));
    assert!(apart(&f.at("runs/x.tre")).is_ok());
    assert!(apart(&f.at("x.tre")).is_ok());
    assert!(keep_apart(&crate_dir, &[("--out", None), ("--cache", None)]).is_ok());
    // spelled with `..`: the place is what counts
    assert!(apart(&f.at("elsewhere/../run/x.tre")).is_err());
    assert!(apart(&f.at("run/../runs/x.tre")).is_ok());
    let deeper = f.at("run/sub");
    assert!(keep_apart(&deeper, &[("--out", Some(&f.at("run/sub/../other")))]).is_ok());
    assert!(keep_apart(&deeper, &[("--out", Some(&f.at("run/sub/x/../y")))]).is_err());
    // a link to the package, or inside it
    #[cfg(unix)]
    {
        std::fs::create_dir_all(f.at("run/sub")).unwrap();
        std::os::unix::fs::symlink(f.at("run"), f.at("link")).unwrap();
        assert!(apart(&f.at("link/x.tre")).is_err());
        assert!(apart(&f.at("link/../x.tre")).is_ok());
    }
    // spelled as a path from here
    let here = std::env::current_dir().unwrap();
    let inside = here.join("rocrate-test-run/x");
    assert!(keep_apart(Path::new("rocrate-test-run"), &[("--out", Some(&inside))]).is_err());
}

#[test]
fn a_step_done_once_on_everything_that_failed_is_named_as_all() {
    let p = Pipeline::loci_to_species();
    let step = p.steps.last().unwrap().clone();
    let report = Report {
        gathered: vec![StepReport {
            step: step.clone(),
            status: Status::Failed("/a/folder of this computer".into()),
            seconds: 0.0,
            note: String::new(),
        }],
        ..Report::default()
    };
    let record = Record {
        pipeline: &p,
        report: &report,
        programs: Vec::new(),
        started: 0,
        ended: 0,
    };
    let metadata = record.metadata(Vec::new(), Vec::new(), Vec::new());
    assert_eq!(
        said(action(&metadata), "error"),
        format!(
            "all: {} failed (what went wrong is in run.log)",
            step.name()
        )
    );
}

#[test]
fn outputs_of_inputs_that_differ_only_in_capitals_are_found_when_the_package_is_written_too() {
    let f = Folder::new();
    f.write("p.txt", "x");
    let p = Pipeline::loci_to_species();
    let item = |name: &str| ItemReport {
        name: name.into(),
        steps: Vec::new(),
        output: Some(Value::Alignment(locus(3, 40))),
    };
    let report = Report {
        items: vec![item("a"), item("A")],
        ..Report::default()
    };
    // (without the look of `sides` before the run, which the command always has)
    let package = Package::open(&f.at("crate"), &f.at("p.txt")).unwrap();
    let why = package
        .write(&p, &report, &Available::default())
        .unwrap_err();
    assert!(
        why.contains("differ only in their capital letters"),
        "{why}"
    );
    assert!(!f.at("crate").exists());
}

#[test]
fn one_input_and_no_step_done_once_has_no_answer_of_the_whole_run_besides_its_output() {
    let f = Folder::new();
    f.write("g/only.gfa", "S\ta\tACGT\n");
    let (report, metadata) = packaged(&f, &Pipeline::inspect_graphs(), "g");
    // the report holds it as the answer of the run, and the package has it once
    assert!(report.output.is_some());
    check_files(&f, &metadata);
    assert_eq!(
        files_in(&f.at("crate")),
        [
            "inputs/only.gfa",
            "outputs/only.tsv",
            "pipeline/p.txt",
            "ro-crate-metadata.json",
            "run.log"
        ]
    );
}
