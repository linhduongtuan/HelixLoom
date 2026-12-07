use super::*;
use crate::pipeline::flow::rocrate::tests::{files_in, loci, packaged, Folder};
use crate::pipeline::flow::rocrate::uri;
use crate::pipeline::flow::{ItemReport, Report, Value};

const GENOME: &str = "ACGTTGCAAGGCTTACGGATCCGATTACAGGCATGCAATTGGCCATAGCTAGCTAGGACT";

/// A package of the species-tree pipeline on two loci, in `crate` of `f`.
fn species(f: &Folder) {
    loci(f, 2);
    packaged(f, &Pipeline::loci_to_species(), "loci");
}

fn metadata_of(f: &Folder) -> PathBuf {
    f.at("crate").join(METADATA)
}

fn field<'a>(entity: &'a mut Json, key: &str) -> &'a mut Json {
    let Json::Object(fields) = entity else {
        panic!("not an object")
    };
    if !fields.iter().any(|(k, _)| k == key) {
        fields.push((key.to_string(), Json::Null));
    }
    fields
        .iter_mut()
        .find(|(k, _)| k == key)
        .map(|(_, v)| v)
        .unwrap()
}

/// Change the entities of the metadata of the package in `crate` of `f`.
fn edit(f: &Folder, change: impl FnOnce(&mut Vec<Json>)) {
    let path = metadata_of(f);
    let mut metadata = json::parse(&std::fs::read_to_string(&path).unwrap()).unwrap();
    let Json::Array(entities) = field(&mut metadata, "@graph") else {
        panic!("no @graph")
    };
    change(entities);
    std::fs::write(path, metadata.to_text()).unwrap();
}

fn entity<'a>(entities: &'a mut [Json], id: &str) -> &'a mut Json {
    entities
        .iter_mut()
        .find(|e| e.get("@id").and_then(Json::as_str) == Some(id))
        .unwrap_or_else(|| panic!("no entity {id}"))
}

fn reference(id: &str) -> Json {
    Json::Object(vec![("@id".into(), Json::String(id.into()))])
}

/// Say that the root holds `id` too (and drop `without`, when given).
fn list(entities: &mut [Json], id: Option<&str>, without: Option<&str>) {
    let Json::Array(parts) = field(entity(entities, "./"), "hasPart") else {
        panic!("no hasPart")
    };
    parts.retain(|p| Some(p.get("@id").and_then(Json::as_str).unwrap_or("")) != without);
    parts.extend(id.map(reference));
}

/// A file described as the package describes the files it holds.
fn file_entity(id: &str, bytes: &[u8]) -> Json {
    Json::Object(vec![
        ("@id".into(), Json::String(id.into())),
        ("@type".into(), Json::String("File".into())),
        ("contentSize".into(), Json::String(bytes.len().to_string())),
        ("sha256".into(), Json::String(sha256::hex(bytes))),
    ])
}

fn fails(f: &Folder) -> String {
    reproduce(&f.at("crate"), None).unwrap_err()
}

#[test]
fn a_package_is_run_again_and_every_output_is_the_same() {
    let f = Folder::new();
    species(&f);
    let before = files_in(&f.at("crate"));
    let (text, same) = reproduce(&f.at("crate"), None).unwrap();
    assert!(same, "{text}");
    assert!(
        text.contains("Reproduced: all 3 outputs are the same as the package's (SHA-256)."),
        "{text}"
    );
    // the same programs and the same version: nothing to note
    assert!(!text.contains("Note:"), "{text}");
    // every file but the metadata, which sums the others
    let held = before.len() - 1;
    assert!(
        text.contains(&format!("; {held} files, each as it was written")),
        "{text}"
    );
    // nothing of the package was touched
    assert_eq!(files_in(&f.at("crate")), before);
    // what this run made can be kept, to look at
    let (text, same) = reproduce(&f.at("crate"), Some(&f.at("again"))).unwrap();
    assert!(
        same && text.contains("Wrote the 3 outputs of this run to "),
        "{text}"
    );
    assert_eq!(
        std::fs::read(f.at("again/result.tre")).unwrap(),
        std::fs::read(f.at("crate/result.tre")).unwrap()
    );
    assert!(f.at("again/outputs/gene1.tre").is_file());
}

#[test]
fn the_files_a_step_reads_come_from_the_package_and_never_from_this_computer() {
    let f = Folder::new();
    f.write("asm/a.fasta", format!(">c\n{GENOME}\n"));
    f.write("asm/b.fasta", format!(">c\n{GENOME}\n"));
    for name in ["a", "b"] {
        f.write(&format!("refs/{name}.fa"), format!(">r\n{GENOME}\n"));
    }
    f.write("one.fa", format!(">r\n{GENOME}\n"));
    for (setting, gone) in [("refs", "refs"), ("one.fa", "one.fa")] {
        let p = Pipeline::parse(&format!(
            "helixloom-pipeline 1\ninput: sequences\nstep verify-assembly ref={}\n",
            f.at(setting).display()
        ))
        .unwrap();
        let (report, _) = packaged(&f, &p, "asm");
        assert_eq!(report.failed(), 0, "{:?}", report.lines());
        // what the pipeline file names is not there any more: only the package has it
        let hidden = f.at(&format!("{gone}.away"));
        std::fs::rename(f.at(gone), &hidden).unwrap();
        let (text, same) = reproduce(&f.at("crate"), None).unwrap();
        assert!(same, "{setting}: {text}");
        std::fs::rename(&hidden, f.at(gone)).unwrap();
        std::fs::remove_dir_all(f.at("crate")).unwrap();
    }
}

#[test]
fn a_step_that_failed_for_want_of_its_file_fails_again_in_the_same_way() {
    let f = Folder::new();
    f.write("asm/a.fasta", format!(">c\n{GENOME}\n"));
    f.write("asm/b.fasta", format!(">c\n{GENOME}\n"));
    // a folder with a file for one of the two inputs: the other input's step fails, and must not be given that one file
    f.write("refs/a.fa", format!(">r\n{GENOME}\n"));
    let p = Pipeline::parse(&format!(
        "helixloom-pipeline 1\ninput: sequences\nstep verify-assembly ref={}\n",
        f.at("refs").display()
    ))
    .unwrap();
    let (report, _) = packaged(&f, &p, "asm");
    assert_eq!(report.failed(), 1);
    let (text, same) = reproduce(&f.at("crate"), None).unwrap();
    assert!(same, "{text}");
    assert!(text.contains("1 failed"), "{text}");
}

#[test]
fn a_run_with_failed_steps_is_reproduced_with_them() {
    let f = Folder::new();
    f.write("g/good.gfa", "S\ta\tACGT\n");
    f.write("g/bad.gfa", "S\ta\n");
    packaged(&f, &Pipeline::inspect_graphs(), "g");
    let (text, same) = reproduce(&f.at("crate"), None).unwrap();
    assert!(same && text.contains("Reproduced: all 1 outputs"), "{text}");
    // a package that says the run did not fail, of a run that does
    edit(&f, |entities| {
        let id = refers(entity(entities, "./"), "mentions")[0].to_string();
        *field(entity(entities, &id), "actionStatus") =
            reference("http://schema.org/CompletedActionStatus");
    });
    let (text, same) = reproduce(&f.at("crate"), None).unwrap();
    assert!(!same, "{text}");
    assert!(
        text.contains("the package says the run did not fail, and this run failed."),
        "{text}"
    );
}

#[test]
fn a_file_that_is_not_as_it_was_written_is_found_before_anything_runs() {
    for (place, what) in [
        ("crate/outputs/gene1.tre", "outputs/gene1.tre"),
        ("crate/inputs/gene2.fasta", "inputs/gene2.fasta"),
        ("crate/pipeline/p.txt", "pipeline/p.txt"),
        ("crate/run.log", "run.log"),
    ] {
        let f = Folder::new();
        species(&f);
        let mut bytes = std::fs::read(f.at(place)).unwrap();
        bytes.push(b' ');
        std::fs::write(f.at(place), bytes).unwrap();
        let why = fails(&f);
        assert!(
            why.contains(&format!("{what} is not as it was written")),
            "{why}"
        );
        assert!(why.contains("is not the package that was written"), "{why}");
    }
}

#[test]
fn a_file_of_the_same_size_with_other_bytes_is_found() {
    let f = Folder::new();
    species(&f);
    let place = f.at("crate/outputs/gene1.tre");
    let mut bytes = std::fs::read(&place).unwrap();
    bytes[0] = if bytes[0] == b'[' { b'(' } else { b'[' };
    std::fs::write(&place, bytes).unwrap();
    let why = fails(&f);
    assert!(
        why.contains("outputs/gene1.tre is not as it was written"),
        "{why}"
    );
}

#[test]
fn a_package_that_lists_no_file_is_said_so() {
    let f = Folder::new();
    species(&f);
    for entry in std::fs::read_dir(f.at("crate")).unwrap() {
        let path = entry.unwrap().path();
        if path.file_name().unwrap() != METADATA {
            if path.is_dir() {
                std::fs::remove_dir_all(&path).unwrap();
            } else {
                std::fs::remove_file(&path).unwrap();
            }
        }
    }
    edit(&f, |entities| {
        *field(entity(entities, "./"), "hasPart") = Json::Array(Vec::new());
    });
    assert!(fails(&f).contains("the package lists no file."));
}

#[test]
fn a_run_on_one_file_that_no_step_takes_for_a_folder_of_its_kind_is_run_again_on_it() {
    let f = Folder::new();
    f.write("g/good.gfa", "S\ta\tACGT\n");
    packaged(&f, &Pipeline::inspect_graphs(), "g");
    // the one input under a name that the folder reader does not accept, as a file named on the command line may be
    std::fs::rename(f.at("crate/inputs/good.gfa"), f.at("crate/inputs/good.txt")).unwrap();
    edit(&f, |entities| {
        *field(entity(entities, "inputs/good.gfa"), "@id") = Json::String("inputs/good.txt".into());
        list(entities, Some("inputs/good.txt"), Some("inputs/good.gfa"));
    });
    let (text, same) = reproduce(&f.at("crate"), None).unwrap();
    assert!(same, "{text}");
    // two such files are no input
    f.write("crate/inputs/two.txt", "S\tb\tACGT\n");
    edit(&f, |entities| {
        list(entities, Some("inputs/two.txt"), None);
        entities.push(file_entity("inputs/two.txt", b"S\tb\tACGT\n"));
    });
    assert!(fails(&f).contains("holds no file of"));
}

#[test]
fn a_file_that_is_gone_or_not_listed_or_a_link_is_found() {
    let f = Folder::new();
    species(&f);
    std::fs::remove_file(f.at("crate/inputs/gene1.fasta")).unwrap();
    assert!(fails(&f).contains("inputs/gene1.fasta"));

    let f = Folder::new();
    species(&f);
    f.write("crate/inputs/extra.fasta", ">a\nACGT\n");
    f.write("crate/deeper/still/more.txt", "x");
    let why = fails(&f);
    assert!(
        why.contains("inputs/extra.fasta is in the folder but not in the metadata"),
        "{why}"
    );
    assert!(
        why.contains("deeper/still/more.txt is in the folder"),
        "{why}"
    );

    #[cfg(unix)]
    {
        let f = Folder::new();
        species(&f);
        let there = f.at("crate/inputs/gene1.fasta");
        std::fs::rename(&there, f.at("copy.fasta")).unwrap();
        std::os::unix::fs::symlink(f.at("copy.fasta"), &there).unwrap();
        let why = fails(&f);
        assert!(
            why.contains("inputs/gene1.fasta is a link, or not a file"),
            "{why}"
        );
        // a folder that is a link, with the files as they were written
        let f = Folder::new();
        species(&f);
        std::fs::rename(f.at("crate/inputs"), f.at("inputs-away")).unwrap();
        std::os::unix::fs::symlink(f.at("inputs-away"), f.at("crate/inputs")).unwrap();
        let why = fails(&f);
        assert!(why.contains("is a link, or not a file"), "{why}");
    }
}

#[test]
fn a_place_listed_twice_is_named_once_however_it_is_spelled() {
    let f = Folder::new();
    species(&f);
    edit(&f, |entities| {
        list(entities, Some("inputs/gene1.fasta"), None);
        list(entities, Some("inputs/gene1%2Efasta"), None);
    });
    let why = fails(&f);
    assert_eq!(
        why.matches("inputs/gene1.fasta is listed twice.").count(),
        2,
        "{why}"
    );
}

#[cfg(unix)]
#[test]
fn the_metadata_that_is_a_link_is_not_read() {
    let f = Folder::new();
    species(&f);
    std::fs::rename(metadata_of(&f), f.at("away.json")).unwrap();
    std::os::unix::fs::symlink(f.at("away.json"), metadata_of(&f)).unwrap();
    let why = fails(&f);
    assert!(why.contains("is a link, or not a file"), "{why}");
    assert!(
        why.contains("is not a package written by `pipeline run --crate`"),
        "{why}"
    );
}

#[cfg(unix)]
#[test]
fn a_name_that_is_not_utf8_is_not_a_place_of_the_package() {
    use std::os::unix::ffi::OsStrExt;
    let odd = Path::new(std::ffi::OsStr::from_bytes(b"outputs/x\xff.tre"));
    assert!(text_of(odd).unwrap_err().contains("not UTF-8"));
    assert_eq!(
        text_of(Path::new("outputs/x.tre")).unwrap(),
        "outputs/x.tre"
    );
}

#[test]
fn a_folder_that_is_no_package_of_a_run_is_said_so() {
    let f = Folder::new();
    std::fs::create_dir(f.at("crate")).unwrap();
    assert!(fails(&f).contains("is not a package written by `pipeline run --crate`"));
    f.write("crate/ro-crate-metadata.json", "not json");
    assert!(fails(&f).contains("ro-crate-metadata.json"));
    f.write("crate/ro-crate-metadata.json", "{\"@graph\": 3}");
    assert!(fails(&f).contains("has no @graph"));
    let f = Folder::new();
    species(&f);
    edit(&f, |entities| {
        *field(entity(entities, "./"), "conformsTo") = reference("https://example.org/other");
    });
    assert!(fails(&f).contains("is not a Process Run Crate"));
    let f = Folder::new();
    species(&f);
    std::fs::remove_dir_all(f.at("crate/pipeline")).unwrap();
    edit(&f, |entities| list(entities, None, Some("pipeline/p.txt")));
    // a package of the right kind that holds no pipeline file
    assert!(fails(&f).contains("should hold one pipeline file"));
}

#[test]
fn a_place_that_leaves_the_package_is_refused() {
    for id in [
        "../p.txt",
        "inputs/../../p.txt",
        "/etc/hosts",
        "inputs//gene1.fasta",
        "./inputs/gene1.fasta",
        "inputs/./gene1.fasta",
        "inputs/",
        "",
        "%2E%2E/p.txt",
        "inputs/%zz",
        "inputs/%2",
        "inputs/%+1",
        "inputs/%FF",
    ] {
        let f = Folder::new();
        species(&f);
        f.write("p.txt", "outside");
        let id = id.to_string();
        edit(&f, |entities| {
            list(entities, Some(&id), None);
            entities.push(file_entity(&id, b"outside"));
        });
        let why = fails(&f);
        assert!(
            why.contains("is not a place inside the package")
                || why.contains("is not a name that a package writes"),
            "{id:?}: {why}"
        );
    }
}

#[test]
fn an_output_that_is_not_the_same_is_named() {
    // an output rewritten, with its size and sum rewritten to fit: the package holds together and says what it does not say now
    let f = Folder::new();
    species(&f);
    let other = b"(a:1,b:1);\n";
    std::fs::write(f.at("crate/outputs/gene1.tre"), other).unwrap();
    edit(&f, |entities| {
        *entity(entities, "outputs/gene1.tre") = file_entity("outputs/gene1.tre", other);
    });
    let (text, same) = reproduce(&f.at("crate"), None).unwrap();
    assert!(!same, "{text}");
    assert!(
        text.contains("outputs/gene1.tre: DIFFERENT from the package's."),
        "{text}"
    );
    assert!(text.contains("Not reproduced: 1 difference."), "{text}");

    // an output that this run does not make, and one that the package does not have
    let f = Folder::new();
    species(&f);
    f.write("crate/outputs/ghost.tre", "(a,b);\n");
    std::fs::remove_file(f.at("crate/outputs/gene2.tre")).unwrap();
    edit(&f, |entities| {
        list(
            entities,
            Some("outputs/ghost.tre"),
            Some("outputs/gene2.tre"),
        );
        entities.push(file_entity("outputs/ghost.tre", b"(a,b);\n"));
    });
    let (text, same) = reproduce(&f.at("crate"), None).unwrap();
    assert!(!same, "{text}");
    assert!(
        text.contains("outputs/ghost.tre: in the package, and not made by this run."),
        "{text}"
    );
    assert!(
        text.contains("outputs/gene2.tre: made by this run, and not in the package."),
        "{text}"
    );
    assert!(text.contains("Not reproduced: 2 differences."), "{text}");
}

#[test]
fn the_versions_of_the_programs_are_noted_when_they_differ() {
    let was = vec![
        ("MAFFT".to_string(), "v7.526".to_string()),
        ("IQ-TREE".to_string(), "3.1.4".to_string()),
        ("Flye".to_string(), "2.9".to_string()),
    ];
    let now = [
        ("MAFFT", "v7.505".to_string()),
        ("IQ-TREE", "3.1.4".to_string()),
    ];
    assert_eq!(
        program_notes(&was, &now),
        [
            "MAFFT was v7.526 when the package was made, and is v7.505 here.",
            "Flye was 2.9 when the package was made, and is not found here."
        ]
    );
    assert!(program_notes(&[], &now).is_empty());

    let f = Folder::new();
    species(&f);
    edit(&f, |entities| {
        *field(entity(entities, "#helixloom"), "softwareVersion") = Json::String("0.0.1".into());
    });
    let (text, same) = reproduce(&f.at("crate"), None).unwrap();
    // a note, not a difference: the outputs are the same
    assert!(same, "{text}");
    assert!(
        text.contains("Note: HelixLoom was 0.0.1 when the package was made, and is "),
        "{text}"
    );
}

#[test]
fn places_and_names_are_read_as_a_package_writes_them() {
    assert_eq!(
        inside("a/b c/d.fa").unwrap(),
        Path::new("a").join("b c").join("d.fa")
    );
    for bad in ["", "/a", "a/", "a//b", "a/./b", "a/../b", "..", "."] {
        assert!(inside(bad).is_err(), "{bad:?}");
    }
    assert_eq!(unuri("a%20b%23%C3%A9").unwrap(), "a b#é");
    for bad in ["%", "%2", "%zz", "%+1", "%FF", "a%C3"] {
        assert!(unuri(bad).is_err(), "{bad:?}");
    }
    // what the writer writes, the reader reads
    for name in ["a b/c #1.fa", "é_(1)/x.fa", "a%b/q?.fa"] {
        assert_eq!(unuri(&uri(name)).unwrap(), name);
    }
}

#[test]
fn a_report_of_an_item_with_no_output_is_not_an_output() {
    // (what `made` hands to the comparison)
    let p = Pipeline::loci_to_species();
    let report = Report {
        items: vec![
            ItemReport {
                name: "a".into(),
                steps: Vec::new(),
                output: Some(Value::Alignment(vec![("x".into(), b"ACGT".to_vec())])),
            },
            ItemReport {
                name: "b".into(),
                steps: Vec::new(),
                output: None,
            },
        ],
        ..Report::default()
    };
    let places: Vec<String> = made(&p, &report).into_iter().map(|m| m.0).collect();
    assert_eq!(places, ["outputs/a.fasta"]);
}
