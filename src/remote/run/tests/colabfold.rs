//! The adapter script `deploy/colabfold_cuda_fold.sh`, run with stand-ins for colabfold-cuda's programs that record what they were given.
//! The real programs were NOT run: they need an NVIDIA GPU and downloaded weights, and nothing of colabfold-cuda was downloaded.

use super::*;
use std::os::unix::fs::PermissionsExt;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

const SCRIPT: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/deploy/colabfold_cuda_fold.sh");
const STRUCTURE: &str = include_str!("../../../../assets/structure/1ubq.pdb");
const RESIDUES: &str = "MQIFVKTLTGKTITLEVEP";

/// A folder with stand-ins for `cf-ef2`, `cf-af2` and `cf-af3`: each writes a structure to the `--out=` it is given, and the arguments it
/// was given, one a line, to `args-<its name>` beside itself. `exit_code` is what they stop with after writing.
fn stand_ins(name: &str, exit_code: i32) -> PathBuf {
    let dir = tools::work_folder(name).expect("a folder");
    std::fs::write(dir.join("canned.pdb"), STRUCTURE).expect("a structure");
    for program in ["cf-ef2", "cf-af2", "cf-af3"] {
        let path = dir.join(program);
        std::fs::write(
            &path,
            format!(
                "#!/bin/sh\nhere=$(dirname \"$0\")\nprintf '%s\\n' \"$@\" > \"$here/args-$(basename \"$0\")\"\necho $$ > \"$here/pid-$(basename \"$0\")\"\n\
                 for a in \"$@\"; do case \"$a\" in --out=*) cp \"$here/canned.pdb\" \"${{a#--out=}}\";; esac; done\nexit {exit_code}\n"
            ),
        )
        .expect("a script");
        std::fs::set_permissions(&path, std::fs::Permissions::from_mode(0o755)).expect("a mode");
    }
    dir
}

fn fasta(dir: &Path, text: &str) -> PathBuf {
    let path = dir.join("input.fasta");
    std::fs::write(&path, text).expect("a FASTA file");
    path
}

/// The script, run by hand with only the settings given (none inherited from the environment of the test).
fn run(input: &Path, output: &Path, settings: &[(&str, &str)]) -> Output {
    let mut cmd = Command::new("/bin/sh");
    cmd.arg(SCRIPT).arg(input).arg(output);
    for name in [
        "COLABFOLD_CUDA_DIR",
        "COLABFOLD_CUDA_MODEL",
        "COLABFOLD_CUDA_SEARCH",
        "COLABFOLD_CUDA_WEIGHTS",
    ] {
        cmd.env_remove(name);
    }
    cmd.envs(settings.iter().copied())
        .output()
        .expect("the script ran")
}

fn arguments_of(dir: &Path, program: &str) -> Option<Vec<String>> {
    let text = std::fs::read_to_string(dir.join(format!("args-{program}"))).ok()?;
    Some(text.lines().map(str::to_string).collect())
}

fn stderr(out: &Output) -> String {
    String::from_utf8_lossy(&out.stderr).into_owned()
}

#[test]
fn the_server_folds_through_the_script_with_the_default_program_and_gets_its_structure() {
    let dir = stand_ins("test-colabfold-server", 0);
    let command = vec![
        "/usr/bin/env".to_string(),
        format!("COLABFOLD_CUDA_DIR={}", dir.display()),
        "/bin/sh".to_string(),
        SCRIPT.to_string(),
    ];
    let done = execute(
        Request::Fold {
            sequence: RESIDUES.as_bytes().to_vec(),
            local: true,
        },
        &Env {
            fold_command: Some(command),
            fold_seconds: 30,
            ..Env::default()
        },
    );
    let Ok(Response::Fold(folded)) = done else {
        panic!("a structure: {:?}", done.err());
    };
    assert_eq!(folded.pdb, STRUCTURE);
    let args = arguments_of(&dir, "cf-ef2").expect("cf-ef2 was run");
    assert_eq!(args.len(), 2, "{args:?}");
    assert_eq!(args[0], format!("--sequence={RESIDUES}"));
    assert!(
        args[1].starts_with("--out=") && args[1].ends_with("output.pdb"),
        "{args:?}"
    );
    assert!(arguments_of(&dir, "cf-af2").is_none() && arguments_of(&dir, "cf-af3").is_none());
}

#[test]
fn the_model_the_search_and_the_weights_folder_are_the_owners_to_choose() {
    let dir = stand_ins("test-colabfold-options", 0);
    let work = dir.join("w");
    std::fs::create_dir_all(&work).expect("a folder");
    let input = fasta(&work, &format!(">q\n{RESIDUES}\n"));
    let out = work.join("o.pdb");
    let dir_text = dir.display().to_string();
    let with = |extra: &[(&str, &str)]| {
        let mut s = vec![("COLABFOLD_CUDA_DIR", dir_text.as_str())];
        s.extend_from_slice(extra);
        let result = run(&input, &out, &s);
        assert!(result.status.success(), "{}", stderr(&result));
    };
    let sequence = format!("--sequence={RESIDUES}");
    let out_arg = format!("--out={}", out.display());

    with(&[
        ("COLABFOLD_CUDA_MODEL", "af2"),
        ("COLABFOLD_CUDA_SEARCH", "1"),
        ("COLABFOLD_CUDA_WEIGHTS", "/a folder/w"),
    ]);
    assert_eq!(
        arguments_of(&dir, "cf-af2").expect("af2"),
        [
            sequence.as_str(),
            out_arg.as_str(),
            "--search",
            "--weights-dir=/a folder/w"
        ]
    );
    // without the setting nothing is sent to the alignment server
    with(&[("COLABFOLD_CUDA_MODEL", "af3")]);
    assert_eq!(
        arguments_of(&dir, "cf-af3").expect("af3"),
        [sequence.as_str(), out_arg.as_str()]
    );
    // ESMFold2 takes no alignment, so the setting does nothing to it
    with(&[("COLABFOLD_CUDA_SEARCH", "1")]);
    assert_eq!(
        arguments_of(&dir, "cf-ef2").expect("ef2"),
        [sequence.as_str(), out_arg.as_str()]
    );
    assert_eq!(
        std::fs::read_to_string(&out).expect("the structure"),
        STRUCTURE
    );
}

#[test]
fn records_are_chains_and_spaces_and_lower_case_are_cleaned() {
    let dir = stand_ins("test-colabfold-chains", 0);
    let input = fasta(&dir, ">a desc\nmqif\nvkt \r\n>b\nGG GG\n\n");
    let result = run(
        &input,
        &dir.join("o.pdb"),
        &[("COLABFOLD_CUDA_DIR", &dir.display().to_string())],
    );
    assert!(result.status.success(), "{}", stderr(&result));
    assert_eq!(
        arguments_of(&dir, "cf-ef2").expect("run")[0],
        "--sequence=MQIFVKT:GGGG"
    );
}

#[test]
fn nothing_but_letters_and_chain_marks_ever_reaches_the_program() {
    let dir = stand_ins("test-colabfold-letters", 0);
    let out = dir.join("o.pdb");
    let dir_text = dir.display().to_string();
    for (what, text) in [
        ("a shell command", ">q\nMQ;touch hacked\n"),
        ("a digit", ">q\nMQ1IF\n"),
        ("a stop mark", ">q\nMQIF*\n"),
        ("an empty record", ">a\nMQIF\n>b\n>c\nMQ\n"),
        ("a record with no residues at the end", ">a\nMQIF\n>b\n"),
        ("no sequence", ">only a header\n"),
        ("an empty file", ""),
    ] {
        let result = run(
            &fasta(&dir, text),
            &out,
            &[("COLABFOLD_CUDA_DIR", &dir_text)],
        );
        assert_eq!(result.status.code(), Some(2), "{what}: {}", stderr(&result));
        assert!(
            arguments_of(&dir, "cf-ef2").is_none(),
            "{what}: the program was run"
        );
    }
    assert!(!dir.join("hacked").exists() && !Path::new("hacked").exists());
}

#[test]
fn a_wrong_setting_or_a_missing_program_is_said_before_anything_runs() {
    let dir = stand_ins("test-colabfold-errors", 0);
    let input = fasta(&dir, &format!(">q\n{RESIDUES}\n"));
    let out = dir.join("o.pdb");
    let dir_text = dir.display().to_string();

    let none = run(&input, &out, &[]);
    assert_eq!(none.status.code(), Some(2));
    assert!(
        stderr(&none).contains("COLABFOLD_CUDA_DIR"),
        "{}",
        stderr(&none)
    );

    let model = run(
        &input,
        &out,
        &[
            ("COLABFOLD_CUDA_DIR", &dir_text),
            ("COLABFOLD_CUDA_MODEL", "../x"),
        ],
    );
    assert_eq!(model.status.code(), Some(2));
    assert!(
        stderr(&model).contains("ef2, af2 or af3"),
        "{}",
        stderr(&model)
    );

    let empty = tools::work_folder("test-colabfold-empty").expect("a folder");
    let missing = run(
        &input,
        &out,
        &[("COLABFOLD_CUDA_DIR", &empty.display().to_string())],
    );
    assert_eq!(missing.status.code(), Some(1));
    assert!(
        stderr(&missing).contains("build.sh"),
        "{}",
        stderr(&missing)
    );

    let unreadable = run(
        &dir.join("nope.fasta"),
        &out,
        &[("COLABFOLD_CUDA_DIR", &dir_text)],
    );
    assert_eq!(unreadable.status.code(), Some(2));
    let words = Command::new("/bin/sh")
        .arg(SCRIPT)
        .arg(&input)
        .output()
        .expect("ran");
    assert_eq!(words.status.code(), Some(2));
    assert!(stderr(&words).contains("usage"), "{}", stderr(&words));
    assert!(!out.exists() && arguments_of(&dir, "cf-ef2").is_none());
}

#[test]
fn a_program_that_fails_gives_its_own_exit_status_to_the_server() {
    let dir = stand_ins("test-colabfold-fails", 3);
    let input = fasta(&dir, &format!(">q\n{RESIDUES}\n"));
    let result = run(
        &input,
        &dir.join("o.pdb"),
        &[("COLABFOLD_CUDA_DIR", &dir.display().to_string())],
    );
    // `exec`: the script is gone and the program's status is the script's
    assert_eq!(result.status.code(), Some(3));
}

#[test]
fn the_program_takes_the_place_of_the_script_so_that_stopping_the_job_stops_it() {
    let dir = stand_ins("test-colabfold-exec", 0);
    let input = fasta(&dir, &format!(">q\n{RESIDUES}\n"));
    let child = Command::new("/bin/sh")
        .arg(SCRIPT)
        .arg(&input)
        .arg(dir.join("o.pdb"))
        .env("COLABFOLD_CUDA_DIR", &dir)
        .spawn()
        .expect("the script started");
    let started = child.id();
    assert!(child.wait_with_output().expect("it ended").status.success());
    let program = std::fs::read_to_string(dir.join("pid-cf-ef2")).expect("the program's number");
    assert_eq!(
        program.trim(),
        started.to_string(),
        "a shell stayed between the server and the program"
    );
}
