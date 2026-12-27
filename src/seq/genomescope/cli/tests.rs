use super::*;

fn folder(name: &str) -> std::path::PathBuf {
    let dir = std::env::temp_dir().join(format!("helixloom-gs-{name}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

fn path(dir: &std::path::Path, name: &str) -> String {
    dir.join(name).to_str().unwrap().to_string()
}

fn args(a: &[&str]) -> Vec<String> {
    a.iter().map(|s| s.to_string()).collect()
}

/// A spectrum of one copy at 20 and two at 40, with errors, as `helixloom kat hist` writes it.
fn spectrum_text() -> String {
    let p = [0.05, 0.01, 20.0, 0.5, 2e5];
    let model = super::super::model::predict(&p, 17, 150);
    let mut out = String::from("# k: 17\n###\n");
    for (x, n) in model.iter().enumerate().skip(1) {
        let wrong = if x < 5 {
            1e6 / 10f64.powi(x as i32)
        } else {
            0.0
        };
        out += &format!("{x}\t{}\n", (n + wrong).round());
    }
    out
}

#[test]
fn a_spectrum_gives_a_summary_and_with_a_folder_four_files() {
    let dir = folder("spectrum");
    let hist = path(&dir, "reads.hist");
    std::fs::write(&hist, spectrum_text()).unwrap();
    let (shown, failed) = run_inner(&args(&[&hist])).unwrap();
    assert!(failed.is_none());
    // k comes from the file
    assert!(shown.starts_with("GenomeScope version 1.0"), "{shown}");
    assert!(shown.contains("\nk = 17\n"), "{shown}");
    let out = path(&dir, "out");
    let (shown, _) = run_inner(&args(&["-o", &out, "-m", "100", &hist])).unwrap();
    assert!(shown.is_empty());
    let read = |name: &str| std::fs::read_to_string(dir.join("out").join(name)).unwrap();
    assert!(read("summary.txt").contains("Genome Haploid Length"));
    assert!(read("model.txt").contains("kmercov"));
    for picture in ["plot.svg", "plot.log.svg"] {
        let svg = read(picture);
        assert!(svg.starts_with("<svg") && svg.trim_end().ends_with("</svg>"));
        assert!(
            svg.contains("full model") && !svg.contains("NaN"),
            "{picture}"
        );
    }
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn reads_are_counted_here_and_give_the_size() {
    let dir = folder("reads");
    let reads = super::super::tests::diploid_reads(30_000, 0.01, 50, 0.003, 3);
    let fasta: String = reads
        .iter()
        .enumerate()
        .map(|(i, r)| format!(">r{i}\n{}\n", String::from_utf8_lossy(r)))
        .collect();
    let (first, second) = fasta.split_at(fasta.find(">r5000\n").unwrap());
    std::fs::write(path(&dir, "a.fa"), first).unwrap();
    std::fs::write(path(&dir, "b.fa"), second).unwrap();
    let a = parse(&args(&[&path(&dir, "a.fa"), &path(&dir, "b.fa")])).unwrap();
    let (spectrum, settings) = load(&a).unwrap();
    assert_eq!((settings.k, settings.read_length), (21, 100));
    let analysis = analyze(&spectrum, settings).unwrap();
    let (s, _) = report::summary(&analysis, settings.k);
    assert!((s.haploid[0] - 30_000.0).abs() < 3000.0, "{s:?}");
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn what_cannot_be_done_is_said() {
    let dir = folder("said");
    let hist = path(&dir, "summary.txt");
    std::fs::write(&hist, spectrum_text()).unwrap();
    let why = |a: &[&str]| run_inner(&args(a)).unwrap_err();
    // writing into the folder of the input would write over it
    let said = why(&["-o", dir.to_str().unwrap(), &hist]);
    assert!(said.contains("written over"), "{said}");
    assert_eq!(std::fs::read_to_string(&hist).unwrap(), spectrum_text());
    assert!(why(&["-k", "21", &hist]).contains("k = 17"));
    assert!(why(&[&hist, &hist]).contains("One spectrum"));
    assert!(why(&["-k", "0", &hist]).contains("above nought"));
    assert!(why(&["-k"]).contains("needs a value"));
    assert!(why(&["--what", &hist]).contains("no option"));
    assert!(why(&[]).contains("Name"));
    assert!(why(&[&path(&dir, "none")]).starts_with("Could not read"));
    let _ = std::fs::remove_dir_all(&dir);
}
