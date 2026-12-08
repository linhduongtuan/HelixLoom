use super::*;

#[test]
fn the_release_comes_from_the_name_or_the_flag() {
    assert_eq!(Odb::of_folder("eukaryota_odb12.2"), Some(Odb::Odb122));
    assert_eq!(Odb::of_folder("fungi_odb10"), Some(Odb::Odb10));
    assert_eq!(Odb::of_folder("fungi"), None);
    assert_eq!(Odb::of_folder("fungi_odb9"), None);
    assert_eq!(Odb::parse("odb12"), Some(Odb::Odb12));
}

#[test]
fn lengths_are_read_by_the_columns_of_their_release() {
    let ten = read_lengths(
        "100at4751\t2\t30.5\t500.2\n\n200at4751\t2\t0.0\t310\n",
        Odb::Odb10,
    )
    .unwrap();
    assert_eq!(
        ten["100at4751"],
        Cutoff {
            length: 500.2,
            sigma: 30.5
        }
    );
    assert_eq!(ten["200at4751"].sigma, 1.0, "a spread of 0 is taken as 1");
    let twelve = read_lengths("100at4751 480 12.5\n", Odb::Odb122).unwrap();
    assert_eq!(
        twelve["100at4751"],
        Cutoff {
            length: 480.0,
            sigma: 12.5
        }
    );
    assert!(read_lengths("100at4751 480\n", Odb::Odb12)
        .unwrap_err()
        .contains("line 1"));
    assert!(read_lengths("a b c d\n", Odb::Odb10)
        .unwrap_err()
        .contains("column 3"));
}

#[test]
fn scores_are_the_first_two_columns() {
    let s = read_scores("100at4751\t55.5\textra\n200at4751 70\n").unwrap();
    assert_eq!((s["100at4751"], s["200at4751"]), (55.5, 70.0));
    assert!(read_scores("100at4751\n").unwrap_err().contains("line 1"));
    assert_eq!(gene_of("100at4751_5476_0:001a2b"), "100at4751");
    assert_eq!(gene_of("plain"), "plain");
}

fn dataset(name: &str, files: &[(&str, &str)]) -> PathBuf {
    let dir = std::env::temp_dir()
        .join(format!("helixloom-lineage-{name}-{}", std::process::id()))
        .join(name);
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    for (file, text) in files {
        std::fs::write(dir.join(file), text).unwrap();
    }
    dir
}

#[test]
fn a_dataset_is_opened_with_its_proteins_and_what_is_missing_is_said() {
    let dir = dataset(
        "fungi_odb12",
        &[
            ("scores_cutoff", "1at4751\t50\n2at4751\t60\n"),
            (
                "refseq_db.faa",
                ">1at4751_9_0:0001 x\nMKV\nla\n>2at4751_9_0:0002\nMQQ\n>empty\n",
            ),
        ],
    );
    let lineage = Lineage::open(&dir, None).unwrap();
    assert_eq!(
        (lineage.odb, lineage.scores.len(), lineage.lengths.len()),
        (Odb::Odb12, 2, 0)
    );
    assert_eq!(
        lineage.proteins().unwrap(),
        [
            ("1at4751_9_0:0001".to_string(), b"MKVLA".to_vec()),
            ("2at4751_9_0:0002".to_string(), b"MQQ".to_vec())
        ]
    );
    assert!(lineage.profile("1at4751").ends_with("hmms/1at4751.hmm"));

    let flagged = dataset(
        "fungi",
        &[
            ("scores_cutoff", "1at4751\t50\n"),
            ("lengths_cutoff", "1at4751 480 12\n"),
        ],
    );
    assert!(Lineage::open(&flagged, None).unwrap_err().contains("--odb"));
    let with = Lineage::open(&flagged, Some(Odb::Odb122)).unwrap();
    assert_eq!(with.lengths["1at4751"].length, 480.0);
    assert!(with.proteins().unwrap_err().contains("no refseq_db.faa"));

    let bare = dataset("bare_odb10", &[]);
    assert!(Lineage::open(&bare, None)
        .unwrap_err()
        .contains("scores_cutoff"));
    let none = dataset("none_odb10", &[("scores_cutoff", "\n")]);
    assert!(Lineage::open(&none, None)
        .unwrap_err()
        .contains("holds no gene"));
}

#[test]
fn a_packed_protein_file_is_read() {
    use std::io::Write as _;
    let dir = dataset("gz_odb10", &[("scores_cutoff", "1at1\t5\n")]);
    let mut packed = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
    packed.write_all(b">1at1_x\nMK\n").unwrap();
    std::fs::write(dir.join("refseq_db.faa.gz"), packed.finish().unwrap()).unwrap();
    assert_eq!(
        Lineage::open(&dir, None).unwrap().proteins().unwrap().len(),
        1
    );
}

#[test]
fn a_folder_named_by_dots_gets_the_name_of_the_folder_it_is() {
    let dir = dataset("dots_odb12", &[("scores_cutoff", "1at1\t50\n")]);
    let sub = dir.join("hmms");
    std::fs::create_dir_all(&sub).unwrap();
    // `hmms/..` is the dataset, and has no last name of its own
    let lineage = Lineage::open(&sub.join(".."), None).unwrap();
    assert_eq!(
        (lineage.name.as_str(), lineage.odb),
        ("dots_odb12", Odb::Odb12)
    );
}
