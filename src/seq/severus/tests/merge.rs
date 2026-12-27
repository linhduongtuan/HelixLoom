//! What this caller writes, read by the merger: the two commands on files, as a user runs them one after the other.

use super::*;

/// One sample with a variant of each kind, every end `by` bases further on.
fn sample(by: usize) -> String {
    let at = |pos: usize| pos + by;
    let two = |name, a: usize, b: &'static str, c: usize| {
        split(name, 4, &[("c1", at(a), 5000, '+'), (b, at(c), 5000, '+')])
    };
    // a deletion, a tandem duplication, a translocation, an inversion seen from both strands, an insertion
    two("del", 15_000, "c1", 23_000)
        + &split(
            "dup",
            4,
            &[("c1", at(39_000), 6000, '+'), ("c1", at(41_000), 6000, '+')],
        )
        + &two("tra", 60_000, "c3", 40_000)
        + &split(
            "inv",
            3,
            &[
                ("c2", at(25_000), 5000, '+'),
                ("c2", at(30_000), 3000, '-'),
                ("c2", at(33_000), 5000, '+'),
            ],
        )
        + &split(
            "vni",
            2,
            &[
                ("c2", at(33_000), 5000, '-'),
                ("c2", at(30_000), 3000, '+'),
                ("c2", at(25_000), 5000, '-'),
            ],
        )
        + &insertion("ins", 4, at(80_000), &sim::genome(300, 9))
}

#[test]
fn what_the_caller_writes_for_two_samples_is_merged_variant_by_variant() {
    let dir = Folder::new("merge");
    let path = |name: &str| dir.0.join(name).to_string_lossy().into_owned();
    let calls: Vec<String> = [0, 20]
        .iter()
        .map(|&by| {
            let reads = dir.put(&format!("s{by}.sam"), format!("{HEADER}{}", sample(by)));
            let out = path(&format!("s{by}.vcf"));
            assert_eq!(cli::run(&[reads, "-o".into(), out.clone()]), 0);
            out
        })
        .collect();
    let merged = path("merged.vcf");
    let args = [
        calls[0].clone(),
        calls[1].clone(),
        "-o".into(),
        merged.clone(),
    ];
    assert_eq!(crate::seq::jasmine::cli::run(&args), 0);
    let records = |path: &str| -> Vec<Vec<String>> {
        let text = std::fs::read_to_string(path).unwrap();
        let data = text.lines().filter(|l| !l.starts_with('#'));
        data.map(|l| l.split('\t').map(String::from).collect())
            .collect()
    };
    let one = records(&calls[0]);
    // DEL, DUP, INV, INS and the two sides of the translocation
    assert_eq!(one.len(), 6, "{one:?}");
    let both = records(&merged);
    assert_eq!(both.len(), one.len(), "{both:?}");
    for record in &both {
        assert!(record[7].contains("SUPP_VEC=11;SUPP=2;"), "{record:?}");
    }
}
