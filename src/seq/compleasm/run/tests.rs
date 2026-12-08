use super::*;
use crate::seq::compleasm::classify::Label;
use crate::seq::compleasm::lineage::Odb;
use crate::seq::compleasm::testing::{genome, lineage, references, table, GENES};

fn labels(retrocopy: bool) -> Vec<(String, Label, usize)> {
    let (genome, proteins) = genome();
    let refs = references(&proteins);
    let dir = lineage("run", &refs);
    let found = Lineage::open(&dir, None).unwrap();
    assert_eq!(found.odb, Odb::Odb12);
    let options = Options {
        retrocopy,
        params: Params::default(),
    };
    let outcome = run(&genome, &found, &options, &|_, fasta| Ok(table(fasta, 300))).unwrap();
    let _ = std::fs::remove_dir_all(dir.parent().unwrap());
    assert_eq!(outcome.proteins, 18);
    assert!(outcome.mean_identity.unwrap() > 0.8);
    outcome
        .genes
        .into_iter()
        .map(|g| (g.id, g.call.label, g.call.hits.len()))
        .collect()
}

#[test]
fn every_kind_of_gene_in_a_made_up_genome_is_called_as_it_was_made() {
    let want = [
        ("1at1", Label::Single, 1),
        ("2at1", Label::Single, 1),
        ("3at1", Label::Fragmented, 1),
        ("4at1", Label::Duplicated, 2),
        ("5at1", Label::Missing, 0),
        ("6at1", Label::Retrocopy, 2),
    ];
    let got = labels(true);
    assert_eq!(got, want.map(|(g, l, n)| (g.to_string(), l, n)));
    assert_eq!(GENES.len(), got.len());
    // without the retrocopy flag the sixth is duplicated
    assert_eq!(labels(false)[5].1, Label::Duplicated);
}

#[test]
fn what_cannot_be_run_is_said() {
    let (genome, proteins) = genome();
    let dir = lineage("run-empty", &references(&proteins));
    let found = Lineage::open(&dir, None).unwrap();
    let options = Options {
        retrocopy: false,
        params: Params::default(),
    };
    let failed = run(&genome, &found, &options, &|_, _| {
        Err("hmmsearch stopped".into())
    });
    assert_eq!(failed.err().unwrap(), "hmmsearch stopped");
    // a lineage whose proteins belong to no gene of its scores
    std::fs::write(dir.join("scores_cutoff"), "9at9\t5\n").unwrap();
    let other = Lineage::open(&dir, None).unwrap();
    let none = run(&genome, &other, &options, &|_, f| Ok(table(f, 300)));
    assert!(none.err().unwrap().contains("No reference protein"));
    let _ = std::fs::remove_dir_all(dir.parent().unwrap());
}
