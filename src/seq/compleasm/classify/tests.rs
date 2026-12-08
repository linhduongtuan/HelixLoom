use super::*;

/// A hit of protein `p` on a contig, with the part of the protein it covers; the HMM covers 400 of 500, so it is complete unless stated.
fn hit(contig: &str, start: usize, end: usize, p: (usize, usize), identity: f64) -> Hit {
    Hit {
        protein: "p".into(),
        p_start: p.0,
        p_end: p.1,
        contig: contig.into(),
        start,
        end,
        strand: '+',
        score: 100,
        identity,
        introns: 0,
        frameshifts: 0,
        mapped: 400,
        model_len: 500,
        translated_len: 400,
        exons: Vec::new(),
    }
}

fn whole(contig: &str, start: usize, end: usize) -> Hit {
    hit(contig, start, end, (0, 500), 0.9)
}

fn short(mut h: Hit) -> Hit {
    h.mapped = 100;
    h.translated_len = 100;
    h
}

fn label(hits: &[Hit], retrocopy: bool) -> Label {
    classify(hits, None, Odb::Odb12, retrocopy).label
}

#[test]
fn a_hit_is_complete_by_the_rule_of_its_release() {
    let sized = |mapped, translated| Hit {
        mapped,
        translated_len: translated,
        ..whole("c", 0, 1)
    };
    let model_500 = |h: &Hit, cutoff: Option<&Cutoff>, odb| is_complete(h, cutoff, odb);
    // odb10: at least the mean less two spreads: 500 - 2 * 20 = 460
    let c10 = Cutoff {
        length: 500.0,
        sigma: 20.0,
    };
    assert!(model_500(&sized(460, 0), Some(&c10), Odb::Odb10));
    assert!(!model_500(&sized(459, 0), Some(&c10), Odb::Odb10));
    // odb12: the least of 0.9 * 500 = 450, 500 - min(25, 80) = 475 and 0.8 * 500 = 400: 400
    let c12 = Cutoff {
        length: 500.0,
        sigma: 40.0,
    };
    assert!(model_500(&sized(400, 0), Some(&c12), Odb::Odb12));
    assert!(!model_500(&sized(399, 0), Some(&c12), Odb::Odb12));
    // a short model: the 80 % of it is the least (0.8 * 300 = 240)
    let small = Hit {
        model_len: 300,
        mapped: 240,
        ..whole("c", 0, 1)
    };
    assert!(model_500(&small, Some(&c12), Odb::Odb12));
    // the margin is no more than 25: 500 - 25 = 475 against 450 and 0.8 * 1000 = 800: 450
    let big_model = |mapped| Hit {
        model_len: 1000,
        mapped,
        ..whole("c", 0, 1)
    };
    assert!(model_500(&big_model(450), Some(&c12), Odb::Odb12));
    assert!(!model_500(&big_model(449), Some(&c12), Odb::Odb12));
    // no entry: 80 % of the model
    assert!(model_500(&sized(400, 0), None, Odb::Odb10));
    assert!(!model_500(&sized(399, 0), None, Odb::Odb10));
    // odb12.2 judges the translated alignment, not the HMM covered
    assert!(model_500(&sized(0, 400), None, Odb::Odb122));
    assert!(!model_500(&sized(500, 399), None, Odb::Odb122));
}

#[test]
fn one_hit_is_single_or_fragmented_and_none_is_missing() {
    assert_eq!(label(&[whole("c", 0, 1500)], false), Label::Single);
    assert_eq!(
        label(&[short(whole("c", 0, 1500))], false),
        Label::Fragmented
    );
    let call = classify(&[], None, Odb::Odb12, false);
    assert_eq!((call.label, call.hits.len()), (Label::Missing, 0));
}

#[test]
fn several_complete_hits_are_single_on_one_run_and_duplicated_apart() {
    // overlapping, and touching (a shared coordinate is the same run)
    assert_eq!(
        label(&[whole("c", 0, 1500), whole("c", 1000, 2500)], false),
        Label::Single
    );
    assert_eq!(
        label(&[whole("c", 0, 1500), whole("c", 1500, 3000)], false),
        Label::Single
    );
    // apart on one contig, and on two
    assert_eq!(
        label(&[whole("c", 0, 1500), whole("c", 1501, 3000)], false),
        Label::Duplicated
    );
    assert_eq!(
        label(&[whole("c", 0, 1500), whole("d", 0, 1500)], false),
        Label::Duplicated
    );
    // one is complete and the other is not: single, whatever the other is
    assert_eq!(
        label(&[whole("c", 0, 1500), short(whole("d", 0, 1500))], false),
        Label::Single
    );
    // the copies are all reported
    let call = classify(
        &[whole("c", 0, 1500), whole("d", 0, 1500)],
        None,
        Odb::Odb12,
        false,
    );
    assert_eq!(call.hits.len(), 2);
    assert_eq!(
        classify(
            &[whole("c", 0, 1500), short(whole("d", 0, 1500))],
            None,
            Odb::Odb12,
            false
        )
        .hits
        .len(),
        1
    );
}

#[test]
fn a_retrocopy_is_a_copy_without_introns_beside_one_with_and_only_when_asked() {
    let with = Hit {
        introns: 6,
        ..whole("c", 0, 5000)
    };
    let without = whole("d", 0, 1500);
    let both = [with.clone(), without.clone()];
    assert_eq!(label(&both, true), Label::Retrocopy);
    assert_eq!(label(&both, false), Label::Duplicated);
    // two with introns, two without, or three copies with two that have introns
    assert_eq!(
        label(
            &[
                with.clone(),
                Hit {
                    contig: "e".into(),
                    ..with.clone()
                }
            ],
            true
        ),
        Label::Duplicated
    );
    assert_eq!(
        label(
            &[
                without.clone(),
                Hit {
                    contig: "e".into(),
                    ..without.clone()
                }
            ],
            true
        ),
        Label::Duplicated
    );
    let third = Hit {
        contig: "e".into(),
        ..with.clone()
    };
    assert_eq!(label(&[with, without, third], true), Label::Duplicated);
}

#[test]
fn hits_none_of_which_is_complete_are_fragmented_or_interspaced() {
    // two pieces of the protein, in two places: together more than the best alone
    let a = short(hit("c", 0, 300, (0, 100), 0.9));
    let b = short(hit("c", 9000, 9300, (120, 220), 0.9));
    assert_eq!(label(&[a.clone(), b.clone()], false), Label::Interspaced);
    assert_eq!(
        classify(&[a.clone(), b.clone()], None, Odb::Odb12, false)
            .hits
            .len(),
        1
    );
    // the same piece of the protein twice: the longer counts, so no more than the best
    let again = short(hit("c", 9000, 9300, (50, 150), 0.9));
    assert_eq!(label(&[a.clone(), again], false), Label::Fragmented);
    // two pieces in one place on the genome (they overlap there): the longer of the two counts
    let near = short(hit("c", 200, 500, (120, 220), 0.9));
    assert_eq!(label(&[a, near], false), Label::Fragmented);
    // a protein that touches at a shared coordinate counts once
    let x = short(hit("c", 0, 300, (0, 100), 0.9));
    let y = short(hit("d", 0, 300, (100, 200), 0.9));
    assert_eq!(label(&[x, y], false), Label::Fragmented);
}

#[test]
fn the_order_of_the_hits_does_not_matter_and_one_protein_is_judged() {
    let (a, b) = (whole("c", 0, 1500), whole("d", 0, 1500));
    assert_eq!(
        classify(&[a.clone(), b.clone()], None, Odb::Odb12, false),
        {
            let c = classify(&[b, a], None, Odb::Odb12, false);
            Call {
                label: c.label,
                hits: c.hits.into_iter().rev().collect(),
            }
        }
    );
    // a weaker hit of another protein is left out
    let other = Hit {
        protein: "q".into(),
        ..whole("d", 0, 1500)
    };
    let weak = Hit {
        identity: 0.5,
        ..other
    };
    assert_eq!(label(&[whole("c", 0, 1500), weak], false), Label::Single);
}

#[test]
fn the_summary_counts_and_writes_its_lines() {
    let call = |label| Call {
        label,
        hits: Vec::new(),
    };
    let calls = [
        Label::Single,
        Label::Single,
        Label::Duplicated,
        Label::Retrocopy,
        Label::Fragmented,
        Label::Interspaced,
        Label::Missing,
        Label::Missing,
    ]
    .map(call);
    let s = Summary::of(&calls);
    assert_eq!(
        (s.single, s.duplicated, s.retrocopy, s.total()),
        (2, 1, 1, 8)
    );
    assert_eq!(
        s.text("fungi_odb10", false),
        "## lineage: fungi_odb10\nS:25.00%, 2\nD:25.00%, 2\nF:12.50%, 1\nI:12.50%, 1\nM:25.00%, 2\nN:8\n"
    );
    assert!(s
        .text("fungi_odb10", true)
        .contains("D:12.50%, 1\nR:12.50%, 1\n"));
    assert_eq!(
        Summary::default().text("x", false),
        "## lineage: x\nS:0.00%, 0\nD:0.00%, 0\nF:0.00%, 0\nI:0.00%, 0\nM:0.00%, 0\nN:0\n"
    );
}

#[test]
fn an_interspaced_gene_is_found_whichever_way_its_parts_lie_along_the_contig() {
    // the first part of the protein at the higher coordinates, as on the reverse strand
    let a = short(hit("c", 9000, 9300, (0, 100), 0.9));
    let b = short(hit("c", 0, 300, (120, 220), 0.9));
    assert_eq!(label(&[a.clone(), b.clone()], false), Label::Interspaced);
    assert_eq!(label(&[b, a], false), Label::Interspaced);
}

#[test]
fn a_call_stands_on_the_hits_that_make_it() {
    // a single gene is reported by its whole hit, not by a heavier part of the protein elsewhere
    let heavy_part = short(hit("c", 0, 300, (0, 500), 0.99));
    let light_whole = hit("d", 0, 1500, (0, 500), 0.9);
    let call = classify(&[heavy_part, light_whole], None, Odb::Odb12, false);
    assert_eq!(
        (call.label, call.hits.len(), call.hits[0].contig.as_str()),
        (Label::Single, 1, "d")
    );
    // a duplicated gene is reported by its whole copies only
    let call = classify(
        &[
            whole("c", 0, 1500),
            whole("d", 0, 1500),
            short(whole("e", 0, 1500)),
        ],
        None,
        Odb::Odb12,
        false,
    );
    assert_eq!((call.label, call.hits.len()), (Label::Duplicated, 2));
}
