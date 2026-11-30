use super::*;

fn table(a: u32, b: u32, c: u32, d: u32) -> Table {
    Table {
        with_present: a,
        without_present: b,
        with_absent: c,
        without_absent: d,
    }
}

fn near(got: f64, want: f64) {
    assert!(
        (got - want).abs() <= want.abs() * 1e-9 + 1e-15,
        "got {got}, want {want}"
    );
}

#[test]
fn the_fisher_test_gives_the_known_two_sided_values() {
    let f = LnFactorials::new(40);
    // the tea-tasting table: of the five tables with these margins, those as unlikely as 16 of 70
    near(ln_fisher(&f, &table(3, 1, 1, 3)).exp(), 34.0 / 70.0);
    near(ln_fisher(&f, &table(1, 3, 3, 1)).exp(), 34.0 / 70.0);
    near(ln_fisher(&f, &table(4, 0, 0, 4)).exp(), 2.0 / 70.0);
    // the paper's example of 10 isolates with gene and trait and 11 with neither (it says 2.8E-6)
    near(ln_fisher(&f, &table(10, 0, 0, 11)).exp(), 1.0 / 352_716.0);
    near(ln_fisher(&f, &table(5, 5, 5, 5)).exp(), 1.0);
    // not symmetric: margins 3, 2 of 8: tables 0, 1, 2 with 10, 15 and 3 of 28
    near(ln_fisher(&f, &table(2, 0, 1, 5)).exp(), 3.0 / 28.0);
    near(ln_fisher(&f, &table(0, 2, 3, 3)).exp(), 13.0 / 28.0);
    // margins that leave no room for fewer than three in the first cell: three or four, with 4 and 1 of 5
    near(ln_fisher(&f, &table(4, 0, 0, 1)).exp(), 1.0 / 5.0);
}

#[test]
fn a_table_with_an_empty_margin_says_nothing() {
    let f = LnFactorials::new(10);
    near(ln_fisher(&f, &table(0, 0, 3, 4)).exp(), 1.0);
    near(ln_fisher(&f, &table(0, 0, 0, 0)).exp(), 1.0);
}

#[test]
fn the_binomial_test_is_two_sided_and_exact() {
    let f = LnFactorials::new(20);
    near(binomial(&f, 7, 7), 0.015625);
    near(binomial(&f, 6, 7), 0.125);
    near(binomial(&f, 1, 7), 0.125);
    near(binomial(&f, 10, 10), 0.001953125);
    near(binomial(&f, 0, 10), 0.001953125);
    near(binomial(&f, 8, 10), 0.109375);
    near(binomial(&f, 5, 10), 1.0);
    near(binomial(&f, 4, 7), 1.0);
    near(binomial(&f, 1, 1), 1.0);
    near(binomial(&f, 0, 0), 1.0);
}

#[test]
fn bonferroni_multiplies_by_the_number_of_tests_and_stops_at_one() {
    near(ln_bonferroni(0.01f64.ln(), 20).exp(), 0.2);
    near(ln_bonferroni(0.2f64.ln(), 20).exp(), 1.0);
    near(ln_bonferroni(0.2f64.ln(), 1).exp(), 0.2);
}

#[test]
fn benjamini_hochberg_gives_each_value_the_smallest_adjusted_one_at_or_after_its_rank() {
    let adjusted = |p: &[f64]| -> Vec<f64> {
        let logs: Vec<f64> = p.iter().map(|p| p.ln()).collect();
        ln_benjamini_hochberg(&logs)
            .iter()
            .map(|q| q.exp())
            .collect()
    };
    // ranks: 0.005, 0.01, 0.03, 0.04 give 0.02, 0.02, 0.04, 0.04
    for (got, want) in adjusted(&[0.01, 0.04, 0.03, 0.005])
        .iter()
        .zip([0.02, 0.04, 0.04, 0.02])
    {
        near(*got, want);
    }
    // the second value alone would be 0.9, and 0.5 * 3 / 3 comes before it
    for (got, want) in adjusted(&[0.45, 0.5, 0.4]).iter().zip([0.5, 0.5, 0.5]) {
        near(*got, want);
    }
    assert_eq!(adjusted(&[0.9, 1.0]), vec![1.0, 1.0]);
    assert!(ln_benjamini_hochberg(&[]).is_empty());
}

#[test]
fn a_p_value_too_small_for_a_number_is_still_told_from_a_larger_one() {
    let f = LnFactorials::new(1100);
    // 550 isolates with gene and trait and 550 with neither: two tables of C(1100, 550) are as likely, about e^-758
    let perfect = ln_fisher(&f, &table(550, 0, 0, 550));
    let but_one = ln_fisher(&f, &table(549, 1, 1, 549));
    assert!(perfect > -760.0 && perfect < -756.0, "{perfect}");
    assert!(perfect < but_one && but_one < -709.0, "{but_one}");
    assert_eq!(perfect.exp(), 0.0);
}

#[test]
fn a_table_is_counted_from_the_isolates_that_have_the_trait_measured() {
    let present = [true, true, true, false, false, false, true];
    let measured = [
        Some(true),
        Some(true),
        Some(false),
        Some(true),
        Some(false),
        Some(false),
        None,
    ];
    assert_eq!(Table::count(&present, measured), table(2, 1, 1, 2));
}

#[test]
fn sensitivity_specificity_and_the_odds_ratio() {
    let t = table(8, 2, 1, 9);
    near(t.sensitivity(), 800.0 / 9.0);
    near(t.specificity(), 900.0 / 11.0);
    near(t.odds_ratio(), 36.0);
    assert!(table(3, 0, 1, 4).odds_ratio().is_infinite());
    near(table(0, 3, 4, 1).odds_ratio(), 0.0);
}
