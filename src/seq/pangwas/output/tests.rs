use super::*;
use crate::seq::pangwas::pairs::Pairs;
use crate::seq::pangwas::stats::Table;
use crate::seq::pangwas::{Hit, Pairwise};

fn hit() -> Hit {
    Hit {
        gene: "tetA".into(),
        other: "group_1".into(),
        annotation: "pump, \"class A\"".into(),
        table: Table {
            with_present: 8,
            without_present: 2,
            with_absent: 1,
            without_absent: 9,
        },
        ln_p: 0.0054776f64.ln(),
        ln_bonferroni: 0.0,
        ln_benjamini: 0.0000028351f64.ln(),
        pairwise: Some(Pairwise {
            pairs: Pairs {
                total: 7,
                supporting: 6,
                opposing: 1,
            },
            best_p: 0.125,
            worst_p: 0.125,
            entire_p: 0.125,
        }),
        empirical: Some(0.001),
    }
}

#[test]
fn the_columns_are_those_of_scoarys_results_file() {
    let text = table(&[hit()], ',');
    let mut lines = text.lines();
    assert_eq!(
        lines.next().unwrap(),
        "Gene,Non-unique gene name,Annotation,Number_pos_present_in,Number_neg_present_in,Number_pos_not_present_in,\
         Number_neg_not_present_in,Sensitivity,Specificity,Odds_ratio,p_value,Bonferroni_p,Benjamini_H_p,\
         Max_pairwise_comparisons,Max_supporting_pairs,Max_opposing_pairs,Best_pairwise_comp_p,Worst_pairwise_comp_p,\
         Empirical_p"
    );
    assert_eq!(
        lines.next().unwrap(),
        "tetA,group_1,\"pump, \"\"class A\"\"\",8,2,1,9,88.89,81.82,36.0000,0.005478,1.000000,2.835100e-6,\
         7,6,1,0.125000,0.125000,0.001000"
    );
    assert_eq!(lines.next(), None);
    assert!(text.ends_with('\n'));
}

#[test]
fn what_was_not_worked_out_is_left_empty_and_an_endless_odds_ratio_is_inf() {
    let bare = Hit {
        table: Table {
            with_present: 2,
            without_present: 0,
            with_absent: 0,
            without_absent: 2,
        },
        pairwise: None,
        empirical: None,
        annotation: String::new(),
        ..hit()
    };
    let text = table(&[bare], ',');
    assert!(
        text.lines()
            .nth(1)
            .unwrap()
            .ends_with(",100.00,100.00,inf,0.005478,1.000000,2.835100e-6,,,,,,"),
        "{text}"
    );
    assert_eq!(table(&[], ',').lines().count(), 1);
}

#[test]
fn the_delimiter_is_the_one_asked_for_and_fields_that_hold_it_are_quoted() {
    let h = Hit {
        gene: "a\tb".into(),
        other: "two\nlines".into(),
        annotation: "a, b".into(),
        ..hit()
    };
    let text = table(&[h], '\t');
    let body = text.split_once('\n').unwrap().1;
    assert!(
        body.starts_with("\"a\tb\"\t\"two\nlines\"\ta, b\t8\t"),
        "{body}"
    );
}

#[test]
fn a_trait_name_makes_a_plain_file_name() {
    assert_eq!(
        file_name("Tetracycline_resistance"),
        "Tetracycline_resistance"
    );
    assert_eq!(file_name("MIC >= 16 (mg/L)"), "MIC____16__mg_L_");
    assert_eq!(file_name("../../etc/passwd"), "___.._etc_passwd");
    assert_eq!(file_name(".hidden"), "_hidden");
    assert_eq!(file_name("a.b-c"), "a.b-c");
    assert_eq!(file_name(""), "trait");
}

#[test]
fn a_p_value_too_small_for_a_number_is_written_from_its_logarithm() {
    let tiny = |mantissa: f64, exponent: f64| mantissa.ln() + exponent * std::f64::consts::LN_10;
    let h = Hit {
        ln_p: tiny(3.2, -330.0),
        ln_bonferroni: tiny(9.999_999_9, -301.0),
        ln_benjamini: tiny(1.5, -200.0),
        ..hit()
    };
    let text = table(&[h], ',');
    assert!(
        text.contains(",3.200000e-330,1.000000e-300,1.500000e-200,"),
        "{text}"
    );
}

#[test]
fn a_column_name_that_holds_the_delimiter_is_quoted_in_the_header_too() {
    let head = table(&[], ' ');
    assert!(
        head.starts_with("Gene \"Non-unique gene name\" Annotation Number_pos_present_in"),
        "{head}"
    );
}

#[test]
fn a_long_trait_name_makes_a_file_name_that_a_computer_takes() {
    assert_eq!(file_name(&"a".repeat(300)), "a".repeat(200));
    assert_eq!(file_name(&"\u{e9}".repeat(300)), "_".repeat(200));
}
