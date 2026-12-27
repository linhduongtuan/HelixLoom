use super::*;
use crate::seq::severus::input::{Row, Secondary};

#[test]
fn quantiles_and_the_n90_are_taken_as_numpy_and_severus_take_them() {
    // values 0, 0, 10: the 0.95 quantile lies nine tenths of the way from the second to the third
    let mut counts = vec![0u64; 11];
    (counts[0], counts[10]) = (2, 1);
    assert!((quantile_of(&counts, 0.95).unwrap() - 9.0).abs() < 1e-9);
    assert_eq!(quantile_of(&[0, 0], 0.5), None);
    assert_eq!(crate::seq::severus::median(&mut [8, 1, 4, 2]), 3);
    // 9000 of 10000 bases are in the first nine; the tenth takes the sum past nine tenths
    let mut lengths = vec![1000; 10];
    assert_eq!(n90(&mut lengths), Some(1000));
    assert_eq!(n90(&mut [10, 1000, 500]), Some(500));
    assert_eq!(n90(&mut []), None);
}

#[test]
fn reads_over_a_place_are_those_that_go_on_both_sides_of_it() {
    let row = |start, end, hp| Row {
        sample: 0,
        read: u64::from(start),
        contig: 0,
        start,
        end,
        read_len: end - start,
        aligned: end - start,
        mm: 0,
        mapq: 60,
        hp,
        split: false,
    };
    let secondary = |start, end| Secondary {
        sample: 0,
        read: 0,
        contig: 0,
        start,
        end,
    };
    let mut data = Data {
        rows: vec![row(100, 5000, 0), row(5000, 9000, 0), row(4000, 6000, 2)],
        secondary: vec![
            secondary(4960, 8000),
            secondary(1000, 5040),
            secondary(100, 9000),
            secondary(6000, 7000),
        ],
        ..Data::default()
    };
    let depth = label(&mut data, 1, &Options::default());
    // the reads that end and start at 5000 do not lie over it
    let at = depth.counts(0, 0, 5000);
    assert_eq!(at.hp, [0, 0, 1]);
    assert_eq!((at.sec_start, at.sec_end, at.sec_all), (1, 1, 3));
    assert_eq!(depth.counts(0, 0, 4999).hp, [1, 0, 1]);
    assert_eq!(depth.counts(1, 0, 4999).hp, [0, 0, 0]);
}
