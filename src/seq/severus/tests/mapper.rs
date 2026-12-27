//! From reads to calls: reads simulated from a genome with known changes, mapped with the program's own mapper.

use super::*;
use crate::seq::dna::revcom;
use crate::seq::minimap;
use crate::seq::variants::mapped::map_to_sam;
use crate::seq::variants::reads::Read;

/// `n` reads of 3000 to 9000 bases from anywhere on either strand, with 1 % of each kind of error.
fn reads(name: &str, genome: &[u8], n: usize, seed: u32) -> Vec<Read> {
    let mut r = sim::Rng::new(seed);
    (0..n)
        .map(|i| {
            let len = 3000 + r.below(6000);
            let start = r.below(genome.len() - len);
            let rev = r.chance(0.5);
            Read {
                name: format!("{name}{i}"),
                seq: sim::read(genome, start, len, rev, 0.01, &mut r),
                qual: Vec::new(),
            }
        })
        .collect()
}

fn mapped(reference: &[u8], reads: &[Read]) -> String {
    let o = minimap::Options {
        cigar: true,
        split: true,
        ..minimap::Options::default()
    };
    let targets = [("g".to_string(), reference.to_vec())];
    sam::write(&map_to_sam(&targets, reads, &o).unwrap())
}

/// POS, END and length of a record.
fn place(record: &[String]) -> (i64, i64, i64) {
    let field = |key: &str| {
        let found = record[7].split(';').find_map(|f| f.strip_prefix(key));
        found.map_or(0, |v| v.parse().unwrap())
    };
    (record[1].parse().unwrap(), field("END="), field("SVLEN="))
}

/// The genome with 1500 bases gone at 12000, 4000 turned round at 22000, 300 gone at 36000 and 250 new ones at 46000.
fn changed(reference: &[u8]) -> Vec<u8> {
    let inserted = sim::genome(250, 8);
    [
        &reference[..12_000],
        &reference[13_500..22_000],
        &revcom(&reference[22_000..26_000]),
        &reference[26_000..36_000],
        &reference[36_300..46_000],
        &inserted,
        &reference[46_000..],
    ]
    .concat()
}

#[test]
fn changes_planted_in_a_random_genome_are_found_through_the_mapper() {
    let reference = sim::genome(60_000, 7);
    let changed = changed(&reference);
    let mut tumour = reads("changed", &changed, 150, 1);
    tumour.extend(reads("same", &reference, 150, 2));
    let normal = reads("normal", &reference, 150, 3);
    let dir = Folder::new("mapper");
    let paths = [
        dir.put("tumour.sam", mapped(&reference, &tumour)),
        dir.put("normal.sam", mapped(&reference, &normal)),
    ];
    let o = Options {
        flank: 1000,
        ..Options::default()
    };
    let calls = call(&paths, true, None, &o).unwrap();
    let v = vcf(&calls, true);
    let said: Vec<String> = v
        .iter()
        .map(|r| {
            let (pos, end, length) = place(r);
            format!(
                "{} {pos} {end} {length} {}",
                r[4].chars().take(5).collect::<String>(),
                r[9]
            )
        })
        .collect();
    eprintln!("{said:#?}");
    // kind, POS, END (0 for an insertion), length, and how far each may be off
    let truth = [
        ("<DEL>", 12_000, 13_500, 1500),
        ("<INV>", 22_000, 26_000, 4000),
        ("<DEL>", 36_000, 36_300, 300),
        ("N", 46_000, 0, 250),
    ];
    assert_eq!(v.len(), truth.len(), "{:?}", filters(&calls));
    for (record, (kind, pos, end, length)) in v.iter().zip(truth) {
        let found = place(record);
        assert!(record[4].starts_with(kind), "{said:?}");
        assert!((found.0 - pos).abs() <= 30, "{said:?}");
        assert!((found.1 - end).abs() <= 30, "{said:?}");
        assert!((found.2 - length).abs() <= 30, "{said:?}");
        // one copy of two is changed
        let share: f64 = record[9].split(':').nth(1).unwrap().parse().unwrap();
        assert!((0.25..=0.8).contains(&share), "{said:?}");
        // and the normal sample has none of it
        assert!(record[10].starts_with("./."), "{record:?}");
    }
    // the same reads of the unchanged genome give nothing
    let unchanged = call(&paths[1..], false, None, &o).unwrap();
    assert!(
        vcf(&unchanged, false).is_empty(),
        "{:?}",
        filters(&unchanged)
    );
}
