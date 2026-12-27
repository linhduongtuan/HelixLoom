//! Measurements, not tests: each is `#[ignore]` and prints what it finds (`cargo test --release NAME -- --ignored --nocapture`). They
//! gave the numbers of `docs/TREES.md`: the time of the search at several sizes, the likelihood it reaches against the older search on
//! simulated alignments, and what a cap on the number of climbs costs.

use super::*;
use crate::seq::likelihood::tests::random_case;
use crate::seq::likelihood::{
    improve_topology, ml_tree_with, optimize_edges, rate_matrix, sites as columns_of, Climb,
};

#[test]
#[ignore = "timing: SEARCH_TIMING=100:3000:0 cargo test --release timing_of_the_search -- --ignored --nocapture (tips:columns:also the older search 1/0, a comma between cases)"]
fn timing_of_the_search() {
    let wanted = std::env::var("SEARCH_TIMING").unwrap_or_else(|_| "10:1000:1,40:2000:1".into());
    for case in wanted.split(',') {
        let parts: Vec<usize> = case.split(':').filter_map(|p| p.parse().ok()).collect();
        let (tips, columns, older) = (parts[0], parts[1], parts[2] == 1);
        let (_, msa) = random_case(tips, columns, 99);
        let patterns = columns_of(&msa).map_or(0, |s| s.patterns.len());
        let run = |how: Climb| {
            let begin = std::time::Instant::now();
            let found = ml_tree_with(&msa, |_| None, how).expect("a tree");
            (begin.elapsed().as_secs_f64(), found)
        };
        let (seconds, found) = run(Climb::Stochastic);
        println!(
            "{tips} tips x {columns} columns ({patterns} patterns): new {seconds:.1} s, ln L {:.3}; {}",
            found.best.ln_l, found.search
        );
        if older {
            let (seconds, found) = run(Climb::OneAtATime);
            println!("    older {seconds:.1} s, ln L {:.3}", found.best.ln_l);
        }
    }
}

#[test]
#[ignore = "measurement: cargo test --release the_search_against_the_older_one_on_simulated_alignments -- --ignored --nocapture"]
fn the_search_against_the_older_one_on_simulated_alignments() {
    let (mut higher, mut equal, mut lower) = (0, 0, 0);
    let (mut new_seconds, mut old_seconds) = (0.0, 0.0);
    for case in 0..20u64 {
        let tips = 20 + (case as usize * 2) % 41;
        let (_, msa) = random_case(tips, 1000, 500 + case);
        let time = |how: Climb| {
            let begin = std::time::Instant::now();
            let found = ml_tree_with(&msa, |_| None, how).expect("a tree");
            (begin.elapsed().as_secs_f64(), found)
        };
        let (s_new, new) = time(Climb::Stochastic);
        let (s_old, old) = time(Climb::OneAtATime);
        let diff = new.best.ln_l - old.best.ln_l;
        match diff {
            d if d > 0.01 => higher += 1,
            d if d < -0.01 => lower += 1,
            _ => equal += 1,
        }
        new_seconds += s_new;
        old_seconds += s_old;
        println!(
            "case {case}: {tips} tips, new {:.3} ({s_new:.1} s), older {:.3} ({s_old:.1} s), difference {diff:+.3}; {}",
            new.best.ln_l, old.best.ln_l, new.search
        );
    }
    println!(
        "higher {higher}, equal {equal}, lower {lower}; time {new_seconds:.0} s against {old_seconds:.0} s ({:.1} times)",
        new_seconds / old_seconds
    );
}

#[test]
#[ignore = "measurement: cargo test --release what_a_cap_on_the_climbs_costs -- --ignored --nocapture"]
fn what_a_cap_on_the_climbs_costs() {
    use crate::seq::likelihood::{fit, Kind};
    use crate::seq::tree::{msa_distances, neighbor_joining, DistanceModel};
    for (tips, case) in [(48usize, 14u64), (54, 17), (58, 19)] {
        let (_, msa) = random_case(tips, 1000, 500 + case);
        let sites = columns_of(&msa).expect("columns");
        let d = msa_distances(&msa, DistanceModel::Kimura2).expect("distances");
        let node = neighbor_joining(&msa.names, &d).expect("a tree");
        let mut start = Tree::from_node(&node, &msa.names).expect("a tree");
        let model = fit(Kind::Hky85, &mut start, &sites);
        let q = rate_matrix(model.kappa, &model.freqs);
        for cap in [1usize, 5, 10, 20, 40, 80, 1000] {
            let mut tree = start.clone();
            let begin = std::time::Instant::now();
            let settings = Settings {
                climbs: cap,
                ..Settings::for_size(tips, sites.patterns.len())
            };
            let found = search(&mut tree, &sites, &q, &model.freqs, &settings);
            println!(
                "{tips} tips, at most {cap} climbs: ln L {:.3} in {:.1} s ({})",
                found.ln_l,
                begin.elapsed().as_secs_f64(),
                found.report.split(": ").nth(1).unwrap_or("")
            );
        }
    }
}

#[test]
#[ignore = "measurement: FIRST_CLIMB=100:3000 cargo test --release one_climb_against_the_older_climb -- --ignored --nocapture"]
fn one_climb_against_the_older_climb() {
    use crate::seq::likelihood::{fit, Kind};
    use crate::seq::tree::{msa_distances, neighbor_joining, DistanceModel};
    let wanted = std::env::var("FIRST_CLIMB").unwrap_or_else(|_| "40:2000".into());
    for case in wanted.split(',') {
        let parts: Vec<usize> = case.split(':').filter_map(|p| p.parse().ok()).collect();
        let (tips, columns) = (parts[0], parts[1]);
        let (_, msa) = random_case(tips, columns, 99);
        let sites = columns_of(&msa).expect("columns");
        let d = msa_distances(&msa, DistanceModel::Kimura2).expect("distances");
        let node = neighbor_joining(&msa.names, &d).expect("a tree");
        let mut start = Tree::from_node(&node, &msa.names).expect("a tree");
        let model = fit(Kind::Hky85, &mut start, &sites);
        let q = rate_matrix(model.kappa, &model.freqs);
        let mut tree = start.clone();
        let begin = std::time::Instant::now();
        let settings = Settings {
            climbs: 1,
            ..Settings::for_size(tips, sites.patterns.len())
        };
        let found = search(&mut tree, &sites, &q, &model.freqs, &settings);
        println!(
            "{tips} tips: one climb {:.3} in {:.1} s",
            found.ln_l,
            begin.elapsed().as_secs_f64()
        );
        let mut older = start.clone();
        let begin = std::time::Instant::now();
        improve_topology(&mut older, &sites, &q, &model.freqs);
        let edges = older.edges();
        optimize_edges(&mut older, &edges, 2, &sites, &q, &model.freqs);
        println!(
            "{tips} tips: older climb {:.3} in {:.1} s",
            older.ln_likelihood(&sites, &q, &model.freqs),
            begin.elapsed().as_secs_f64()
        );
    }
}
