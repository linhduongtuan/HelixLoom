//! What a page sends the worker that works for it and what the worker sends back: bytes. Writing and reading them is the same on
//! every target, so it is tested on a desktop.

use super::{Aligner, Answer, Work};
use crate::pipeline::steps::{Aligned, Named, Primers, Tree};
use crate::pipeline::{Available, Choice, Outcome};
use crate::remote::tasks;
use crate::remote::wire::{meta, Container};
use crate::seq::estimate::{Analysis, Estimate, EstimateOptions};
use crate::seq::msa::Msa;
use crate::seq::newick::NwTree;
use crate::seq::tree::{DistanceModel, Node};
use crate::ui::windows::tree::Built;
use std::collections::HashMap;

const NOT_WORK: &str = "What the worker was asked did not come through whole.";
const NOT_AN_ANSWER: &str = "What the worker answered did not come through whole.";

/// The sequences as two sections: how long each name and each sequence is, and then all of them end to end. Nothing is
/// trimmed or escaped, so a name comes back as it was.
fn with_sequences(c: Container, seqs: &[Named]) -> Container {
    let mut lengths = String::new();
    let mut bytes = Vec::new();
    for (name, seq) in seqs {
        lengths += &format!("{} {}\n", name.len(), seq.len());
        bytes.extend(name.as_bytes());
        bytes.extend(seq);
    }
    c.with("lengths", lengths).with("bytes", bytes)
}

fn sequences_of(c: &Container) -> Result<Vec<Named>, String> {
    let bad = || "The sequences did not come through whole.".to_string();
    let mut rest = c.bytes("bytes").ok_or_else(bad)?;
    let mut seqs = Vec::new();
    for line in c.text("lengths").ok_or_else(bad)?.lines() {
        let (name, seq) = line.split_once(' ').ok_or_else(bad)?;
        let name: usize = name.parse().map_err(|_| bad())?;
        let seq: usize = seq.parse().map_err(|_| bad())?;
        if name > rest.len() || seq > rest.len() - name {
            return Err(bad());
        }
        let (name, after) = rest.split_at(name);
        let (seq, after) = after.split_at(seq);
        let name = String::from_utf8(name.to_vec()).map_err(|_| bad())?;
        seqs.push((name, seq.to_vec()));
        rest = after;
    }
    if rest.is_empty() {
        Ok(seqs)
    } else {
        Err(bad())
    }
}

fn method_lines(o: &EstimateOptions) -> String {
    format!(
        "analysis={}\nmodel={}\nbootstrap={}\ngenerations={}\n",
        o.analysis.name(),
        tasks::model_name(o.model),
        o.bootstrap,
        o.generations
    )
}

fn number(m: &HashMap<&str, &str>, key: &str) -> Result<usize, String> {
    let value = m.get(key).and_then(|v| v.parse().ok());
    value.ok_or_else(|| NOT_WORK.to_string())
}

fn method_of(m: &HashMap<&str, &str>) -> Result<EstimateOptions, String> {
    Ok(EstimateOptions {
        analysis: m
            .get("analysis")
            .and_then(|a| Analysis::from_name(a))
            .ok_or(NOT_WORK)?,
        model: DistanceModel::ALL
            .into_iter()
            .find(|d| m.get("model") == Some(&tasks::model_name(*d)))
            .ok_or(NOT_WORK)?,
        bootstrap: number(m, "bootstrap")?,
        generations: number(m, "generations")?,
    })
}

/// What the page sends the worker.
pub fn ask(work: &Work) -> Vec<u8> {
    let with_meta = |text: String| Container::new().with("meta", text);
    match work {
        Work::Align(seqs, aligner) => {
            let engine = match aligner {
                Aligner::CentreStar => tasks::align_meta(false, None),
                Aligner::Progressive(options) => tasks::align_meta(false, Some(options)),
                Aligner::Squint => "engine=squint\n".to_string(),
            };
            with_sequences(with_meta(format!("work=align\n{engine}")), seqs)
        }
        Work::Tree(msa, options) => {
            let rows: Vec<Named> = msa.names.iter().cloned().zip(msa.rows.clone()).collect();
            let c = with_meta(format!("work=tree\n{}", method_lines(options)));
            with_sequences(c, &rows)
        }
        Work::AlignAndTree(seqs, options) => {
            let c = with_meta(format!("work=align-tree\n{}", method_lines(options)));
            with_sequences(c, seqs)
        }
        Work::Pipeline {
            seqs,
            target,
            settings,
            choice,
            // the programs of a computer: a worker has none
            available: _,
        } => {
            let target = target.map_or(String::new(), |(a, n)| format!("{a},{n}"));
            let c = with_meta(format!(
                "work=pipeline\nalign={}\ntree={}\nprimers={}\nuse_installed={}\nbootstrap={}\ntarget={target}\n",
                u8::from(choice.align),
                u8::from(choice.tree),
                u8::from(choice.primers),
                u8::from(choice.use_installed),
                choice.bootstrap
            ));
            with_sequences(c.with("settings", tasks::settings_text(settings)), seqs)
        }
    }
    .encode()
}

/// The work that the bytes of `ask` say.
fn asked(bytes: &[u8]) -> Result<Work, String> {
    let c = Container::decode(bytes)?;
    let m = meta(c.require("meta")?);
    let seqs = sequences_of(&c)?;
    let yes = |key: &str| m.get(key) == Some(&"1");
    Ok(match m.get("work").copied() {
        Some("align") => Work::Align(
            seqs,
            match m.get("engine").copied() {
                Some("builtin") => Aligner::CentreStar,
                Some("progressive") => Aligner::Progressive(tasks::progressive_options(&m)),
                Some("squint") => Aligner::Squint,
                _ => return Err(NOT_WORK.into()),
            },
        ),
        Some("tree") => {
            let (names, rows) = seqs.into_iter().unzip();
            Work::Tree(Msa { names, rows }, method_of(&m)?)
        }
        Some("align-tree") => Work::AlignAndTree(seqs, method_of(&m)?),
        Some("pipeline") => Work::Pipeline {
            seqs,
            target: match m.get("target").copied().unwrap_or("") {
                "" => None,
                t => Some(
                    t.split_once(',')
                        .and_then(|(a, n)| Some((a.parse().ok()?, n.parse().ok()?)))
                        .ok_or(NOT_WORK)?,
                ),
            },
            settings: Box::new(tasks::settings_parse(c.require("settings")?)?),
            choice: Choice {
                align: yes("align"),
                tree: yes("tree"),
                primers: yes("primers"),
                use_installed: yes("use_installed"),
                bootstrap: number(&m, "bootstrap")?,
            },
            available: Available::default(),
        },
        _ => return Err(NOT_WORK.into()),
    })
}

fn with_alignment(c: Container, a: &Aligned) -> Container {
    let c = c.with("engine", a.engine.as_str());
    with_sequences(c.with("seconds", a.seconds.to_string()), &a.rows)
}

fn seconds_of(c: &Container, name: &str) -> Result<f64, String> {
    c.require(name)?
        .parse()
        .map_err(|_| NOT_AN_ANSWER.to_string())
}

fn alignment_of(c: &Container) -> Result<Aligned, String> {
    Ok(Aligned {
        rows: sequences_of(c)?,
        engine: c.require("engine")?.to_string(),
        seconds: seconds_of(c, "seconds")?,
    })
}

fn lines_of(c: &Container, name: &str) -> Result<Vec<String>, String> {
    Ok(c.require(name)?.lines().map(str::to_string).collect())
}

fn node_of(newick: &str) -> Result<Node, String> {
    let trees = NwTree::parse_all(newick)?;
    let first = trees.first().map(NwTree::to_node);
    first.ok_or_else(|| NOT_AN_ANSWER.to_string())
}

/// What the worker sends back: what the work gave, or why it gave nothing. A tree goes as the text that reads back as exactly
/// that tree, as one from a workstation does.
fn tell(answer: &Result<Answer, String>) -> Vec<u8> {
    let of = |kind: &str| Container::new().with("answer", kind);
    match answer {
        Err(why) => Container::new().with("error", why.as_str()),
        Ok(Answer::Aligned(a)) => with_alignment(of("aligned"), a),
        Ok(Answer::Tree(e)) => of("tree")
            .with("newick", e.tree.newick_exact())
            .with("details", e.details.join("\n")),
        Ok(Answer::Built(b)) => {
            let c = of("built").with("details", b.details.join("\n"));
            match &b.tree {
                Ok(tree) => c.with("newick", tree.newick_exact()),
                Err(why) => c.with("no_tree", why.as_str()),
            }
        }
        Ok(Answer::Pipeline(o)) => {
            let mut c = of("pipeline").with("log", o.log.join("\n"));
            if let Some(a) = &o.aligned {
                c = with_alignment(c, a);
            }
            if let Some(t) = &o.tree {
                c = c
                    .with("newick", t.newick.as_str())
                    .with("tree_engine", t.engine.as_str())
                    .with("model", t.model.as_str())
                    .with("tree_seconds", t.seconds.to_string());
                if let Some(l) = t.ln_likelihood {
                    c = c.with("ln_likelihood", l.to_string());
                }
            }
            if let Some(p) = &o.primers {
                c = c
                    .with("primer_engine", p.engine.as_str())
                    .with("primer_seconds", p.seconds.to_string())
                    .with("primers", tasks::primer_rows(p));
            }
            c
        }
    }
    .encode()
}

/// What the worker answers to what it was sent.
pub fn answer(bytes: &[u8]) -> Vec<u8> {
    tell(&asked(bytes).and_then(|work| work.run()))
}

fn tree_step_of(c: &Container, newick: &str) -> Result<Tree, String> {
    let ln_likelihood = match c.text("ln_likelihood") {
        None => None,
        Some(l) => Some(l.parse().map_err(|_| NOT_AN_ANSWER.to_string())?),
    };
    Ok(Tree {
        newick: newick.to_string(),
        engine: c.require("tree_engine")?.to_string(),
        model: c.require("model")?.to_string(),
        ln_likelihood,
        seconds: seconds_of(c, "tree_seconds")?,
    })
}

fn primers_of(c: &Container, rows: &str) -> Result<Primers, String> {
    Ok(Primers {
        pairs: tasks::parse_primer_rows(rows)?,
        engine: c.require("primer_engine")?.to_string(),
        seconds: seconds_of(c, "primer_seconds")?,
    })
}

/// The worker's answer, as the page takes it.
pub fn read(answered: &[u8]) -> Result<Answer, String> {
    let c = Container::decode(answered)?;
    if let Some(why) = c.text("error") {
        return Err(why.to_string());
    }
    Ok(match c.require("answer")? {
        "aligned" => Answer::Aligned(alignment_of(&c)?),
        "tree" => Answer::Tree(Estimate {
            tree: node_of(c.require("newick")?)?,
            details: lines_of(&c, "details")?,
        }),
        "built" => Answer::Built(Built {
            details: lines_of(&c, "details")?,
            tree: match c.text("no_tree") {
                Some(why) => Err(why.to_string()),
                None => Ok(node_of(c.require("newick")?)?),
            },
        }),
        "pipeline" => {
            let aligned = c.bytes("bytes").map(|_| alignment_of(&c)).transpose()?;
            let tree = c.text("newick").map(|t| tree_step_of(&c, t)).transpose()?;
            let primers = c.text("primers").map(|p| primers_of(&c, p)).transpose()?;
            Answer::Pipeline(Outcome {
                log: lines_of(&c, "log")?,
                aligned,
                tree,
                primers,
            })
        }
        _ => return Err(NOT_AN_ANSWER.into()),
    })
}

#[cfg(all(test, not(target_arch = "wasm32")))]
mod tests {
    use super::super::Aligner;
    use super::*;
    use crate::pipeline::steps::Named;
    use crate::pipeline::{Available, Choice};
    use crate::remote::wire::Container;
    use crate::seq::clustal;
    use crate::seq::estimate::{Analysis, EstimateOptions};
    use crate::seq::msa::Msa;
    use crate::seq::primer3::Settings;
    use crate::seq::tree::DistanceModel;

    /// `n` sequences of `length` bases that are related: one made up, and copies of it with a few bases changed. The first
    /// names are ones that a FASTA file or a Newick text would not give back as they are.
    fn family(n: usize, length: usize) -> Vec<Named> {
        let mut state = 7u64;
        let mut next = |below: usize| {
            state = state
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (state >> 33) as usize % below
        };
        let first: Vec<u8> = (0..length).map(|_| b"ACGT"[next(4)]).collect();
        let odd = [" first  one |x ", "it's (odd):1", "zweite\u{a0}Sequenz\tb"];
        (0..n)
            .map(|k| {
                let mut seq = first.clone();
                for _ in 0..length / 12 {
                    let at = next(length);
                    seq[at] = b"ACGT"[next(4)];
                }
                let name = odd
                    .get(k)
                    .map_or_else(|| format!("s{k}"), |s| s.to_string());
                (name, seq)
            })
            .collect()
    }

    fn msa(n: usize) -> Msa {
        let (names, rows) = family(n, 240).into_iter().unzip();
        Msa { names, rows }
    }

    fn method(analysis: Analysis) -> EstimateOptions {
        EstimateOptions {
            analysis,
            model: DistanceModel::JukesCantor,
            bootstrap: 25,
            generations: 1_000,
        }
    }

    fn pipeline() -> Work {
        Work::Pipeline {
            seqs: family(5, 600),
            target: Some((280, 30)),
            settings: Box::new(Settings {
                opt_tm: 59.5,
                num_return: 3,
                product_min: 120,
                ..Settings::default()
            }),
            choice: Choice {
                align: true,
                tree: true,
                primers: true,
                use_installed: false,
                bootstrap: 7,
            },
            available: Available::default(),
        }
    }

    /// What `work` gives here, and the same answer after it has been to the page as bytes.
    fn here_and_back(work: &Work) -> (Answer, Answer) {
        let here = work.run();
        let back = read(&tell(&here)).expect("an answer that reads");
        (here.expect("an answer"), back)
    }

    #[test]
    fn what_a_worker_is_asked_arrives_as_it_was_asked() {
        // none of the settings is the usual one, so that one that did not travel would show
        let unusual = clustal::Options {
            guide: clustal::Guide::Upgma,
            free_end_gaps: true,
            refine: 0,
            fast: true,
        };
        assert_ne!(unusual, clustal::Options::default());
        let mut all = vec![
            Work::Align(family(4, 90), Aligner::CentreStar),
            Work::Align(family(4, 90), Aligner::Progressive(unusual)),
            Work::Align(family(4, 90), Aligner::Squint),
            Work::Align(vec![("nothing".into(), Vec::new())], Aligner::Squint),
            Work::Align(Vec::new(), Aligner::CentreStar),
            pipeline(),
        ];
        for analysis in [
            Analysis::NeighborJoining,
            Analysis::Upgma,
            Analysis::Likelihood,
            Analysis::Bayesian,
        ] {
            for model in DistanceModel::ALL {
                let options = EstimateOptions {
                    model,
                    ..method(analysis)
                };
                all.push(Work::Tree(msa(5), options));
                all.push(Work::AlignAndTree(family(5, 90), options));
            }
        }
        if let Work::Pipeline { mut choice, .. } = pipeline() {
            (choice.align, choice.primers, choice.use_installed) = (false, false, true);
            all.push(Work::Pipeline {
                seqs: family(2, 90),
                target: None,
                settings: Box::default(),
                choice,
                available: Available::default(),
            });
        }
        for work in all {
            assert_eq!(asked(&ask(&work)).expect("work that reads"), work);
        }
    }

    #[test]
    fn a_worker_is_told_of_no_programs() {
        let mut work = pipeline();
        if let Work::Pipeline { available, .. } = &mut work {
            available.mafft = Some(crate::pipeline::tools::Installed {
                path: "/somewhere/mafft".into(),
                version: "7".into(),
            });
        }
        assert_eq!(asked(&ask(&work)).expect("work that reads"), pipeline());
    }

    #[test]
    fn an_alignment_comes_back_as_it_was_made() {
        for aligner in [
            Aligner::CentreStar,
            Aligner::Progressive(clustal::Options::default()),
            Aligner::Squint,
        ] {
            let (here, back) = here_and_back(&Work::Align(family(4, 120), aligner));
            let (here, back) = (
                here.into_aligned().expect("an alignment"),
                back.into_aligned().expect("an alignment"),
            );
            assert_eq!(back.rows, here.rows);
            assert_eq!(back.engine, here.engine);
            assert_eq!(back.seconds, here.seconds);
        }
    }

    #[test]
    fn a_tree_of_every_method_comes_back_as_it_was_made() {
        for analysis in [
            Analysis::NeighborJoining,
            Analysis::Upgma,
            Analysis::Likelihood,
            Analysis::Bayesian,
        ] {
            let (here, back) = here_and_back(&Work::Tree(msa(6), method(analysis)));
            let (here, back) = (
                here.into_tree().expect("a tree"),
                back.into_tree().expect("a tree"),
            );
            assert_eq!(back.tree.newick_exact(), here.tree.newick_exact());
            assert_eq!(back.tree, here.tree, "{analysis:?}");
            assert_eq!(back.details, here.details);
        }
    }

    #[test]
    fn the_windows_build_comes_back_with_its_lines_whether_it_made_a_tree_or_not() {
        let made = Work::AlignAndTree(family(5, 180), method(Analysis::NeighborJoining));
        // two sequences are too few for a likelihood tree: the line about the alignment is there all the same
        let not_made = Work::AlignAndTree(family(2, 180), method(Analysis::Likelihood));
        for (work, a_tree) in [(made, true), (not_made, false)] {
            let (here, back) = here_and_back(&work);
            let (here, back) = (
                here.into_built().expect("a build"),
                back.into_built().expect("a build"),
            );
            assert_eq!(here.tree.is_ok(), a_tree);
            assert_eq!(back.tree, here.tree);
            assert!(!here.details.is_empty());
            assert_eq!(back.details, here.details);
        }
    }

    #[test]
    fn a_pipeline_run_comes_back_with_all_three_of_its_results() {
        let (here, back) = here_and_back(&pipeline());
        let (here, back) = (
            here.into_outcome().expect("a run"),
            back.into_outcome().expect("a run"),
        );
        assert_eq!(back.log, here.log);
        let (a, b) = (
            here.aligned.expect("an alignment"),
            back.aligned.expect("an alignment"),
        );
        assert_eq!((b.rows, b.engine, b.seconds), (a.rows, a.engine, a.seconds));
        let (a, b) = (here.tree.expect("a tree"), back.tree.expect("a tree"));
        assert!(a.ln_likelihood.is_some());
        assert_eq!(
            (b.newick, b.engine, b.model, b.ln_likelihood, b.seconds),
            (a.newick, a.engine, a.model, a.ln_likelihood, a.seconds)
        );
        let (a, b) = (
            here.primers.expect("primers"),
            back.primers.expect("primers"),
        );
        assert!(!a.pairs.is_empty());
        assert_eq!(
            (b.pairs, b.engine, b.seconds),
            (a.pairs, a.engine, a.seconds)
        );
    }

    #[test]
    fn a_pipeline_run_comes_back_without_the_steps_it_was_not_asked_for() {
        let mut work = pipeline();
        if let Work::Pipeline { choice, .. } = &mut work {
            (choice.align, choice.tree) = (false, false);
        }
        let (_, back) = here_and_back(&work);
        let back = back.into_outcome().expect("a run");
        assert!(back.aligned.is_none() && back.tree.is_none() && back.primers.is_some());
    }

    #[test]
    fn a_refusal_comes_back_in_its_own_words() {
        let refused = [
            Work::Align(
                family(1, 90),
                Aligner::Progressive(clustal::Options::default()),
            ),
            Work::Align(
                vec![
                    ("clean".into(), b"MKTAYIAKQRQISFVK".to_vec()),
                    (
                        "copied".into(),
                        "MKTAYIAK\u{a0}QRQISFVK".as_bytes().to_vec(),
                    ),
                ],
                Aligner::Squint,
            ),
            Work::Tree(msa(2), method(Analysis::Likelihood)),
        ];
        for work in refused {
            let here = work.run().err().expect("a refusal");
            let back = read(&answer(&ask(&work))).err().expect("a refusal");
            assert_eq!(back, here);
        }
    }

    #[test]
    fn bytes_that_did_not_come_through_whole_are_an_error_and_never_a_panic() {
        let work = Work::Align(family(2, 24), Aligner::CentreStar);
        let whole = ask(&work);
        for k in 0..whole.len() {
            assert!(read(&answer(&whole[..k])).is_err(), "asked, cut at {k}");
        }
        for work in [work, Work::Tree(msa(4), method(Analysis::NeighborJoining))] {
            let whole = tell(&work.run());
            // (the last byte only closes the last section)
            for k in 0..whole.len() - 1 {
                assert!(read(&whole[..k]).is_err(), "told, cut at {k}");
            }
        }
        for (lengths, bytes) in [
            ("1 999\n", "a"),
            ("999 1\n", "a"),
            ("1 18446744073709551615\n", "a"),
            ("1\n", "a"),
            ("x y\n", "a"),
            ("1 1\n", "a sequence and more"),
        ] {
            let bad = Container::new()
                .with("meta", "work=align\nengine=squint\n")
                .with("lengths", lengths)
                .with("bytes", bytes)
                .encode();
            let why = read(&answer(&bad)).err().expect(lengths);
            assert!(
                why.contains("did not come through whole"),
                "{lengths}: {why}"
            );
        }
    }
}
