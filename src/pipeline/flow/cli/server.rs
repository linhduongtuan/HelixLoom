//! `helixloom pipeline run … --server HOST:PORT`: the files are read here and sent, with the pipeline, to a workstation (`helixloom serve`);
//! it runs them, keeps the answers of the steps in a cache of its own, and sends the report back, which is then written as a run here is.

use crate::pipeline::flow::{Pipeline, Report, Value};
use crate::remote::cli::token_from;
use crate::remote::client::Remote;
use crate::remote::flow::FlowJob;
use crate::remote::tasks::{Request, Response};
use crate::remote::{clean_line, one_line};
use std::path::Path;

/// A step that reads a file named in its settings names one of this computer, and a workstation has no way to ask for it: such a pipeline
/// is run here.
pub fn keep_here_what_reads_files(p: &Pipeline) -> Result<(), String> {
    match p.steps.iter().position(|step| step.reads_a_file()) {
        Some(k) => Err(format!(
            "Step {} ({}) reads a file named in its settings, which is a file of this computer only: run the pipeline here, without --server.",
            k + 1,
            p.steps[k].name()
        )),
        None => Ok(()),
    }
}

/// A file whose name a message would change (a name with a tab, a line break or spaces at its ends) cannot be told apart there from the
/// name that comes back, so a run here is asked for instead of a run that renames it.
fn keep_names_that_travel(items: &[(String, Value)]) -> Result<(), String> {
    match items.iter().find(|(name, _)| clean_line(name) != *name) {
        Some((name, _)) => Err(format!(
            "The file {name:?} has a name that cannot be sent (spaces at its ends, or a tab or line break in it): rename it, or run the pipeline here, without --server."
        )),
        None => Ok(()),
    }
}

/// The report is written here, under the names of the files, so it must be about the files that were sent: a workstation that answers
/// for another name (`../../x`, `/etc/x`) is not believed.
fn keep_what_was_asked(sent: &[String], report: &Report) -> Result<(), String> {
    let known = |name: &String| sent.contains(name);
    if report.items.iter().all(|item| known(&item.name)) && report.left_out.iter().all(known) {
        Ok(())
    } else {
        Err(
            "The workstation answered for files that were not sent, so its report is not used."
                .into(),
        )
    }
}

/// Run the pipeline on `items` at the workstation `address`, and wait for its report. The token is read from the file, else from the
/// environment, and is not in any message that comes back.
pub fn run_there(
    address: &str,
    token_file: Option<&Path>,
    p: &Pipeline,
    items: Vec<(String, Value)>,
) -> Result<Report, String> {
    let token = token_from(token_file, |name| std::env::var(name).ok())?;
    let remote = Remote::new(address, &token)?;
    ask(p, items, |request, label| remote.run(request, label))
}

/// The request made, sent by `send`, and the report that comes back kept if it is about the files that were sent.
fn ask(
    p: &Pipeline,
    items: Vec<(String, Value)>,
    send: impl FnOnce(&Request, &str) -> Result<Response, String>,
) -> Result<Report, String> {
    keep_names_that_travel(&items)?;
    let label = one_line(&format!("{} on {} files", p.name, items.len()));
    let sent: Vec<String> = items.iter().map(|(name, _)| name.clone()).collect();
    let request = Request::Flow(FlowJob {
        pipeline: p.clone(),
        loci: items,
    });
    let report = send(&request, &label)
        .and_then(Response::into_flow)
        .map(|result| result.report)?;
    keep_what_was_asked(&sent, &report)?;
    Ok(report)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::pipeline::flow::ItemReport;

    fn said_for(names: &[&str], left_out: &[&str]) -> Report {
        Report {
            items: names
                .iter()
                .map(|name| ItemReport {
                    name: name.to_string(),
                    steps: Vec::new(),
                    output: None,
                })
                .collect(),
            left_out: left_out.iter().map(|name| name.to_string()).collect(),
            ..Report::default()
        }
    }

    #[test]
    fn a_report_about_files_that_were_not_sent_is_not_believed() {
        let sent = ["gene1".to_string(), "gene2".to_string()];
        assert!(keep_what_was_asked(&sent, &said_for(&["gene2", "gene1"], &["gene2"])).is_ok());
        assert!(keep_what_was_asked(&sent, &said_for(&[], &[])).is_ok());
        // a name that would put a file outside the folder of --out-dir, a root, another file, a name left out that was not sent
        for (items, left) in [
            (&["../../x"][..], &[][..]),
            (&["gene1", "/tmp/x"], &[]),
            (&["gene3"], &[]),
            (&["gene1"], &["gene1/../.."]),
        ] {
            let why = keep_what_was_asked(&sent, &said_for(items, left)).unwrap_err();
            assert!(why.contains("not sent"), "{items:?} {left:?}: {why}");
        }
    }

    #[test]
    fn the_first_step_that_reads_a_file_of_this_computer_is_the_one_named() {
        let pipeline = |steps: &str| {
            Pipeline::parse(&format!("helixloom-pipeline 1\ninput: reads\n{steps}\n"))
                .expect("a pipeline")
        };
        let both = Pipeline::parse(
            "helixloom-pipeline 1\ninput: gfa\nstep hybrid long=a.fq\nstep rotate genes=b.fa\n",
        )
        .expect("a pipeline");
        let why = keep_here_what_reads_files(&both).unwrap_err();
        assert!(why.contains("Step 1 (hybrid)"), "{why}");
        assert!(keep_here_what_reads_files(&pipeline("step qc")).is_ok());
    }

    #[test]
    fn a_name_a_message_would_change_is_refused_and_a_plain_one_goes() {
        let one = |name: &str| vec![(name.to_string(), Value::Sequences(Vec::new()))];
        assert!(keep_names_that_travel(&one("gene 1")).is_ok());
        assert!(keep_names_that_travel(&one("é.ü")).is_ok());
        for name in [" gene", "gene ", "a\tb", "a\nb", "a\u{1b}b"] {
            let why = keep_names_that_travel(&one(name)).unwrap_err();
            assert!(why.contains("cannot be sent"), "{name:?}: {why}");
        }
    }

    fn flow_answer(request: &Request) -> Result<Response, String> {
        match request {
            Request::Flow(job) => crate::remote::flow::run(job.clone(), None).map(Response::Flow),
            _ => Err("not a flow".into()),
        }
    }

    fn two_files() -> (Pipeline, Vec<(String, Value)>) {
        let item = |k: u64| {
            (
                format!("gene{k}"),
                Value::Alignment(crate::pipeline::flow::tests::locus(k * 17, 150)),
            )
        };
        (Pipeline::loci_to_species(), vec![item(1), item(2)])
    }

    #[test]
    fn what_is_sent_comes_back_as_a_report_when_it_is_about_those_files() {
        let (p, items) = two_files();
        let report = ask(&p, items, |request, label| {
            assert!(label.contains("2 files"), "{label}");
            flow_answer(request)
        })
        .expect("a report");
        assert_eq!(report.items.len(), 2);
        assert_eq!(report.items[0].name, "gene1");
    }

    #[test]
    fn a_workstation_that_answers_for_other_names_is_not_believed_and_a_name_that_cannot_go_is_not_sent(
    ) {
        let (p, items) = two_files();
        let forged = ask(&p, items, |request, _| {
            let Response::Flow(mut result) = flow_answer(request)? else {
                unreachable!()
            };
            result.report.items[0].name = "../../x".into();
            Ok(Response::Flow(result))
        });
        assert!(forged.unwrap_err().contains("not sent"));
        let (p, mut items) = two_files();
        items[1].0 = "gene2\n".into();
        let why = ask(&p, items, |_, _| panic!("sent")).unwrap_err();
        assert!(why.contains("cannot be sent"), "{why}");
    }
}
