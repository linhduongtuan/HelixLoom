//! Work that can take long enough to notice, where a page does it itself: aligning, building a tree, and the Pipelines
//! page's run, which does both. On a computer it runs on a thread. A web page has no threads, so there it runs in a Web
//! Worker: a thread of the browser's, with a copy of the program of its own. The page goes on meanwhile, and ending the
//! worker is what stops a run.

#[cfg(any(target_arch = "wasm32", test))]
mod bytes;
#[cfg(target_arch = "wasm32")]
mod worker;

use crate::pipeline::steps::{self, Aligned, Named};
use crate::pipeline::tools::WorkFolder;
use crate::pipeline::{self, Available, Choice, Outcome};
use crate::seq::clustal;
use crate::seq::estimate::{estimate, Estimate, EstimateOptions};
use crate::seq::msa::Msa;
use crate::seq::primer3::Settings;
use crate::ui::design::Look;
use crate::ui::job::Job;
use crate::ui::windows::tree::{make_tree, Built};
use eframe::egui::{self, RichText, Ui};

/// An aligner that is part of the program. (MAFFT is not: it runs as itself, and only on a computer.)
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Aligner {
    CentreStar,
    Progressive(clustal::Options),
    Squint,
}

/// What there is to do, with all that doing it needs: a worker is given this and nothing else.
#[derive(Debug, PartialEq)]
pub enum Work {
    Align(Vec<Named>, Aligner),
    /// A tree from an alignment.
    Tree(Msa, EstimateOptions),
    /// An alignment and a tree from it: the Phylogenetic Tree window.
    AlignAndTree(Vec<Named>, EstimateOptions),
    /// The steps of the Pipelines page. `available` is the programs of a computer: a worker has none, and is told of none.
    Pipeline {
        seqs: Vec<Named>,
        target: Option<(usize, usize)>,
        settings: Box<Settings>,
        choice: Choice,
        available: Available,
    },
}

/// What a piece of work gave.
pub enum Answer {
    Aligned(Aligned),
    Tree(Estimate),
    Built(Built),
    Pipeline(Outcome),
}

/// `into_…` methods: the answer of the kind asked for.
macro_rules! into_variant {
    ($($method:ident, $variant:ident, $type:ty;)*) => {$(
        pub fn $method(self) -> Result<$type, String> {
            match self {
                Answer::$variant(answer) => Ok(answer),
                _ => Err("The answer is to another question than was asked.".into()),
            }
        }
    )*};
}

impl Answer {
    into_variant! {
        into_aligned, Aligned, Aligned;
        into_tree, Tree, Estimate;
        into_built, Built, Built;
        into_outcome, Pipeline, Outcome;
    }
}

impl Work {
    /// Do it, here and now.
    pub fn run(&self) -> Result<Answer, String> {
        match self {
            Work::Align(seqs, aligner) => match aligner {
                Aligner::CentreStar => steps::align(seqs, None, &WorkFolder::none()),
                Aligner::Progressive(options) => steps::align_progressive(seqs, options),
                Aligner::Squint => crate::seq::squint::align(seqs),
            }
            .map(Answer::Aligned),
            Work::Tree(msa, options) => estimate(msa, options).map(Answer::Tree),
            Work::AlignAndTree(seqs, options) => Ok(Answer::Built(make_tree(seqs, options))),
            Work::Pipeline {
                seqs,
                target,
                settings,
                choice,
                available,
            } => pipeline::run(seqs, *target, settings, choice, available).map(Answer::Pipeline),
        }
    }
}

/// Start `work`; the job gives what `then` makes of its answer. With the job comes the hold on a run that can be stopped, where
/// there is one: letting go of that ends the run's worker.
pub fn spawn<T: Send + 'static>(
    ctx: &egui::Context,
    work: Work,
    then: impl FnOnce(Result<Answer, String>) -> T + Send + 'static,
) -> (Job<T>, Option<Running>) {
    #[cfg(target_arch = "wasm32")]
    let (work, then) = match worker::spawn(ctx, work, then) {
        Ok((job, running)) => return (job, Some(running)),
        // no worker can be started: the page does it itself, and waits
        Err(back) => *back,
    };
    (Job::spawn(ctx, move || then(work.run())), None)
}

#[cfg(not(target_arch = "wasm32"))]
type End = Box<dyn FnOnce() + Send>;
#[cfg(target_arch = "wasm32")]
type End = Box<dyn FnOnce()>;

/// A run that can be stopped. Letting go of it ends its worker, whether the run is over or not.
pub struct Running {
    since: web_time::Instant,
    end: Option<End>,
}

impl Running {
    #[cfg(any(target_arch = "wasm32", test))]
    pub fn new(end: End) -> Running {
        Running {
            since: web_time::Instant::now(),
            end: Some(end),
        }
    }

    /// The Cancel button of the run, with how long it has been going. True when the button was clicked.
    pub fn cancel_row(&self, ui: &mut Ui, look: &Look) -> bool {
        ui.horizontal(|ui| {
            let clicked = ui.button("Cancel").clicked();
            let going = format!("{} s", self.since.elapsed().as_secs());
            ui.label(RichText::new(going).size(12.0).color(look.dim));
            clicked
        })
        .inner
    }
}

impl Drop for Running {
    fn drop(&mut self) {
        if let Some(end) = self.end.take() {
            end();
        }
    }
}

/// A run for a test to stop, and whether it has been stopped.
#[cfg(test)]
pub fn a_run_to_stop() -> (Running, std::sync::Arc<std::sync::atomic::AtomicBool>) {
    let ended = std::sync::Arc::new(std::sync::atomic::AtomicBool::new(false));
    let flag = ended.clone();
    let end = move || flag.store(true, std::sync::atomic::Ordering::SeqCst);
    (Running::new(Box::new(end)), ended)
}

#[cfg(all(test, not(target_arch = "wasm32")))]
mod tests {
    use super::*;
    use crate::ui::job::Poll;

    #[test]
    fn on_a_computer_the_work_is_done_on_another_thread_and_there_is_nothing_to_stop() {
        let work = Work::Align(Vec::new(), Aligner::CentreStar);
        let here = std::thread::current().id();
        let (job, running) = spawn(&egui::Context::default(), work, move |answer| {
            (answer.is_err(), std::thread::current().id() != here)
        });
        assert!(running.is_none());
        let until = std::time::Instant::now() + std::time::Duration::from_secs(10);
        loop {
            match job.poll() {
                Poll::Running if std::time::Instant::now() < until => {
                    std::thread::sleep(std::time::Duration::from_millis(5))
                }
                Poll::Done(said) => return assert_eq!(said, (true, true)),
                _ => panic!("the work gave no answer"),
            }
        }
    }
}
