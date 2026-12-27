//! Pipelines: the sequences through alignment, a tree and primer pairs in one run, with MAFFT, IQ-TREE and primer3
//! when they are installed and the built-in methods when they are not; and the same steps saved as a Snakemake
//! and a Nextflow workflow, for running anywhere those programs are.

use super::home::program_chip;
use super::workstation::{run_button, ComputeView, Place};
use super::Workspace;
use crate::pipeline::export::{write_folder, Plan, PrimerSpec};
use crate::pipeline::steps::{fasta_text, Named, PrimerPair};
use crate::pipeline::tools::Installed;
use crate::pipeline::{Available, Choice, Outcome};
use crate::provenance::{self, Asked, Provenance};
use crate::remote::tasks::{Request, Response};
use crate::remote::weight::Weight;
use crate::seq::newick::NwTree;
use crate::ui::app::{Action, App};
use crate::ui::background;
use crate::ui::design::{self, Look, Tone};
use crate::ui::dialog;
use crate::ui::fonts::FontWeight;
use crate::ui::job::{Job, Poll};
use crate::ui::provenance as made_ui;
use crate::ui::windows::tree::open_sequences;
use eframe::egui::{self, RichText, ScrollArea, Ui};
use std::time::Duration;

pub mod flow;
mod kept;
mod record;
use record::made_by;
pub use record::{described, Kept};

/// What the button that runs a pipeline says, in both modes of the page.
const RUN: &str = "Run pipeline";

/// IQ-TREE's smallest number of ultrafast bootstrap replicates.
const BOOTSTRAP_REPLICATES: usize = 1000;
const WORKING_REDRAW: Duration = Duration::from_millis(200);
/// The example's primers go around these bases of its first isolate: where they start, and how many.
const EXAMPLE_TARGET: (usize, usize) = (200, 60);
/// How many of the sequences in use are listed by name.
const LISTED: usize = 3;
/// Rows of the tree's Newick text that are shown.
const NEWICK_ROWS: usize = 3;
/// The programs that run the steps, and the ones that run an exported workflow.
const ENGINES: [(&str, &str); 3] = [
    ("MAFFT", "MAFFT: built-in aligner"),
    ("IQ-TREE", "IQ-TREE: built-in tree search"),
    ("primer3", "primer3: built-in port"),
];
const RUNNERS: [&str; 2] = ["Snakemake", "Nextflow"];

/// Where the sequences of a run come from.
#[derive(Clone, Copy, PartialEq, Eq, Debug, Default)]
pub enum Source {
    /// Every sequence open in Sequences.
    #[default]
    Open,
    /// Six made-up isolates, so the page can be tried without data.
    Example,
}

pub struct PipelinesPage {
    /// The fixed route, or a pipeline file run on a folder.
    pub mode: flow::Mode,
    pub flow: flow::FlowPage,
    pub source: Source,
    pub align: bool,
    pub tree: bool,
    pub primers: bool,
    pub use_installed: bool,
    pub bootstrap: bool,
    /// Run at the next frame (the example was asked for).
    pub run_requested: bool,
    job: Option<Job<Result<Outcome, String>>>,
    /// The hold on a run that can be stopped: in a web page it runs in a worker (`ui/background.rs`). It goes with `job`.
    running: Option<background::Running>,
    pub outcome: Option<Outcome>,
    /// Counted up whenever `outcome` is set (`set_outcome`): the session keeps the run, and tells by this that it is another one.
    shown: u64,
    pub message: String,
    /// What the run that is going was asked, with what was ticked to bring back for *Run again*.
    asked: Option<(Asked, Kept)>,
    /// The record of what made `outcome`.
    pub made: Option<(Provenance, Kept)>,
}

impl Default for PipelinesPage {
    fn default() -> Self {
        PipelinesPage {
            mode: flow::Mode::default(),
            flow: flow::FlowPage::default(),
            source: Source::default(),
            align: true,
            tree: true,
            primers: true,
            use_installed: true,
            bootstrap: false,
            run_requested: false,
            job: None,
            running: None,
            outcome: None,
            shown: 0,
            message: String::new(),
            asked: None,
            made: None,
        }
    }
}

impl PipelinesPage {
    pub fn is_running(&self) -> bool {
        self.job.is_some() || self.flow.is_running()
    }

    fn kept(&self) -> Kept {
        (
            self.source,
            [
                self.align,
                self.tree,
                self.primers,
                self.use_installed,
                self.bootstrap,
            ],
        )
    }

    fn restore(&mut self, (source, ticked): Kept) {
        self.source = source;
        [
            self.align,
            self.tree,
            self.primers,
            self.use_installed,
            self.bootstrap,
        ] = ticked;
    }

    /// Show what a run on the workstation gave, fetched from its list: what it was made from is not known here, so the
    /// record of the run that was on the page goes.
    pub fn show_fetched(&mut self, outcome: Outcome, note: String) {
        // a worker that is still running would put its answer over this one
        self.stop_running();
        self.set_outcome(Some(outcome));
        (self.message, self.made) = (note, None);
    }

    /// End the run that can be stopped, if one is going, and say whether one was.
    fn stop_running(&mut self) -> bool {
        let was = self.running.take().is_some();
        if was {
            (self.job, self.asked) = (None, None);
        }
        was
    }

    /// Show `outcome`, or none. Every change of the run that is shown goes through here, so that it is counted.
    fn set_outcome(&mut self, outcome: Option<Outcome>) {
        self.outcome = outcome;
        self.shown += 1;
    }

    /// The steps to run. A tree needs an alignment, so choosing a tree aligns too.
    fn choice(&self) -> Choice {
        Choice {
            align: self.align || self.tree,
            tree: self.tree,
            primers: self.primers,
            use_installed: self.use_installed,
            bootstrap: if self.bootstrap {
                BOOTSTRAP_REPLICATES
            } else {
                0
            },
        }
    }
}

/// The six isolates of the example.
fn example_sequences() -> Vec<Named> {
    crate::sample::tree_demo()
        .into_iter()
        .map(|d| (d.name, d.seq))
        .collect()
}

/// Where the primers go, in words.
fn target_text(target: Option<(usize, usize)>) -> String {
    target.map_or("anywhere along it".to_string(), |(start, length)| {
        format!("around bases {} to {}", start + 1, start + length)
    })
}

#[derive(Default)]
struct Clicks {
    run: bool,
    cancel: bool,
    example: bool,
    export: bool,
    open_sequence: bool,
    to_alignment: bool,
    to_trees: bool,
    copy_alignment: bool,
    copy_newick: bool,
    /// What was pressed under the record of the run.
    made: made_ui::Asks,
}

impl App {
    /// The sequences of a run, and the bases of the first one the primers go around (start and length).
    fn pipeline_input(&self) -> (Vec<Named>, Option<(usize, usize)>) {
        match self.platform.pipelines.source {
            Source::Open => (open_sequences(&self.docs), self.pipeline_target()),
            Source::Example => (example_sequences(), self.pipeline_target()),
        }
    }

    fn pipeline_target(&self) -> Option<(usize, usize)> {
        match self.platform.pipelines.source {
            Source::Open => self
                .docs
                .first()
                .and_then(|d| d.selection())
                .map(|(a, b)| (a, b - a)),
            Source::Example => Some(EXAMPLE_TARGET),
        }
    }

    /// The name and length of each sequence a run would use.
    fn pipeline_listing(&self) -> Vec<(String, usize)> {
        match self.platform.pipelines.source {
            Source::Open => self
                .docs
                .iter()
                .map(|d| (d.doc.name.clone(), d.doc.len()))
                .collect(),
            Source::Example => example_sequences()
                .into_iter()
                .map(|(name, bases)| (name, bases.len()))
                .collect(),
        }
    }

    /// How big a run of the steps ticked over the sequences in `listing` is.
    fn pipeline_weight(&self, listing: &[(String, usize)]) -> Weight {
        let letters = listing.iter().map(|(_, length)| length).sum();
        Weight::of_pipeline(listing.len(), letters, &self.platform.pipelines.choice())
    }

    /// The programs on this computer, for a run that stays here (a run on the workstation uses its own).
    fn available(&self) -> Available {
        let p = &self.platform;
        Available {
            mafft: p.installed("MAFFT"),
            iqtree: p.installed("IQ-TREE"),
            primer3: p.installed("primer3"),
        }
    }

    /// The same steps as a workflow file would name them: the program's own name when it was found.
    fn plan(&self) -> Plan {
        let command = |label: &str, fallback: &str| {
            self.platform
                .installed(label)
                .and_then(|p| p.path.file_name().map(|n| n.to_string_lossy().into_owned()))
                .unwrap_or_else(|| fallback.to_string())
        };
        let choice = self.platform.pipelines.choice();
        Plan {
            align: choice.align,
            tree: choice.tree,
            primers: choice.primers,
            bootstrap: choice.bootstrap,
            mafft: command("MAFFT", "mafft"),
            iqtree: command("IQ-TREE", "iqtree3"),
            primer3: command("primer3", "primer3_core"),
        }
    }

    /// Start a requested run once the programs have been looked for, and collect a finished one.
    pub(super) fn pipelines_tick(&mut self, ctx: &egui::Context) {
        self.flow_tick(ctx);
        let p = &self.platform;
        // wait until the programs are known where the run would go
        let ready = p.pipelines.run_requested
            && !p.pipelines.is_running()
            && p.programs_known_at(&p.place(&self.pipeline_weight(&self.pipeline_listing())));
        if ready {
            self.start_pipeline(ctx);
        }
        let page = &mut self.platform.pipelines;
        let Some(polled) = page.job.as_ref().map(Job::poll) else {
            return;
        };
        // the run is over, however it went: its worker goes with it
        if !matches!(polled, Poll::Running) {
            page.running = None;
        }
        match polled {
            Poll::Running => ctx.request_repaint_after(WORKING_REDRAW),
            Poll::Done(done) => {
                page.job = None;
                let asked = page.asked.take();
                match done {
                    Ok(outcome) => {
                        page.made = asked.map(|(asked, kept)| {
                            let (programs, seconds) = made_by(&outcome);
                            (asked.made(programs, seconds), kept)
                        });
                        page.message = "Done.".into();
                        page.set_outcome(Some(outcome));
                    }
                    Err(why) => page.message = why,
                }
            }
            Poll::Died => {
                page.job = None;
                page.message = "The run stopped without an answer.".into();
            }
        }
    }

    fn start_pipeline(&mut self, ctx: &egui::Context) {
        let (seqs, target) = self.pipeline_input();
        let available = self.available();
        let settings = self.p3_win.settings.clone();
        let choice = self.platform.pipelines.choice();
        let letters = seqs.iter().map(|s| s.1.len()).sum();
        let place = self
            .platform
            .place(&Weight::of_pipeline(seqs.len(), letters, &choice));
        let page = &mut self.platform.pipelines;
        page.run_requested = false;
        page.set_outcome(None);
        page.made = None;
        if seqs.is_empty() {
            page.message =
                "There is no sequence: open one in Sequences, or use the example.".into();
            return;
        }
        if choice.align && seqs.len() < 2 {
            page.message = "Aligning needs at least two sequences.".into();
            return;
        }
        let (inputs, parameters) = described(&seqs, target, &settings, &choice);
        let asked = Asked {
            analysis: "Pipeline",
            inputs,
            parameters,
            ran_on: match place {
                Place::There(_) => "the workstation",
                Place::Here => "this computer",
            },
        };
        page.asked = Some((asked, page.kept()));
        let Place::There(remote) = place else {
            page.message = "Working…".into();
            let work = background::Work::Pipeline {
                seqs,
                target,
                settings: Box::new(settings),
                choice,
                available,
            };
            let (job, running) = background::spawn(ctx, work, |answer| answer?.into_outcome());
            (page.job, page.running) = (Some(job), running);
            return;
        };
        page.message = "Working on the workstation…".into();
        let label = format!("Pipeline on {} sequences", seqs.len());
        let request = Request::Pipeline {
            seqs,
            target,
            settings,
            choice,
        };
        page.job = Some(Job::spawn_async(ctx, async move {
            remote
                .run_async(&request, &label)
                .await
                .and_then(Response::into_pipeline)
        }));
    }

    /// Save the Snakemake and Nextflow files for the chosen steps in a folder the person picks.
    fn export_pipeline(&mut self) {
        let (seqs, target) = self.pipeline_input();
        if seqs.is_empty() {
            self.platform.pipelines.message =
                "There is no sequence: open one in Sequences, or use the example.".into();
            return;
        }
        if dialog::IN_BROWSER {
            self.platform.pipelines.message =
                "Saving the workflow files needs a folder: not available in the browser yet."
                    .into();
            return;
        }
        let Some(dir) = dialog::FileDialog::new()
            .set_title("Folder for the workflow files")
            .pick_folder()
        else {
            return;
        };
        let settings = self.p3_win.settings.clone();
        let plan = self.plan();
        let first = seqs.first();
        let made = write_folder(
            &dir,
            &seqs,
            &plan,
            first.map(|sequence| PrimerSpec {
                sequence,
                target,
                settings: &settings,
            }),
        );
        self.platform.pipelines.message = match made {
            Ok(files) => format!(
                "Saved {} files in {}. Run `snakemake --cores 1` or `nextflow run main.nf` there.",
                files.len(),
                dir.display()
            ),
            Err(e) => e,
        };
    }

    pub(super) fn pipelines_page(&mut self, ui: &mut Ui, out: &mut Vec<Action>) {
        let look = self.prefs.look();
        let listing = self.pipeline_listing();
        let (open, target) = (self.docs.len(), self.pipeline_target());
        // where a run with the steps as ticked would go, and so whose programs it would use
        let weight = self.pipeline_weight(&listing);
        let programs = self.platform.programs_at(&self.platform.place(&weight));
        let view = self.platform.workstation.view(&weight);
        let flow_view = self
            .platform
            .workstation
            .view(&self.platform.pipelines.flow.weight());
        let mut c = Clicks::default();
        let mut flow_clicks = flow::FlowClicks::default();
        // the sequences and the settings as they are, for the record of the run to say what has changed since: asked only
        // while the record is open
        let (docs, primer_settings) = (&self.docs, &self.p3_win.settings);
        let (source, choice) = (
            self.platform.pipelines.source,
            self.platform.pipelines.choice(),
        );
        let now = move || {
            let seqs = match source {
                Source::Open => open_sequences(docs),
                Source::Example => example_sequences(),
            };
            described(&seqs, target, primer_settings, &choice)
        };
        let page = &mut self.platform.pipelines;
        let input = Input {
            listing: &listing,
            open,
            target,
            known: programs.is_some(),
            programs: programs.as_deref().unwrap_or_default(),
            view,
        };
        design::page(ui, |ui| {
            design::page_header(
                ui,
                &look,
                "Pipelines",
                "Align, build a tree and pick primers in one run, or export the same steps as a workflow",
                |ui| {
                    // a browser has no folders, so there the page has only its fixed route. The header is filled from
                    // the right: the mode that is named last is the first that is read
                    if !dialog::IN_BROWSER {
                        ui.selectable_value(&mut page.mode, flow::Mode::File, "Pipeline file");
                        ui.selectable_value(&mut page.mode, flow::Mode::Route, "Fixed route");
                    }
                },
            );
            design::controls_panel(ui, &look, "pipelines_options", |ui| match page.mode {
                flow::Mode::Route => options_panel(ui, &look, page, &input, &mut c),
                flow::Mode::File => {
                    flow::options(ui, &look, &mut page.flow, flow_view, &mut flow_clicks);
                }
            });
            design::results_area(ui, |ui| match page.mode {
                flow::Mode::Route => results(ui, &look, page, now, &mut c),
                flow::Mode::File => flow::results(ui, &look, &page.flow, &mut flow_clicks),
            });
        });
        self.apply_flow_clicks(flow_clicks, ui.ctx(), out);
        self.apply_pipeline_clicks(c, ui.ctx(), out);
    }

    fn apply_pipeline_clicks(&mut self, c: Clicks, ctx: &egui::Context, out: &mut Vec<Action>) {
        if c.example {
            out.push(Action::Example(Workspace::Pipelines));
        }
        if c.open_sequence {
            out.push(Action::Go(Workspace::Sequences));
        }
        // not when the answer came in the frame of the click
        if c.cancel && self.platform.pipelines.stop_running() {
            self.platform.pipelines.message = "The run was cancelled.".into();
        }
        if c.run {
            self.platform.pipelines.run_requested = true;
        }
        if c.export {
            self.export_pipeline();
        }
        let page = &mut self.platform.pipelines;
        if let (true, Some((made, _))) = (c.made.copy, &page.made) {
            ctx.copy_text(made.to_text());
            page.message = "Copied the record of the run.".into();
        }
        if let (true, Some(kept)) = (c.made.again, page.made.as_ref().map(|(_, kept)| *kept)) {
            // with what the run that is shown was ticked with, on the sequences as they are now
            page.restore(kept);
            page.run_requested = true;
        }
        self.checks_win.open |= c.made.checks;
        let Some(done) = &self.platform.pipelines.outcome else {
            return;
        };
        if c.copy_alignment {
            if let Some(a) = &done.aligned {
                ctx.copy_text(fasta_text(&a.rows));
                self.platform.pipelines.message = "Copied the alignment as FASTA.".into();
            }
        }
        if c.copy_newick {
            if let Some(t) = &done.tree {
                ctx.copy_text(t.newick.clone());
                self.platform.pipelines.message = "Copied the tree as Newick.".into();
            }
        }
        if c.to_alignment {
            if let Some(aligned) = done.aligned.clone() {
                let page = &mut self.platform.alignment;
                page.show_aligned(aligned, "The alignment of the Pipelines run.");
                out.push(Action::Go(Workspace::Alignment));
            }
        }
        if c.to_trees {
            let parsed = done
                .tree
                .as_ref()
                .and_then(|t| NwTree::parse_all(&t.newick).ok())
                .and_then(|trees| trees.first().map(NwTree::to_node));
            if let Some(node) = parsed {
                let log = done.log.clone();
                self.show_tree(node, "The tree of the Pipelines run.");
                self.tree_win.details = log;
                out.push(Action::Go(Workspace::Trees));
            }
        }
    }
}

/// What the options panel shows about the run to come and the programs around.
struct Input<'a> {
    /// The name and length of each sequence the run would use.
    listing: &'a [(String, usize)],
    /// How many sequences are open in Sequences, whichever are in use.
    open: usize,
    target: Option<(usize, usize)>,
    programs: &'a [(&'static str, Option<Installed>)],
    /// The search for the programs is over, so one that is not in `programs` is missing.
    known: bool,
    /// Where the run would go: `programs` are the ones that computer has.
    view: ComputeView,
}

impl Input<'_> {
    fn found(&self, label: &str) -> Option<&Installed> {
        self.programs
            .iter()
            .find(|(l, _)| *l == label)
            .and_then(|(_, f)| f.as_ref())
    }
}

fn options_panel(
    ui: &mut Ui,
    look: &Look,
    page: &mut PipelinesPage,
    input: &Input,
    c: &mut Clicks,
) {
    design::section(ui, look, "Sequences");
    ui.radio_value(
        &mut page.source,
        Source::Open,
        format!("Those open in Sequences ({})", input.open),
    );
    ui.radio_value(
        &mut page.source,
        Source::Example,
        "The example: six made-up isolates",
    );
    for (name, length) in input.listing.iter().take(LISTED) {
        ui.label(
            RichText::new(format!("{name} · {length} bases"))
                .size(12.0)
                .color(look.dim),
        );
    }
    if input.listing.len() > LISTED {
        ui.label(
            RichText::new(format!("and {} more", input.listing.len() - LISTED))
                .size(12.0)
                .color(look.dim),
        );
    }
    if input.listing.is_empty() {
        ui.label(
            RichText::new("Nothing is open in Sequences.")
                .size(12.0)
                .color(look.dim),
        );
    }

    design::section(ui, look, "Steps");
    ui.checkbox(&mut page.align, "Align the sequences");
    ui.checkbox(&mut page.tree, "Build a tree")
        .on_hover_text("Needs the alignment, so it is made too");
    ui.checkbox(&mut page.primers, "Pick primer pairs");
    if page.primers {
        ui.label(
            RichText::new(format!(
                "On the first sequence, {}.",
                target_text(input.target)
            ))
            .size(12.0)
            .color(look.dim),
        );
    }

    design::section(ui, look, "Programs");
    ui.horizontal_wrapped(|ui| {
        if !input.known {
            design::chip(ui, look, "Looking for installed programs…", Tone::Neutral);
            return;
        }
        for (label, instead) in ENGINES {
            program_chip(ui, look, label, input.found(label), instead);
        }
    });
    ui.checkbox(&mut page.use_installed, "Use the installed programs")
        .on_hover_text("When off, the built-in methods are used even where a program is installed");
    ui.checkbox(&mut page.bootstrap, "Ultrafast bootstrap (IQ-TREE)");

    let state = (input.known, page.is_running());
    c.run = run_button(ui, look, input.view, RUN, state);
    if let Some(running) = &page.running {
        c.cancel = running.cancel_row(ui, look);
    }
    // right under the button, where a failure (the workstation cannot be reached, say) is seen
    if !page.message.is_empty() {
        ui.label(RichText::new(&page.message).size(12.0).color(look.dim));
    }

    design::section(ui, look, "As a workflow");
    ui.label(
        RichText::new("The same steps as files for Snakemake and Nextflow, to run anywhere those are installed.")
            .size(12.0)
            .color(look.dim),
    );
    c.export = ui.button("Save workflow files…").clicked();
    if input.known {
        ui.horizontal_wrapped(|ui| {
            for label in RUNNERS {
                let missing = format!("{label} not found");
                program_chip(ui, look, label, input.found(label), &missing);
            }
        });
    }
}

/// A result's card: a title, and what the step made.
fn result_card(ui: &mut Ui, look: &Look, title: &str, add: impl FnOnce(&mut Ui)) {
    design::titled_card(ui, look, title, add);
    ui.add_space(design::CARD_GAP);
}

fn results(
    ui: &mut Ui,
    look: &Look,
    page: &PipelinesPage,
    now: impl FnOnce() -> (Vec<provenance::Input>, Vec<(String, String)>),
    c: &mut Clicks,
) {
    let Some(done) = &page.outcome else {
        let pick = design::empty_state(
            ui,
            look,
            "No run yet",
            "Choose the sequences and the steps on the left and press Run pipeline. The alignment, the tree and the \
             primer pairs appear here, each with a button that opens it in its own workspace.",
            &["Try the example", "Open a sequence"],
        );
        match pick {
            Some(0) => c.example = true,
            Some(1) => c.open_sequence = true,
            _ => {}
        }
        return;
    };
    ScrollArea::vertical()
        .auto_shrink([false, false])
        .show(ui, |ui| {
            result_card(ui, look, "What ran", |ui| {
                for line in &done.log {
                    ui.label(RichText::new(line).color(look.dim));
                }
                if let Some((made, _)) = &page.made {
                    c.made = made_ui::section(ui, look, made, now, !page.is_running());
                }
            });
            if let Some(a) = &done.aligned {
                result_card(ui, look, "Alignment", |ui| {
                    ui.horizontal_wrapped(|ui| {
                        design::chip(
                            ui,
                            look,
                            &format!("{} sequences", a.rows.len()),
                            Tone::Neutral,
                        );
                        design::chip(ui, look, &format!("{} columns", a.columns()), Tone::Neutral);
                        design::chip(
                            ui,
                            look,
                            &format!("{} · {:.2} s", a.engine, a.seconds),
                            Tone::Accent,
                        );
                    });
                    ui.horizontal_wrapped(|ui| {
                        c.to_alignment =
                            design::primary_button(ui, look, "Open in Alignment").clicked();
                        c.copy_alignment = ui.button("Copy FASTA").clicked();
                    });
                });
            }
            if let Some(t) = &done.tree {
                result_card(ui, look, "Tree", |ui| {
                    ui.horizontal_wrapped(|ui| {
                        design::chip(ui, look, &t.engine, Tone::Accent);
                        if !t.model.is_empty() {
                            design::chip(ui, look, &format!("model {}", t.model), Tone::Neutral);
                        }
                        if let Some(l) = t.ln_likelihood {
                            design::chip(ui, look, &format!("ln L {l:.2}"), Tone::Neutral);
                        }
                        design::chip(ui, look, &format!("{:.2} s", t.seconds), Tone::Neutral);
                    });
                    // read-only: a text box on a borrowed string cannot be edited
                    let mut shown: &str = &t.newick;
                    ui.add(
                        egui::TextEdit::multiline(&mut shown)
                            .font(egui::TextStyle::Monospace)
                            .desired_rows(NEWICK_ROWS)
                            .desired_width(f32::INFINITY),
                    );
                    ui.horizontal_wrapped(|ui| {
                        c.to_trees = design::primary_button(ui, look, "Draw in Trees").clicked();
                        c.copy_newick = ui.button("Copy Newick").clicked();
                    });
                });
            }
            if let Some(p) = &done.primers {
                result_card(ui, look, "Primer pairs", |ui| {
                    ui.horizontal_wrapped(|ui| {
                        design::chip(ui, look, &format!("{} pairs", p.pairs.len()), Tone::Neutral);
                        design::chip(
                            ui,
                            look,
                            &format!("{} · {:.2} s", p.engine, p.seconds),
                            Tone::Accent,
                        );
                    });
                    if p.pairs.is_empty() {
                        ui.label(
                            RichText::new(
                                "No pair fits the primer settings; widen them in Tools → Primer3.",
                            )
                            .color(look.dim),
                        );
                    } else {
                        primer_rows(ui, look, &p.pairs);
                    }
                });
            }
        });
}

fn primer_rows(ui: &mut Ui, look: &Look, pairs: &[PrimerPair]) {
    egui::Grid::new("pipeline_primers")
        .striped(true)
        .spacing([14.0, 6.0])
        .show(ui, |ui| {
            for h in [
                "#",
                "Left primer",
                "Tm",
                "Right primer",
                "Tm",
                "Product",
                "Penalty",
            ] {
                ui.label(RichText::new(h).size(11.5).semibold().color(look.dim));
            }
            ui.end_row();
            for (k, p) in pairs.iter().enumerate() {
                ui.label((k + 1).to_string());
                ui.label(RichText::new(&p.left).monospace());
                ui.label(format!("{:.1}", p.left_tm));
                ui.label(RichText::new(&p.right).monospace());
                ui.label(format!("{:.1}", p.right_tm));
                ui.label(p.product_size.to_string());
                ui.label(format!("{:.3}", p.penalty));
                ui.end_row();
            }
        });
}

#[cfg(test)]
mod tests;
