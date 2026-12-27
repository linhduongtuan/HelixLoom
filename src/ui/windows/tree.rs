//! Tools → Phylogenetic Tree: align the open sequences, then build a neighbour-joining, UPGMA or
//! maximum-likelihood tree, with bootstrap support for the distance methods.

use crate::seq::msa::center_star;
use crate::seq::tree::{DistanceModel, Node};
use crate::ui::app::App;
use crate::ui::background;
use crate::ui::job::{Job, Poll};
use crate::ui::state::DocView;
use eframe::egui::{self, pos2, vec2, Align2, Color32, FontId, Painter, Sense, Stroke, Ui};
use std::collections::HashMap;
use std::time::Duration;
// a page has no `std::time::Instant` (it panics there); `web_time` is the same on a computer and works in a page
use web_time::Instant;

// the estimation itself is shared with the Phylogeny page and the workstation server
use crate::seq::estimate::{estimate, Analysis, EstimateOptions};

const ROW_HEIGHT: f32 = 22.0;
const LABEL_WIDTH: f32 = 150.0;
const TREE_MARGIN: f32 = 8.0;
const MIN_TREE_WIDTH: f32 = 320.0;
const TREE_MAX_HEIGHT: f32 = 320.0;
const MAX_REPLICATES: usize = 1000;
/// How often the window is drawn again while a tree is being built, to show the seconds.
const WORKING_REDRAW: Duration = Duration::from_millis(250);

/// Generations a Bayesian run starts with, and the range the window allows.
const DEFAULT_GENERATIONS: usize = 10_000;
const GENERATION_RANGE: std::ops::RangeInclusive<usize> = 1_000..=1_000_000;

pub struct TreeWin {
    pub open: bool,
    pub analysis: Analysis,
    pub model: DistanceModel,
    /// Bootstrap replicates for the distance methods; 0 for none.
    pub bootstrap: usize,
    /// Generations of each Bayesian run.
    pub generations: usize,
    pub tree: Option<Node>,
    /// Counted up whenever `tree` is set (`set_tree`): the session keeps the tree, and tells by this that it is another one.
    pub changed: u64,
    pub details: Vec<String>,
    pub message: String,
    /// The tree that is being built: on a worker thread, or in a web page in a Web Worker.
    job: Option<Building>,
}

/// A build that is going: the job, since when, and which tree (`TreeWin::changed`) was shown when it began.
struct Building {
    /// An error here is a worker that gave no answer; a build that failed says so in its `Built`.
    job: Job<Result<Built, String>>,
    /// The hold on a run that can be stopped: in a web page it is built in a worker (`ui/background.rs`).
    running: Option<background::Running>,
    since: Instant,
    seen: u64,
}

/// What a build of the tree gave: the lines about it, and the tree or why there is none.
pub(in crate::ui) struct Built {
    pub details: Vec<String>,
    pub tree: Result<Node, String>,
}

impl Built {
    fn of(answer: Result<background::Answer, String>) -> Result<Built, String> {
        answer.and_then(background::Answer::into_built)
    }
}

/// Align the sequences and build the tree: the work of *Build tree*, on whichever thread it is given.
pub(in crate::ui) fn make_tree(seqs: &[(String, Vec<u8>)], options: &EstimateOptions) -> Built {
    let mut details = Vec::new();
    if seqs.len() < 2 {
        return Built {
            details,
            tree: Err("Open at least two sequences to build a tree.".into()),
        };
    }
    let msa = match center_star(seqs) {
        Ok(m) => m,
        Err(e) => {
            return Built {
                details,
                tree: Err(e),
            }
        }
    };
    details.push(format!(
        "{} sequences aligned into {} columns (centre-star alignment).",
        msa.rows.len(),
        msa.columns()
    ));
    match estimate(&msa, options) {
        Ok(done) => {
            details.extend(done.details);
            Built {
                details,
                tree: Ok(done.tree),
            }
        }
        Err(e) => Built {
            details,
            tree: Err(e),
        },
    }
}

impl TreeWin {
    /// A tree is being built on a worker thread.
    pub fn is_building(&self) -> bool {
        self.job.is_some()
    }

    /// End a build that can be stopped, if one is going, and say whether one was.
    fn stop_running(&mut self) -> bool {
        let can = self.job.as_ref().is_some_and(|b| b.running.is_some());
        if can {
            self.job = None;
        }
        can
    }

    /// A tree from elsewhere is going to be shown: a worker that is still building would put its answer over it.
    pub(in crate::ui) fn another_tree_was_opened(&mut self) {
        if self.stop_running() {
            self.message = "The build was stopped, because another tree was opened.".into();
        }
    }

    /// Show `tree`, or none. Every change of the tree goes through here, so that it is counted.
    pub fn set_tree(&mut self, tree: Option<Node>) {
        self.tree = tree;
        self.changed += 1;
    }
}

impl Default for TreeWin {
    fn default() -> Self {
        TreeWin {
            open: false,
            analysis: Analysis::NeighborJoining,
            model: DistanceModel::Kimura2,
            bootstrap: 100,
            generations: DEFAULT_GENERATIONS,
            tree: None,
            changed: 0,
            details: Vec::new(),
            message: String::new(),
            job: None,
        }
    }
}

/// Draws a tree left to right, branch lengths to scale, leaves in order from the top.
struct Plot {
    painter: Painter,
    scale: f32,
    top: f32,
    stroke: Stroke,
    text: Color32,
}

impl Plot {
    /// Draw `node` and everything below it; `x0` is where its branch starts. Returns the node's y.
    fn node(&self, node: &Node, x0: f32, next_row: &mut usize) -> f32 {
        let x = x0 + node.length as f32 * self.scale;
        let y = if node.is_leaf() {
            let y = self.top + ROW_HEIGHT * (*next_row as f32 + 0.5);
            *next_row += 1;
            let font = FontId::proportional(13.0);
            let at = pos2(x + 6.0, y);
            self.painter
                .text(at, Align2::LEFT_CENTER, &node.name, font, self.text);
            y
        } else {
            let ys: Vec<f32> = node
                .children
                .iter()
                .map(|c| self.node(c, x, next_row))
                .collect();
            let (lo, hi) = ys
                .iter()
                .fold((f32::MAX, f32::MIN), |(lo, hi), &y| (lo.min(y), hi.max(y)));
            self.painter
                .line_segment([pos2(x, lo), pos2(x, hi)], self.stroke);
            let y = (lo + hi) / 2.0;
            if let Some(s) = node.support {
                let font = FontId::proportional(10.0);
                // above the branch that arrives at the node, so it never runs into a leaf name
                let at = pos2(x - 3.0, y - 2.0);
                let label = format!("{s:.0}");
                self.painter.text(
                    at,
                    Align2::RIGHT_BOTTOM,
                    label,
                    font,
                    self.text.gamma_multiply(0.7),
                );
            }
            y
        };
        self.painter
            .line_segment([pos2(x0, y), pos2(x, y)], self.stroke);
        y
    }
}

fn draw_tree(ui: &mut Ui, root: &Node) {
    let width = ui.available_width().max(MIN_TREE_WIDTH);
    let height = ROW_HEIGHT * root.leaf_count() as f32 + 2.0 * TREE_MARGIN;
    let (rect, _) = ui.allocate_exact_size(vec2(width, height), Sense::hover());
    let depth = root.depth().max(f64::EPSILON) as f32;
    let color = ui.visuals().text_color();
    let plot = Plot {
        painter: ui.painter_at(rect),
        scale: (width - LABEL_WIDTH - 2.0 * TREE_MARGIN) / depth,
        top: rect.top() + TREE_MARGIN,
        stroke: Stroke::new(1.5, color),
        text: color,
    };
    plot.node(root, rect.left() + TREE_MARGIN, &mut 0);
}

/// Name and bases of every open sequence; a repeated name gets " #2", " #3" so leaves stay distinct.
pub fn open_sequences(docs: &[DocView]) -> Vec<(String, Vec<u8>)> {
    let mut seen: HashMap<&str, usize> = HashMap::new();
    docs.iter()
        .map(|d| {
            let count = seen.entry(d.doc.name.as_str()).or_insert(0);
            *count += 1;
            let name = match *count {
                1 => d.doc.name.clone(),
                n => format!("{} #{n}", d.doc.name),
            };
            (name, d.doc.seq.clone())
        })
        .collect()
}

impl App {
    /// Copy out what a build needs, the open sequences and the settings, and say which tree is shown now. The tree stays where it is
    /// until the build is over (as on the Phylogeny page): the session keeps it and the pages show it meanwhile.
    fn begin_tree(&mut self) -> (Vec<(String, Vec<u8>)>, EstimateOptions, u64) {
        let seqs = open_sequences(&self.docs);
        let w = &mut self.tree_win;
        w.message.clear();
        let options = EstimateOptions {
            analysis: w.analysis,
            model: w.model,
            bootstrap: w.bootstrap,
            generations: w.generations,
        };
        (seqs, options, w.changed)
    }

    /// Show what a build gave, which began when tree number `seen` was shown. A tree replaces the one shown, and the Phylogeny page's
    /// record, which does not describe it. A build that failed takes the tree away, unless another was put there while it ran (by the
    /// Phylogeny page or by opening a file): that one keeps its lines and its record.
    fn end_tree(&mut self, built: Built, seen: u64) {
        let w = &mut self.tree_win;
        match built.tree {
            Ok(tree) => {
                self.platform.phylogeny.made = None;
                w.details = built.details;
                w.set_tree(Some(tree));
            }
            Err(e) => {
                w.message = e;
                if w.changed == seen {
                    self.platform.phylogeny.made = None;
                    w.details = built.details;
                    w.set_tree(None);
                }
            }
        }
    }

    /// Align the open sequences and build the chosen kind of tree, here and now (the command line and the tests; the window's
    /// button uses `start_tree`, which does not make the window wait).
    pub fn build_tree(&mut self) {
        let (seqs, options, seen) = self.begin_tree();
        self.end_tree(make_tree(&seqs, &options), seen);
    }

    /// Start building the tree on a worker thread: the window goes on, and `tree_tick` takes the answer. A build that is
    /// going is left to finish.
    pub fn start_tree(&mut self, ctx: &egui::Context) {
        if self.tree_win.is_building() {
            return;
        }
        let (seqs, options, seen) = self.begin_tree();
        let work = background::Work::AlignAndTree(seqs, options);
        let (job, running) = background::spawn(ctx, work, Built::of);
        self.tree_win.job = Some(Building {
            job,
            running,
            since: Instant::now(),
            seen,
        });
    }

    /// `start_tree` with the work given: a test gives one that waits, or fails.
    #[cfg(test)]
    fn start_with(
        &mut self,
        ctx: &egui::Context,
        work: impl FnOnce(Vec<(String, Vec<u8>)>, EstimateOptions) -> Built + Send + 'static,
    ) {
        if self.tree_win.is_building() {
            return;
        }
        let (seqs, options, seen) = self.begin_tree();
        self.tree_win.job = Some(Building {
            job: Job::spawn(ctx, move || Ok(work(seqs, options))),
            running: None,
            since: Instant::now(),
            seen,
        });
    }

    /// Once a frame: take the tree of a finished build.
    pub fn tree_tick(&mut self, ctx: &egui::Context) {
        let Some(polled) = self.tree_win.job.as_ref().map(|b| b.job.poll()) else {
            return;
        };
        match polled {
            Poll::Running => ctx.request_repaint_after(WORKING_REDRAW),
            Poll::Done(Ok(built)) => {
                if let Some(done) = self.tree_win.job.take() {
                    self.end_tree(built, done.seen);
                }
            }
            // that says nothing about the tree that is shown, which stays
            Poll::Done(Err(why)) => {
                self.tree_win.job = None;
                self.tree_win.message = why;
            }
            Poll::Died => {
                self.tree_win.job = None;
                self.tree_win.message =
                    "The tree could not be built: the work stopped without an answer.".into();
            }
        }
    }

    pub fn tree_window(&mut self, ctx: &egui::Context) {
        if !self.tree_win.open {
            return;
        }
        let mut open = true;
        let mut build = false;
        let mut cancel = false;
        crate::ui::design::window("Phylogenetic Tree")
            .open(&mut open)
            .default_size([580.0, 480.0])
            .show(ctx, |ui| {
                ui.label(format!(
                    "Uses the {} open sequences: they are aligned together first.",
                    self.docs.len()
                ));
                let w = &mut self.tree_win;
                ui.horizontal(|ui| {
                    ui.radio_value(&mut w.analysis, Analysis::NeighborJoining, "Neighbor-Joining");
                    ui.radio_value(&mut w.analysis, Analysis::Upgma, "UPGMA");
                    ui.radio_value(&mut w.analysis, Analysis::Likelihood, "Maximum likelihood");
                    ui.radio_value(&mut w.analysis, Analysis::Bayesian, "Bayesian");
                });
                if w.analysis == Analysis::Likelihood {
                    ui.label(if cfg!(target_arch = "wasm32") {
                        "Models JC69, K80, F81 and HKY85 are compared by BIC; the topology is searched by interchanges, perturbed and climbed again. Tens of tips can take half a minute, and longer in a browser."
                    } else {
                        "Models JC69, K80, F81 and HKY85 are compared by BIC; the topology is searched by interchanges, perturbed and climbed again. Tens of tips can take half a minute; the window goes on meanwhile."
                    });
                } else if w.analysis == Analysis::Bayesian {
                    ui.horizontal(|ui| {
                        ui.label("HKY85, two independent runs of");
                        ui.add(
                            egui::DragValue::new(&mut w.generations)
                                .range(GENERATION_RANGE)
                                .speed(100.0),
                        );
                        ui.label("generations");
                    });
                } else {
                    ui.horizontal(|ui| {
                        for m in DistanceModel::ALL {
                            ui.radio_value(&mut w.model, m, m.label());
                        }
                        ui.label("Bootstrap");
                        ui.add(egui::DragValue::new(&mut w.bootstrap).range(0..=MAX_REPLICATES));
                    });
                }
                let building = w
                    .job
                    .as_ref()
                    .map(|b| (b.since.elapsed(), b.running.is_some()));
                ui.horizontal(|ui| {
                    build = ui
                        .add_enabled(building.is_none(), egui::Button::new("Build tree"))
                        .clicked();
                    if let Some((seconds, can_stop)) = building {
                        ui.spinner();
                        ui.label(format!("Building the tree… {:.0} s", seconds.as_secs_f32()));
                        cancel = can_stop && ui.button("Cancel").clicked();
                    }
                });
                if !w.message.is_empty() {
                    ui.label(&w.message);
                }
                w.details.iter().for_each(|line| {
                    ui.label(line);
                });
                if let Some(tree) = &w.tree {
                    egui::ScrollArea::vertical()
                        .max_height(TREE_MAX_HEIGHT)
                        .show(ui, |ui| draw_tree(ui, tree));
                    ui.separator();
                    let mut text = tree.newick();
                    ui.add(
                        egui::TextEdit::multiline(&mut text)
                            .font(egui::TextStyle::Monospace)
                            .desired_rows(2)
                            .desired_width(f32::INFINITY),
                    );
                    if ui.button("Copy Newick").clicked() {
                        ui.ctx().copy_text(tree.newick());
                    }
                }
            });
        if build {
            self.start_tree(ctx);
        }
        // not when the answer came in the frame of the click
        if cancel && self.tree_win.stop_running() {
            self.tree_win.message = "The build was cancelled.".into();
        }
        self.tree_win.open = open;
    }
}

#[cfg(test)]
mod tests;
