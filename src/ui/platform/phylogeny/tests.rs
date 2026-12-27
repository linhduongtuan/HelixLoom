use super::*;
use crate::seq::newick::NwTree;
use crate::seq::tree::Node;
use crate::ui::app::Startup;
use crate::ui::testing::Screen;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{mpsc, Arc};

fn tree_of(text: &str) -> Node {
    NwTree::parse_all(text).expect("a tree")[0].to_node()
}

fn estimated(text: &str) -> Estimate {
    Estimate {
        tree: tree_of(text),
        details: vec!["made in the test".into()],
    }
}

/// The page with a tree on it and an estimation going that can be stopped. The answer is the test's to send.
fn one_that_can_be_stopped() -> (App, mpsc::Sender<Result<Estimate, String>>, Arc<AtomicBool>) {
    let mut app = App::new(Startup::default());
    app.platform.no_programs_here();
    app.workspace = Workspace::Phylogeny;
    app.show_tree(tree_of("(a:1,b:1,c:1);"), "");
    let (running, ended) = background::a_run_to_stop();
    let (send, answer) = mpsc::channel();
    let page = &mut app.platform.phylogeny;
    page.job = Some((
        Job::spawn(&egui::Context::default(), move || {
            answer.recv().expect("an answer")
        }),
        Instant::now(),
    ));
    page.running = Some(running);
    page.message = "Estimating…".into();
    (app, send, ended)
}

#[test]
fn an_estimation_that_can_be_stopped_has_a_cancel_button_that_ends_its_worker() {
    let (mut app, _send, ended) = one_that_can_be_stopped();
    let before = app.tree_win.tree.clone();
    let mut screen = Screen::new();
    screen.settle(&mut app);
    assert!(!ended.load(Ordering::SeqCst));
    screen.click(&mut app, "Cancel");
    assert!(ended.load(Ordering::SeqCst), "the worker was ended");
    let page = &app.platform.phylogeny;
    assert!(!page.is_running());
    assert_eq!(page.message, "The estimation was cancelled.");
    assert_eq!(app.tree_win.tree, before, "the tree that was there stays");
    screen.settle(&mut app);
    assert!(screen.find("Cancel").is_none(), "{}", screen.text());
}

#[test]
fn an_estimation_that_cannot_be_stopped_has_no_cancel_button() {
    let (mut app, _send, _ended) = one_that_can_be_stopped();
    app.platform.phylogeny.running = None;
    let mut screen = Screen::new();
    screen.settle(&mut app);
    assert!(app.platform.phylogeny.is_running());
    assert!(screen.find("Cancel").is_none(), "{}", screen.text());
}

#[test]
fn a_worker_goes_with_its_estimation_however_it_ends() {
    let failed = "The estimation stopped before it was done.".to_string();
    // an answer, a failure, and no answer at all (the sender is dropped and the job dies)
    for answer in [
        Some(Ok(estimated("(a:1,b:2,c:3);"))),
        Some(Err(failed)),
        None,
    ] {
        let (mut app, send, ended) = one_that_can_be_stopped();
        let ctx = egui::Context::default();
        app.phylogeny_tick(&ctx);
        assert!(!ended.load(Ordering::SeqCst), "not while it runs");
        match answer {
            Some(answer) => {
                let _ = send.send(answer);
            }
            None => drop(send),
        }
        for _ in 0..3000 {
            if !app.platform.phylogeny.is_running() {
                break;
            }
            std::thread::sleep(Duration::from_millis(5));
            app.phylogeny_tick(&ctx);
        }
        assert!(!app.platform.phylogeny.is_running());
        assert!(ended.load(Ordering::SeqCst));
        assert!(app.platform.phylogeny.running.is_none());
    }
}

#[test]
fn a_tree_opened_while_a_worker_estimates_is_not_written_over_by_its_answer() {
    let (mut app, send, ended) = one_that_can_be_stopped();
    let opened = tree_of("(x:1,y:1,z:1);");
    app.show_tree(opened.clone(), "Opened x.nwk");
    assert!(ended.load(Ordering::SeqCst), "the worker was ended");
    let page = &app.platform.phylogeny;
    assert!(!page.is_running());
    assert_eq!(
        page.message,
        "The estimation was stopped, because another tree was opened."
    );
    let _ = send.send(Ok(estimated("(a:1,b:2,c:3);")));
    let ctx = egui::Context::default();
    for _ in 0..20 {
        std::thread::sleep(Duration::from_millis(5));
        app.phylogeny_tick(&ctx);
    }
    assert_eq!(app.tree_win.tree, Some(opened));
}

#[test]
fn opening_a_tree_says_nothing_on_the_page_when_nothing_was_being_estimated() {
    let mut app = App::new(Startup::default());
    app.platform.phylogeny.message = "Estimated a tree of 3 tips in 0.10 s.".into();
    app.show_tree(tree_of("(x:1,y:1,z:1);"), "Opened x.nwk");
    assert_eq!(
        app.platform.phylogeny.message,
        "Estimated a tree of 3 tips in 0.10 s."
    );
}

#[test]
fn the_example_is_not_loaded_over_an_estimation_that_is_running() {
    let (mut app, _send, ended) = one_that_can_be_stopped();
    let before = app.tree_win.tree.clone();
    app.load_example(Workspace::Phylogeny);
    assert!(!app.platform.phylogeny.run_when_ready);
    assert!(!app.platform.alignment.run_when_shown);
    assert_eq!(
        app.platform.phylogeny.message,
        "Try the example again when this run has finished."
    );
    assert!(!ended.load(Ordering::SeqCst));
    assert_eq!(app.tree_win.tree, before);
}
