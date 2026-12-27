use super::*;
use crate::ui::app::Startup;
use crate::ui::background;
use crate::ui::platform::Workspace;
use crate::ui::state::DocView;
use crate::ui::testing::Screen;
use std::sync::mpsc;

fn app_with_the_demo() -> App {
    let mut app = App::new(Startup::default());
    app.platform.no_programs_here();
    app.docs = crate::sample::tree_demo()
        .into_iter()
        .map(DocView::new)
        .collect();
    app.tree_win.open = true;
    app
}

/// A build that is not over until the test sends on the channel, put where `start_tree` puts it; what is sent is what it ends with.
fn hold(app: &mut App, ctx: &egui::Context) -> mpsc::Sender<Result<Node, String>> {
    let (release, held) = mpsc::channel::<Result<Node, String>>();
    let job = Job::spawn(ctx, move || {
        Ok(Built {
            details: vec!["held".into()],
            tree: held.recv().unwrap_or_else(|_| Err("dropped".into())),
        })
    });
    app.tree_win.job = Some(Building {
        job,
        running: None,
        since: Instant::now(),
        seen: app.tree_win.changed,
    });
    release
}

fn a_tree() -> Node {
    crate::seq::newick::NwTree::parse_all("(a:1,b:1,c:1);").expect("a tree")[0].to_node()
}

/// Draw frames until the window has no build going, as the program does between frames.
fn until_built(screen: &mut Screen, app: &mut App) {
    for _ in 0..3000 {
        screen.frame(app, Vec::new());
        if !app.tree_win.is_building() {
            return;
        }
        std::thread::sleep(Duration::from_millis(5));
    }
    panic!("the tree was not built in time");
}

#[test]
fn the_button_builds_the_same_tree_on_a_thread_as_the_command_line_builds_at_once() {
    for analysis in [Analysis::NeighborJoining, Analysis::Likelihood] {
        let mut at_once = app_with_the_demo();
        at_once.tree_win.analysis = analysis;
        at_once.build_tree();
        let want = at_once.tree_win.tree.clone().expect("a tree");

        let mut app = app_with_the_demo();
        app.tree_win.analysis = analysis;
        let mut screen = Screen::new();
        screen.settle(&mut app);
        screen.click(&mut app, "Build tree");
        until_built(&mut screen, &mut app);
        assert_eq!(
            app.tree_win.tree.as_ref().map(Node::newick),
            Some(want.newick())
        );
        assert_eq!(app.tree_win.details, at_once.tree_win.details);
        assert!(app.tree_win.message.is_empty(), "{}", app.tree_win.message);
        assert!(app.platform.phylogeny.made.is_none());
    }
}

#[test]
fn while_a_tree_is_being_built_the_button_waits_and_the_window_says_so_and_goes_on() {
    let mut app = app_with_the_demo();
    let mut screen = Screen::new();
    let ctx = screen.ctx().clone();
    let release = hold(&mut app, &ctx);
    screen.settle(&mut app);
    assert!(app.tree_win.is_building());
    assert!(
        screen.text().contains("Building the tree"),
        "{}",
        screen.text()
    );
    // a click on the button does not start another build, and the one going on is not lost
    screen.click(&mut app, "Build tree");
    screen.frame(&mut app, Vec::new());
    assert!(app.tree_win.is_building());
    assert!(app.tree_win.tree.is_none());
    // frames go on while it runs: the window can be drawn, and `start_tree` itself refuses
    app.start_tree(&ctx);
    assert!(app.tree_win.is_building());
    release
        .send(Err("the held build".into()))
        .expect("the build is waiting");
    until_built(&mut screen, &mut app);
    assert_eq!(app.tree_win.message, "the held build");
    assert_eq!(app.tree_win.details, ["held"]);
    assert!(app.tree_win.tree.is_none());
    assert!(!screen.text().contains("Building the tree"));
}

#[test]
fn a_build_that_panics_is_said_so_and_the_window_can_build_again() {
    let mut app = app_with_the_demo();
    let mut screen = Screen::new();
    let ctx = screen.ctx().clone();
    // the thread ends without an answer; the panic message goes to the test's own output
    let job = Job::spawn(&ctx, || -> Result<Built, String> {
        panic!("a build that dies")
    });
    app.tree_win.job = Some(Building {
        job,
        running: None,
        since: Instant::now(),
        seen: app.tree_win.changed,
    });
    until_built(&mut screen, &mut app);
    assert!(
        app.tree_win.message.contains("stopped without an answer"),
        "{}",
        app.tree_win.message
    );
    screen.settle(&mut app);
    screen.click(&mut app, "Build tree");
    until_built(&mut screen, &mut app);
    assert!(app.tree_win.tree.is_some());
    assert!(app.tree_win.message.is_empty());
}

/// The Phylogeny page's example, estimated.
fn estimated_on_the_phylogeny_page(app: &mut App, screen: &mut Screen) {
    app.load_example(Workspace::Phylogeny);
    app.workspace = Workspace::Phylogeny;
    for _ in 0..3000 {
        screen.frame(app, Vec::new());
        if app.platform.phylogeny.made.is_some() && !app.platform.phylogeny.is_running() {
            return;
        }
        std::thread::sleep(Duration::from_millis(5));
    }
    panic!("the page did not estimate");
}

#[test]
fn a_tree_built_after_the_estimation_of_the_phylogeny_page_is_not_shown_under_its_record() {
    // the page's estimation finished while this window's build was going: its record does not describe the tree that arrives
    let mut app = App::new(Startup::default());
    let mut screen = Screen::new();
    let ctx = screen.ctx().clone();
    let release = hold(&mut app, &ctx);
    estimated_on_the_phylogeny_page(&mut app, &mut screen);
    release.send(Ok(a_tree())).expect("the build is waiting");
    until_built(&mut screen, &mut app);
    assert!(app.platform.phylogeny.made.is_none());
    assert_eq!(
        app.tree_win.tree.as_ref().map(Node::newick),
        Some(a_tree().newick())
    );
    assert_eq!(app.tree_win.details, ["held"]);
}

#[test]
fn a_build_that_fails_after_the_phylogeny_page_made_a_tree_leaves_that_tree_with_its_lines_and_its_record(
) {
    let mut app = App::new(Startup::default());
    let mut screen = Screen::new();
    let ctx = screen.ctx().clone();
    let release = hold(&mut app, &ctx);
    estimated_on_the_phylogeny_page(&mut app, &mut screen);
    let (tree, details) = (
        app.tree_win.tree.as_ref().map(Node::newick),
        app.tree_win.details.clone(),
    );
    assert!(tree.is_some() && !details.is_empty());
    release
        .send(Err("the build failed".into()))
        .expect("the build is waiting");
    until_built(&mut screen, &mut app);
    assert_eq!(app.tree_win.message, "the build failed");
    assert_eq!(app.tree_win.tree.as_ref().map(Node::newick), tree);
    assert_eq!(app.tree_win.details, details);
    assert!(app.platform.phylogeny.made.is_some());
}

#[test]
fn a_build_that_fails_after_a_tree_was_opened_from_a_file_leaves_that_tree_without_the_lines_of_the_build(
) {
    let mut app = app_with_the_demo();
    let mut screen = Screen::new();
    // two sequences are too few for a likelihood tree
    app.docs.truncate(2);
    app.tree_win.analysis = Analysis::Likelihood;
    app.start_with(screen.ctx(), |seqs, options| {
        std::thread::sleep(Duration::from_millis(100));
        make_tree(&seqs, &options)
    });
    assert!(app.tree_win.is_building());
    app.show_tree(a_tree(), "Opened a.nwk");
    until_built(&mut screen, &mut app);
    assert!(!app.tree_win.message.is_empty(), "the build was to fail");
    assert_eq!(
        app.tree_win.tree.as_ref().map(Node::newick),
        Some(a_tree().newick())
    );
    assert!(
        app.tree_win.details.is_empty(),
        "{:?}",
        app.tree_win.details
    );
}

#[test]
fn the_tree_that_is_shown_stays_while_another_is_built_and_goes_when_the_build_fails() {
    let mut app = app_with_the_demo();
    let mut screen = Screen::new();
    screen.settle(&mut app);
    screen.click(&mut app, "Build tree");
    until_built(&mut screen, &mut app);
    let (shown, details) = (
        app.tree_win.tree.as_ref().map(Node::newick),
        app.tree_win.details.clone(),
    );
    assert!(shown.is_some() && !details.is_empty());
    // a second build, through the button's own path, that is not over until the test says so
    let (release, held) = mpsc::channel::<()>();
    app.start_with(screen.ctx(), move |_, _| {
        let _ = held.recv();
        Built {
            details: vec!["held".into()],
            tree: Err("it failed".into()),
        }
    });
    screen.settle(&mut app);
    // the window, and the session behind it, still have the tree while the other is built
    assert_eq!(app.tree_win.tree.as_ref().map(Node::newick), shown);
    assert_eq!(app.tree_win.details, details);
    assert!(screen.text().contains("Building the tree"));
    release.send(()).expect("the build is waiting");
    until_built(&mut screen, &mut app);
    // a build that fails does not leave the tree of the one before beside its message
    assert!(app.tree_win.tree.is_none());
    assert_eq!(app.tree_win.message, "it failed");
}

#[test]
fn fewer_than_two_sequences_are_said_so_in_the_window_the_same_way() {
    let mut app = app_with_the_demo();
    app.docs.truncate(1);
    let mut screen = Screen::new();
    screen.settle(&mut app);
    screen.click(&mut app, "Build tree");
    until_built(&mut screen, &mut app);
    assert_eq!(
        app.tree_win.message,
        "Open at least two sequences to build a tree."
    );
    assert!(app.tree_win.tree.is_none());
}

/// Draw one frame as the program does and say how long the context would wait before the next one.
fn wait_after_a_frame(screen: &Screen, app: &mut App, frame: &mut u32) -> Duration {
    let mut input = crate::ui::headless::frame_input_at(*frame, screen.ctx().zoom_factor());
    input.events = Vec::new();
    *frame += 1;
    let mut out = screen.ctx().run_ui(input, |ui| app.draw(ui));
    out.textures_delta.clear();
    out.viewport_output[&egui::ViewportId::ROOT].repaint_delay
}

/// The wait after thirty frames, a window fading in asking for each of them at once.
fn wait_when_settled(screen: &Screen, app: &mut App, frame: &mut u32) -> Duration {
    (0..30).fold(Duration::ZERO, |_, _| {
        wait_after_a_frame(screen, app, frame)
    })
}

#[test]
fn the_build_runs_on_another_thread_than_the_window() {
    let mut app = app_with_the_demo();
    let screen = Screen::new();
    let window = std::thread::current().id();
    let (seen, thread) = mpsc::channel();
    app.start_with(screen.ctx(), move |seqs, options| {
        let _ = seen.send(std::thread::current().id());
        make_tree(&seqs, &options)
    });
    assert_ne!(thread.recv().expect("the work ran"), window);
}

#[test]
fn the_button_looks_unavailable_while_a_build_goes_and_available_again_after() {
    let mut app = app_with_the_demo();
    let mut screen = Screen::new();
    let ctx = screen.ctx().clone();
    // the window fades in for a dozen frames, in which its text is pale
    let settle =
        |screen: &mut Screen, app: &mut App| (0..30).for_each(|_| screen.frame(app, Vec::new()));
    settle(&mut screen, &mut app);
    assert_eq!(screen.is_pale("Build tree"), Some(false));
    let release = hold(&mut app, &ctx);
    settle(&mut screen, &mut app);
    assert_eq!(screen.is_pale("Build tree"), Some(true));
    assert_eq!(screen.is_pale("UPGMA"), Some(false));
    release
        .send(Err("held".into()))
        .expect("the build is waiting");
    until_built(&mut screen, &mut app);
    settle(&mut screen, &mut app);
    assert_eq!(screen.is_pale("Build tree"), Some(false));
}

#[test]
fn the_window_asks_to_be_drawn_again_while_a_build_goes_and_the_spinner_stops_asking_when_it_is_over(
) {
    let mut app = app_with_the_demo();
    let screen = Screen::new();
    let (mut frame, ctx) = (0, screen.ctx().clone());
    assert_eq!(
        wait_when_settled(&screen, &mut app, &mut frame),
        Duration::MAX
    );
    let release = hold(&mut app, &ctx);
    // with the window shut it is `tree_tick` alone that asks (egui takes the time of the frame off the wait)
    app.tree_win.open = false;
    let wait = wait_when_settled(&screen, &mut app, &mut frame);
    assert!(wait > Duration::ZERO && wait <= WORKING_REDRAW, "{wait:?}");
    // with it open the spinner asks for every frame
    app.tree_win.open = true;
    assert_eq!(
        wait_when_settled(&screen, &mut app, &mut frame),
        Duration::ZERO
    );
    release
        .send(Err("held".into()))
        .expect("the build is waiting");
    for _ in 0..3000 {
        wait_after_a_frame(&screen, &mut app, &mut frame);
        if !app.tree_win.is_building() {
            break;
        }
        std::thread::sleep(Duration::from_millis(5));
    }
    assert!(!app.tree_win.is_building());
    // the thread asks for one more frame just after it has sent its answer, and the tray's notice that a job has ended
    // animates for a while: what must be gone is the spinner, which asks for every frame
    std::thread::sleep(Duration::from_millis(100));
    assert_ne!(
        wait_when_settled(&screen, &mut app, &mut frame),
        Duration::ZERO
    );
}

#[test]
fn a_window_shut_while_a_build_goes_still_takes_the_tree_when_it_is_done() {
    let mut app = app_with_the_demo();
    let mut screen = Screen::new();
    screen.settle(&mut app);
    app.start_with(screen.ctx(), |seqs, options| {
        std::thread::sleep(Duration::from_millis(150));
        make_tree(&seqs, &options)
    });
    app.tree_win.open = false;
    until_built(&mut screen, &mut app);
    assert!(app.tree_win.tree.is_some());
    assert!(app.tree_win.message.is_empty());
}

#[test]
fn an_analysis_that_fails_says_why_and_keeps_the_line_about_the_alignment_and_shows_nothing_of_the_build_before(
) {
    let mut app = app_with_the_demo();
    let mut screen = Screen::new();
    screen.settle(&mut app);
    screen.click(&mut app, "Build tree");
    until_built(&mut screen, &mut app);
    assert!(app.tree_win.tree.is_some());
    // two sequences can be aligned, and are too few for a likelihood tree
    app.docs.truncate(2);
    app.tree_win.analysis = Analysis::Likelihood;
    screen.settle(&mut app);
    screen.click(&mut app, "Build tree");
    until_built(&mut screen, &mut app);
    assert_eq!(
        app.tree_win.message,
        "A likelihood tree needs at least three sequences."
    );
    assert!(app.tree_win.tree.is_none());
    assert_eq!(app.tree_win.details.len(), 1, "{:?}", app.tree_win.details);
    assert!(
        app.tree_win.details[0].starts_with("2 sequences aligned into"),
        "{:?}",
        app.tree_win.details
    );
    screen.settle(&mut app);
    assert!(screen.text().contains("2 sequences aligned into"));
}

#[test]
fn a_tree_that_is_being_built_shows_in_the_job_tray() {
    let mut app = app_with_the_demo();
    let screen = Screen::new();
    let ctx = screen.ctx().clone();
    assert!(!app.running_sources().iter().any(|s| s.key == "tree"));
    let release = hold(&mut app, &ctx);
    assert!(app.running_sources().iter().any(|s| s.key == "tree"));
    release
        .send(Err("held".into()))
        .expect("the build is waiting");
}

/// A build that can be stopped, put where `start_tree` puts it. The answer is the test's to send.
fn one_that_can_be_stopped(
    app: &mut App,
) -> (
    mpsc::Sender<Result<Node, String>>,
    std::sync::Arc<std::sync::atomic::AtomicBool>,
) {
    let release = hold(app, &egui::Context::default());
    let (running, ended) = background::a_run_to_stop();
    app.tree_win.job.as_mut().expect("the held build").running = Some(running);
    (release, ended)
}

fn was(ended: &std::sync::atomic::AtomicBool) -> bool {
    ended.load(std::sync::atomic::Ordering::SeqCst)
}

#[test]
fn a_build_that_can_be_stopped_has_a_cancel_button_that_ends_its_worker() {
    let mut app = app_with_the_demo();
    app.tree_win.set_tree(Some(a_tree()));
    let (_release, ended) = one_that_can_be_stopped(&mut app);
    let mut screen = Screen::new();
    // the window fades in for a dozen frames
    (0..30).for_each(|_| screen.frame(&mut app, Vec::new()));
    assert!(!was(&ended));
    screen.click(&mut app, "Cancel");
    assert!(was(&ended), "the worker was ended");
    assert!(!app.tree_win.is_building());
    assert_eq!(app.tree_win.message, "The build was cancelled.");
    assert_eq!(
        app.tree_win.tree,
        Some(a_tree()),
        "the tree that was there stays"
    );
    screen.settle(&mut app);
    assert!(screen.find("Cancel").is_none(), "{}", screen.text());
}

#[test]
fn a_build_that_cannot_be_stopped_has_no_cancel_button() {
    let mut app = app_with_the_demo();
    let mut screen = Screen::new();
    let ctx = screen.ctx().clone();
    let _release = hold(&mut app, &ctx);
    (0..30).for_each(|_| screen.frame(&mut app, Vec::new()));
    assert!(app.tree_win.is_building());
    assert!(screen.find("Cancel").is_none(), "{}", screen.text());
}

#[test]
fn a_worker_goes_with_its_build_however_it_ends() {
    for answer in [Ok(a_tree()), Err("it failed".to_string())] {
        let mut app = app_with_the_demo();
        let (release, ended) = one_that_can_be_stopped(&mut app);
        let ctx = egui::Context::default();
        app.tree_tick(&ctx);
        assert!(!was(&ended), "not while it runs");
        release.send(answer).expect("the build is waiting");
        for _ in 0..3000 {
            if !app.tree_win.is_building() {
                break;
            }
            std::thread::sleep(Duration::from_millis(5));
            app.tree_tick(&ctx);
        }
        assert!(!app.tree_win.is_building());
        assert!(was(&ended));
    }
}

#[test]
fn a_tree_opened_while_a_worker_builds_is_not_written_over_by_its_answer() {
    let mut app = app_with_the_demo();
    let (release, ended) = one_that_can_be_stopped(&mut app);
    let opened =
        crate::seq::newick::NwTree::parse_all("(x:1,y:1,z:1);").expect("a tree")[0].to_node();
    app.show_tree(opened.clone(), "Opened x.nwk");
    assert!(was(&ended), "the worker was ended");
    assert!(!app.tree_win.is_building());
    assert_eq!(
        app.tree_win.message,
        "The build was stopped, because another tree was opened."
    );
    let _ = release.send(Ok(a_tree()));
    let ctx = egui::Context::default();
    for _ in 0..20 {
        std::thread::sleep(Duration::from_millis(5));
        app.tree_tick(&ctx);
    }
    assert_eq!(app.tree_win.tree, Some(opened));
}

#[test]
fn a_worker_that_fails_leaves_the_tree_that_is_shown_and_how_it_was_made() {
    let mut app = app_with_the_demo();
    app.tree_win.set_tree(Some(a_tree()));
    app.tree_win.details = vec!["how it was made".into()];
    let ctx = egui::Context::default();
    let (running, _ended) = background::a_run_to_stop();
    app.tree_win.job = Some(Building {
        job: Job::spawn(&ctx, || Built::of(Err("The worker stopped.".into()))),
        running: Some(running),
        since: Instant::now(),
        seen: app.tree_win.changed,
    });
    for _ in 0..3000 {
        app.tree_tick(&ctx);
        if !app.tree_win.is_building() {
            break;
        }
        std::thread::sleep(Duration::from_millis(5));
    }
    assert!(!app.tree_win.is_building());
    assert_eq!(app.tree_win.message, "The worker stopped.");
    assert_eq!(app.tree_win.tree, Some(a_tree()));
    assert_eq!(app.tree_win.details, ["how it was made"]);
}
