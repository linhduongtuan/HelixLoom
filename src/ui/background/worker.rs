//! Starting the worker and waiting for its answer. This runs only in a browser: it was tried there (docs/WEB.md), and
//! `cargo test` does not reach it.

use super::{bytes, Aligner, Answer, Running, Work};
use crate::ui::job::Job;
use eframe::egui;
use std::future::Future;
use wasm_bindgen::{JsCast as _, JsValue};

/// What the worker calls, in its own copy of the program.
#[wasm_bindgen::prelude::wasm_bindgen]
pub fn helixloom_work(asked: &[u8]) -> Vec<u8> {
    bytes::answer(asked)
}

/// A run that was started, or what it was to be started with, given back where no worker can be.
type Started<T, F> = Result<(Job<T>, Running), Box<(Work, F)>>;

/// Start `work` in a worker, so that the page goes on.
pub(super) fn spawn<T, F>(ctx: &egui::Context, work: Work, then: F) -> Started<T, F>
where
    T: Send + 'static,
    F: FnOnce(Result<Answer, String>) -> T + 'static,
{
    let Some((running, said)) = start(bytes::ask(&work)) else {
        return Err(Box::new((work, then)));
    };
    let job = Job::spawn_async(ctx, async move {
        then(match said.await {
            Said::Done(answered) => bytes::read(&answered),
            Said::Failed(why) => Err(format!(
                "{} stopped before it was done ({why}). Try fewer or shorter sequences, or run it on a workstation.",
                name(&work)
            )),
            Said::Unstarted(why) => {
                log::warn!("HelixLoom cannot work in the background here, so the page waits: {why}");
                work.run()
            }
            // nobody is waiting for this: the run was let go, and its job with it
            Said::Ended => Err("The run was cancelled.".to_string()),
        })
    });
    Ok((job, running))
}

fn name(work: &Work) -> &'static str {
    match work {
        Work::Align(_, Aligner::Squint) => "SQUINT",
        Work::Align(..) => "The alignment",
        Work::Tree(..) | Work::AlignAndTree(..) => "Building the tree",
        Work::Pipeline { .. } => "The run",
    }
}

/// How a worker's run ended.
enum Said {
    Done(Vec<u8>),
    /// It ran and broke off.
    Failed(String),
    /// It could not run this: its files did not load, or its stack is too small. The page does it itself.
    Unstarted(String),
    /// It was ended before it said anything.
    Ended,
}

/// A worker that has been given `asked`, and what it will say. None where there can be none: a page that does not say where its
/// program is (one that was not made by `scripts/build-web.sh`), or a browser that refuses the worker.
fn start(asked: Vec<u8>) -> Option<(Running, impl Future<Output = Said>)> {
    let document = web_sys::window()?.document()?;
    let canvas = document.get_element_by_id(crate::web::CANVAS_ID)?;
    let base = document.base_uri().ok()??;
    // whole addresses: the worker's own is a blob's, which a relative one could not start from
    let file = |attribute: &str| {
        let named = canvas.get_attribute(attribute)?;
        Some(web_sys::Url::new_with_base(&named, &base).ok()?.href())
    };
    let (script, program) = (file("data-script")?, file("data-program")?);
    // A worker's stack can be much smaller than the page's (512 KB in Safari), and some of the work recurses about as deep as
    // there are sequences. A run that ends that way is left to the page, as one whose worker never started is.
    let code = format!(
        "self.onmessage = async (event) => {{
            let run;
            try {{
                run = await import({script:?});
                await run.default({{ module_or_path: {program:?} }});
            }} catch (why) {{
                self.postMessage({{ unstarted: String(why) }});
                return;
            }}
            try {{
                const answered = run.helixloom_work(event.data);
                self.postMessage({{ done: answered }}, [answered.buffer]);
            }} catch (why) {{
                const said = String(why);
                const small = /call stack|too much recursion/.test(said);
                self.postMessage(small ? {{ unstarted: said }} : {{ failed: said }});
            }}
        }};"
    );
    let kind = web_sys::BlobPropertyBag::new();
    kind.set_type("text/javascript");
    let parts = js_sys::Array::of1(&code.into());
    let blob = web_sys::Blob::new_with_str_sequence_and_options(&parts, &kind).ok()?;
    let address = web_sys::Url::create_object_url_with_blob(&blob).ok()?;
    let worker = web_sys::Worker::new(&address);
    let Ok(worker) = worker else {
        let _ = web_sys::Url::revoke_object_url(&address);
        log::warn!("HelixLoom cannot work in the background here: {worker:?}");
        return None;
    };
    // whatever the worker says first, a message or that it could not run, is the answer
    let mut settle = None;
    let answered = js_sys::Promise::new(&mut |resolve, _| {
        worker.set_onmessage(Some(&resolve));
        worker.set_onerror(Some(&resolve));
        settle = Some(resolve);
    });
    let settle = settle?;
    let ended = worker.clone();
    let running = Running::new(Box::new(move || {
        ended.terminate();
        let _ = web_sys::Url::revoke_object_url(&address);
        // whatever still waits for the answer is let go
        let _ = settle.call1(&JsValue::NULL, &JsValue::UNDEFINED);
    }));
    worker
        .post_message(&js_sys::Uint8Array::from(asked.as_slice()))
        .ok()?;
    let said = async move {
        let event = wasm_bindgen_futures::JsFuture::from(answered)
            .await
            .unwrap_or(JsValue::UNDEFINED);
        if event.is_undefined() {
            return Said::Ended;
        }
        let said = event.dyn_ref::<web_sys::MessageEvent>().map(|m| m.data());
        let get = |key: &str| {
            let value = js_sys::Reflect::get(said.as_ref()?, &JsValue::from_str(key)).ok()?;
            (!value.is_undefined()).then_some(value)
        };
        if let Some(done) = get("done") {
            return Said::Done(js_sys::Uint8Array::new(&done).to_vec());
        }
        let words = |value: JsValue| value.as_string().unwrap_or_default();
        if let Some(why) = get("failed") {
            return Said::Failed(words(why));
        }
        let why = get("unstarted").map(words);
        Said::Unstarted(why.unwrap_or_else(|| "the worker could not run".into()))
    };
    Some((running, said))
}
