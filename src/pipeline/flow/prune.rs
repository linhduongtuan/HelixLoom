//! Keeping a cache of answers to a size, or to the answers that were used lately (`helixloom pipeline prune-cache`).

use super::Cache;
use std::path::Path;
use std::time::{Duration, SystemTime};

/// What a pruning did, in answers and in bytes.
#[derive(Debug, PartialEq)]
pub struct Pruned {
    pub removed: usize,
    pub removed_bytes: u64,
    pub kept: usize,
    pub kept_bytes: u64,
}

/// Say that an answer was used now: its time of change is made now, so that pruning goes by what was used and not by what was made.
pub(super) fn used(path: &Path) {
    #[cfg(not(target_arch = "wasm32"))]
    let _ = std::fs::File::options()
        .write(true)
        .open(path)
        .and_then(|f| f.set_modified(SystemTime::now()));
    // (a browser has no cache folder)
    #[cfg(target_arch = "wasm32")]
    let _ = path;
}

/// Remove an answer. One that is gone already (another pruning, or a clearing, was quicker) is as good as removed; any other fault stops the
/// pruning, and says how many answers it had removed by then.
fn forget(path: &Path, removed: usize) -> Result<(), String> {
    match std::fs::remove_file(path) {
        Err(e) if e.kind() != std::io::ErrorKind::NotFound => Err(format!(
            "Could not remove {} (after removing {removed}): {e}",
            path.display()
        )),
        _ => Ok(()),
    }
}

impl Cache {
    /// Forget the answers that were last used more than `older_than` before `now`, then the least recently used until what is left is no
    /// more than `max_bytes`. An answer is used when it is made and when it is found again. Files that are not answers are not touched.
    pub fn prune(
        &self,
        max_bytes: Option<u64>,
        older_than: Option<Duration>,
        now: SystemTime,
    ) -> Result<Pruned, String> {
        let mut answers: Vec<_> = self
            .answers()
            .map(|path| {
                let meta = std::fs::metadata(&path).ok();
                let used = meta.as_ref().and_then(|m| m.modified().ok());
                (
                    used.unwrap_or(SystemTime::UNIX_EPOCH),
                    path,
                    meta.map_or(0, |m| m.len()),
                )
            })
            .collect();
        // the oldest first; a name settles a tie
        answers.sort();
        let mut left: u64 = answers.iter().map(|a| a.2).sum();
        let mut done = Pruned {
            removed: 0,
            removed_bytes: 0,
            kept: answers.len(),
            kept_bytes: left,
        };
        for (used, path, size) in answers {
            // (a time that is still to come, as a clock set back makes, is not old)
            let old = older_than
                .is_some_and(|limit| now.duration_since(used).is_ok_and(|age| age > limit));
            if !old && max_bytes.is_none_or(|room| left <= room) {
                // none that is left is older, and what is left fits
                break;
            }
            forget(&path, done.removed)?;
            left -= size;
            done.removed += 1;
            done.removed_bytes += size;
        }
        done.kept -= done.removed;
        done.kept_bytes = left;
        Ok(done)
    }
}

#[cfg(test)]
mod tests;
