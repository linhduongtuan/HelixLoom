use super::*;
use crate::pipeline::flow::rocrate::tests::Folder;
use crate::pipeline::flow::{Kind, Value};
use std::time::{Duration, SystemTime};

const DAY: Duration = Duration::from_secs(86_400);

/// Now, to the second: a file system that keeps times coarser than a clock would make an answer a hair older than it was set.
fn whole_seconds() -> SystemTime {
    let since = SystemTime::now()
        .duration_since(SystemTime::UNIX_EPOCH)
        .unwrap();
    SystemTime::UNIX_EPOCH + Duration::from_secs(since.as_secs())
}

fn tree() -> Value {
    Value::Tree("((a:1,b:1):1,(c:1,d:1):1);".into())
}

/// Three answers of one size, last used 10, 5 and 1 days before `now`.
fn three(f: &Folder, now: SystemTime) -> (Cache, u64) {
    let cache = Cache::open(&f.at("cache")).unwrap();
    for (key, days) in [("k0", 10), ("k1", 5), ("k2", 1)] {
        cache.put(key, &tree(), "n").unwrap();
        used_at(f, key, now - DAY * days);
    }
    let size = std::fs::metadata(f.at("cache/k0.value")).unwrap().len();
    (cache, size)
}

fn used_at(f: &Folder, key: &str, when: SystemTime) {
    std::fs::File::options()
        .write(true)
        .open(f.at(&format!("cache/{key}.value")))
        .unwrap()
        .set_modified(when)
        .unwrap();
}

fn kept(f: &Folder) -> Vec<&'static str> {
    ["k0", "k1", "k2"]
        .into_iter()
        .filter(|k| f.at(&format!("cache/{k}.value")).exists())
        .collect()
}

#[test]
fn the_least_recently_used_answers_go_first_until_what_is_left_fits() {
    let now = whole_seconds();
    for (room, left, removed) in [
        (3, vec!["k0", "k1", "k2"], 0),
        (2, vec!["k1", "k2"], 1),
        (1, vec!["k2"], 2),
        (0, vec![], 3),
    ] {
        let f = Folder::new();
        let (cache, size) = three(&f, now);
        let done = cache
            .prune(Some(size * room + size / 2), None, now)
            .unwrap();
        assert_eq!(kept(&f), left, "room for {room}");
        assert_eq!(
            done,
            Pruned {
                removed,
                removed_bytes: size * removed as u64,
                kept: 3 - removed,
                kept_bytes: size * (3 - removed as u64),
            }
        );
    }
    // exactly as big as the limit fits
    let f = Folder::new();
    let (cache, size) = three(&f, now);
    assert_eq!(cache.prune(Some(size * 2), None, now).unwrap().removed, 1);
}

#[test]
fn an_answer_last_used_longer_ago_than_the_limit_goes_and_one_just_as_old_stays() {
    let now = whole_seconds();
    for (days, left) in [
        (20, vec!["k0", "k1", "k2"]),
        (10, vec!["k0", "k1", "k2"]),
        (7, vec!["k1", "k2"]),
        (5, vec!["k1", "k2"]),
        (3, vec!["k2"]),
        (1, vec!["k2"]),
    ] {
        let f = Folder::new();
        let (cache, _) = three(&f, now);
        cache.prune(None, Some(DAY * days), now).unwrap();
        assert_eq!(kept(&f), left, "{days} days");
    }
}

#[test]
fn both_limits_apply_and_no_limit_removes_nothing() {
    let now = whole_seconds();
    let f = Folder::new();
    let (cache, size) = three(&f, now);
    cache
        .prune(Some(size + size / 2), Some(DAY * 7), now)
        .unwrap();
    assert_eq!(kept(&f), ["k2"]);

    let f = Folder::new();
    let (cache, size) = three(&f, now);
    let done = cache.prune(None, None, now).unwrap();
    assert_eq!(kept(&f).len(), 3);
    assert_eq!((done.removed, done.kept, done.kept_bytes), (0, 3, size * 3));
}

#[test]
fn an_answer_that_is_found_again_counts_as_used_now() {
    let now = whole_seconds();
    let f = Folder::new();
    let (cache, size) = three(&f, now);
    // the oldest is asked for: it is then the one that was used last
    assert!(cache.get("k0", Kind::Tree).is_some());
    cache.prune(Some(size * 2), None, now).unwrap();
    assert_eq!(kept(&f), ["k0", "k2"]);
    // one that is asked for and not there, or damaged, is not made new
    assert!(cache.get("nothing", Kind::Tree).is_none());
    std::fs::write(f.at("cache/k2.value"), "damaged").unwrap();
    used_at(&f, "k2", now - DAY * 30);
    assert!(cache.get("k2", Kind::Tree).is_none());
    let old = std::fs::metadata(f.at("cache/k2.value")).unwrap();
    assert!(old.modified().unwrap() < now - DAY * 29);
}

#[test]
fn a_time_in_the_future_is_not_old_and_what_is_not_an_answer_is_left_alone() {
    let now = whole_seconds();
    let f = Folder::new();
    let (cache, _) = three(&f, now);
    used_at(&f, "k0", now + DAY);
    // files of other kinds, however old and however big
    f.write("cache/notes.txt", "mine");
    f.write("cache/foreign.value", "something else\n");
    f.write("cache/.k9.1-1.tmp", "half");
    for name in ["notes.txt", "foreign.value", ".k9.1-1.tmp"] {
        std::fs::File::options()
            .write(true)
            .open(f.at(&format!("cache/{name}")))
            .unwrap()
            .set_modified(now - DAY * 99)
            .unwrap();
    }
    let done = cache
        .prune(Some(0), Some(Duration::from_secs(60)), now)
        .unwrap();
    assert_eq!((done.removed, done.kept), (3, 0));
    for name in ["notes.txt", "foreign.value", ".k9.1-1.tmp"] {
        assert!(f.at(&format!("cache/{name}")).exists(), "{name}");
    }
    // and with room for everything, a time in the future does not count as old
    let f = Folder::new();
    let (cache, _) = three(&f, now);
    used_at(&f, "k0", now + DAY);
    // (what is older than the limit goes, and the time to come is looked at after all of them)
    cache.prune(None, Some(DAY / 2), now).unwrap();
    assert_eq!(kept(&f), ["k0"]);
}

#[test]
fn an_answer_that_is_gone_already_is_as_good_as_removed_and_another_fault_says_how_far_it_got() {
    let f = Folder::new();
    // a pruning that was beaten to it by another
    assert!(forget(&f.at("cache/nothing.value"), 2).is_ok());
    // a folder cannot be removed as a file is
    std::fs::create_dir_all(f.at("cache/dir.value")).unwrap();
    let why = forget(&f.at("cache/dir.value"), 3).unwrap_err();
    assert!(why.contains("dir.value (after removing 3):"), "{why}");
}
