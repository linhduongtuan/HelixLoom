use super::*;

/// A mask from text: `#` a base the reference covers, `.` one it does not.
fn mask(text: &str) -> Vec<bool> {
    text.bytes().map(|b| b == b'#').collect()
}

#[test]
fn without_trim_and_split_the_read_is_whole() {
    assert_eq!(cut(&mask("##..#"), false, None), [(0, 5)]);
    assert_eq!(cut(&mask("....."), false, None), [(0, 5)]);
    assert!(cut(&[], false, None).is_empty());
    assert!(cut(&[], true, Some(1)).is_empty());
}

#[test]
fn trim_takes_the_bad_bases_off_each_end_and_only_there() {
    assert_eq!(cut(&mask("..##..#.."), true, None), [(2, 7)]);
    assert_eq!(cut(&mask("#######"), true, None), [(0, 7)]);
    assert_eq!(cut(&mask(".#"), true, None), [(1, 2)]);
    assert_eq!(cut(&mask("#."), true, None), [(0, 1)]);
    // a read that nothing covers is trimmed away
    assert!(cut(&mask("....."), true, None).is_empty());
}

#[test]
fn split_cuts_out_the_bad_stretches_of_that_many_bases_or_more() {
    let m = mask("##...##..###....#");
    assert_eq!(cut(&m, false, Some(3)), [(0, 2), (5, 12), (16, 17)]);
    assert_eq!(cut(&m, false, Some(4)), [(0, 12), (16, 17)]);
    assert_eq!(cut(&m, false, Some(5)), [(0, 17)]);
    // one base is enough: every bad stretch goes (the README's toy example)
    assert_eq!(cut(&m, false, Some(1)), [(0, 2), (5, 7), (9, 12), (16, 17)]);
}

#[test]
fn split_without_trim_leaves_a_short_bad_stretch_at_an_end_and_cuts_a_long_one() {
    assert_eq!(cut(&mask("..##.."), false, Some(3)), [(0, 6)]);
    assert_eq!(cut(&mask("...##..."), false, Some(3)), [(3, 5)]);
    assert!(cut(&mask("...."), false, Some(3)).is_empty());
    assert_eq!(cut(&mask("...."), false, Some(5)), [(0, 4)]);
}

#[test]
fn trim_and_split_together_cut_both_the_ends_and_the_long_stretches() {
    // the ends are bad whatever their length; the stretch between is bad only when long enough
    assert_eq!(cut(&mask("..##...##.."), true, Some(3)), [(2, 4), (7, 9)]);
    assert_eq!(cut(&mask("..##..##.."), true, Some(3)), [(2, 8)]);
    assert_eq!(cut(&mask("#.#"), true, Some(1)), [(0, 1), (2, 3)]);
}

/// The pieces from a per-base reading of the words: each base is bad or not, and the pieces are the stretches of bases that are not.
fn plain_cut(covered: &[bool], trim: bool, split: Option<usize>) -> Vec<(usize, usize)> {
    let n = covered.len();
    let mut bad = vec![false; n];
    let mut i = 0;
    while i < n {
        let mut j = i;
        while j < n && !covered[j] == !covered[i] {
            j += 1;
        }
        // the stretch i..j is all covered or all not
        if !covered[i] {
            let touches = i == 0 || j == n;
            if (trim && touches) || split.is_some_and(|s| j - i >= s) {
                bad[i..j].fill(true);
            }
        }
        i = j;
    }
    let mut pieces = Vec::new();
    let mut start = None;
    // (a bad base after the last closes a piece that runs to the end)
    for (i, is_bad) in bad.iter().copied().chain(std::iter::once(true)).enumerate() {
        match (!is_bad, start) {
            (true, None) => start = Some(i),
            (false, Some(s)) => {
                pieces.push((s, i));
                start = None;
            }
            _ => {}
        }
    }
    pieces
}

#[test]
fn the_pieces_agree_with_a_plain_reading_on_many_random_reads() {
    use crate::seq::minimap::sim::Rng;
    let mut rng = Rng::new(32);
    for case in 0..4000 {
        let n = rng.below(40);
        // runs of covered and not covered bases
        let mut covered = Vec::new();
        while covered.len() < n {
            let (run, value) = (1 + rng.below(8), rng.chance(0.5));
            covered.extend(std::iter::repeat_n(value, run));
        }
        covered.truncate(n);
        let trim = rng.chance(0.5);
        let split = rng.chance(0.6).then(|| 1 + rng.below(6));
        assert_eq!(
            cut(&covered, trim, split),
            plain_cut(&covered, trim, split),
            "case {case}: {covered:?} {trim} {split:?}"
        );
    }
}
