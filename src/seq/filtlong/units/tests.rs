use super::*;

#[test]
fn whole_numbers_and_suffixes_in_any_case() {
    for (text, bases) in [
        ("0", 0),
        ("500", 500),
        ("20k", 20_000),
        ("20kb", 20_000),
        ("20KB", 20_000),
        ("3m", 3_000_000),
        ("3Mb", 3_000_000),
        ("2g", 2_000_000_000),
        ("2GB", 2_000_000_000),
        ("  7k  ", 7_000),
        ("18446744073709551615", u64::MAX),
    ] {
        assert_eq!(parse_size(text), Ok(bases), "{text}");
    }
}

#[test]
fn decimals_are_taken_and_a_thousand_is_a_thousand() {
    for (text, bases) in [
        ("1.5g", 1_500_000_000),
        ("0.5k", 500),
        ("2.5kb", 2_500),
        ("0.1k", 100),
        // 1.001 times 1000 comes out as 1000.9999999999999, which is rounded and not cut
        ("1.001k", 1001),
        ("2.007kb", 2007),
        ("12.0", 12),
        ("1.", 1),
        (".5k", 500),
    ] {
        assert_eq!(parse_size(text), Ok(bases), "{text}");
    }
}

#[test]
fn what_is_no_size_is_refused() {
    for text in [
        "",
        "k",
        "kb",
        "abc",
        "-5",
        "+5",
        "1.2.3",
        ".",
        "1e3",
        "inf",
        "nan",
        "5x",
        "1 k",
        "1kk",
        "5bk",
        "99999999999g",
        "18446744073709551616",
        "18446744073709551616.0",
        "20000000000.0g",
    ] {
        let err = parse_size(text).unwrap_err();
        assert!(err.contains("is not a size"), "{text}: {err}");
    }
}
