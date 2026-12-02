//! Sizes as people write them on a command line: `500`, `20kb`, `1.5g`.

/// A number of bases: a whole number, or a number (a decimal point allowed) followed by `k`, `m` or `g`, each with or without a `b`, in
/// any case. A thousand is 1,000 (not 1,024), as the README of Filtlong writes "Mbp" and "Gbp".
pub fn parse_size(text: &str) -> Result<u64, String> {
    let bad = || {
        format!("'{text}' is not a size: write a number, with k, m or g after it if you like (for example 500, 20kb, 1.5g).")
    };
    let lower = text.trim().to_ascii_lowercase();
    let (digits, factor) = [
        ("kb", 1_000u64),
        ("k", 1_000),
        ("mb", 1_000_000),
        ("m", 1_000_000),
        ("gb", 1_000_000_000),
        ("g", 1_000_000_000),
    ]
    .iter()
    .find_map(|&(suffix, factor)| lower.strip_suffix(suffix).map(|d| (d, factor)))
    .unwrap_or((lower.as_str(), 1));
    // (a second point is refused by the float parser below)
    let dots = digits.matches('.').count();
    if digits.is_empty() || !digits.bytes().all(|b| b.is_ascii_digit() || b == b'.') {
        return Err(bad());
    }
    if dots == 0 {
        let whole: u64 = digits.parse().map_err(|_| bad())?;
        return whole.checked_mul(factor).ok_or_else(bad);
    }
    let value = digits.parse::<f64>().map_err(|_| bad())? * factor as f64;
    // 2^64 as a float is the first value that does not fit
    if !value.is_finite() || value >= 18_446_744_073_709_551_616.0 {
        return Err(bad());
    }
    Ok(value.round() as u64)
}

#[cfg(test)]
mod tests;
