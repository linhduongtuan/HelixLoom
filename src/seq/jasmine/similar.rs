//! How alike two inserted sequences are: by the k-mers they share, or by the changes that turn one into the other.

/// The most cells of the table that one comparison by edit distance may fill (a few seconds): a larger one is refused.
const MOST_CELLS: u128 = 1_000_000_000;

/// The k-mers of the bases of a sequence, sorted. Letters that are not A, C, G or T are passed over, so that a k-mer spans them.
/// `k` is from 1 to 31.
pub fn kmers(seq: &[u8], k: usize) -> Vec<u64> {
    let mask = (1u64 << (2 * k)) - 1;
    let (mut word, mut seen) = (0u64, 0usize);
    let mut all = Vec::new();
    for b in seq {
        let code = match b.to_ascii_uppercase() {
            b'A' => 0,
            b'C' => 1,
            b'G' => 2,
            b'T' => 3,
            _ => continue,
        };
        word = ((word << 2) | code) & mask;
        seen += 1;
        if seen >= k {
            all.push(word);
        }
    }
    all.sort_unstable();
    all
}

/// The k-mers in both over the k-mers in either, each as often as it is there; 1 when a sequence has none.
pub fn jaccard(a: &[u64], b: &[u64]) -> f64 {
    if a.is_empty() || b.is_empty() {
        return 1.0;
    }
    let (mut i, mut j, mut both) = (0, 0, 0usize);
    while i < a.len() && j < b.len() {
        match a[i].cmp(&b[j]) {
            std::cmp::Ordering::Less => i += 1,
            std::cmp::Ordering::Greater => j += 1,
            std::cmp::Ordering::Equal => {
                both += 1;
                i += 1;
                j += 1;
            }
        }
    }
    both as f64 / (a.len() + b.len() - both) as f64
}

/// Whether one minus the edit distance over the longer length is at least `need`. Only the cells that a distance still small enough
/// can pass through are filled, two rows at a time.
pub fn edit_similar(a: &[u8], b: &[u8], need: f64) -> Result<bool, String> {
    let (a, b) = if a.len() <= b.len() { (a, b) } else { (b, a) };
    let (short, long) = (a.len(), b.len());
    let slack = (1.0 - need + 1e-9) * long as f64;
    if slack < 0.0 {
        return Ok(false);
    }
    let most = (slack as usize).min(long);
    // letters that both begin with, or end with, change nothing
    let same = |(x, y): &(&u8, &u8)| x.eq_ignore_ascii_case(y);
    let start = a.iter().zip(b).take_while(same).count();
    let (a, b) = (&a[start..], &b[start..]);
    let end = a.iter().rev().zip(b.iter().rev()).take_while(same).count();
    let (a, b) = (&a[..a.len() - end], &b[..b.len() - end]);
    if b.len() <= most {
        return Ok(true);
    }
    if b.len() - a.len() > most {
        return Ok(false);
    }
    let cells = (a.len() as u128 + 1) * (2 * most + 1).min(b.len() + 1) as u128;
    if cells > MOST_CELLS {
        return Err(format!(
            "two inserted sequences of {short} and {long} bases are too long to be compared by --use-edit-dist; leave it out to compare their k-mers"
        ));
    }
    Ok(within(a, b, most))
}

/// Whether the edit distance of `a` and the longer `b` is at most `most`.
fn within(a: &[u8], b: &[u8], most: usize) -> bool {
    const FAR: usize = usize::MAX / 2;
    let mut above = vec![FAR; b.len() + 1];
    let mut row = vec![FAR; b.len() + 1];
    for (j, v) in above.iter_mut().enumerate().take(most + 1) {
        *v = j;
    }
    for i in 1..=a.len() {
        let low = i.saturating_sub(most);
        let high = b.len().min(i + most);
        let mut best = FAR;
        if low == 0 {
            row[0] = i;
            best = i;
        } else {
            row[low - 1] = FAR;
        }
        for j in low.max(1)..=high {
            let change = usize::from(!a[i - 1].eq_ignore_ascii_case(&b[j - 1]));
            let v = (above[j - 1] + change)
                .min(above[j] + 1)
                .min(row[j - 1] + 1);
            row[j] = v;
            best = best.min(v);
        }
        if best > most {
            return false;
        }
        std::mem::swap(&mut above, &mut row);
    }
    above[b.len()] <= most
}

#[cfg(test)]
mod tests;
