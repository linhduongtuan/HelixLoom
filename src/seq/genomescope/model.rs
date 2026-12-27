//! The model of GenomeScope: the k-mer spectrum of a diploid genome as four negative binomial peaks, at one to four times the coverage of
//! a k-mer that is on one of the two copies.

/// What is fitted, in this order: the share of the genome that is duplicated (`d`), the heterozygosity (`r`), the coverage of a k-mer of
/// one copy (`kmercov`), the overdispersion (`bias`) and the length.
pub const NAMES: [&str; 5] = ["d", "r", "kmercov", "bias", "length"];
pub type Params = [f64; 5];

/// The negative binomial probabilities of 0 to `most`, with the mean `mu` and the dispersion `size` (R's `dnbinom`). Each comes from the
/// one before, so that no gamma function is needed and a very large `size` loses nothing. Not a number unless both are above nought.
pub fn nbinom(size: f64, mu: f64, most: usize) -> Vec<f64> {
    if !(size > 0.0 && mu > 0.0) {
        return vec![f64::NAN; most + 1];
    }
    let mut out = vec![0.0; most + 1];
    let step = (mu / (size + mu)).ln();
    let mut log = -size * (mu / size).ln_1p();
    out[0] = log.exp();
    for (x, share) in out.iter_mut().enumerate().skip(1) {
        log += ((size + (x - 1) as f64) / x as f64).ln() + step;
        *share = log.exp();
        // past the peak the rest only gets smaller, and this is nought already
        if *share == 0.0 && x as f64 > mu {
            break;
        }
    }
    out
}

/// The share of the k-mers that hold no heterozygous place, and of those that hold one.
fn shares(r: f64, k: usize) -> (f64, f64) {
    let same = (1.0 - r).powi(k as i32);
    (same, 1.0 - same)
}

fn peaks(weights: &[f64], kmercov: f64, bias: f64, length: f64, most: usize) -> Vec<f64> {
    let mut out = vec![0.0; most + 1];
    for (peak, weight) in (1..).zip(weights) {
        let mu = kmercov * f64::from(peak);
        for (y, p) in out.iter_mut().zip(nbinom(mu / bias, mu, most)) {
            *y += weight * length * p;
        }
    }
    out
}

/// The model at the coverages 0 to `most`.
pub fn predict(p: &Params, k: usize, most: usize) -> Vec<f64> {
    let [d, r, kmercov, bias, length] = *p;
    let (same, differ) = shares(r, k);
    let weights = [
        2.0 * (1.0 - d) * differ + 2.0 * d * differ * differ + 2.0 * d * same * differ,
        (1.0 - d) * same + d * differ * differ,
        2.0 * d * same * differ,
        d * same * same,
    ];
    peaks(&weights, kmercov, bias, length, most)
}

/// The two peaks of what is not duplicated, as GenomeScope's report works them out.
pub fn unique(p: &Params, k: usize, most: usize) -> Vec<f64> {
    let [d, r, kmercov, bias, length] = *p;
    let (same, differ) = shares(r, k);
    let weights = [
        2.0 * (1.0 - d) * differ,
        d * differ * differ + (1.0 - d) * same,
    ];
    peaks(&weights, kmercov, bias, length, most)
}
