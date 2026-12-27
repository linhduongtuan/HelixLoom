//! The best length of one branch by Newton's method, from the length it has: the likelihood of the branch, its slope and its
//! curvature in the logarithm of the length, from the same sums over patterns that `EdgeScan` makes, with the derivatives of the
//! transition matrix (`P' = Q P`, `P'' = Q Q P`). A few steps take the place of the twenty tries of golden-section search, which
//! stays as the way out where Newton's steps do not settle.

use super::Env;
use crate::seq::likelihood::{
    expm, golden, mat_mul, EdgeScan, LOG_TOLERANCE, MAX_BRANCH, MIN_BRANCH,
};

/// Steps at the most before golden-section search takes over.
const STEPS: usize = 30;
/// A step in the logarithm of the length smaller than this is the last.
const SETTLED: f64 = 1e-6;
/// The longest step, in the logarithm of the length (a factor of about twenty).
const LONGEST: f64 = 3.0;
/// Halvings of a step that lowers the likelihood, at the most.
const HALVINGS: usize = 30;

/// The log-likelihood of the branch at length `exp(u)`, its slope and its curvature in `u`; `None` where a pattern's likelihood is not
/// a positive number.
fn at(scan: &EdgeScan, env: &Env, u: f64) -> Option<[f64; 3]> {
    let t = u.exp();
    let p = expm(env.q, t);
    let p1 = mat_mul(env.q, &p);
    let p2 = mat_mul(env.q, &p1);
    let mut sum = [scan.taken, 0.0, 0.0];
    for (w, count) in scan.weights.iter().zip(&env.sites.counts) {
        let [mut l, mut l1, mut l2] = [0.0; 3];
        for (k, w) in w.iter().enumerate() {
            let (i, j) = (k / 4, k % 4);
            l += w * p[i][j];
            l1 += w * p1[i][j];
            l2 += w * p2[i][j];
        }
        if l <= 0.0 || !l.is_finite() {
            return None;
        }
        let (a, b) = (l1 / l, l2 / l);
        sum[0] += count * l.ln();
        sum[1] += count * a;
        sum[2] += count * (b - a * a);
    }
    // from `t` to `u = ln t`
    Some([sum[0], t * sum[1], t * t * sum[2] + t * sum[1]])
}

fn newton(scan: &EdgeScan, env: &Env, start: f64) -> Option<f64> {
    let (low, high) = (MIN_BRANCH.ln(), MAX_BRANCH.ln());
    let mut u = start.max(MIN_BRANCH).ln().clamp(low, high);
    let mut here = at(scan, env, u)?;
    for _ in 0..STEPS {
        // Newton's step where the curve bends down, else a push the way it rises
        let step = if here[2] < 0.0 {
            -here[1] / here[2]
        } else {
            here[1].signum()
        };
        let mut step = step.clamp(-LONGEST, LONGEST);
        let mut halvings = 0;
        let (next, there) = loop {
            let next = (u + step).clamp(low, high);
            let there = at(scan, env, next)?;
            if there[0] >= here[0] - 1e-12 * here[0].abs() {
                break (next, there);
            }
            halvings += 1;
            if halvings > HALVINGS {
                return None;
            }
            step /= 2.0;
        };
        let moved = (next - u).abs();
        (u, here) = (next, there);
        if moved < SETTLED {
            return Some(u.exp());
        }
    }
    None
}

/// The best length of the branch, found from `start`.
pub(super) fn best_length(scan: &EdgeScan, env: &Env, start: f64) -> f64 {
    newton(scan, env, start).unwrap_or_else(|| {
        golden(
            |x| scan.ln_likelihood(env.sites, env.q, x.exp()),
            MIN_BRANCH.ln(),
            MAX_BRANCH.ln(),
            LOG_TOLERANCE,
        )
        .exp()
    })
}
