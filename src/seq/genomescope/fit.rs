//! Non-linear least squares by Levenberg and Marquardt, in the place of R's `nls`, for the five parameters of the model.

use super::model::{predict, Params};

/// R's measure of convergence (the part of the residual that a further step could still take away, against the rest) and its limit.
const TOLERANCE: f64 = 1e-5;
/// A fit is given up after `MOST_STEPS`: a low coverage can need well over fifty. Over more than `WIDE` coverages a step costs so much,
/// and what never converges runs them all, that `MOST_STEPS_WIDE` are taken.
const MOST_STEPS: usize = 200;
const MOST_STEPS_WIDE: usize = 50;
const WIDE: usize = 10_000;
/// The least overdispersion: as good as a Poisson peak. Below nought there is no model, and peaks as narrow as Poisson ones (or narrower,
/// as reads spread very evenly give) have their best fit there.
pub(super) const LEAST_BIAS: f64 = 1e-6;

#[derive(Clone, Debug)]
pub struct Fit {
    pub params: Params,
    /// The standard error of each parameter.
    pub errors: Params,
    /// The residual standard error, and the degrees of freedom it has.
    pub sigma: f64,
    pub freedom: usize,
}

type Matrix = [[f64; 5]; 5];

/// Solves `a x = b` by elimination with the largest pivot; `None` when `a` is singular for all that can be told.
fn solve(mut a: Matrix, mut b: Params) -> Option<Params> {
    for col in 0..5 {
        let pivot = (col..5).max_by(|&i, &j| a[i][col].abs().total_cmp(&a[j][col].abs()))?;
        // not a number counts as nought
        let sound = a[pivot][col].abs() > 1e-12;
        if !sound {
            return None;
        }
        a.swap(col, pivot);
        b.swap(col, pivot);
        let (top, rest) = a.split_at_mut(col + 1);
        for (i, row) in rest.iter_mut().enumerate() {
            let factor = row[col] / top[col][col];
            for (cell, above) in row.iter_mut().zip(&top[col]).skip(col) {
                *cell -= factor * above;
            }
            b[col + 1 + i] -= factor * b[col];
        }
    }
    let mut x = [0.0; 5];
    for i in (0..5).rev() {
        let known: f64 = (i + 1..5).map(|j| a[i][j] * x[j]).sum();
        x[i] = (b[i] - known) / a[i][i];
    }
    Some(x)
}

/// The data: `y[i]` k-mers at the coverage `from + i`.
struct Data<'a> {
    k: usize,
    from: usize,
    y: &'a [f64],
}

impl Data<'_> {
    fn model(&self, p: &Params) -> Vec<f64> {
        let mut all = predict(p, self.k, self.from + self.y.len() - 1);
        all.split_off(self.from)
    }

    fn residuals(&self, p: &Params) -> Vec<f64> {
        let model = self.model(p);
        self.y.iter().zip(model).map(|(y, m)| y - m).collect()
    }

    /// The normal equations at `p`, with each column of the Jacobian brought to length one (`scale` holds the lengths).
    fn equations(&self, p: &Params, residuals: &[f64]) -> (Matrix, Params, Params) {
        // the size a parameter has when it is near nought, for the width of the difference
        const SMALL: Params = [0.01, 0.001, 1.0, 0.01, 1.0];
        let columns: Vec<Vec<f64>> = (0..5)
            .map(|j| {
                let h = 1e-6 * p[j].abs().max(SMALL[j]);
                let (mut up, mut down) = (*p, *p);
                up[j] += h;
                down[j] -= h;
                let (up, down) = (self.model(&up), self.model(&down));
                up.iter()
                    .zip(down)
                    .map(|(u, d)| (u - d) / (2.0 * h))
                    .collect()
            })
            .collect();
        let dot = |a: &[f64], b: &[f64]| a.iter().zip(b).map(|(a, b)| a * b).sum::<f64>();
        let mut scale = [1.0; 5];
        for (s, c) in scale.iter_mut().zip(&columns) {
            let length = dot(c, c).sqrt();
            if length > 0.0 {
                *s = length;
            }
        }
        let mut a = [[0.0; 5]; 5];
        let mut g = [0.0; 5];
        for i in 0..5 {
            for j in 0..5 {
                a[i][j] = dot(&columns[i], &columns[j]) / (scale[i] * scale[j]);
            }
            g[i] = dot(&columns[i], residuals) / scale[i];
        }
        (a, g, scale)
    }
}

fn squares(v: &[f64]) -> f64 {
    let sum: f64 = v.iter().map(|x| x * x).sum();
    match sum.is_finite() {
        true => sum,
        false => f64::INFINITY,
    }
}

/// The standard errors from the normal equations at the end; `None` when they are singular (R: "singular gradient").
fn finish(data: &Data<'_>, params: Params, rss: f64) -> Option<Fit> {
    let residuals = data.residuals(&params);
    let (a, _, scale) = data.equations(&params, &residuals);
    let freedom = data.y.len() - 5;
    let variance = rss / freedom as f64;
    let mut errors = [0.0; 5];
    for j in 0..5 {
        let mut one = [0.0; 5];
        one[j] = 1.0;
        let inverse = solve(a, one)?[j];
        errors[j] = (inverse * variance).sqrt() / scale[j];
        if !errors[j].is_finite() {
            return None;
        }
    }
    Some(Fit {
        params,
        errors,
        sigma: variance.sqrt(),
        freedom,
    })
}

/// Fits the model to `y`, the numbers of k-mers at the coverages from `from` on, starting at `start`. `None` when it does not converge.
pub fn fit(y: &[f64], from: usize, k: usize, start: Params) -> Option<Fit> {
    if y.len() <= 5 {
        return None;
    }
    let data = Data { k, from, y };
    let (mut p, mut damping) = (start, 1e-3);
    let mut residuals = data.residuals(&p);
    let mut rss = squares(&residuals);
    let total = squares(y);
    let most = if y.len() > WIDE {
        MOST_STEPS_WIDE
    } else {
        MOST_STEPS
    };
    for _ in 0..most {
        if !rss.is_finite() {
            return None;
        }
        let (mut a, mut g, scale) = data.equations(&p, &residuals);
        // at the least overdispersion and still pushing down: `bias` is held there and the other four are fitted
        if p[3] <= LEAST_BIAS && g[3] < 0.0 {
            for (i, row) in a.iter_mut().enumerate() {
                row[3] = f64::from(i == 3);
            }
            a[3] = [0.0, 0.0, 0.0, 1.0, 0.0];
            g[3] = 0.0;
        }
        let reachable: Option<f64> =
            solve(a, g).map(|z| z.iter().zip(&g).map(|(z, g)| z * g).sum());
        let settled = reachable.is_some_and(|r| (r / (rss - r).max(0.0)).sqrt() < TOLERANCE);
        // data that the model passes through leave nothing to measure convergence against
        if settled || rss <= 1e-20 * total {
            return finish(&data, p, rss);
        }
        loop {
            let mut damped = a;
            for (i, row) in damped.iter_mut().enumerate() {
                row[i] += damping;
            }
            if let Some(step) = solve(damped, g) {
                let mut next: Params = std::array::from_fn(|j| p[j] + step[j] / scale[j]);
                next[3] = next[3].max(LEAST_BIAS);
                let after = data.residuals(&next);
                if squares(&after) < rss {
                    (p, rss, residuals) = (next, squares(&after), after);
                    damping = (damping / 10.0).max(1e-10);
                    break;
                }
            }
            damping *= 10.0;
            if damping > 1e12 {
                return None;
            }
        }
    }
    None
}
