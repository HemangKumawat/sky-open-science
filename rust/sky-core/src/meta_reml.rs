//! Random-effects meta-analysis: DerSimonian-Laird and iterative REML, failing closed.
//!
//! Engine: `code/blood_genomics/meta_gene_level_reml_6cohort.py` (`reml_or_dl_meta`,
//! `reml_tau2`, `t_to_hedges_g_paired`). Lean: `proof/MetaAndConfoundGuards.lean`, whose
//! `simonsohnPPGuarded` sets the pattern used throughout: divide only by a quantity already
//! checked positive and finite, and return no value rather than a total-function artefact.

use std::fmt;

/// REML convergence tolerance on `tau^2`, scaled by `1 + tau^2` (engine `tol = 1e-10`).
pub const REML_TOL: f64 = 1e-10;
/// REML iteration cap.
pub const REML_MAX_ITER: usize = 10_000;

/// Between-cohort variance estimator.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Method {
    /// DerSimonian-Laird moment estimator.
    DerSimonianLaird,
    /// Restricted maximum likelihood: Fisher scoring from the DL start, with step halving.
    Reml,
}

/// Fail-closed refusals.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MetaError {
    /// Effect and variance vectors differ in length.
    LengthMismatch {
        /// Number of effects.
        effects: usize,
        /// Number of variances.
        variances: usize,
    },
    /// Fewer than two cohorts: heterogeneity `Q` has no degrees of freedom.
    TooFewCohorts {
        /// Number of cohorts supplied.
        k: usize,
    },
    /// An effect or variance is NaN or infinite.
    NonFinite {
        /// Cohort index.
        index: usize,
    },
    /// Zero or negative within-cohort variance: the weight `1 / v` does not exist.
    NonPositiveVariance {
        /// Cohort index.
        index: usize,
    },
    /// Weights overflow or underflow, so a pooled quantity is not a positive finite number.
    DegenerateWeights,
    /// REML did not converge within [`REML_MAX_ITER`] iterations.
    NotConverged {
        /// Iterations spent.
        iterations: usize,
    },
}

impl fmt::Display for MetaError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "meta-analysis guard refused input: {self:?}")
    }
}

impl std::error::Error for MetaError {}

/// Pooled random-effects estimate.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct MetaResult {
    /// Pooled effect `mu`.
    pub mu: f64,
    /// Standard error of `mu`, `sqrt(1 / sum w)`.
    pub se: f64,
    /// Wald statistic `mu / se`.
    pub z: f64,
    /// Between-cohort variance, `tau^2 >= 0`.
    pub tau2: f64,
    /// Cochran heterogeneity `Q >= 0` (fixed-effect weights).
    pub q: f64,
    /// Higgins `I^2` in `[0, 100]` percent.
    pub i2: f64,
    /// Number of cohorts.
    pub k: usize,
    /// REML iterations used (`0` for DL).
    pub iterations: usize,
}

/// Random-effects pooling of effects `y` with within-cohort variances `v` (engine
/// `reml_or_dl_meta`). On success `tau2 >= 0`, `q >= 0`, `0 <= i2 <= 100`, `se > 0`, all finite.
pub fn random_effects(y: &[f64], v: &[f64], method: Method) -> Result<MetaResult, MetaError> {
    if y.len() != v.len() {
        return Err(MetaError::LengthMismatch { effects: y.len(), variances: v.len() });
    }
    let k = y.len();
    if k < 2 {
        return Err(MetaError::TooFewCohorts { k });
    }
    for (index, (&yi, &vi)) in y.iter().zip(v).enumerate() {
        if !(yi.is_finite() && vi.is_finite()) {
            return Err(MetaError::NonFinite { index });
        }
        if vi <= 0.0 {
            return Err(MetaError::NonPositiveVariance { index });
        }
        if !vi.recip().is_finite() {
            return Err(MetaError::DegenerateWeights);
        }
    }
    // DerSimonian-Laird with w = 1 / v. C = sum w - sum w^2 / sum w is accumulated as
    // 2 sum_{i<j} w_i w_j / sum w, which has no cancellation when one weight dominates.
    let (sw, mu_fe, _) = moments(y, v, 0.0);
    let q: f64 = y.iter().zip(v).map(|(&yi, &vi)| (yi - mu_fe).powi(2) / vi).sum();
    let (mut prefix, mut pairs) = (0.0, 0.0);
    for &vi in v {
        pairs += prefix / vi;
        prefix += vi.recip();
    }
    let c = 2.0 * pairs / sw;
    let df = (k - 1) as f64;
    if !(q.is_finite() && c.is_finite() && c > 0.0) {
        return Err(MetaError::DegenerateWeights);
    }
    let tau_dl = ((q - df) / c).max(0.0);
    let (tau2, iterations) = match method {
        Method::DerSimonianLaird => (tau_dl, 0),
        Method::Reml => reml_tau2(y, v, tau_dl)?,
    };
    let (sw, mu, _) = moments(y, v, tau2);
    let se = sw.recip().sqrt();
    let z = mu / se;
    if !([sw, mu, se, z].iter().all(|x| x.is_finite()) && se > 0.0) {
        return Err(MetaError::DegenerateWeights);
    }
    let i2 = if q > 0.0 { (100.0 * (q - df) / q).clamp(0.0, 100.0) } else { 0.0 };
    Ok(MetaResult { mu, se, z, tau2, q, i2, k, iterations })
}

/// Engine `reml_tau2`: Fisher scoring `t <- max(0, sum w^2 ((y - mu)^2 - v) / sum w^2 + 1 / sum w)`,
/// whose fixed point solves the REML score equation `sum w^2 (y - mu)^2 = sum w - sum w^2 / sum w`.
/// Step halving keeps the restricted likelihood non-decreasing.
fn reml_tau2(y: &[f64], v: &[f64], start: f64) -> Result<(f64, usize), MetaError> {
    let mut tau2 = start;
    let mut ll = reml_loglik(y, v, tau2);
    for iteration in 1..=REML_MAX_ITER {
        let (sw, mu, sw2) = moments(y, v, tau2);
        let num: f64 = y
            .iter()
            .zip(v)
            .map(|(&yi, &vi)| ((yi - mu).powi(2) - vi) / (vi + tau2).powi(2))
            .sum();
        let raw = num / sw2 + sw.recip();
        if !raw.is_finite() {
            return Err(MetaError::DegenerateWeights);
        }
        let mut next = raw.max(0.0);
        let mut ll_next = reml_loglik(y, v, next);
        for _ in 0..60 {
            if ll_next >= ll - 1e-12 * (1.0 + ll.abs()) {
                break;
            }
            next = 0.5 * (tau2 + next);
            ll_next = reml_loglik(y, v, next);
        }
        if !ll_next.is_finite() {
            return Err(MetaError::DegenerateWeights);
        }
        let step = (next - tau2).abs();
        tau2 = next;
        ll = ll_next;
        if step <= REML_TOL * (1.0 + tau2) {
            return Ok((tau2, iteration));
        }
    }
    Err(MetaError::NotConverged { iterations: REML_MAX_ITER })
}

/// Restricted log-likelihood up to a constant: `-(sum ln(v + t) + ln sum w + sum w (y - mu)^2) / 2`.
fn reml_loglik(y: &[f64], v: &[f64], tau2: f64) -> f64 {
    let (sw, mu, _) = moments(y, v, tau2);
    let s: f64 = y
        .iter()
        .zip(v)
        .map(|(&yi, &vi)| (vi + tau2).ln() + (yi - mu).powi(2) / (vi + tau2))
        .sum();
    -0.5 * (s + sw.ln())
}

/// `(sum w, mu, sum w^2)` for random-effects weights `w = 1 / (v + tau2)`.
fn moments(y: &[f64], v: &[f64], tau2: f64) -> (f64, f64, f64) {
    let (mut sw, mut swy, mut sw2) = (0.0, 0.0, 0.0);
    for (&yi, &vi) in y.iter().zip(v) {
        let w = (vi + tau2).recip();
        sw += w;
        swy += w * yi;
        sw2 += w * w;
    }
    (sw, swy / sw, sw2)
}

/// Engine `t_to_hedges_g_paired`: `g = t / sqrt(n) * J(n - 1)`, `v = 1/n + g^2 / (2n)`;
/// `None` for `n < 3` (the small-sample correction needs `df >= 2`) or a non-finite `t`.
pub fn hedges_g_paired(t: f64, n_pairs: usize) -> Option<(f64, f64)> {
    if n_pairs < 3 || !t.is_finite() {
        return None;
    }
    let n = n_pairs as f64;
    let j = 1.0 - 3.0 / (4.0 * (n - 1.0) - 1.0);
    let g = t / n.sqrt() * j;
    Some((g, 1.0 / n + g * g / (2.0 * n)))
}

/// Lean `simonsohnPPGuarded`: `Some(p / alpha)` iff `0 <= p < alpha` with `alpha` finite; the
/// value then lies in `[0, 1)` (Lean `simonsohnPPGuarded_some_unit_interval`).
pub fn simonsohn_pp(p: f64, alpha: f64) -> Option<f64> {
    (alpha.is_finite() && (0.0..alpha).contains(&p)).then_some(p / alpha)
}
