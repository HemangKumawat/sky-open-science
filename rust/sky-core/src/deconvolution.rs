//! Non-negative least squares (Lawson-Hanson active-set NNLS), simplex cell-type
//! deconvolution, and uncentered Guard G25 residual intercept estimation.
//!
//! Engine: `code/blood_genomics/audit_f1_blood_deconvolution_N709.py` (`deconvolve_nnls`,
//! `paired_raw_and_cell_adjusted`). Lean specs: `proof/DeconvolutionConfoundGuard.lean`
//! and `proof/ForensicStatsAndDeconv.lean` (`nnls_convex_combination_bounds`,
//! `nnls_simplex_mass_conservation`, `g25_multicell_uncentered_cancellation`).

use std::fmt;

/// KKT dual-gradient optimality tolerance for Lawson-Hanson NNLS.
const KKT_TOL: f64 = 1e-12;
/// Relative pivot threshold below which an upper-triangular `R` diagonal is treated as singular.
const RANK_TOL: f64 = 1e-12;

/// Fail-closed refusals for NNLS deconvolution and Guard G25 OLS adjustment.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum DeconvError {
    /// Zero rows or zero columns supplied.
    EmptyInput,
    /// Matrix or vector length does not match declared dimensions.
    DimensionMismatch {
        /// Expected number of elements.
        expected: usize,
        /// Supplied number of elements.
        got: usize,
    },
    /// An input entry is NaN or infinite.
    NonFinite {
        /// Flat index of the first non-finite value.
        index: usize,
    },
    /// All NNLS weights collapsed to zero, so simplex normalization `w / sum(w)` is undefined.
    ZeroTotalMass,
    /// Insufficient degrees of freedom (`n_samples <= 1 + n_covariates`) or rank-deficient design.
    SingularDesign,
    /// Active-set solver exceeded its iteration cap without meeting KKT optimality.
    NotConverged {
        /// Iterations spent.
        iterations: usize,
    },
}

impl fmt::Display for DeconvError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "deconvolution guard refused input: {self:?}")
    }
}

impl std::error::Error for DeconvError {}

/// Solution of `min_{x >= 0} ||A x - b||_2`.
#[derive(Debug, Clone, PartialEq)]
pub struct NnlsResult {
    /// Non-negative coefficient vector `x` (`x[j] >= 0.0` for every `j`).
    pub weights: Vec<f64>,
    /// Euclidean residual norm `||A x - b||_2`.
    pub residual_norm: f64,
    /// Active-set outer iterations performed.
    pub iterations: usize,
}

/// Simplex-normalized NNLS deconvolution result (`sum(proportions) == 1.0`).
#[derive(Debug, Clone, PartialEq)]
pub struct SimplexResult {
    /// Raw non-negative NNLS weights.
    pub weights: Vec<f64>,
    /// Simplex proportions `w_j / sum(w)` lying in `[0, 1]` and summing to `1`.
    pub proportions: Vec<f64>,
    /// Total mass `sum(w) > 0`.
    pub total_mass: f64,
    /// Euclidean NNLS residual norm `||A w - b||_2`.
    pub residual_norm: f64,
    /// Active-set outer iterations performed.
    pub iterations: usize,
}

/// Guard G25 uncentered OLS cell-fraction-adjusted intercept estimate.
#[derive(Debug, Clone, PartialEq)]
pub struct UncenteredOlsResult {
    /// Uncentered intercept `E[delta_y | delta_frac = 0]` (intracellular effect).
    pub intercept: f64,
    /// Standard error of the intercept.
    pub intercept_se: f64,
    /// Student `t`-statistic of the intercept (`0.0` on exact noiseless zero intercept).
    pub intercept_t: f64,
    /// Residual degrees of freedom `n_samples - 1 - n_covariates`.
    pub df: usize,
    /// Estimated lineage-shift slopes `beta_1 .. beta_p`.
    pub slopes: Vec<f64>,
    /// Uncentered residual sum of squares.
    pub rss: f64,
}

fn check_finite(xs: &[f64]) -> Result<(), DeconvError> {
    match xs.iter().position(|x| !x.is_finite()) {
        Some(index) => Err(DeconvError::NonFinite { index }),
        None => Ok(()),
    }
}

/// Solves unconstrained least squares `min ||M z - rhs||_2` via Householder QR decomposition,
/// where `M` is column-major (`cols.len()` columns, each of length `n_rows`).
/// Returns `Some((z, r_upper))` when `M` has full column rank, `None` when rank-deficient.
fn qr_least_squares(cols: &[Vec<f64>], rhs: &[f64]) -> Option<(Vec<f64>, Vec<Vec<f64>>)> {
    let m = rhs.len();
    let p = cols.len();
    if p == 0 || m < p {
        return None;
    }
    let mut a: Vec<Vec<f64>> = cols.to_vec();
    let mut b = rhs.to_vec();

    for k in 0..p {
        let mut norm_sq = 0.0;
        for row in a[k].iter().skip(k) {
            norm_sq += row * row;
        }
        let norm = norm_sq.sqrt();
        if !norm.is_finite() || norm == 0.0 {
            return None;
        }
        let alpha = if a[k][k] >= 0.0 { -norm } else { norm };
        let v0 = a[k][k] - alpha;
        let mut v_norm_sq = v0 * v0;
        for row in a[k].iter().skip(k + 1) {
            v_norm_sq += row * row;
        }
        if v_norm_sq == 0.0 || !v_norm_sq.is_finite() {
            return None;
        }
        let beta = 2.0 / v_norm_sq;
        let mut v = vec![0.0; m - k];
        v[0] = v0;
        v[1..].copy_from_slice(&a[k][(k + 1)..m]);
        // Apply reflection to columns k..p
        for col in a.iter_mut().skip(k) {
            let mut dot = 0.0;
            for i in 0..(m - k) {
                dot += v[i] * col[k + i];
            }
            let scale = beta * dot;
            for i in 0..(m - k) {
                col[k + i] -= scale * v[i];
            }
        }
        // Exact diagonal placement avoids rounding drift
        a[k][k] = alpha;
        a[k][(k + 1)..m].fill(0.0);
        // Apply reflection to rhs
        let mut dot_b = 0.0;
        for i in 0..(m - k) {
            dot_b += v[i] * b[k + i];
        }
        let scale_b = beta * dot_b;
        for i in 0..(m - k) {
            b[k + i] -= scale_b * v[i];
        }
    }

    // Check numerical rank against largest |R_kk|
    let max_diag = (0..p).map(|k| a[k][k].abs()).fold(0.0_f64, f64::max);
    if !max_diag.is_finite() || max_diag == 0.0 {
        return None;
    }
    for (k, col) in a.iter().enumerate().take(p) {
        if !col[k].is_finite() || col[k].abs() <= RANK_TOL * max_diag {
            return None;
        }
    }

    // Back-substitution on upper-triangular R (stored column-major in top p x p of `a`)
    let mut z = vec![0.0; p];
    for i in (0..p).rev() {
        let mut rhs_i = b[i];
        for j in (i + 1)..p {
            rhs_i -= a[j][i] * z[j];
        }
        let zi = rhs_i / a[i][i];
        if !zi.is_finite() {
            return None;
        }
        z[i] = zi;
    }

    let r_upper: Vec<Vec<f64>> = (0..p).map(|i| (0..p).map(|j| if j >= i { a[j][i] } else { 0.0 }).collect()).collect();
    Some((z, r_upper))
}

/// Fail-closed Lawson-Hanson (1974) active-set Non-Negative Least Squares solver
/// minimizing `||A x - b||_2` subject to `x >= 0`.
///
/// `a` is row-major with `n_rows * n_cols` entries; `b` has length `n_rows`.
pub fn nnls_solve(
    a: &[f64],
    n_rows: usize,
    n_cols: usize,
    b: &[f64],
) -> Result<NnlsResult, DeconvError> {
    if n_rows == 0 || n_cols == 0 {
        return Err(DeconvError::EmptyInput);
    }
    let expected_a = n_rows.checked_mul(n_cols).ok_or(DeconvError::EmptyInput)?;
    if a.len() != expected_a {
        return Err(DeconvError::DimensionMismatch { expected: expected_a, got: a.len() });
    }
    if b.len() != n_rows {
        return Err(DeconvError::DimensionMismatch { expected: n_rows, got: b.len() });
    }
    check_finite(a)?;
    check_finite(b)?;

    let cols: Vec<Vec<f64>> = (0..n_cols)
        .map(|j| (0..n_rows).map(|i| a[i * n_cols + j]).collect())
        .collect();
    let max_a = a.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
    let max_b = b.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
    let grad_scale = (max_a * max_b).max(1.0);

    let mut passive = vec![false; n_cols];
    let mut blocked = vec![false; n_cols];
    let mut x = vec![0.0_f64; n_cols];
    let max_outer = (10 * n_cols).max(50);
    let max_inner = (10 * n_cols).max(50);

    for outer in 0..max_outer {
        // Residual r = b - A x
        let mut r = b.to_vec();
        for j in 0..n_cols {
            let xj = x[j];
            if xj != 0.0 {
                for (ri, &aij) in r.iter_mut().zip(&cols[j]) {
                    *ri -= aij * xj;
                }
            }
        }
        // Dual gradient w = A^T r; select largest positive inactive coordinate
        let mut best_idx: Option<usize> = None;
        let mut best_val = KKT_TOL * grad_scale;
        for j in 0..n_cols {
            if passive[j] || blocked[j] {
                continue;
            }
            let wj: f64 = cols[j].iter().zip(&r).map(|(&aij, &ri)| aij * ri).sum();
            if !wj.is_finite() {
                return Err(DeconvError::NonFinite { index: j });
            }
            if wj > best_val {
                best_val = wj;
                best_idx = Some(j);
            }
        }
        let Some(t) = best_idx else {
            // KKT optimality reached
            let residual_norm = residual_l2(&cols, &x, b)?;
            return Ok(NnlsResult { weights: x, residual_norm, iterations: outer });
        };

        passive[t] = true;
        // Inner feasibility loop
        let mut converged_inner = false;
        for _ in 0..max_inner {
            let active_cols: Vec<usize> = (0..n_cols).filter(|&j| passive[j]).collect();
            if active_cols.is_empty() {
                converged_inner = true;
                break;
            }
            let sub_cols: Vec<Vec<f64>> = active_cols.iter().map(|&j| cols[j].clone()).collect();
            let Some((s_sub, _)) = qr_least_squares(&sub_cols, b) else {
                // Newly introduced column is linearly dependent on current passive set
                passive[t] = false;
                blocked[t] = true;
                converged_inner = true;
                break;
            };
            let mut s = vec![0.0_f64; n_cols];
            for (&j, &val) in active_cols.iter().zip(&s_sub) {
                s[j] = val;
            }
            if active_cols.iter().all(|&j| s[j] > 0.0) {
                x = s;
                blocked.fill(false);
                converged_inner = true;
                break;
            }
            // Interpolate to boundary along the segment x -> s
            let mut alpha = f64::INFINITY;
            for &j in &active_cols {
                if s[j] <= 0.0 {
                    let denom = x[j] - s[j];
                    if denom > 0.0 {
                        let cand = x[j] / denom;
                        if cand < alpha {
                            alpha = cand;
                        }
                    }
                }
            }
            if !alpha.is_finite() || alpha < 0.0 {
                passive[t] = false;
                blocked[t] = true;
                converged_inner = true;
                break;
            }
            for &j in &active_cols {
                x[j] += alpha * (s[j] - x[j]);
                if x[j] <= 1e-15 {
                    x[j] = 0.0;
                    passive[j] = false;
                }
            }
        }
        if !converged_inner {
            return Err(DeconvError::NotConverged { iterations: outer + 1 });
        }
    }

    Err(DeconvError::NotConverged { iterations: max_outer })
}

fn residual_l2(cols: &[Vec<f64>], x: &[f64], b: &[f64]) -> Result<f64, DeconvError> {
    let mut r = b.to_vec();
    for (j, col) in cols.iter().enumerate() {
        let xj = x[j];
        for (ri, &aij) in r.iter_mut().zip(col) {
            *ri -= aij * xj;
        }
    }
    let norm = r.iter().map(|v| v * v).sum::<f64>().sqrt();
    if !norm.is_finite() {
        return Err(DeconvError::NonFinite { index: 0 });
    }
    Ok(norm)
}

/// Solves NNLS deconvolution `min_{w >= 0} ||A w - b||_2` and projects onto the probability
/// simplex `p_j = w_j / sum(w)` (Lean `nnls_simplex_mass_conservation`). Fails closed with
/// [`DeconvError::ZeroTotalMass`] whenever `sum(w) <= 0`.
pub fn deconvolve_simplex(
    a: &[f64],
    n_rows: usize,
    n_cols: usize,
    b: &[f64],
) -> Result<SimplexResult, DeconvError> {
    let nnls = nnls_solve(a, n_rows, n_cols, b)?;
    let total_mass: f64 = nnls.weights.iter().sum();
    if !total_mass.is_finite() || total_mass <= 0.0 {
        return Err(DeconvError::ZeroTotalMass);
    }
    let proportions: Vec<f64> = nnls.weights.iter().map(|&w| (w / total_mass).clamp(0.0, 1.0)).collect();
    if proportions.iter().any(|p| !p.is_finite()) {
        return Err(DeconvError::ZeroTotalMass);
    }
    Ok(SimplexResult {
        weights: nnls.weights,
        proportions,
        total_mass,
        residual_norm: nnls.residual_norm,
        iterations: nnls.iterations,
    })
}

/// Guard G25 uncentered OLS residual intercept estimator:
/// fits `delta_y_i = alpha + sum_{c=1..p} beta_c * delta_fracs_{i, c} + eps_i` WITHOUT
/// centering `delta_fracs`, so `alpha = E[delta_y | delta_frac = 0]` removes systematic
/// leukocyte demargination (Lean `DeconvolutionConfoundGuard.uncentered_ols_recovers_intracellular`
/// and `ForensicStatsAndDeconv.g25_multicell_uncentered_cancellation`).
///
/// `delta_fracs` is row-major with `n_samples * n_covariates` entries.
pub fn uncentered_ols_intercept(
    delta_y: &[f64],
    delta_fracs: &[f64],
    n_samples: usize,
    n_covariates: usize,
) -> Result<UncenteredOlsResult, DeconvError> {
    if n_samples == 0 {
        return Err(DeconvError::EmptyInput);
    }
    if delta_y.len() != n_samples {
        return Err(DeconvError::DimensionMismatch { expected: n_samples, got: delta_y.len() });
    }
    let expected_df = n_samples.checked_mul(n_covariates).ok_or(DeconvError::EmptyInput)?;
    if delta_fracs.len() != expected_df {
        return Err(DeconvError::DimensionMismatch { expected: expected_df, got: delta_fracs.len() });
    }
    check_finite(delta_y)?;
    check_finite(delta_fracs)?;

    let p = 1 + n_covariates;
    if n_samples <= p {
        return Err(DeconvError::SingularDesign);
    }

    // Build column-major uncentered design matrix X = [1, delta_fracs]
    let mut cols: Vec<Vec<f64>> = Vec::with_capacity(p);
    cols.push(vec![1.0_f64; n_samples]);
    for c in 0..n_covariates {
        cols.push((0..n_samples).map(|i| delta_fracs[i * n_covariates + c]).collect());
    }

    let (coef, r_upper) = qr_least_squares(&cols, delta_y).ok_or(DeconvError::SingularDesign)?;
    let intercept = coef[0];
    let slopes = coef[1..].to_vec();

    // Residual sum of squares
    let mut rss = 0.0;
    for i in 0..n_samples {
        let mut pred = intercept;
        for (c, &bc) in slopes.iter().enumerate() {
            pred += bc * delta_fracs[i * n_covariates + c];
        }
        let e = delta_y[i] - pred;
        rss += e * e;
    }
    if !rss.is_finite() {
        return Err(DeconvError::NonFinite { index: 0 });
    }

    // Compute ((X^T X)^(-1))_{0,0} = ||R^(-T) e_0||_2^2 via forward substitution on R^T u = e_0
    let mut u = vec![0.0_f64; p];
    for i in 0..p {
        let mut rhs = if i == 0 { 1.0 } else { 0.0 };
        for j in 0..i {
            rhs -= r_upper[j][i] * u[j];
        }
        let ui = rhs / r_upper[i][i];
        if !ui.is_finite() {
            return Err(DeconvError::SingularDesign);
        }
        u[i] = ui;
    }
    let cov00: f64 = u.iter().map(|v| v * v).sum();
    let df = n_samples - p;
    let s2 = rss / (df as f64);
    let intercept_se = (s2 * cov00).sqrt();
    if !intercept_se.is_finite() {
        return Err(DeconvError::SingularDesign);
    }
    let intercept_t = if intercept_se > 0.0 {
        intercept / intercept_se
    } else if intercept.abs() <= 1e-15 {
        0.0
    } else {
        intercept.signum() * f64::INFINITY
    };

    Ok(UncenteredOlsResult { intercept, intercept_se, intercept_t, df, slopes, rss })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn nnls_clamps_negative_coordinates_and_preserves_simplex() {
        let a = [1.0, 0.0, 0.0, 1.0];
        let b = [2.5, -1.0];
        let sol = nnls_solve(&a, 2, 2, &b);
        assert!(sol.is_ok());
        if let Ok(r) = sol {
            assert!((r.weights[0] - 2.5).abs() < 1e-12);
            assert_eq!(r.weights[1], 0.0);
            assert!((r.residual_norm - 1.0).abs() < 1e-12);
        }
        let sim = deconvolve_simplex(&a, 2, 2, &b);
        assert!(sim.is_ok());
        if let Ok(s) = sim {
            assert!((s.proportions[0] - 1.0).abs() < 1e-12);
            assert_eq!(s.proportions[1], 0.0);
        }
    }

    #[test]
    fn g25_uncentered_ols_eliminates_planted_monocyte_shift() {
        // Lean `g25_planted_shift_exact_cancellation`: eM - eL = 3, deInt = 0, systematic shift
        let df = [0.10, 0.12, 0.15, 0.18, 0.20, 0.22];
        let dy: Vec<f64> = df.iter().map(|&f| 3.0 * f).collect();
        let res = uncentered_ols_intercept(&dy, &df, df.len(), 1);
        assert!(res.is_ok());
        if let Ok(ols) = res {
            assert!(ols.intercept.abs() < 1e-12);
            assert!((ols.slopes[0] - 3.0).abs() < 1e-12);
            assert_eq!(ols.df, 4);
        }
    }
}
