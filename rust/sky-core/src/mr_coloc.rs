//! Two-sample Mendelian Randomization (Wald ratio, IVW, Stock-Yogo F-stat, Steiger
//! directionality) and Wakefield ABF Bayesian Colocalization (`coloc.abf`), failing closed.
//!
//! Engine: `code/blood_genomics/run_f5_twosample_cis_mr.py`. Lean specs:
//! `proof/MendelianRandomizationGuards.lean` and `proof/DiscreteHelmholtzAndMR.lean`
//! (`coloc_posterior_simplex_sum`, `coloc_h4_dominance_iff_weights`, `steiger_asymmetry`,
//! `wald_ratio_sign_iff_pos_exp`, `mr_fstat_ge_10_cross_mult`).

use std::fmt;

use crate::forensic_stats::{chi2_upper_p, norm_sf};

/// Stock-Yogo weak-instrument F-statistic threshold (Guard G28).
pub const STOCK_YOGO_F_MIN: f64 = 10.0;
/// Standard Giambartolomei et al. (2014) `coloc.abf` default prior `(p1, p2, p12)`.
pub const COLOC_DEFAULT_PRIORS: (f64, f64, f64) = (1e-4, 1e-4, 1e-5);

/// Fail-closed refusals for MR and Bayesian colocalization.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MrError {
    /// Empty instrument or SNP locus array supplied.
    EmptyInput,
    /// Input arrays differ in length.
    LengthMismatch,
    /// An input number is NaN or infinite.
    NonFinite {
        /// Index of offending entry (0 for scalar inputs).
        index: usize,
    },
    /// Exposure effect is zero, making the Wald ratio `beta_out / beta_exp` undefined.
    ZeroExposureEffect {
        /// Instrument index.
        index: usize,
    },
    /// Standard error, variance, or sample size is not strictly positive.
    NonPositiveScale {
        /// Entry index.
        index: usize,
    },
    /// Colocalization prior probabilities are invalid (must be positive with `p1 + p2 + p12 < 1`).
    InvalidPriors,
    /// Weights or log-evidence underflowed/overflowed to non-finite values.
    DegenerateWeights,
}

impl fmt::Display for MrError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "mr-coloc guard refused input: {self:?}")
    }
}

impl std::error::Error for MrError {}

/// Single-instrument two-sample Wald ratio Mendelian Randomization result.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct WaldMrResult {
    /// Causal effect estimate `beta_out / beta_exp`.
    pub beta_mr: f64,
    /// First-order standard error `|se_out / beta_exp|`.
    pub se_first_order: f64,
    /// Second-order delta-method standard error incorporating `se_exp`.
    pub se_delta: f64,
    /// Wald Z-statistic `beta_mr / se_delta`.
    pub z: f64,
    /// Two-sided normal p-value.
    pub p_value: f64,
    /// Instrument strength `F = (beta_exp / se_exp)^2`.
    pub f_stat: f64,
    /// Guard G28 strong-instrument indicator (`f_stat >= 10.0`).
    pub strong_instrument: bool,
}

/// Multi-instrument Inverse-Variance Weighted (IVW) Mendelian Randomization result.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct IvwMrResult {
    /// Pooled IVW causal effect estimate.
    pub beta_ivw: f64,
    /// Standard error `sqrt(1 / sum w_i)`.
    pub se_ivw: f64,
    /// Wald Z-statistic `beta_ivw / se_ivw`.
    pub z_ivw: f64,
    /// Two-sided normal p-value.
    pub p_ivw: f64,
    /// Cochran heterogeneity statistic `Q` across instruments (`0.0` for `k = 1`).
    pub cochran_q: f64,
    /// Upper-tail chi-square p-value for Cochran's `Q` (`1.0` for `k = 1`).
    pub cochran_q_p: f64,
    /// Mean instrument `F`-statistic across the `k` instruments.
    pub mean_f: f64,
    /// Number of instruments pooled.
    pub k: usize,
}

/// Steiger variance-explained causal directionality result (Guard G28).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SteigerResult {
    /// Exposure variance explained `z_exp^2 / (z_exp^2 + n_exp)`.
    pub r2_exp: f64,
    /// Outcome variance explained `z_out^2 / (z_out^2 + n_out)`.
    pub r2_out: f64,
    /// Difference `r2_exp - r2_out`.
    pub delta_r2: f64,
    /// True iff `r2_exp > r2_out` (asymmetric & irreflexive per Lean `steiger_asymmetry`).
    pub correct_causal_direction: bool,
}

/// Giambartolomei / Wakefield ABF Bayesian Colocalization posterior probabilities.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ColocResult {
    /// Posterior probabilities `[PP.H0, PP.H1, PP.H2, PP.H3, PP.H4]` summing to `1.0`.
    pub pp: [f64; 5],
    /// Number of harmonized SNPs in the locus.
    pub n_snps: usize,
    /// Guard G28 shared-causal dominance indicator (`PP.H4 >= 3 * PP.H3`).
    pub h4_dominates_h3: bool,
}

/// Exact instrument strength `F = (beta_exp / se_exp)^2`, failing closed on non-finite or `se <= 0`.
pub fn instrument_f_stat(beta_exp: f64, se_exp: f64) -> Result<f64, MrError> {
    if !beta_exp.is_finite() || !se_exp.is_finite() {
        return Err(MrError::NonFinite { index: 0 });
    }
    if se_exp <= 0.0 {
        return Err(MrError::NonPositiveScale { index: 0 });
    }
    let ratio = beta_exp / se_exp;
    let f = ratio * ratio;
    if !f.is_finite() {
        return Err(MrError::DegenerateWeights);
    }
    Ok(f)
}

/// Two-sample Wald ratio Mendelian Randomization with 2nd-order delta-method SE.
pub fn wald_mr(
    beta_exp: f64,
    se_exp: f64,
    beta_out: f64,
    se_out: f64,
) -> Result<WaldMrResult, MrError> {
    for (index, &val) in [beta_exp, se_exp, beta_out, se_out].iter().enumerate() {
        if !val.is_finite() {
            return Err(MrError::NonFinite { index });
        }
    }
    if se_exp <= 0.0 {
        return Err(MrError::NonPositiveScale { index: 1 });
    }
    if se_out <= 0.0 {
        return Err(MrError::NonPositiveScale { index: 3 });
    }
    if beta_exp == 0.0 {
        return Err(MrError::ZeroExposureEffect { index: 0 });
    }
    let beta_mr = beta_out / beta_exp;
    let se_first_order = (se_out / beta_exp).abs();
    let term_out = se_out / beta_exp;
    let term_exp = (beta_out * se_exp) / (beta_exp * beta_exp);
    let se_delta = (term_out * term_out + term_exp * term_exp).sqrt();
    let f_stat = instrument_f_stat(beta_exp, se_exp)?;
    if !(beta_mr.is_finite() && se_first_order.is_finite() && se_delta.is_finite() && se_delta > 0.0) {
        return Err(MrError::DegenerateWeights);
    }
    let z = beta_mr / se_delta;
    let p_value = (2.0 * norm_sf(z.abs()).ok_or(MrError::DegenerateWeights)?).clamp(0.0, 1.0);
    Ok(WaldMrResult {
        beta_mr,
        se_first_order,
        se_delta,
        z,
        p_value,
        f_stat,
        strong_instrument: f_stat >= STOCK_YOGO_F_MIN,
    })
}

/// Multi-instrument second-order Inverse-Variance Weighted (IVW) Mendelian Randomization.
pub fn ivw_mr(
    beta_exp: &[f64],
    se_exp: &[f64],
    beta_out: &[f64],
    se_out: &[f64],
) -> Result<IvwMrResult, MrError> {
    let k = beta_exp.len();
    if k == 0 {
        return Err(MrError::EmptyInput);
    }
    if se_exp.len() != k || beta_out.len() != k || se_out.len() != k {
        return Err(MrError::LengthMismatch);
    }
    let mut ratios = Vec::with_capacity(k);
    let mut weights = Vec::with_capacity(k);
    let mut sum_w = 0.0;
    let mut sum_wr = 0.0;
    let mut sum_f = 0.0;

    for i in 0..k {
        let (be, se, bo, so) = (beta_exp[i], se_exp[i], beta_out[i], se_out[i]);
        if !(be.is_finite() && se.is_finite() && bo.is_finite() && so.is_finite()) {
            return Err(MrError::NonFinite { index: i });
        }
        if se <= 0.0 || so <= 0.0 {
            return Err(MrError::NonPositiveScale { index: i });
        }
        if be == 0.0 {
            return Err(MrError::ZeroExposureEffect { index: i });
        }
        let r = bo / be;
        let t1 = so / be;
        let t2 = (bo * se) / (be * be);
        let var_r = t1 * t1 + t2 * t2;
        if !var_r.is_finite() || var_r <= 0.0 {
            return Err(MrError::DegenerateWeights);
        }
        let w = var_r.recip();
        let f_i = (be / se).powi(2);
        if !(r.is_finite() && w.is_finite() && f_i.is_finite()) {
            return Err(MrError::DegenerateWeights);
        }
        ratios.push(r);
        weights.push(w);
        sum_w += w;
        sum_wr += w * r;
        sum_f += f_i;
    }

    if !(sum_w.is_finite() && sum_w > 0.0 && sum_wr.is_finite()) {
        return Err(MrError::DegenerateWeights);
    }
    let beta_ivw = sum_wr / sum_w;
    let se_ivw = sum_w.recip().sqrt();
    let z_ivw = beta_ivw / se_ivw;
    if !([beta_ivw, se_ivw, z_ivw].iter().all(|v| v.is_finite()) && se_ivw > 0.0) {
        return Err(MrError::DegenerateWeights);
    }
    let p_ivw = (2.0 * norm_sf(z_ivw.abs()).ok_or(MrError::DegenerateWeights)?).clamp(0.0, 1.0);
    let cochran_q = if k > 1 {
        weights.iter().zip(&ratios).map(|(&w, &r)| w * (r - beta_ivw).powi(2)).sum()
    } else {
        0.0
    };
    let cochran_q_p = if k > 1 {
        chi2_upper_p(cochran_q, (k - 1) as f64).ok_or(MrError::DegenerateWeights)?
    } else {
        1.0
    };
    Ok(IvwMrResult {
        beta_ivw,
        se_ivw,
        z_ivw,
        p_ivw,
        cochran_q,
        cochran_q_p,
        mean_f: sum_f / (k as f64),
        k,
    })
}

/// Steiger variance-explained causal directionality test (Guard G28; Lean `steiger_asymmetry`).
pub fn steiger_direction(
    z_exp: f64,
    n_exp: f64,
    z_out: f64,
    n_out: f64,
) -> Result<SteigerResult, MrError> {
    for (index, &val) in [z_exp, n_exp, z_out, n_out].iter().enumerate() {
        if !val.is_finite() {
            return Err(MrError::NonFinite { index });
        }
    }
    if n_exp <= 0.0 {
        return Err(MrError::NonPositiveScale { index: 1 });
    }
    if n_out <= 0.0 {
        return Err(MrError::NonPositiveScale { index: 3 });
    }
    let ze2 = z_exp * z_exp;
    let zo2 = z_out * z_out;
    let r2_exp = ze2 / (ze2 + n_exp);
    let r2_out = zo2 / (zo2 + n_out);
    if !(r2_exp.is_finite() && r2_out.is_finite()) {
        return Err(MrError::DegenerateWeights);
    }
    Ok(SteigerResult {
        r2_exp,
        r2_out,
        delta_r2: r2_exp - r2_out,
        correct_causal_direction: r2_exp > r2_out,
    })
}

fn logaddexp(a: f64, b: f64) -> f64 {
    if a == f64::NEG_INFINITY {
        return b;
    }
    if b == f64::NEG_INFINITY {
        return a;
    }
    let hi = a.max(b);
    let lo = a.min(b);
    hi + (lo - hi).exp().ln_1p()
}

fn logsumexp(xs: &[f64]) -> f64 {
    let max_v = xs.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    if max_v == f64::NEG_INFINITY {
        return f64::NEG_INFINITY;
    }
    let sum_exp: f64 = xs.iter().map(|&v| (v - max_v).exp()).sum();
    max_v + sum_exp.ln()
}

/// Wakefield (2009) / Giambartolomei et al. (2014) Bayesian Colocalization (`coloc.abf`).
///
/// Computes exact posterior probabilities `[PP.H0, PP.H1, PP.H2, PP.H3, PP.H4]` summing to `1.0`
/// (Lean `DiscreteHelmholtzAndMR.coloc_posterior_simplex_sum`), using a cancellation-free `O(m)`
/// prefix/suffix log-sum-exp decomposition for `H3` (`i != j`).
#[allow(clippy::too_many_arguments)]
pub fn coloc_abf(
    beta1: &[f64],
    var1: &[f64],
    beta2: &[f64],
    var2: &[f64],
    w1: f64,
    w2: f64,
    p1: f64,
    p2: f64,
    p12: f64,
) -> Result<ColocResult, MrError> {
    let m = beta1.len();
    if m == 0 {
        return Err(MrError::EmptyInput);
    }
    if var1.len() != m || beta2.len() != m || var2.len() != m {
        return Err(MrError::LengthMismatch);
    }
    if !([w1, w2, p1, p2, p12].iter().all(|v| v.is_finite())) {
        return Err(MrError::NonFinite { index: 0 });
    }
    if w1 <= 0.0 || w2 <= 0.0 {
        return Err(MrError::NonPositiveScale { index: 0 });
    }
    if p1 <= 0.0 || p2 <= 0.0 || p12 <= 0.0 || (p1 + p2 + p12) >= 1.0 {
        return Err(MrError::InvalidPriors);
    }

    let mut log_abf1 = Vec::with_capacity(m);
    let mut log_abf2 = Vec::with_capacity(m);
    let mut log_abf12 = Vec::with_capacity(m);

    for i in 0..m {
        let (b1, v1, b2, v2) = (beta1[i], var1[i], beta2[i], var2[i]);
        if !(b1.is_finite() && v1.is_finite() && b2.is_finite() && v2.is_finite()) {
            return Err(MrError::NonFinite { index: i });
        }
        if v1 <= 0.0 || v2 <= 0.0 {
            return Err(MrError::NonPositiveScale { index: i });
        }
        let r1 = w1 / (v1 + w1);
        let r2 = w2 / (v2 + w2);
        let z1_sq = (b1 * b1) / v1;
        let z2_sq = (b2 * b2) / v2;
        let la1 = 0.5 * ((v1 / (v1 + w1)).ln() + r1 * z1_sq);
        let la2 = 0.5 * ((v2 / (v2 + w2)).ln() + r2 * z2_sq);
        if !(la1.is_finite() && la2.is_finite()) {
            return Err(MrError::DegenerateWeights);
        }
        log_abf1.push(la1);
        log_abf2.push(la2);
        log_abf12.push(la1 + la2);
    }

    let ls1 = logsumexp(&log_abf1);
    let ls2 = logsumexp(&log_abf2);
    let ls12 = logsumexp(&log_abf12);

    // Cancellation-free O(m) log(sum_{i != j} exp(la1[i] + la2[j])) via prefix/suffix logsumexp
    let ls_h3_sum = if m < 2 {
        f64::NEG_INFINITY
    } else {
        let mut pref = vec![f64::NEG_INFINITY; m];
        for i in 1..m {
            pref[i] = logaddexp(pref[i - 1], log_abf2[i - 1]);
        }
        let mut suff = vec![f64::NEG_INFINITY; m];
        for i in (0..(m - 1)).rev() {
            suff[i] = logaddexp(suff[i + 1], log_abf2[i + 1]);
        }
        let terms: Vec<f64> = (0..m)
            .map(|i| log_abf1[i] + logaddexp(pref[i], suff[i]))
            .collect();
        logsumexp(&terms)
    };

    let logs = [
        0.0,
        p1.ln() + ls1,
        p2.ln() + ls2,
        if ls_h3_sum == f64::NEG_INFINITY {
            f64::NEG_INFINITY
        } else {
            p1.ln() + p2.ln() + ls_h3_sum
        },
        p12.ln() + ls12,
    ];
    let log_denom = logsumexp(&logs);
    if !log_denom.is_finite() {
        return Err(MrError::DegenerateWeights);
    }
    let mut pp = [0.0_f64; 5];
    for (slot, &lv) in pp.iter_mut().zip(&logs) {
        *slot = if lv == f64::NEG_INFINITY { 0.0 } else { (lv - log_denom).exp() };
    }
    let total: f64 = pp.iter().sum();
    if !total.is_finite() || total <= 0.0 {
        return Err(MrError::DegenerateWeights);
    }
    for slot in &mut pp {
        *slot /= total;
    }
    let h4_dominates_h3 = pp[4] >= 3.0 * pp[3];
    Ok(ColocResult { pp, n_snps: m, h4_dominates_h3 })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn mr_wald_ivw_steiger_and_coloc_unit_checks() {
        let strong = wald_mr(0.5, 0.05, 0.25, 0.04);
        assert!(strong.is_ok_and(|w| (w.beta_mr - 0.5).abs() < 1e-12 && (w.f_stat - 100.0).abs() < 1e-12 && w.strong_instrument));
        let weak = wald_mr(0.1, 0.05, 0.05, 0.04);
        assert!(weak.is_ok_and(|w| (w.f_stat - 4.0).abs() < 1e-12 && !w.strong_instrument));
        let st = steiger_direction(10.0, 500.0, 5.0, 100_000.0);
        assert!(st.is_ok_and(|s| s.correct_causal_direction && s.r2_exp > s.r2_out));
        let coloc1 = coloc_abf(&[0.4], &[0.002], &[0.4], &[0.002], 0.04, 0.04, 1e-4, 1e-4, 1e-5);
        assert!(coloc1.is_ok_and(|c| c.pp[3] == 0.0 && (c.pp.iter().sum::<f64>() - 1.0).abs() < 1e-12));
    }
}
