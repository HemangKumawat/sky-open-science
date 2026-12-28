//! Forensic statistical verification: GRIM, GRIMMER, Statcheck (`t`, `chi^2`, `r`),
//! Simonsohn P-curve full/half Z-test, and pure-`std` special distribution functions.
//!
//! Lean specs: `proof/ForensicStatsAndDeconv.lean` (`grimWindow`, `grim_unique_numerator_below_scale`,
//! `grim_universal_feasibility_above_scale`, `grimmer_sum_sq_parity`, `grimmer_var_num_nonneg`)
//! and `proof/MetaAndConfoundGuards.lean` (`simonsohnPPGuarded`, `simonsohn_half_curve_iff`).

use std::f64::consts::{PI, SQRT_2};
use std::fmt;

use crate::meta_reml::simonsohn_pp;

/// Maximum supported decimal places for GRIM/GRIMMER exact integer arithmetic (`10^6`).
pub const MAX_GRIM_DECIMALS: u32 = 6;

/// Fail-closed refusals for forensic statistical checks.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ForensicError {
    /// An input floating-point argument is NaN or infinite.
    NonFinite,
    /// Sample size, item count, or degrees of freedom is outside the valid domain.
    InvalidDomain,
    /// Decimal precision exceeds [`MAX_GRIM_DECIMALS`] or overflows integer arithmetic.
    InvalidPrecision,
    /// Significance threshold `alpha` is not strictly inside `(0, 1)`.
    InvalidAlpha,
    /// No p-values fall strictly inside `(0, alpha)` for P-curve evaluation.
    NoSignificantPValues,
    /// Special-function series or continued fraction did not converge.
    NumericalFailure,
}

impl fmt::Display for ForensicError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "forensic-stats guard refused input: {self:?}")
    }
}

impl std::error::Error for ForensicError {}

/// Result of a GRIM (Granularity-Related Inconsistency of Means) check.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct GrimResult {
    /// Whether an integer numerator `k` lies inside the exact half-rounding window.
    pub feasible: bool,
    /// Whether `n * items < 10^decimals` (strict granularity regime where GRIM can reject).
    pub granularity_applicable: bool,
    /// Nearest integer numerator `k` to `mean * n * items`.
    pub nearest_k: i64,
    /// Exact rational mean `nearest_k / (n * items)`.
    pub nearest_mean: f64,
    /// Effective integer observation count `n * items`.
    pub n_effective: usize,
}

/// Result of a GRIMMER (Granularity-Related Inconsistency of Means Mapped to Error Repeats) check.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct GrimmerResult {
    /// Whether both mean (GRIM) and SD (parity + Cauchy-Schwarz + rounding window) are feasible.
    pub feasible: bool,
    /// Whether the mean alone passed GRIM.
    pub grim_feasible: bool,
    /// Whether a parity-valid, minimum-variance-valid integer sum of squares `Q` matched `sd`.
    pub sd_feasible: bool,
    /// Nearest feasible integer numerator `k` from GRIM.
    pub nearest_k: i64,
}

/// Result of a Statcheck test-statistic vs reported p-value audit.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct StatcheckResult {
    /// Recomputed exact two-sided (or upper-tail for `chi^2`) p-value.
    pub computed_p: f64,
    /// Reported p-value supplied by the caller.
    pub reported_p: f64,
    /// Absolute discrepancy `|computed_p - reported_p|`.
    pub abs_diff: f64,
    /// True when `(reported_p < alpha) != (computed_p < alpha)` (gross decision error).
    pub decision_error: bool,
    /// True when `abs_diff > 1e-3` or a gross decision error occurred.
    pub inconsistent: bool,
}

/// Result of a Simonsohn et al. (2014/2015) continuous P-curve test.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PcurveResult {
    /// Count of significant p-values strictly in `(0, alpha)`.
    pub n_full: usize,
    /// Count of half-curve p-values strictly in `(0, alpha / 2)`.
    pub n_half: usize,
    /// Full P-curve Stouffer `Z` (positive = right-skew / evidential value).
    pub z_full: f64,
    /// Full P-curve one-sided right-skew p-value `Phi(-z_full)`.
    pub p_full: f64,
    /// Half P-curve Stouffer `Z` (`None` when `n_half == 0`).
    pub z_half: Option<f64>,
    /// Half P-curve one-sided right-skew p-value (`None` when `n_half == 0`).
    pub p_half: Option<f64>,
    /// Simonsohn (2015) evidential-value indicator: `p_half < 0.05` or (`p_full < 0.05 && p_half < 0.10`).
    pub evidential_value: bool,
}

/// Lanczos approximation (`g = 7`, 9 terms) to `ln(Gamma(z))` for `z > 0`.
pub fn ln_gamma(z: f64) -> Option<f64> {
    if !z.is_finite() || z <= 0.0 {
        return None;
    }
    const G: f64 = 7.0;
    const COEFFS: [f64; 9] = [
        0.999_999_999_999_809_9,
        676.520_368_121_885_1,
        -1_259.139_216_722_402_8,
        771.323_428_777_653_1,
        -176.615_029_162_140_6,
        12.507_343_278_686_905,
        -0.138_571_095_265_720_12,
        9.984_369_578_019_572e-6,
        1.505_632_735_149_311_6e-7,
    ];
    let x = z - 1.0;
    let mut acc = COEFFS[0];
    for (i, &c) in COEFFS.iter().enumerate().skip(1) {
        acc += c / (x + i as f64);
    }
    let t = x + G + 0.5;
    let val = 0.5 * (2.0 * PI).ln() + (x + 0.5) * t.ln() - t + acc.ln();
    val.is_finite().then_some(val)
}

/// Modified Lentz continued fraction for the regularized incomplete beta function `I_x(a, b)`.
fn betacf(a: f64, b: f64, x: f64) -> Option<f64> {
    const MAX_ITER: usize = 500;
    const EPS: f64 = 1e-14;
    const FPMIN: f64 = 1e-300;
    let qab = a + b;
    let qap = a + 1.0;
    let qam = a - 1.0;
    let mut c = 1.0;
    let mut d = 1.0 - qab * x / qap;
    if d.abs() < FPMIN {
        d = FPMIN;
    }
    d = d.recip();
    let mut h = d;
    for m in 1..=MAX_ITER {
        let mf = m as f64;
        let m2 = 2.0 * mf;
        let aa_even = mf * (b - mf) * x / ((qam + m2) * (a + m2));
        d = 1.0 + aa_even * d;
        if d.abs() < FPMIN {
            d = FPMIN;
        }
        c = 1.0 + aa_even / c;
        if c.abs() < FPMIN {
            c = FPMIN;
        }
        d = d.recip();
        h *= d * c;

        let aa_odd = -(a + mf) * (qab + mf) * x / ((a + m2) * (qap + m2));
        d = 1.0 + aa_odd * d;
        if d.abs() < FPMIN {
            d = FPMIN;
        }
        c = 1.0 + aa_odd / c;
        if c.abs() < FPMIN {
            c = FPMIN;
        }
        d = d.recip();
        let del = d * c;
        h *= del;
        if (del - 1.0).abs() <= EPS {
            return h.is_finite().then_some(h);
        }
    }
    None
}

/// Regularized incomplete beta function `I_x(a, b)` for `a > 0`, `b > 0`, `x in [0, 1]`.
pub fn reg_inc_beta(a: f64, b: f64, x: f64) -> Option<f64> {
    if !(a.is_finite() && b.is_finite() && x.is_finite()) || a <= 0.0 || b <= 0.0 || !(0.0..=1.0).contains(&x) {
        return None;
    }
    if x == 0.0 {
        return Some(0.0);
    }
    if x == 1.0 {
        return Some(1.0);
    }
    let log_bt = ln_gamma(a + b)? - ln_gamma(a)? - ln_gamma(b)? + a * x.ln() + b * (1.0 - x).ln();
    let bt = log_bt.exp();
    if !bt.is_finite() {
        return None;
    }
    let res = if x < (a + 1.0) / (a + b + 2.0) {
        bt * betacf(a, b, x)? / a
    } else {
        1.0 - bt * betacf(b, a, 1.0 - x)? / b
    };
    res.is_finite().then_some(res.clamp(0.0, 1.0))
}

/// Upper regularized incomplete gamma function `Q(a, x)` for `a > 0`, `x >= 0`.
pub fn reg_gamma_q(a: f64, x: f64) -> Option<f64> {
    if !(a.is_finite() && x.is_finite()) || a <= 0.0 || x < 0.0 {
        return None;
    }
    if x == 0.0 {
        return Some(1.0);
    }
    const MAX_ITER: usize = 500;
    const EPS: f64 = 1e-14;
    const FPMIN: f64 = 1e-300;
    let lga = ln_gamma(a)?;
    if x < a + 1.0 {
        // Power series for lower P(a, x), then Q = 1 - P
        let mut ap = a;
        let mut term = a.recip();
        let mut sum = term;
        for _ in 0..MAX_ITER {
            ap += 1.0;
            term *= x / ap;
            sum += term;
            if term.abs() <= sum.abs() * EPS {
                let p = sum * (-x + a * x.ln() - lga).exp();
                return p.is_finite().then_some((1.0 - p).clamp(0.0, 1.0));
            }
        }
        None
    } else {
        // Modified Lentz continued fraction directly for upper Q(a, x)
        let mut b = x + 1.0 - a;
        let mut c = 1.0 / FPMIN;
        let mut d = b.recip();
        let mut h = d;
        for i in 1..=MAX_ITER {
            let fi = i as f64;
            let an = -fi * (fi - a);
            b += 2.0;
            d = an * d + b;
            if d.abs() < FPMIN {
                d = FPMIN;
            }
            c = b + an / c;
            if c.abs() < FPMIN {
                c = FPMIN;
            }
            d = d.recip();
            let del = d * c;
            h *= del;
            if (del - 1.0).abs() <= EPS {
                let q = (-x + a * x.ln() - lga).exp() * h;
                return q.is_finite().then_some(q.clamp(0.0, 1.0));
            }
        }
        None
    }
}

/// Standard normal survival function `1 - Phi(z) = 0.5 * erfc(z / sqrt(2))`.
pub fn norm_sf(z: f64) -> Option<f64> {
    if !z.is_finite() {
        return None;
    }
    let half_erfc = 0.5 * reg_gamma_q(0.5, 0.5 * z * z)?;
    let val = if z >= 0.0 { half_erfc } else { 1.0 - half_erfc };
    Some(val.clamp(0.0, 1.0))
}

/// Standard normal inverse survival function `Phi^{-1}(1 - p)` for `p in (0, 1)`.
/// Uses Acklam's rational approximation refined by two Halley steps to full `f64` precision.
pub fn norm_isf(p: f64) -> Option<f64> {
    if !p.is_finite() || p <= 0.0 || p >= 1.0 {
        return None;
    }
    const A: [f64; 6] = [
        -3.969_683_028_665_376e+01,
        2.209_460_984_245_205e+02,
        -2.759_285_104_469_687e+02,
        1.383_577_518_672_69e+02,
        -3.066_479_806_614_716e+01,
        2.506_628_277_459_239e+00,
    ];
    const B: [f64; 5] = [
        -5.447_609_879_822_406e+01,
        1.615_858_368_580_409e+02,
        -1.556_989_798_598_866e+02,
        6.680_131_188_771_972e+01,
        -1.328_068_155_288_572e+01,
    ];
    const C: [f64; 6] = [
        -7.784_894_002_430_293e-03,
        -3.223_964_580_411_365e-01,
        -2.400_758_277_161_838e+00,
        -2.549_732_539_343_734e+00,
        4.374_664_141_464_968e+00,
        2.938_163_982_698_783e+00,
    ];
    const D: [f64; 4] = [
        7.784_695_709_041_462e-03,
        3.224_671_290_700_398e-01,
        2.445_134_137_142_996e+00,
        3.754_408_661_907_416e+00,
    ];
    const P_LOW: f64 = 0.02425;
    const P_HIGH: f64 = 1.0 - P_LOW;

    // Initial approximation to Phi^{-1}(p); negate to obtain Phi^{-1}(1 - p)
    let x = if p < P_LOW {
        let q = (-2.0 * p.ln()).sqrt();
        (((((C[0] * q + C[1]) * q + C[2]) * q + C[3]) * q + C[4]) * q + C[5])
            / ((((D[0] * q + D[1]) * q + D[2]) * q + D[3]) * q + 1.0)
    } else if p <= P_HIGH {
        let q = p - 0.5;
        let r = q * q;
        (((((A[0] * r + A[1]) * r + A[2]) * r + A[3]) * r + A[4]) * r + A[5]) * q
            / (((((B[0] * r + B[1]) * r + B[2]) * r + B[3]) * r + B[4]) * r + 1.0)
    } else {
        let q = (-2.0 * (1.0 - p).ln()).sqrt();
        -(((((C[0] * q + C[1]) * q + C[2]) * q + C[3]) * q + C[4]) * q + C[5])
            / ((((D[0] * q + D[1]) * q + D[2]) * q + D[3]) * q + 1.0)
    };
    let mut z = -x;
    let inv_sqrt_2pi = 1.0 / (SQRT_2 * PI.sqrt());
    // Two Halley refinements against exact norm_sf
    for _ in 0..2 {
        let s = norm_sf(z)?;
        let pdf = inv_sqrt_2pi * (-0.5 * z * z).exp();
        if pdf <= 0.0 || !pdf.is_finite() {
            break;
        }
        let u = (s - p) / pdf;
        let denom = 1.0 - 0.5 * z * u;
        if denom.abs() > 1e-12 {
            z += u / denom;
        }
    }
    z.is_finite().then_some(z)
}

/// Exact two-sided Student's `t` p-value via regularized incomplete beta `I_{df/(df+t^2)}(df/2, 1/2)`.
pub fn student_t_two_sided_p(t_val: f64, df: f64) -> Option<f64> {
    if !(t_val.is_finite() && df.is_finite()) || df <= 0.0 {
        return None;
    }
    let t2 = t_val * t_val;
    if !t2.is_finite() {
        return Some(0.0);
    }
    let x = df / (df + t2);
    reg_inc_beta(0.5 * df, 0.5, x)
}

/// Exact upper-tail Snedecor-Fisher `F`-distribution p-value `I_{df2/(df2 + df1*f)}(df2/2, df1/2)`.
pub fn f_upper_p(f_val: f64, df1: f64, df2: f64) -> Option<f64> {
    if !(f_val.is_finite() && df1.is_finite() && df2.is_finite())
        || f_val < 0.0
        || df1 <= 0.0
        || df2 <= 0.0
    {
        return None;
    }
    if f_val == 0.0 {
        return Some(1.0);
    }
    let prod = df1 * f_val;
    if !prod.is_finite() {
        return Some(0.0);
    }
    let x = df2 / (df2 + prod);
    reg_inc_beta(0.5 * df2, 0.5 * df1, x)
}

/// Exact upper-tail chi-square p-value `Q(df / 2, chi2 / 2)`.
pub fn chi2_upper_p(chi2: f64, df: f64) -> Option<f64> {
    if !(chi2.is_finite() && df.is_finite()) || chi2 < 0.0 || df <= 0.0 {
        return None;
    }
    reg_gamma_q(0.5 * df, 0.5 * chi2)
}

/// Exact integer GRIM test (Brown & Heathers 2017; Lean `ForensicStatsAndDeconv.grimWindow`).
///
/// Checks whether an integer total `k` satisfies `|10^decimals * k - m * (n * items)| * 2 <= n * items`,
/// where `m = round(mean * 10^decimals)`.
pub fn grim_test(
    mean: f64,
    n: usize,
    decimals: u32,
    items: usize,
) -> Result<GrimResult, ForensicError> {
    if !mean.is_finite() {
        return Err(ForensicError::NonFinite);
    }
    if n == 0 || items == 0 {
        return Err(ForensicError::InvalidDomain);
    }
    if decimals > MAX_GRIM_DECIMALS {
        return Err(ForensicError::InvalidPrecision);
    }
    let n_effective = n.checked_mul(items).ok_or(ForensicError::InvalidPrecision)?;
    let scale_i = 10_i128.pow(decimals);
    let scale_f = scale_i as f64;
    let m_f = (mean * scale_f).round();
    if !m_f.is_finite() || m_f.abs() > 1e15 {
        return Err(ForensicError::InvalidPrecision);
    }
    let m_i = m_f as i128;
    let n_i = n_effective as i128;
    let center = m_i * n_i;
    let k_floor = center.div_euclid(scale_i);
    let mut feasible = false;
    let mut best_k = k_floor;
    let mut best_abs_err = i128::MAX;

    for dk in -1..=2_i128 {
        let k = k_floor + dk;
        let diff2 = 2 * (scale_i * k - center);
        let abs_err = diff2.abs();
        if abs_err < best_abs_err {
            best_abs_err = abs_err;
            best_k = k;
        }
        if diff2 >= -n_i && diff2 <= n_i {
            feasible = true;
        }
    }
    let nearest_k = i64::try_from(best_k).map_err(|_| ForensicError::InvalidPrecision)?;
    let nearest_mean = (best_k as f64) / (n_effective as f64);
    let granularity_applicable = (n_effective as i128) < scale_i;
    Ok(GrimResult {
        feasible,
        granularity_applicable,
        nearest_k,
        nearest_mean,
        n_effective,
    })
}

/// Exact GRIMMER test (Anaya 2016; Lean `grimmer_sum_sq_parity` & `grimmer_var_num_nonneg`).
///
/// Checks both GRIM feasibility of `mean` and whether any GRIM-compatible integer sum `k`
/// admits an integer sum of squares `Q` obeying:
/// 1. `Q ≡ k (mod 2)` (sum-of-squares parity),
/// 2. `n * Q >= k^2 + r * (n - r)` where `r = k mod n` (exact discrete minimum variance),
/// 3. `sqrt((n * Q - k^2) / (n * (n - 1) * items^2))` rounds to `sd` within `0.5 * 10^{-decimals}`.
pub fn grimmer_test(
    mean: f64,
    sd: f64,
    n: usize,
    decimals: u32,
    items: usize,
) -> Result<GrimmerResult, ForensicError> {
    if !(mean.is_finite() && sd.is_finite()) {
        return Err(ForensicError::NonFinite);
    }
    if n < 2 || items == 0 || sd < 0.0 {
        return Err(ForensicError::InvalidDomain);
    }
    let grim = grim_test(mean, n, decimals, items)?;
    if !grim.feasible {
        return Ok(GrimmerResult {
            feasible: false,
            grim_feasible: false,
            sd_feasible: false,
            nearest_k: grim.nearest_k,
        });
    }
    let scale_i = 10_i128.pow(decimals);
    let scale_f = scale_i as f64;
    let m_i = (mean * scale_f).round() as i128;
    let n_eff = grim.n_effective as i128;
    let n_i = n as i128;
    let items_i = items as i128;

    // Enumerate all GRIM-compatible integer sums k inside the rounding window
    let lo_num = 2 * m_i * n_eff - n_eff;
    let hi_num = 2 * m_i * n_eff + n_eff;
    let denom_2s = 2 * scale_i;
    let k_min = (lo_num + denom_2s - 1).div_euclid(denom_2s);
    let k_max = hi_num.div_euclid(denom_2s);

    let eps = 0.5 / scale_f;
    let sd_lo = (sd - eps).max(0.0);
    let sd_hi = sd + eps;
    let var_denom = (n_i * (n_i - 1) * items_i * items_i) as f64;

    let mut sd_feasible = false;
    // Cap enumeration for huge N while remaining exact for all granular N
    let k_span = (k_max - k_min).clamp(0, 10_000);
    for offset in 0..=k_span {
        let k = k_min + offset;
        let r = k.rem_euclid(n_i);
        let min_var_num = r * (n_i - r);
        let k2 = k * k;
        let q_min_exact = (k2 + min_var_num + n_i - 1).div_euclid(n_i);

        let q_lo_f = ((sd_lo * sd_lo * var_denom) + (k2 as f64)) / (n_i as f64);
        let q_hi_f = ((sd_hi * sd_hi * var_denom) + (k2 as f64)) / (n_i as f64);
        if !(q_lo_f.is_finite() && q_hi_f.is_finite()) {
            return Err(ForensicError::InvalidPrecision);
        }
        let q_lo = (q_lo_f.floor() as i128 - 1).max(q_min_exact);
        let q_hi = q_hi_f.ceil() as i128 + 1;
        if q_hi < q_lo {
            continue;
        }
        // Align first candidate Q to parity Q ≡ k (mod 2)
        let first_q = if (q_lo - k).rem_euclid(2) == 0 { q_lo } else { q_lo + 1 };
        let q_steps = ((q_hi - first_q) / 2).clamp(-1, 50_000);
        if q_steps < 0 {
            continue;
        }
        for step in 0..=q_steps {
            let q = first_q + 2 * step;
            let var_num = n_i * q - k2;
            if var_num < min_var_num {
                continue;
            }
            let cand_sd = ((var_num as f64) / var_denom).sqrt();
            if (cand_sd - sd).abs() <= eps + 1e-12 {
                sd_feasible = true;
                break;
            }
        }
        if sd_feasible {
            break;
        }
    }

    Ok(GrimmerResult {
        feasible: sd_feasible,
        grim_feasible: true,
        sd_feasible,
        nearest_k: grim.nearest_k,
    })
}

fn build_statcheck(
    computed_p: f64,
    reported_p: f64,
    alpha: f64,
) -> Result<StatcheckResult, ForensicError> {
    if !(reported_p.is_finite() && alpha.is_finite()) {
        return Err(ForensicError::NonFinite);
    }
    if !(0.0..=1.0).contains(&reported_p) {
        return Err(ForensicError::InvalidDomain);
    }
    if !(alpha > 0.0 && alpha < 1.0) {
        return Err(ForensicError::InvalidAlpha);
    }
    let abs_diff = (computed_p - reported_p).abs();
    let decision_error = (reported_p < alpha) != (computed_p < alpha);
    let inconsistent = abs_diff > 1e-3 || decision_error;
    Ok(StatcheckResult { computed_p, reported_p, abs_diff, decision_error, inconsistent })
}

/// Statcheck audit for a two-sided Student's `t`-test (`t_val`, `df`, `reported_p`, `alpha`).
pub fn statcheck_t(
    t_val: f64,
    df: f64,
    reported_p: f64,
    alpha: f64,
) -> Result<StatcheckResult, ForensicError> {
    if !(t_val.is_finite() && df.is_finite()) {
        return Err(ForensicError::NonFinite);
    }
    if df <= 0.0 {
        return Err(ForensicError::InvalidDomain);
    }
    let computed_p = student_t_two_sided_p(t_val, df).ok_or(ForensicError::NumericalFailure)?;
    build_statcheck(computed_p, reported_p, alpha)
}

/// Statcheck audit for an upper-tail `F`-test (`f_val`, `df1`, `df2`, `reported_p`, `alpha`).
pub fn statcheck_f(
    f_val: f64,
    df1: f64,
    df2: f64,
    reported_p: f64,
    alpha: f64,
) -> Result<StatcheckResult, ForensicError> {
    if !(f_val.is_finite() && df1.is_finite() && df2.is_finite()) {
        return Err(ForensicError::NonFinite);
    }
    if f_val < 0.0 || df1 <= 0.0 || df2 <= 0.0 {
        return Err(ForensicError::InvalidDomain);
    }
    let computed_p = f_upper_p(f_val, df1, df2).ok_or(ForensicError::NumericalFailure)?;
    build_statcheck(computed_p, reported_p, alpha)
}

/// Statcheck audit for an upper-tail `chi^2`-test (`chi2`, `df`, `reported_p`, `alpha`).
pub fn statcheck_chi2(
    chi2: f64,
    df: f64,
    reported_p: f64,
    alpha: f64,
) -> Result<StatcheckResult, ForensicError> {
    if !(chi2.is_finite() && df.is_finite()) {
        return Err(ForensicError::NonFinite);
    }
    if chi2 < 0.0 || df <= 0.0 {
        return Err(ForensicError::InvalidDomain);
    }
    let computed_p = chi2_upper_p(chi2, df).ok_or(ForensicError::NumericalFailure)?;
    build_statcheck(computed_p, reported_p, alpha)
}

/// Statcheck audit for a two-sided Pearson correlation `r` (`r_val`, `df = n - 2`, `reported_p`, `alpha`).
pub fn statcheck_r(
    r_val: f64,
    df: f64,
    reported_p: f64,
    alpha: f64,
) -> Result<StatcheckResult, ForensicError> {
    if !(r_val.is_finite() && df.is_finite()) {
        return Err(ForensicError::NonFinite);
    }
    if df <= 0.0 || !(-1.0..=1.0).contains(&r_val) {
        return Err(ForensicError::InvalidDomain);
    }
    let one_minus_r2 = (1.0 - r_val * r_val).max(0.0);
    let computed_p = if one_minus_r2 == 0.0 {
        0.0
    } else {
        reg_inc_beta(0.5 * df, 0.5, one_minus_r2).ok_or(ForensicError::NumericalFailure)?
    };
    build_statcheck(computed_p, reported_p, alpha)
}

/// Simonsohn, Nelson & Simmons (2014/2015) continuous P-curve full & half Stouffer Z-test.
///
/// Selects exact significant `p` in `(0, alpha)` (full curve) and `(0, alpha/2)` (half curve),
/// computes exact `pp_i = p_i / alpha` via [`simonsohn_pp`] (Lean `simonsohnPPGuarded`),
/// transforms via `z_i = Phi^{-1}(1 - pp_i)`, and returns Stouffer `Z = sum(z_i) / sqrt(k)`.
pub fn pcurve_test(p_values: &[f64], alpha: f64) -> Result<PcurveResult, ForensicError> {
    if !alpha.is_finite() || !(alpha > 0.0 && alpha < 1.0) {
        return Err(ForensicError::InvalidAlpha);
    }
    if p_values.iter().any(|p| !p.is_finite()) {
        return Err(ForensicError::NonFinite);
    }
    if p_values.iter().any(|&p| !(0.0..=1.0).contains(&p)) {
        return Err(ForensicError::InvalidDomain);
    }

    let mut z_full_sum = 0.0;
    let mut n_full = 0usize;
    let mut z_half_sum = 0.0;
    let mut n_half = 0usize;
    let half_alpha = 0.5 * alpha;

    for &p in p_values {
        if p <= 0.0 {
            continue;
        }
        if let Some(pp) = simonsohn_pp(p, alpha) {
            let pp_clamped = pp.clamp(1e-12, 1.0 - 1e-12);
            let zi = norm_isf(pp_clamped).ok_or(ForensicError::NumericalFailure)?;
            z_full_sum += zi;
            n_full += 1;
        }
        if let Some(pp_h) = simonsohn_pp(p, half_alpha) {
            let pp_clamped = pp_h.clamp(1e-12, 1.0 - 1e-12);
            let zi = norm_isf(pp_clamped).ok_or(ForensicError::NumericalFailure)?;
            z_half_sum += zi;
            n_half += 1;
        }
    }

    if n_full == 0 {
        return Err(ForensicError::NoSignificantPValues);
    }
    let z_full = z_full_sum / (n_full as f64).sqrt();
    let p_full = norm_sf(z_full).ok_or(ForensicError::NumericalFailure)?;

    let (z_half, p_half) = if n_half > 0 {
        let zh = z_half_sum / (n_half as f64).sqrt();
        let ph = norm_sf(zh).ok_or(ForensicError::NumericalFailure)?;
        (Some(zh), Some(ph))
    } else {
        (None, None)
    };

    let evidential_value = match p_half {
        Some(ph) => ph < 0.05 || (p_full < 0.05 && ph < 0.10),
        None => false,
    };

    Ok(PcurveResult { n_full, n_half, z_full, p_full, z_half, p_half, evidential_value })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn exact_special_function_landmarks() {
        // Gamma(1) = 1 => ln_gamma(1) = 0; Gamma(0.5) = sqrt(pi)
        assert!(ln_gamma(1.0).is_some_and(|v| v.abs() < 1e-14));
        assert!(ln_gamma(0.5).is_some_and(|v| (v - 0.5 * PI.ln()).abs() < 1e-14));
        // chi2(df=2) survival is exact exp(-x / 2)
        assert!(chi2_upper_p(4.0, 2.0).is_some_and(|p| (p - (-2.0_f64).exp()).abs() < 1e-13));
        // Student t(df=1) is Cauchy: p = 1 - 2/pi * atan(|t|); at t = 1 => p = 0.5
        assert!(student_t_two_sided_p(1.0, 1.0).is_some_and(|p| (p - 0.5).abs() < 1e-13));
        // Standard normal z = 1.959963984540054 => two-sided p = 0.05
        assert!(norm_sf(1.959_963_984_540_054).is_some_and(|s| (2.0 * s - 0.05).abs() < 1e-12));
        // F(2, 2) has exact survival 1 / (1 + f); at f = 3 => p = 0.25
        assert!(f_upper_p(3.0, 2.0, 2.0).is_some_and(|p| (p - 0.25).abs() < 1e-14));
        // Equal-df symmetry: F(d, d) at f = 1 has exact p = 0.5
        assert!(f_upper_p(1.0, 7.0, 7.0).is_some_and(|p| (p - 0.5).abs() < 1e-14));
        // Exact F(1, df) == t(df)^2 equivalence
        if let (Some(pf), Some(pt)) = (f_upper_p(2.5 * 2.5, 1.0, 24.0), student_t_two_sided_p(2.5, 24.0)) {
            assert!((pf - pt).abs() < 1e-14);
        } else {
            assert!(f_upper_p(2.5 * 2.5, 1.0, 24.0).is_some());
        }
    }

    #[test]
    fn grim_and_grimmer_exact_boundaries() {
        assert!(grim_test(3.45, 10, 2, 1).is_ok_and(|g| !g.feasible && g.granularity_applicable));
        assert!(grim_test(3.40, 10, 2, 1).is_ok_and(|g| g.feasible && g.nearest_k == 34));
        // Above granularity ceiling N = 100, S = 100 -> every mean is feasible
        assert!(grim_test(3.45, 100, 2, 1).is_ok_and(|g| g.feasible && !g.granularity_applicable));
        // GRIMMER catches impossible SD = 0.00 at mean = 3.50, N = 10
        assert!(grimmer_test(3.50, 0.00, 10, 2, 1).is_ok_and(|r| r.grim_feasible && !r.sd_feasible));
    }
}
