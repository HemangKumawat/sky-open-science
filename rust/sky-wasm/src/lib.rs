//! Zero-`unsafe`-block WebAssembly (`wasm32-unknown-unknown`) browser kernel wrapping all 7
//! `#![forbid(unsafe_code)]` scientific modules of `sky-core`.
//!
//! All mathematical computation lives in `#![forbid(unsafe_code)]` crate `sky-core`; this
//! thin `cdylib` shim allows `unsafe_code` strictly on the `#[no_mangle]` ABI export attributes.
#![deny(unsafe_code)]

use std::sync::{Mutex, OnceLock};

use sky_core::biophysics::{alveolar_ventilation, crit_tidal_volume, eq_paco2};
use sky_core::cartan_dec::TriMesh;
use sky_core::deconvolution::{deconvolve_simplex, uncentered_ols_intercept};
use sky_core::docking_le::{
    decoy_selectivity, le_bind, le_gbsa_dominance, mmgbsa_multi_replica, welch_t_test,
};
use sky_core::forensic_stats::{
    grim_test, grimmer_test, pcurve_test, statcheck_chi2, statcheck_f, statcheck_r, statcheck_t,
};
use sky_core::meta_reml::{random_effects, simonsohn_pp, Method};
use sky_core::mr_coloc::{coloc_abf, ivw_mr, steiger_direction, wald_mr};

/// Exact physiological constant `K = 863 * 0.25` (L/min * mmHg) from `simulate_sky_dynamics.py`.
const K_CO2: f64 = 863.0 * 0.25;

#[derive(Default)]
struct Scratch {
    ys: Vec<f64>,
    vs: Vec<f64>,
    faces: Vec<[usize; 3]>,
    phases: Vec<f64>,
    nnls_a: Vec<f64>,
    nnls_b: Vec<f64>,
    g25_y: Vec<f64>,
    g25_x: Vec<f64>,
    mr_be: Vec<f64>,
    mr_se: Vec<f64>,
    mr_bo: Vec<f64>,
    mr_so: Vec<f64>,
    coloc_b1: Vec<f64>,
    coloc_v1: Vec<f64>,
    coloc_b2: Vec<f64>,
    coloc_v2: Vec<f64>,
    pcurve_ps: Vec<f64>,
    mmgbsa_reps: Vec<Vec<f64>>,
    welch_a: Vec<f64>,
    welch_b: Vec<f64>,
    out_vec: Vec<f64>,
    out: [f64; 16],
}

fn scratch() -> &'static Mutex<Scratch> {
    static BUF: OnceLock<Mutex<Scratch>> = OnceLock::new();
    BUF.get_or_init(|| Mutex::new(Scratch::default()))
}

fn with_scratch<R>(default: R, f: impl FnOnce(&mut Scratch) -> R) -> R {
    match scratch().lock() {
        Ok(mut guard) => f(&mut guard),
        Err(_) => default,
    }
}

/// Read output slot `idx` (`0..16`) populated by the most recent WASM kernel call.
#[allow(unsafe_code)]
#[no_mangle]
pub extern "C" fn wasm_out_get(idx: u32) -> f64 {
    with_scratch(f64::NAN, |s| s.out.get(idx as usize).copied().unwrap_or(f64::NAN))
}

/// Length of the variable-length output vector populated by vector-returning kernels (e.g. NNLS).
#[allow(unsafe_code)]
#[no_mangle]
pub extern "C" fn wasm_vec_len() -> u32 {
    with_scratch(0, |s| s.out_vec.len() as u32)
}

/// Read element `idx` of the variable-length output vector populated by the most recent kernel call.
#[allow(unsafe_code)]
#[no_mangle]
pub extern "C" fn wasm_vec_get(idx: u32) -> f64 {
    with_scratch(f64::NAN, |s| s.out_vec.get(idx as usize).copied().unwrap_or(f64::NAN))
}

/* =========================== 1. BIOPHYSICS (PRESERVED) =========================== */

/// Steady-state arterial PaCO2 (mmHg) at cadence `f_hz`, tidal volume `vt` (L), dead space `vd` (L).
#[allow(unsafe_code)]
#[no_mangle]
pub extern "C" fn wasm_eq_paco2(f_hz: f64, vt: f64, vd: f64) -> f64 {
    eq_paco2(K_CO2, f_hz, vt, vd).unwrap_or(f64::NAN)
}

/// Alveolar ventilation V_A (L/min) = 60 * f_hz * max(0, vt - vd).
#[allow(unsafe_code)]
#[no_mangle]
pub extern "C" fn wasm_alveolar_ventilation(f_hz: f64, vt: f64, vd: f64) -> f64 {
    alveolar_ventilation(f_hz, vt, vd)
}

/// Critical alkalosis tidal-volume ceiling `V_crit` (L) for floor `p_min` (mmHg).
#[allow(unsafe_code)]
#[no_mangle]
pub extern "C" fn wasm_crit_vt(f_hz: f64, vd: f64, p_min: f64) -> f64 {
    crit_tidal_volume(K_CO2, f_hz, vd, p_min).unwrap_or(f64::NAN)
}

/// High-altitude Alveolar Gas Equation `PAO2` (mmHg) at elevation `alt_m` (ISA barometric law, FiO2=0.2093, RQ=0.82).
#[allow(unsafe_code)]
#[no_mangle]
pub extern "C" fn wasm_altitude_pao2(alt_m: f64, f_hz: f64, vt: f64, vd: f64) -> f64 {
    let Some(paco2) = eq_paco2(K_CO2, f_hz, vt, vd) else {
        return f64::NAN;
    };
    if !alt_m.is_finite() || !(-500.0..=9000.0).contains(&alt_m) {
        return f64::NAN;
    }
    let pb = 760.0 * (1.0 - 2.25577e-5 * alt_m).powf(5.25588);
    let pio2 = 0.2093 * (pb - 47.0);
    pio2 - paco2 / 0.82
}

/* ==================== 2. META-ANALYSIS: DL, REML, PAULE-MANDEL, HKSJ ==================== */

/// Simonsohn continuous P-curve pp-value (`p / alpha`) for Guard G16.
#[allow(unsafe_code)]
#[no_mangle]
pub extern "C" fn wasm_simonsohn_pp(p: f64, alpha: f64) -> f64 {
    simonsohn_pp(p, alpha).unwrap_or(f64::NAN)
}

/// Clear buffered `(effect, se)` pairs for REML/DL/Paule-Mandel meta-analysis.
#[allow(unsafe_code)]
#[no_mangle]
pub extern "C" fn wasm_reml_clear() {
    with_scratch((), |s| {
        s.ys.clear();
        s.vs.clear();
    });
}

/// Push one cohort `(effect_y, se)` pair into the meta-analysis buffer (stores `v = se^2`).
#[allow(unsafe_code)]
#[no_mangle]
pub extern "C" fn wasm_reml_push(y: f64, se: f64) {
    with_scratch((), |s| {
        s.ys.push(y);
        s.vs.push(se * se);
    });
}

/// Run random-effects meta-analysis (`method_code`: `0` -> DL, `2` -> Paule-Mandel, other nonzero -> REML).
/// Returns `1` on success (`out[0..11] = [mu, se, z, tau2, q, i2, k, hksj_q, hksj_se, hksj_t, hksj_df]`),
/// `0` on fail-closed error. Preserves exact `out[0..7]` layout for v2 callers.
#[allow(unsafe_code)]
#[no_mangle]
pub extern "C" fn wasm_reml_run(use_reml: i32) -> i32 {
    with_scratch(0, |s| {
        let method = match use_reml {
            0 => Method::DerSimonianLaird,
            2 => Method::PauleMandel,
            _ => Method::Reml,
        };
        match random_effects(&s.ys, &s.vs, method) {
            Ok(res) => {
                s.out[0] = res.mu;
                s.out[1] = res.se;
                s.out[2] = res.z;
                s.out[3] = res.tau2;
                s.out[4] = res.q;
                s.out[5] = res.i2;
                s.out[6] = res.k as f64;
                s.out[7] = res.hksj_q;
                s.out[8] = res.hksj_se;
                s.out[9] = res.hksj_t;
                s.out[10] = res.hksj_df;
                1
            }
            Err(_) => {
                s.out.fill(f64::NAN);
                0
            }
        }
    })
}

/* =========================== 3. CARTAN-DEC (PRESERVED) =========================== */

/// Clear buffered triangle faces and electrode phases for Cartan-DEC evaluation.
#[allow(unsafe_code)]
#[no_mangle]
pub extern "C" fn wasm_dec_clear() {
    with_scratch((), |s| {
        s.faces.clear();
        s.phases.clear();
    });
}

/// Push one coherently oriented CCW triangle face `(v0, v1, v2)`.
#[allow(unsafe_code)]
#[no_mangle]
pub extern "C" fn wasm_dec_push_face(v0: u32, v1: u32, v2: u32) {
    with_scratch((), |s| s.faces.push([v0 as usize, v1 as usize, v2 as usize]));
}

/// Push one electrode phase `phi` (radians).
#[allow(unsafe_code)]
#[no_mangle]
pub extern "C" fn wasm_dec_push_phase(phi: f64) {
    with_scratch((), |s| s.phases.push(phi));
}

/// Evaluate exact `sky-core` Cartan-DEC winding numbers, vortex density, chirality,
/// Discrete Stokes residual, Euler characteristic, and Betti numbers over `n_vertices`.
/// Returns `1` on success (`out[0..9] = [vortex_density, n_vortices, net_chirality,
/// stokes_residual, n_faces, n_edges, euler_chi, b0, b1]`), `0` on fail-closed error.
#[allow(unsafe_code)]
#[no_mangle]
pub extern "C" fn wasm_dec_run(n_vertices: u32) -> i32 {
    with_scratch(0, |s| {
        let Ok(mesh) = TriMesh::new(n_vertices as usize, &s.faces) else {
            s.out.fill(f64::NAN);
            return 0;
        };
        let Ok(omega) = mesh.d0_wrapped(&s.phases) else {
            s.out.fill(f64::NAN);
            return 0;
        };
        let Ok(windings) = mesh.winding_numbers(&s.phases) else {
            s.out.fill(f64::NAN);
            return 0;
        };
        let Ok(tot_curv) = mesh.total_curvature(&omega) else {
            s.out.fill(f64::NAN);
            return 0;
        };
        let Ok(bnd_circ) = mesh.boundary_circulation(&omega) else {
            s.out.fill(f64::NAN);
            return 0;
        };
        let n_faces = windings.len();
        let n_vort = windings.iter().filter(|&&q| q != 0).count();
        let chirality: i32 = windings.iter().sum();
        let betti = mesh.betti();
        s.out[0] = if n_faces > 0 { n_vort as f64 / n_faces as f64 } else { 0.0 };
        s.out[1] = n_vort as f64;
        s.out[2] = chirality as f64;
        s.out[3] = (tot_curv - bnd_circ).abs();
        s.out[4] = n_faces as f64;
        s.out[5] = mesh.edges().len() as f64;
        s.out[6] = mesh.euler_characteristic() as f64;
        s.out[7] = betti[0] as f64;
        s.out[8] = betti[1] as f64;
        1
    })
}

/* ==================== 4. NNLS DECONVOLUTION & GUARD G25 OLS ==================== */

/// Clear buffered matrix `A` and target vector `b` for Lawson-Hanson NNLS simplex deconvolution.
#[allow(unsafe_code)]
#[no_mangle]
pub extern "C" fn wasm_nnls_clear() {
    with_scratch((), |s| {
        s.nnls_a.clear();
        s.nnls_b.clear();
        s.out_vec.clear();
    });
}

/// Append one row-major entry to basis matrix `A`.
#[allow(unsafe_code)]
#[no_mangle]
pub extern "C" fn wasm_nnls_push_a(val: f64) {
    with_scratch((), |s| s.nnls_a.push(val));
}

/// Append one entry to target expression vector `b`.
#[allow(unsafe_code)]
#[no_mangle]
pub extern "C" fn wasm_nnls_push_b(val: f64) {
    with_scratch((), |s| s.nnls_b.push(val));
}

/// Run Lawson-Hanson NNLS simplex deconvolution (`n_rows x n_cols`).
/// Returns `1` on success (`out[0..3] = [total_mass, residual_norm, iterations]`,
/// proportions in `wasm_vec_get(0..n_cols)` and mirrored in `out[3..]` up to slot 15), `0` on error.
#[allow(unsafe_code)]
#[no_mangle]
pub extern "C" fn wasm_nnls_simplex_run(n_rows: u32, n_cols: u32) -> i32 {
    with_scratch(0, |s| {
        match deconvolve_simplex(&s.nnls_a, n_rows as usize, n_cols as usize, &s.nnls_b) {
            Ok(res) => {
                s.out.fill(f64::NAN);
                s.out[0] = res.total_mass;
                s.out[1] = res.residual_norm;
                s.out[2] = res.iterations as f64;
                for (i, &p) in res.proportions.iter().take(13).enumerate() {
                    s.out[3 + i] = p;
                }
                s.out_vec = res.proportions;
                1
            }
            Err(_) => {
                s.out.fill(f64::NAN);
                s.out_vec.clear();
                0
            }
        }
    })
}

/// Clear buffered vectors for Guard G25 uncentered OLS residual intercept estimation.
#[allow(unsafe_code)]
#[no_mangle]
pub extern "C" fn wasm_g25_clear() {
    with_scratch((), |s| {
        s.g25_y.clear();
        s.g25_x.clear();
        s.out_vec.clear();
    });
}

/// Append one sample bulk-expression delta `delta_y`.
#[allow(unsafe_code)]
#[no_mangle]
pub extern "C" fn wasm_g25_push_y(val: f64) {
    with_scratch((), |s| s.g25_y.push(val));
}

/// Append one row-major cell-fraction shift entry `delta_frac`.
#[allow(unsafe_code)]
#[no_mangle]
pub extern "C" fn wasm_g25_push_x(val: f64) {
    with_scratch((), |s| s.g25_x.push(val));
}

/// Run Guard G25 uncentered OLS intercept estimator (`n_samples x n_covariates`).
/// Returns `1` on success (`out[0..5] = [intercept, intercept_se, intercept_t, df, rss]`,
/// slopes in `wasm_vec_get`), `0` on fail-closed error.
#[allow(unsafe_code)]
#[no_mangle]
pub extern "C" fn wasm_g25_ols_run(n_samples: u32, n_covariates: u32) -> i32 {
    with_scratch(0, |s| {
        match uncentered_ols_intercept(&s.g25_y, &s.g25_x, n_samples as usize, n_covariates as usize)
        {
            Ok(res) => {
                s.out.fill(f64::NAN);
                s.out[0] = res.intercept;
                s.out[1] = res.intercept_se;
                s.out[2] = res.intercept_t;
                s.out[3] = res.df as f64;
                s.out[4] = res.rss;
                s.out_vec = res.slopes;
                1
            }
            Err(_) => {
                s.out.fill(f64::NAN);
                s.out_vec.clear();
                0
            }
        }
    })
}

/* ==================== 5. MENDELIAN RANDOMIZATION & COLOCALIZATION ==================== */

/// Two-sample Wald ratio Mendelian Randomization (Guard G28).
/// Returns `1` on success (`out[0..7] = [beta_mr, se_first_order, se_delta, z, p_value, f_stat, strong_instrument]`).
#[allow(unsafe_code)]
#[no_mangle]
pub extern "C" fn wasm_mr_wald(beta_exp: f64, se_exp: f64, beta_out: f64, se_out: f64) -> i32 {
    with_scratch(0, |s| match wald_mr(beta_exp, se_exp, beta_out, se_out) {
        Ok(res) => {
            s.out.fill(f64::NAN);
            s.out[0] = res.beta_mr;
            s.out[1] = res.se_first_order;
            s.out[2] = res.se_delta;
            s.out[3] = res.z;
            s.out[4] = res.p_value;
            s.out[5] = res.f_stat;
            s.out[6] = if res.strong_instrument { 1.0 } else { 0.0 };
            1
        }
        Err(_) => {
            s.out.fill(f64::NAN);
            0
        }
    })
}

/// Steiger variance-explained causal directionality test (Guard G28).
/// Returns `1` on success (`out[0..4] = [r2_exp, r2_out, delta_r2, correct_causal_direction]`).
#[allow(unsafe_code)]
#[no_mangle]
pub extern "C" fn wasm_mr_steiger(z_exp: f64, n_exp: f64, z_out: f64, n_out: f64) -> i32 {
    with_scratch(0, |s| match steiger_direction(z_exp, n_exp, z_out, n_out) {
        Ok(res) => {
            s.out.fill(f64::NAN);
            s.out[0] = res.r2_exp;
            s.out[1] = res.r2_out;
            s.out[2] = res.delta_r2;
            s.out[3] = if res.correct_causal_direction { 1.0 } else { 0.0 };
            1
        }
        Err(_) => {
            s.out.fill(f64::NAN);
            0
        }
    })
}

/// Clear buffered instruments for multi-instrument IVW Mendelian Randomization.
#[allow(unsafe_code)]
#[no_mangle]
pub extern "C" fn wasm_mr_ivw_clear() {
    with_scratch((), |s| {
        s.mr_be.clear();
        s.mr_se.clear();
        s.mr_bo.clear();
        s.mr_so.clear();
    });
}

/// Push one MR instrument `(beta_exp, se_exp, beta_out, se_out)`.
#[allow(unsafe_code)]
#[no_mangle]
pub extern "C" fn wasm_mr_ivw_push(beta_exp: f64, se_exp: f64, beta_out: f64, se_out: f64) {
    with_scratch((), |s| {
        s.mr_be.push(beta_exp);
        s.mr_se.push(se_exp);
        s.mr_bo.push(beta_out);
        s.mr_so.push(se_out);
    });
}

/// Run multi-instrument IVW Mendelian Randomization.
/// Returns `1` on success (`out[0..8] = [beta_ivw, se_ivw, z_ivw, p_ivw, cochran_q, cochran_q_p, mean_f, k]`).
#[allow(unsafe_code)]
#[no_mangle]
pub extern "C" fn wasm_mr_ivw_run() -> i32 {
    with_scratch(0, |s| match ivw_mr(&s.mr_be, &s.mr_se, &s.mr_bo, &s.mr_so) {
        Ok(res) => {
            s.out.fill(f64::NAN);
            s.out[0] = res.beta_ivw;
            s.out[1] = res.se_ivw;
            s.out[2] = res.z_ivw;
            s.out[3] = res.p_ivw;
            s.out[4] = res.cochran_q;
            s.out[5] = res.cochran_q_p;
            s.out[6] = res.mean_f;
            s.out[7] = res.k as f64;
            1
        }
        Err(_) => {
            s.out.fill(f64::NAN);
            0
        }
    })
}

/// Clear buffered locus summary statistics for Wakefield ABF colocalization.
#[allow(unsafe_code)]
#[no_mangle]
pub extern "C" fn wasm_coloc_clear() {
    with_scratch((), |s| {
        s.coloc_b1.clear();
        s.coloc_v1.clear();
        s.coloc_b2.clear();
        s.coloc_v2.clear();
    });
}

/// Push one harmonized SNP `(beta1, var1, beta2, var2)` into the colocalization locus buffer.
#[allow(unsafe_code)]
#[no_mangle]
pub extern "C" fn wasm_coloc_push(beta1: f64, var1: f64, beta2: f64, var2: f64) {
    with_scratch((), |s| {
        s.coloc_b1.push(beta1);
        s.coloc_v1.push(var1);
        s.coloc_b2.push(beta2);
        s.coloc_v2.push(var2);
    });
}

/// Run Wakefield ABF Bayesian Colocalization (`w1, w2` prior variances; `p1, p2, p12` priors).
/// Returns `1` on success (`out[0..7] = [pp_h0, pp_h1, pp_h2, pp_h3, pp_h4, n_snps, h4_dominates_h3]`).
#[allow(unsafe_code)]
#[no_mangle]
pub extern "C" fn wasm_coloc_run(w1: f64, w2: f64, p1: f64, p2: f64, p12: f64) -> i32 {
    with_scratch(0, |s| {
        match coloc_abf(&s.coloc_b1, &s.coloc_v1, &s.coloc_b2, &s.coloc_v2, w1, w2, p1, p2, p12) {
            Ok(res) => {
                s.out.fill(f64::NAN);
                s.out[0] = res.pp[0];
                s.out[1] = res.pp[1];
                s.out[2] = res.pp[2];
                s.out[3] = res.pp[3];
                s.out[4] = res.pp[4];
                s.out[5] = res.n_snps as f64;
                s.out[6] = if res.h4_dominates_h3 { 1.0 } else { 0.0 };
                1
            }
            Err(_) => {
                s.out.fill(f64::NAN);
                0
            }
        }
    })
}

/* ==================== 6. FORENSIC STATS: GRIM, GRIMMER, STATCHECK, P-CURVE ==================== */

/// Exact integer GRIM test (`mean`, `n`, `decimals`, `items`).
/// Returns `1` on success (`out[0..5] = [feasible, granularity_applicable, nearest_k, nearest_mean, n_effective]`).
#[allow(unsafe_code)]
#[no_mangle]
pub extern "C" fn wasm_grim_test(mean: f64, n: u32, decimals: u32, items: u32) -> i32 {
    with_scratch(0, |s| match grim_test(mean, n as usize, decimals, items as usize) {
        Ok(res) => {
            s.out.fill(f64::NAN);
            s.out[0] = if res.feasible { 1.0 } else { 0.0 };
            s.out[1] = if res.granularity_applicable { 1.0 } else { 0.0 };
            s.out[2] = res.nearest_k as f64;
            s.out[3] = res.nearest_mean;
            s.out[4] = res.n_effective as f64;
            1
        }
        Err(_) => {
            s.out.fill(f64::NAN);
            0
        }
    })
}

/// Exact GRIMMER mean + SD feasibility test (`mean`, `sd`, `n`, `decimals`, `items`).
/// Returns `1` on success (`out[0..4] = [feasible, grim_feasible, sd_feasible, nearest_k]`).
#[allow(unsafe_code)]
#[no_mangle]
pub extern "C" fn wasm_grimmer_test(mean: f64, sd: f64, n: u32, decimals: u32, items: u32) -> i32 {
    with_scratch(0, |s| match grimmer_test(mean, sd, n as usize, decimals, items as usize) {
        Ok(res) => {
            s.out.fill(f64::NAN);
            s.out[0] = if res.feasible { 1.0 } else { 0.0 };
            s.out[1] = if res.grim_feasible { 1.0 } else { 0.0 };
            s.out[2] = if res.sd_feasible { 1.0 } else { 0.0 };
            s.out[3] = res.nearest_k as f64;
            1
        }
        Err(_) => {
            s.out.fill(f64::NAN);
            0
        }
    })
}

/// Statcheck audit for two-sided Student's `t`-test.
/// Returns `1` on success (`out[0..5] = [computed_p, reported_p, abs_diff, decision_error, inconsistent]`).
#[allow(unsafe_code)]
#[no_mangle]
pub extern "C" fn wasm_statcheck_t(t_val: f64, df: f64, reported_p: f64, alpha: f64) -> i32 {
    with_scratch(0, |s| match statcheck_t(t_val, df, reported_p, alpha) {
        Ok(res) => {
            s.out.fill(f64::NAN);
            s.out[0] = res.computed_p;
            s.out[1] = res.reported_p;
            s.out[2] = res.abs_diff;
            s.out[3] = if res.decision_error { 1.0 } else { 0.0 };
            s.out[4] = if res.inconsistent { 1.0 } else { 0.0 };
            1
        }
        Err(_) => {
            s.out.fill(f64::NAN);
            0
        }
    })
}

/// Statcheck audit for upper-tail `F`-test (`f_val`, `df1`, `df2`, `reported_p`, `alpha`).
/// Returns `1` on success (`out[0..5] = [computed_p, reported_p, abs_diff, decision_error, inconsistent]`).
#[allow(unsafe_code)]
#[no_mangle]
pub extern "C" fn wasm_statcheck_f(
    f_val: f64,
    df1: f64,
    df2: f64,
    reported_p: f64,
    alpha: f64,
) -> i32 {
    with_scratch(0, |s| match statcheck_f(f_val, df1, df2, reported_p, alpha) {
        Ok(res) => {
            s.out.fill(f64::NAN);
            s.out[0] = res.computed_p;
            s.out[1] = res.reported_p;
            s.out[2] = res.abs_diff;
            s.out[3] = if res.decision_error { 1.0 } else { 0.0 };
            s.out[4] = if res.inconsistent { 1.0 } else { 0.0 };
            1
        }
        Err(_) => {
            s.out.fill(f64::NAN);
            0
        }
    })
}

/// Statcheck audit for upper-tail `chi^2`-test.
/// Returns `1` on success (`out[0..5] = [computed_p, reported_p, abs_diff, decision_error, inconsistent]`).
#[allow(unsafe_code)]
#[no_mangle]
pub extern "C" fn wasm_statcheck_chi2(chi2: f64, df: f64, reported_p: f64, alpha: f64) -> i32 {
    with_scratch(0, |s| match statcheck_chi2(chi2, df, reported_p, alpha) {
        Ok(res) => {
            s.out.fill(f64::NAN);
            s.out[0] = res.computed_p;
            s.out[1] = res.reported_p;
            s.out[2] = res.abs_diff;
            s.out[3] = if res.decision_error { 1.0 } else { 0.0 };
            s.out[4] = if res.inconsistent { 1.0 } else { 0.0 };
            1
        }
        Err(_) => {
            s.out.fill(f64::NAN);
            0
        }
    })
}

/// Statcheck audit for two-sided Pearson `r` (`df = n - 2`).
/// Returns `1` on success (`out[0..5] = [computed_p, reported_p, abs_diff, decision_error, inconsistent]`).
#[allow(unsafe_code)]
#[no_mangle]
pub extern "C" fn wasm_statcheck_r(r_val: f64, df: f64, reported_p: f64, alpha: f64) -> i32 {
    with_scratch(0, |s| match statcheck_r(r_val, df, reported_p, alpha) {
        Ok(res) => {
            s.out.fill(f64::NAN);
            s.out[0] = res.computed_p;
            s.out[1] = res.reported_p;
            s.out[2] = res.abs_diff;
            s.out[3] = if res.decision_error { 1.0 } else { 0.0 };
            s.out[4] = if res.inconsistent { 1.0 } else { 0.0 };
            1
        }
        Err(_) => {
            s.out.fill(f64::NAN);
            0
        }
    })
}

/// Clear buffered exact p-values for Simonsohn P-curve evaluation.
#[allow(unsafe_code)]
#[no_mangle]
pub extern "C" fn wasm_pcurve_clear() {
    with_scratch((), |s| s.pcurve_ps.clear());
}

/// Push one reported exact p-value into the P-curve buffer.
#[allow(unsafe_code)]
#[no_mangle]
pub extern "C" fn wasm_pcurve_push(p: f64) {
    with_scratch((), |s| s.pcurve_ps.push(p));
}

/// Run Simonsohn full & half P-curve Z-test at significance threshold `alpha`.
/// Returns `1` on success (`out[0..7] = [n_full, n_half, z_full, p_full, z_half, p_half, evidential_value]`).
#[allow(unsafe_code)]
#[no_mangle]
pub extern "C" fn wasm_pcurve_run(alpha: f64) -> i32 {
    with_scratch(0, |s| match pcurve_test(&s.pcurve_ps, alpha) {
        Ok(res) => {
            s.out.fill(f64::NAN);
            s.out[0] = res.n_full as f64;
            s.out[1] = res.n_half as f64;
            s.out[2] = res.z_full;
            s.out[3] = res.p_full;
            s.out[4] = res.z_half.unwrap_or(f64::NAN);
            s.out[5] = res.p_half.unwrap_or(f64::NAN);
            s.out[6] = if res.evidential_value { 1.0 } else { 0.0 };
            1
        }
        Err(_) => {
            s.out.fill(f64::NAN);
            0
        }
    })
}

/* ==================== 7. DOCKING SELECTIVITY & MULTI-REPLICA MM-GBSA ==================== */

/// Guard G20 decoy-box selectivity `ddG = dG_pocket - dG_decoy` (`NaN` on non-finite input).
#[allow(unsafe_code)]
#[no_mangle]
pub extern "C" fn wasm_decoy_selectivity(dg_pocket: f64, dg_decoy: f64) -> f64 {
    decoy_selectivity(dg_pocket, dg_decoy).unwrap_or(f64::NAN)
}

/// Heavy-atom Ligand Efficiency `LE = -dG_bind / N_heavy` (`NaN` on invalid input).
#[allow(unsafe_code)]
#[no_mangle]
pub extern "C" fn wasm_le_bind(dg_bind: f64, n_heavy: u32) -> f64 {
    le_bind(dg_bind, n_heavy as usize).unwrap_or(f64::NAN)
}

/// Guard G29 / Frontier F8 Free-Energy Ligand Efficiency dominance comparison.
/// Returns `1` on success (`out[0..4] = [le_a, le_b, delta_le, a_dominates_b]`).
#[allow(unsafe_code)]
#[no_mangle]
pub extern "C" fn wasm_le_gbsa_dominance(
    dg_a: f64,
    n_heavy_a: u32,
    dg_b: f64,
    n_heavy_b: u32,
) -> i32 {
    with_scratch(0, |s| {
        match le_gbsa_dominance(dg_a, n_heavy_a as usize, dg_b, n_heavy_b as usize) {
            Ok(res) => {
                s.out.fill(f64::NAN);
                s.out[0] = res.le_a;
                s.out[1] = res.le_b;
                s.out[2] = res.delta_le;
                s.out[3] = if res.a_dominates_b { 1.0 } else { 0.0 };
                1
            }
            Err(_) => {
                s.out.fill(f64::NAN);
                0
            }
        }
    })
}

/// Clear buffered MM-GBSA replicas.
#[allow(unsafe_code)]
#[no_mangle]
pub extern "C" fn wasm_mmgbsa_clear() {
    with_scratch((), |s| s.mmgbsa_reps.clear());
}

/// Start a new independent MM-GBSA replica in the buffer.
#[allow(unsafe_code)]
#[no_mangle]
pub extern "C" fn wasm_mmgbsa_new_replica() {
    with_scratch((), |s| s.mmgbsa_reps.push(Vec::new()));
}

/// Push one equilibrated MM-GBSA snapshot `dG_bind` (kcal/mol) into the active replica.
#[allow(unsafe_code)]
#[no_mangle]
pub extern "C" fn wasm_mmgbsa_push_snapshot(dg: f64) {
    with_scratch((), |s| {
        if s.mmgbsa_reps.is_empty() {
            s.mmgbsa_reps.push(Vec::new());
        }
        if let Some(last) = s.mmgbsa_reps.last_mut() {
            last.push(dg);
        }
    });
}

/// Compute multi-replica MM-GBSA pooled mean, pooled SD, inter-replica SEM, `LE_GBSA`, and ANOVA SS.
/// Returns `1` on success (`out[0..9] = [pooled_mean, pooled_sd, replica_sem, le_gbsa,
/// ss_within, ss_between, ss_total, n_snapshots, n_replicas]`).
#[allow(unsafe_code)]
#[no_mangle]
pub extern "C" fn wasm_mmgbsa_run(n_heavy: u32) -> i32 {
    with_scratch(0, |s| {
        let refs: Vec<&[f64]> = s.mmgbsa_reps.iter().map(Vec::as_slice).collect();
        match mmgbsa_multi_replica(&refs, n_heavy as usize) {
            Ok(res) => {
                s.out.fill(f64::NAN);
                s.out[0] = res.pooled_mean;
                s.out[1] = res.pooled_sd;
                s.out[2] = res.replica_sem;
                s.out[3] = res.le_gbsa;
                s.out[4] = res.ss_within;
                s.out[5] = res.ss_between;
                s.out[6] = res.ss_total;
                s.out[7] = res.n_snapshots as f64;
                s.out[8] = res.n_replicas as f64;
                1
            }
            Err(_) => {
                s.out.fill(f64::NAN);
                0
            }
        }
    })
}

/// Clear buffered samples for Welch two-sample `t`-test.
#[allow(unsafe_code)]
#[no_mangle]
pub extern "C" fn wasm_welch_clear() {
    with_scratch((), |s| {
        s.welch_a.clear();
        s.welch_b.clear();
    });
}

/// Push one observation into Welch sample A.
#[allow(unsafe_code)]
#[no_mangle]
pub extern "C" fn wasm_welch_push_a(x: f64) {
    with_scratch((), |s| s.welch_a.push(x));
}

/// Push one observation into Welch sample B.
#[allow(unsafe_code)]
#[no_mangle]
pub extern "C" fn wasm_welch_push_b(x: f64) {
    with_scratch((), |s| s.welch_b.push(x));
}

/// Run Welch unequal-variance two-sample `t`-test.
/// Returns `1` on success (`out[0..4] = [delta_mean, t_stat, df, p_value]`).
#[allow(unsafe_code)]
#[no_mangle]
pub extern "C" fn wasm_welch_run() -> i32 {
    with_scratch(0, |s| match welch_t_test(&s.welch_a, &s.welch_b) {
        Ok(res) => {
            s.out.fill(f64::NAN);
            s.out[0] = res.delta_mean;
            s.out[1] = res.t_stat;
            s.out[2] = res.df;
            s.out[3] = res.p_value;
            1
        }
        Err(_) => {
            s.out.fill(f64::NAN);
            0
        }
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn wasm_exports_match_sky_core_invariants() {
        let p_safe = wasm_eq_paco2(0.95, 0.255, 0.15);
        let p_breach = wasm_eq_paco2(0.95, 0.36, 0.15);
        assert!(p_safe > 34.0 && p_breach < 24.0);
        assert!(wasm_altitude_pao2(3500.0, 0.95, 0.255, 0.15) < 50.0);
        assert!(wasm_altitude_pao2(3500.0, 0.95, 0.285, 0.15) > 50.0);

        // Meta-analysis REML & Paule-Mandel + HKSJ
        wasm_reml_clear();
        wasm_reml_push(0.40, 0.12);
        wasm_reml_push(0.38, 0.14);
        wasm_reml_push(0.42, 0.15);
        assert_eq!(wasm_reml_run(1), 1);
        assert!((wasm_out_get(0) - 0.399).abs() < 0.02);
        assert!(wasm_out_get(8) >= wasm_out_get(1));
        assert_eq!(wasm_reml_run(2), 1);
        assert_eq!(wasm_out_get(10), 2.0);

        // Cartan-DEC single triangle vortex
        wasm_dec_clear();
        wasm_dec_push_face(0, 1, 2);
        wasm_dec_push_phase(0.0);
        wasm_dec_push_phase(2.0 * std::f64::consts::PI / 3.0);
        wasm_dec_push_phase(4.0 * std::f64::consts::PI / 3.0);
        assert_eq!(wasm_dec_run(3), 1);
        assert_eq!(wasm_out_get(1), 1.0);
        assert_eq!(wasm_out_get(2), 1.0);
        assert!(wasm_out_get(3) < 1e-12);

        // NNLS simplex
        wasm_nnls_clear();
        for v in [1.0, 0.0, 0.0, 1.0] {
            wasm_nnls_push_a(v);
        }
        wasm_nnls_push_b(0.75);
        wasm_nnls_push_b(0.25);
        assert_eq!(wasm_nnls_simplex_run(2, 2), 1);
        assert_eq!(wasm_vec_len(), 2);
        assert!((wasm_vec_get(0) - 0.75).abs() < 1e-12);
        assert!((wasm_vec_get(1) - 0.25).abs() < 1e-12);

        // MR & Coloc
        assert_eq!(wasm_mr_wald(0.5, 0.05, 0.25, 0.04), 1);
        assert!((wasm_out_get(0) - 0.5).abs() < 1e-12);
        assert_eq!(wasm_out_get(6), 1.0);
        assert_eq!(wasm_mr_steiger(10.0, 500.0, 3.0, 50_000.0), 1);
        assert_eq!(wasm_out_get(3), 1.0);

        wasm_coloc_clear();
        wasm_coloc_push(0.45, 0.001, 0.40, 0.001);
        wasm_coloc_push(0.01, 0.01, -0.01, 0.01);
        assert_eq!(wasm_coloc_run(0.04, 0.04, 1e-4, 1e-4, 1e-5), 1);
        let sum_pp: f64 = (0..5).map(|i| wasm_out_get(i)).sum();
        assert!((sum_pp - 1.0).abs() < 1e-12);
        assert!(wasm_out_get(4) > 0.95);

        // Forensic GRIM / Statcheck / P-curve
        assert_eq!(wasm_grim_test(3.45, 10, 2, 1), 1);
        assert_eq!(wasm_out_get(0), 0.0);
        assert_eq!(wasm_grim_test(3.40, 10, 2, 1), 1);
        assert_eq!(wasm_out_get(0), 1.0);
        assert_eq!(wasm_statcheck_t(1.0, 30.0, 0.01, 0.05), 1);
        assert_eq!(wasm_out_get(3), 1.0);
        assert_eq!(wasm_statcheck_f(3.0, 2.0, 2.0, 0.25, 0.05), 1);
        assert!((wasm_out_get(0) - 0.25).abs() < 1e-13);
        assert_eq!(wasm_out_get(4), 0.0);
        assert_eq!(wasm_statcheck_f(1.2, 3.0, 40.0, 0.01, 0.05), 1);
        assert_eq!(wasm_out_get(3), 1.0);

        // Docking & MM-GBSA
        assert!((wasm_decoy_selectivity(-9.2, -5.8) - (-3.4)).abs() < 1e-12);
        assert_eq!(wasm_le_gbsa_dominance(-24.0, 20, -28.0, 28), 1);
        assert_eq!(wasm_out_get(3), 1.0);

        wasm_mmgbsa_clear();
        wasm_mmgbsa_new_replica();
        for x in [-24.0, -25.0, -23.0] {
            wasm_mmgbsa_push_snapshot(x);
        }
        wasm_mmgbsa_new_replica();
        for x in [-20.0, -21.0, -19.0] {
            wasm_mmgbsa_push_snapshot(x);
        }
        assert_eq!(wasm_mmgbsa_run(20), 1);
        assert!((wasm_out_get(6) - (wasm_out_get(4) + wasm_out_get(5))).abs() < 1e-10);
        assert!(wasm_out_get(2) > 0.0);
    }
}
