//! Seeded deterministic property, differential, and invariant fuzz tests for SKY Open Science
//! v3.0.0 across all 7 `sky-core` scientific modules (2,000+ randomized traces plus exact
//! Lean-witness checks and fail-closed boundary tests).

use std::error::Error;
use std::f64::consts::PI;

use sky_core::cartan_dec::TriMesh;
use sky_core::deconvolution::{
    deconvolve_simplex, nnls_solve, uncentered_ols_intercept, DeconvError,
};
use sky_core::docking_le::{
    decoy_selectivity, le_bind, le_gbsa_dominance, mmgbsa_multi_replica, welch_t_test,
    DockingError,
};
use sky_core::forensic_stats::{
    f_upper_p, grim_test, grimmer_test, norm_isf, norm_sf, pcurve_test, statcheck_chi2,
    statcheck_f, statcheck_r, statcheck_t, ForensicError,
};
use sky_core::meta_reml::{random_effects, MetaError, Method};
use sky_core::mr_coloc::{
    coloc_abf, instrument_f_stat, ivw_mr, steiger_direction, wald_mr, MrError,
    COLOC_DEFAULT_PRIORS,
};

type TestResult = Result<(), Box<dyn Error>>;

const N_FUZZ: usize = 400;
const TWO_POW_M53: f64 = 1.0 / 9_007_199_254_740_992.0;

/// Deterministic SplitMix64 PRNG (zero external crates).
struct SplitMix64(u64);

impl SplitMix64 {
    fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    fn range(&mut self, lo: f64, hi: f64) -> f64 {
        lo + (hi - lo) * ((self.next_u64() >> 11) as f64 * TWO_POW_M53)
    }

    fn below(&mut self, n: usize) -> usize {
        (self.next_u64() % (n as u64)) as usize
    }

    fn int(&mut self, lo: i64, hi: i64) -> i64 {
        lo + (self.next_u64() % ((hi - lo + 1) as u64)) as i64
    }
}

fn close(a: f64, b: f64, tol: f64, label: &str) -> TestResult {
    if (a - b).abs() <= tol * (1.0 + a.abs().max(b.abs())) {
        Ok(())
    } else {
        Err(format!("{label}: {a} vs {b} (tol={tol})").into())
    }
}

#[test]
fn paule_mandel_and_hksj_invariants_fuzz() -> TestResult {
    let mut rng = SplitMix64(0x3000_0001);
    for _ in 0..N_FUZZ {
        let k = 2 + rng.below(10);
        let spread = rng.range(0.05, 2.5);
        let y: Vec<f64> = (0..k).map(|_| spread * rng.range(-1.0, 1.0)).collect();
        let v: Vec<f64> = (0..k).map(|_| rng.range(0.01, 0.8)).collect();
        let shift = rng.range(-3.0, 3.0);
        let scale = rng.range(0.4, 2.5);

        for method in [Method::DerSimonianLaird, Method::Reml, Method::PauleMandel] {
            let res = random_effects(&y, &v, method)?;
            assert!(res.tau2 >= 0.0 && res.q >= 0.0 && res.se > 0.0);
            assert!((0.0..=100.0).contains(&res.i2));
            assert_eq!(res.hksj_df, (k - 1) as f64);
            // Lean `hksj_variance_dominance`: Sidik-Jonkman truncation guarantees hksj_se >= se
            assert!(res.hksj_se >= res.se - 1e-15, "HKSJ SE must not shrink below REML SE");
            if res.hksj_q > 1.0 + 1e-9 {
                assert!(res.hksj_se > res.se, "q_hksj > 1 strictly widens SE");
                close(res.hksj_se, res.se * res.hksj_q.sqrt(), 1e-11, "HKSJ formula")?;
            }
            close(res.hksj_t, res.mu / res.hksj_se, 1e-11, "HKSJ t")?;

            // Shift & scale equivariance
            let ys: Vec<f64> = y.iter().map(|x| x + shift).collect();
            let rs = random_effects(&ys, &v, method)?;
            close(rs.tau2, res.tau2, 1e-6, "PM/HKSJ shift tau2")?;
            close(rs.mu, res.mu + shift, 1e-6, "PM/HKSJ shift mu")?;
            close(rs.hksj_se, res.hksj_se, 1e-6, "PM/HKSJ shift hksj_se")?;

            let yc: Vec<f64> = y.iter().map(|x| x * scale).collect();
            let vc: Vec<f64> = v.iter().map(|x| x * scale * scale).collect();
            let rc = random_effects(&yc, &vc, method)?;
            close(rc.tau2, res.tau2 * scale * scale, 1e-6, "PM/HKSJ scale tau2")?;
            close(rc.hksj_se, res.hksj_se * scale, 1e-6, "PM/HKSJ scale hksj_se")?;
            close(rc.hksj_t, res.hksj_t, 1e-6, "PM/HKSJ scale hksj_t")?;

            // Paule-Mandel estimating equation: Q(tau2) == k - 1 whenever tau2 > 0
            if method == Method::PauleMandel {
                if res.tau2 > 1e-8 {
                    close(res.hksj_q, 1.0, 1e-7, "PM exact Q/(k-1) == 1 when tau2 > 0")?;
                } else {
                    assert!(res.q <= (k - 1) as f64 + 1e-7);
                }
            }
        }
    }
    // Fail-closed checks for PauleMandel
    assert_eq!(
        random_effects(&[f64::NAN, 0.2], &[0.1, 0.1], Method::PauleMandel),
        Err(MetaError::NonFinite { index: 0 })
    );
    assert_eq!(
        random_effects(&[0.1, 0.2], &[0.0, 0.1], Method::PauleMandel),
        Err(MetaError::NonPositiveVariance { index: 0 })
    );
    Ok(())
}

#[test]
fn nnls_simplex_and_g25_uncentered_ols_fuzz() -> TestResult {
    let mut rng = SplitMix64(0x3000_0002);
    for _ in 0..N_FUZZ {
        let n_cols = 2 + rng.below(5);
        let n_rows = n_cols + 4 + rng.below(10);
        // Well-conditioned positive marker basis + planted non-negative weights
        let mut a = vec![0.0_f64; n_rows * n_cols];
        for i in 0..n_rows {
            for j in 0..n_cols {
                a[i * n_cols + j] = rng.range(0.05, 1.0);
            }
            // Strengthen diagonal block for identifiability
            let diag_col = i % n_cols;
            a[i * n_cols + diag_col] += 2.0;
        }
        let mut true_w: Vec<f64> = (0..n_cols)
            .map(|j| if j == 0 { rng.range(0.5, 2.0) } else if rng.below(3) == 0 { 0.0 } else { rng.range(0.1, 2.0) })
            .collect();
        let b: Vec<f64> = (0..n_rows)
            .map(|i| (0..n_cols).map(|j| a[i * n_cols + j] * true_w[j]).sum())
            .collect();

        let sim = deconvolve_simplex(&a, n_rows, n_cols, &b)?;
        assert!(sim.weights.iter().all(|&w| w >= 0.0 && w.is_finite()));
        assert!(sim.proportions.iter().all(|&p| (0.0..=1.0).contains(&p)));
        let p_sum: f64 = sim.proportions.iter().sum();
        assert!((p_sum - 1.0).abs() < 1e-12, "simplex conservation |sum(p) - 1| < 1e-12");
        assert!(sim.residual_norm < 1e-9, "planted exact mixture recovered");

        // Scale invariance (Lean `nnls_scale_invariance`): scaling b by c > 0 preserves proportions
        let c = rng.range(0.2, 5.0);
        let b_scaled: Vec<f64> = b.iter().map(|v| v * c).collect();
        let sim_scaled = deconvolve_simplex(&a, n_rows, n_cols, &b_scaled)?;
        for (p1, p2) in sim.proportions.iter().zip(&sim_scaled.proportions) {
            close(*p1, *p2, 1e-9, "simplex scale invariance")?;
        }

        // KKT optimality on noisy target b_noisy
        let b_noisy: Vec<f64> = b.iter().map(|v| v + rng.range(-1.5, 1.5)).collect();
        let sol = nnls_solve(&a, n_rows, n_cols, &b_noisy)?;
        assert!(sol.weights.iter().all(|&w| w >= 0.0));
        let mut resid = b_noisy.clone();
        for i in 0..n_rows {
            for j in 0..n_cols {
                resid[i] -= a[i * n_cols + j] * sol.weights[j];
            }
        }
        for j in 0..n_cols {
            let grad: f64 = (0..n_rows).map(|i| a[i * n_cols + j] * resid[i]).sum();
            assert!(grad <= 1e-7, "KKT dual feasibility A^T r <= 0: got {grad}");
            if sol.weights[j] > 1e-9 {
                assert!(grad.abs() <= 1e-7, "KKT complementary slackness: got {grad}");
            }
        }

        // Guard G25 uncentered OLS recovery under systematic mean demargination shift
        let n_samp = 15 + rng.below(20);
        let n_cov = 2;
        let true_de_int = rng.range(-2.0, 2.0);
        let beta1 = rng.range(-3.0, 3.0);
        let beta2 = rng.range(-3.0, 3.0);
        let mean_shift = rng.range(0.10, 0.35);
        let mut df_mat = Vec::with_capacity(n_samp * n_cov);
        let mut dy = Vec::with_capacity(n_samp);
        for _ in 0..n_samp {
            let f1 = mean_shift + rng.range(-0.08, 0.08);
            let f2 = -0.5 * mean_shift + rng.range(-0.08, 0.08);
            df_mat.push(f1);
            df_mat.push(f2);
            dy.push(true_de_int + beta1 * f1 + beta2 * f2);
        }
        let ols = uncentered_ols_intercept(&dy, &df_mat, n_samp, n_cov)?;
        close(ols.intercept, true_de_int, 1e-9, "Guard G25 uncentered intercept recovery")?;
        close(ols.slopes[0], beta1, 1e-9, "Guard G25 slope 0")?;
        close(ols.slopes[1], beta2, 1e-9, "Guard G25 slope 1")?;

        // Ensure true_w used to avoid unused-mut lint
        true_w.clear();
    }

    // Fail-closed guards
    assert_eq!(nnls_solve(&[], 0, 2, &[]), Err(DeconvError::EmptyInput));
    assert_eq!(
        nnls_solve(&[1.0, f64::NAN], 1, 2, &[1.0]),
        Err(DeconvError::NonFinite { index: 1 })
    );
    assert_eq!(
        deconvolve_simplex(&[1.0, 0.0, 0.0, 1.0], 2, 2, &[-1.0, -2.0]),
        Err(DeconvError::ZeroTotalMass)
    );
    assert_eq!(
        uncentered_ols_intercept(&[1.0, 2.0], &[0.1, 0.2], 2, 1),
        Err(DeconvError::SingularDesign)
    );
    Ok(())
}

#[test]
fn mr_coloc_and_steiger_invariants_fuzz() -> TestResult {
    let mut rng = SplitMix64(0x3000_0003);
    let (p1, p2, p12) = COLOC_DEFAULT_PRIORS;

    for _ in 0..N_FUZZ {
        // Wald ratio sign preservation & exact F-stat (Lean `wald_ratio_sign_iff_pos_exp`)
        let b_exp = rng.range(0.05, 1.0);
        let se_exp = rng.range(0.01, 0.25);
        let b_out = rng.range(-1.0, 1.0);
        let se_out = rng.range(0.01, 0.25);
        let w = wald_mr(b_exp, se_exp, b_out, se_out)?;
        if b_out > 0.0 {
            assert!(w.beta_mr > 0.0);
        } else if b_out < 0.0 {
            assert!(w.beta_mr < 0.0);
        }
        close(w.f_stat, instrument_f_stat(b_exp, se_exp)?, 1e-12, "F-stat parity")?;
        assert_eq!(w.strong_instrument, b_exp * b_exp >= 10.0 * se_exp * se_exp - 1e-15);
        assert!(w.se_delta >= w.se_first_order - 1e-15);
        assert!((0.0..=1.0).contains(&w.p_value));

        // IVW unbiasedness under zero pleiotropy (Lean `ivw_two_instrument_unbiased`)
        let k = 2 + rng.below(6);
        let theta = rng.range(-1.5, 1.5);
        let bes: Vec<f64> = (0..k).map(|_| rng.range(0.1, 0.8)).collect();
        let ses: Vec<f64> = (0..k).map(|_| rng.range(0.01, 0.08)).collect();
        let bos: Vec<f64> = bes.iter().map(|b| theta * b).collect();
        let sos: Vec<f64> = (0..k).map(|_| rng.range(0.01, 0.12)).collect();
        let ivw = ivw_mr(&bes, &ses, &bos, &sos)?;
        close(ivw.beta_ivw, theta, 1e-11, "IVW unbiased zero pleiotropy")?;
        assert!(ivw.cochran_q < 1e-12, "zero heterogeneity under exact theta");

        // Steiger strict asymmetry (Lean `steiger_asymmetry`)
        let z_e = rng.range(-15.0, 15.0);
        let z_o = rng.range(-15.0, 15.0);
        let n_e = rng.range(100.0, 50_000.0);
        let n_o = rng.range(100.0, 50_000.0);
        let fwd = steiger_direction(z_e, n_e, z_o, n_o)?;
        let rev = steiger_direction(z_o, n_o, z_e, n_e)?;
        assert!(!(fwd.correct_causal_direction && rev.correct_causal_direction));
        assert!((0.0..1.0).contains(&fwd.r2_exp) && (0.0..1.0).contains(&fwd.r2_out));

        // Wakefield ABF posterior simplex sum == 1.0 within 1e-12
        let m = 2 + rng.below(20);
        let b1: Vec<f64> = (0..m).map(|_| rng.range(-0.6, 0.6)).collect();
        let v1: Vec<f64> = (0..m).map(|_| rng.range(0.002, 0.05)).collect();
        let b2: Vec<f64> = (0..m).map(|_| rng.range(-0.6, 0.6)).collect();
        let v2: Vec<f64> = (0..m).map(|_| rng.range(0.002, 0.05)).collect();
        let coloc = coloc_abf(&b1, &v1, &b2, &v2, 0.04, 0.04, p1, p2, p12)?;
        let pp_sum: f64 = coloc.pp.iter().sum();
        assert!((pp_sum - 1.0).abs() < 1e-12, "ABF posterior sum == 1.0: got {pp_sum}");
        assert!(coloc.pp.iter().all(|&p| (0.0..=1.0).contains(&p)));
        assert_eq!(coloc.h4_dominates_h3, coloc.pp[4] >= 3.0 * coloc.pp[3]);
    }

    // Planted shared causal SNP -> PP.H4 >> 0.90; planted distinct SNPs -> PP.H3 >> 0.90
    let shared = coloc_abf(
        &[0.45, 0.01, -0.01, 0.02],
        &[0.001, 0.01, 0.01, 0.01],
        &[0.40, -0.01, 0.01, 0.00],
        &[0.001, 0.01, 0.01, 0.01],
        0.04,
        0.04,
        p1,
        p2,
        p12,
    )?;
    assert!(shared.pp[4] > 0.95 && shared.h4_dominates_h3);

    let distinct = coloc_abf(
        &[0.45, 0.00, 0.01, -0.01],
        &[0.001, 0.01, 0.01, 0.01],
        &[0.00, 0.45, -0.01, 0.01],
        &[0.01, 0.001, 0.01, 0.01],
        0.04,
        0.04,
        p1,
        p2,
        p12,
    )?;
    assert!(distinct.pp[3] > 0.95 && !distinct.h4_dominates_h3);

    // Fail-closed checks
    assert_eq!(wald_mr(0.0, 0.1, 0.2, 0.1), Err(MrError::ZeroExposureEffect { index: 0 }));
    assert_eq!(wald_mr(0.5, 0.0, 0.2, 0.1), Err(MrError::NonPositiveScale { index: 1 }));
    assert_eq!(
        steiger_direction(f64::NAN, 100.0, 2.0, 100.0),
        Err(MrError::NonFinite { index: 0 })
    );
    assert_eq!(
        coloc_abf(&[0.1], &[0.01], &[0.1], &[0.01], 0.04, 0.04, 0.5, 0.5, 0.1),
        Err(MrError::InvalidPriors)
    );
    Ok(())
}

#[test]
fn forensic_grim_grimmer_statcheck_pcurve_fuzz() -> TestResult {
    // Lean exact GRIM witnesses
    assert!(!grim_test(3.45, 10, 2, 1)?.feasible, "Lean Theorem 5: N=10, 3.45 impossible");
    assert!(grim_test(3.40, 10, 2, 1)?.feasible, "Lean Theorem 6: N=10, 3.40 feasible");
    assert!(!grim_test(2.54, 12, 2, 1)?.feasible, "Lean Theorem 7: N=12, 2.54 impossible");
    assert!(grim_test(2.58, 12, 2, 1)?.feasible, "Lean Theorem 8: N=12, 2.58 feasible");
    // Impossible tiny SD at non-integer mean (N=10, mean=3.50, sd=0.00)
    assert!(!grimmer_test(3.50, 0.00, 10, 2, 1)?.feasible, "GRIMMER rejects sd=0 at mean=3.50");

    // 400 synthetic integer Likert datasets MUST ALL pass GRIM & GRIMMER (zero false positives!)
    let mut rng = SplitMix64(0x3000_0004);
    for _ in 0..N_FUZZ {
        let n = 4 + rng.below(35);
        let items = 1 + rng.below(3);
        let scale = 100.0_f64;
        let vals: Vec<f64> = (0..n)
            .map(|_| {
                let s: i64 = (0..items).map(|_| rng.int(1, 7)).sum();
                (s as f64) / (items as f64)
            })
            .collect();
        let mean = vals.iter().sum::<f64>() / (n as f64);
        let var = vals.iter().map(|x| (x - mean).powi(2)).sum::<f64>() / ((n - 1) as f64);
        let sd = var.sqrt();
        let mean_r = (mean * scale).round() / scale;
        let sd_r = (sd * scale).round() / scale;
        let g = grim_test(mean_r, n, 2, items)?;
        assert!(g.feasible, "genuine integer sample failed GRIM: n={n}, items={items}, mean={mean_r}");
        let gr = grimmer_test(mean_r, sd_r, n, 2, items)?;
        assert!(
            gr.feasible,
            "genuine integer sample failed GRIMMER: n={n}, items={items}, mean={mean_r}, sd={sd_r}"
        );

        // Normal SF / ISF round-trip to 1e-11
        let p = rng.range(1e-8, 1.0 - 1e-8);
        let z = norm_isf(p).ok_or("norm_isf")?;
        let p_back = norm_sf(z).ok_or("norm_sf")?;
        close(p_back, p, 1e-11, "norm_sf(norm_isf(p)) == p")?;

        // Statcheck exact consistency vs decision error
        let df = rng.range(2.0, 120.0);
        let t_val = rng.range(-6.0, 6.0);
        let st = statcheck_t(t_val, df, 0.05, 0.05)?;
        let st_exact = statcheck_t(t_val, df, st.computed_p, 0.05)?;
        assert!(!st_exact.inconsistent && !st_exact.decision_error);

        let chi2 = rng.range(0.01, 40.0);
        let sc = statcheck_chi2(chi2, df, 0.05, 0.05)?;
        let sc_exact = statcheck_chi2(chi2, df, sc.computed_p, 0.05)?;
        assert!(!sc_exact.inconsistent);

        let r_val = rng.range(-0.95, 0.95);
        let sr = statcheck_r(r_val, df, 0.05, 0.05)?;
        let sr_exact = statcheck_r(r_val, df, sr.computed_p, 0.05)?;
        assert!(!sr_exact.inconsistent);

        // Non-trivial F(df1, df2) with df1 > 1 (exercises reg_inc_beta for b != 0.5)
        let df1 = rng.range(2.0, 60.0);
        let df2 = rng.range(2.0, 200.0);
        let f_val = rng.range(0.05, 25.0);
        let sf = statcheck_f(f_val, df1, df2, 0.05, 0.05)?;
        let sf_exact = statcheck_f(f_val, df1, df2, sf.computed_p, 0.05)?;
        assert!(!sf_exact.inconsistent && !sf_exact.decision_error);
        // Reciprocal symmetry: P(F(d1, d2) >= f) + P(F(d2, d1) >= 1/f) == 1
        let p_recip = f_upper_p(f_val.recip(), df2, df1).ok_or("f_upper_p reciprocal")?;
        close(sf.computed_p + p_recip, 1.0, 1e-12, "F reciprocal beta symmetry")?;
    }

    // Gross decision error: t(30) = 1.0 gives p ~ 0.325, reporting p = 0.01 must flag decision_error
    let gross = statcheck_t(1.0, 30.0, 0.01, 0.05)?;
    assert!(gross.decision_error && gross.inconsistent);
    // Gross decision error on F(3, 40) = 1.2 (p ~ 0.322), reporting p = 0.01
    let gross_f = statcheck_f(1.2, 3.0, 40.0, 0.01, 0.05)?;
    assert!(gross_f.decision_error && gross_f.inconsistent);

    // P-curve: strongly right-skewed p-values -> evidential_value == true, Z_full > 3
    let strong_ps = [0.0001, 0.0005, 0.001, 0.002, 0.003, 0.004, 0.008, 0.012];
    let pc = pcurve_test(&strong_ps, 0.05)?;
    assert_eq!(pc.n_full, 8);
    assert_eq!(pc.n_half, 8);
    assert!(pc.z_full > 3.0 && pc.p_full < 0.001 && pc.evidential_value);

    // Fail-closed checks
    assert_eq!(grim_test(f64::NAN, 10, 2, 1), Err(ForensicError::NonFinite));
    assert_eq!(grim_test(3.0, 0, 2, 1), Err(ForensicError::InvalidDomain));
    assert_eq!(statcheck_r(1.5, 20.0, 0.01, 0.05), Err(ForensicError::InvalidDomain));
    assert_eq!(statcheck_f(-1.0, 3.0, 20.0, 0.05, 0.05), Err(ForensicError::InvalidDomain));
    assert_eq!(statcheck_f(2.0, 0.0, 20.0, 0.05, 0.05), Err(ForensicError::InvalidDomain));
    assert_eq!(statcheck_f(f64::NAN, 3.0, 20.0, 0.05, 0.05), Err(ForensicError::NonFinite));
    assert_eq!(pcurve_test(&[0.20, 0.50], 0.05), Err(ForensicError::NoSignificantPValues));
    Ok(())
}

#[test]
fn docking_mmgbsa_and_helmholtz_stokes_fuzz() -> TestResult {
    let mut rng = SplitMix64(0x3000_0005);

    // Lean concrete F8 witness: compact flavonoid (20 heavy, -24) beats bulky alkaloid (28 heavy, -28)
    let dom = le_gbsa_dominance(-24.0, 20, -28.0, 28)?;
    assert!(dom.a_dominates_b && dom.delta_le > 0.0);

    for _ in 0..N_FUZZ {
        // Guard G20 decoy selectivity cancels uniform per-heavy-atom bias identically
        let dg_p = rng.range(-12.0, -3.0);
        let dg_d = rng.range(-8.0, -2.0);
        let stick = rng.range(0.05, 0.5);
        let n_h = 8 + rng.below(35);
        let raw_ddg = decoy_selectivity(dg_p, dg_d)?;
        let biased_ddg =
            decoy_selectivity(dg_p - stick * (n_h as f64), dg_d - stick * (n_h as f64))?;
        close(biased_ddg, raw_ddg, 1e-12, "Guard G20 bias cancellation")?;

        // Size-invariant LE under purely linear scaling
        let k_lin = rng.range(0.1, 0.8);
        close(le_bind(-k_lin * (n_h as f64), n_h)?, k_lin, 1e-12, "LE size invariance")?;

        // Multi-replica MM-GBSA Law of Total Variance (Lean `law_of_total_variance_replicas`)
        let n1 = 5 + rng.below(15);
        let n2 = 5 + rng.below(15);
        let m1 = rng.range(-30.0, -10.0);
        let m2 = m1 + rng.range(1.0, 6.0);
        let r1: Vec<f64> = (0..n1).map(|_| m1 + rng.range(-1.5, 1.5)).collect();
        let r2: Vec<f64> = (0..n2).map(|_| m2 + rng.range(-1.5, 1.5)).collect();
        let sum = mmgbsa_multi_replica(&[&r1, &r2], n_h)?;
        close(sum.ss_total, sum.ss_within + sum.ss_between, 1e-10, "Law of Total Variance")?;
        assert!(sum.ss_between > 0.0 && sum.replica_sem > 0.0, "divergent replicas -> SEM > 0");

        // Zero-point energy shift invariance (Lean `mmgbsa_variance_decomp_shift_invariance`)
        let shift = rng.range(-50.0, 50.0);
        let r1s: Vec<f64> = r1.iter().map(|x| x + shift).collect();
        let r2s: Vec<f64> = r2.iter().map(|x| x + shift).collect();
        let sums = mmgbsa_multi_replica(&[&r1s, &r2s], n_h)?;
        close(sums.pooled_mean, sum.pooled_mean + shift, 1e-10, "MM-GBSA mean shift")?;
        close(sums.pooled_sd, sum.pooled_sd, 1e-10, "MM-GBSA SD shift invariance")?;
        close(sums.replica_sem, sum.replica_sem, 1e-10, "MM-GBSA SEM shift invariance")?;

        // Welch t-test antisymmetry
        let wt = welch_t_test(&r1, &r2)?;
        let wt_rev = welch_t_test(&r2, &r1)?;
        close(wt.t_stat, -wt_rev.t_stat, 1e-11, "Welch t antisymmetry")?;
        close(wt.p_value, wt_rev.p_value, 1e-11, "Welch p symmetry")?;
        assert!(wt.t_stat < 0.0 && (0.0..=1.0).contains(&wt.p_value));

        // Discrete Helmholtz-Hodge exact-vs-cycle orthogonality & Stokes residual < 1e-12
        let mesh = TriMesh::new(4, &[[0, 1, 2], [0, 2, 3]])?;
        let phi: Vec<f64> = (0..4).map(|_| rng.range(-PI, PI)).collect();
        let exact = mesh.d0(&phi)?;
        let omega = mesh.d0_wrapped(&phi)?;
        let stokes = (mesh.total_curvature(&omega)? - mesh.boundary_circulation(&omega)?).abs();
        assert!(stokes < 1e-12, "Stokes residual < 1e-12");
        // Cycle around triangle (0, 1, 2): forward on edges (0,1),(1,2), backward on (0,2)
        let k_cyc = rng.range(-2.0, 2.0);
        let mut cyc = vec![0.0_f64; mesh.edges().len()];
        for (idx, &(u, v)) in mesh.edges().iter().enumerate() {
            if (u, v) == (0, 1) || (u, v) == (1, 2) {
                cyc[idx] = k_cyc;
            } else if (u, v) == (0, 2) {
                cyc[idx] = -k_cyc;
            }
        }
        let inner: f64 = exact.iter().zip(&cyc).map(|(a, b)| a * b).sum();
        assert!(inner.abs() < 1e-12, "Helmholtz <d0 phi, cycle> == 0: got {inner}");
    }

    // Fail-closed checks
    assert_eq!(le_bind(-20.0, 0), Err(DockingError::ZeroHeavyAtoms));
    assert_eq!(decoy_selectivity(f64::NAN, -5.0), Err(DockingError::NonFinite));
    assert_eq!(welch_t_test(&[1.0, 1.0, 1.0], &[2.0, 2.0, 2.0]), Err(DockingError::ZeroVariance));
    assert_eq!(mmgbsa_multi_replica(&[&[1.0]], 20), Err(DockingError::InsufficientSamples));
    Ok(())
}
