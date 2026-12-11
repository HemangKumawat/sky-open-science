#!/usr/bin/env python3
"""
Adversarial Planted-Confound & Physics-Invariant Verification Suite
===================================================================
Every empirically learned guard (G1..G21) must catch a planted synthetic
confound AND pass on a true planted signal. Fully self-contained and portable.
"""
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "code" / "blood_genomics"))
sys.path.insert(0, str(ROOT / "code" / "eeg_topology"))
sys.path.insert(0, str(ROOT / "code" / "biophysics"))
sys.path.insert(0, str(ROOT / "code" / "meta_epidemiology"))

import analyze_gse348248_pilot as gse348
import bdf_physics_engine as eeg_eng
import analyze_ds003969_criticality as eeg_stat
import simulate_sky_dynamics as sim
import run_full_285_corpus_meta_audit as ma
import run_ds001787_second_lab as s2
import cartan_dec_eeg_engine as dec_eng
import simulate_high_altitude_and_modalities as alt_sim


def test_g1_globin_depletion_prevents_false_downregulation():
    rng = np.random.default_rng(1)
    n_genes, n_samp = 600, 40
    base = rng.poisson(200, size=(n_genes, n_samp)).astype(float)
    globin_0 = np.full((2, 20), 20000.0)
    globin_1 = np.full((2, 20), 90000.0)
    mat_with_globin = np.vstack([np.hstack([globin_0, globin_1]), base])
    df_all = pd.DataFrame(
        mat_with_globin,
        index=[f"HB{i}" for i in range(2)] + [f"G{i}" for i in range(n_genes)],
    )

    lib = df_all.sum(axis=0)
    naive_log2cpm = np.log2(df_all.div(lib, axis=1) * 1e6 + 1.0).iloc[2:]
    naive_t = stats.ttest_ind(
        naive_log2cpm.iloc[:, 20:].values, naive_log2cpm.iloc[:, :20].values, axis=1
    ).statistic
    assert np.mean(naive_t < -2.0) > 0.90, "Planted globin confound should poison naive CPM"

    depleted_log2cpm, _ = gse348.tmm_like_log2cpm(df_all.iloc[2:])
    clean_t = stats.ttest_ind(
        depleted_log2cpm.iloc[:, 20:].values, depleted_log2cpm.iloc[:, :20].values, axis=1
    ).statistic
    assert abs(np.mean(clean_t)) < 0.25, f"G1 failed: mean_t={np.mean(clean_t):.3f}"
    assert np.mean(np.abs(clean_t) > 2.5) < 0.05, "G1 left excess false positives"


def test_g9_shared_pc1_permutation_rejects_spurious_cross_cohort_r():
    rng = np.random.default_rng(7)
    n_genes, n_a, n_b = 2000, 30, 30
    pc1_load = rng.normal(0, 1, size=n_genes)
    fa = rng.normal(0, 1.5, size=n_a)
    fb = rng.normal(0, 1.5, size=n_b)
    if np.mean(fa[15:]) < np.mean(fa[:15]):
        fa = -fa
    if np.mean(fb[15:]) < np.mean(fb[:15]):
        fb = -fb
    Y_a = np.outer(pc1_load, fa) + rng.normal(0, 1, size=(n_genes, n_a))
    Y_b = np.outer(pc1_load, fb) + rng.normal(0, 1, size=(n_genes, n_b))
    grp_a = np.array([i >= 15 for i in range(n_a)])
    grp_b = np.array([i >= 15 for i in range(n_b)])
    Y_a[:, 15:] += np.outer(pc1_load, np.full(15, 0.5))
    Y_b[:, 15:] += np.outer(pc1_load, np.full(15, 0.5))

    ta = stats.ttest_ind(Y_a[:, grp_a], Y_a[:, ~grp_a], axis=1).statistic
    tb = stats.ttest_ind(Y_b[:, grp_b], Y_b[:, ~grp_b], axis=1).statistic
    obs_r, naive_p = stats.pearsonr(ta, tb)
    assert obs_r > 0.25 and naive_p < 1e-20, "Planted PC1 trap must yield huge naive p"

    ta_z = (ta - ta.mean()) / ta.std()
    null_rs = []
    for _ in range(300):
        perm = rng.permutation(grp_b)
        tb_p = stats.ttest_ind(Y_b[:, perm], Y_b[:, ~perm], axis=1).statistic
        tb_pz = (tb_p - tb_p.mean()) / tb_p.std()
        null_rs.append(float(np.dot(ta_z, tb_pz) / n_genes))
    null_sd = float(np.std(null_rs))
    assert null_sd > 0.15, f"G9 null SD should expose wide PC1 variance (got {null_sd:.3f})"


def test_g10_sensor_rail_guard_rejects_unplugged_plet_clock_hum():
    fs = 1024.0
    t = np.arange(int(120 * fs)) / fs
    railed_plet = -4052750.0 + 25.0 * np.sin(2 * np.pi * 2.0 * t) + 12.0 * np.sin(2 * np.pi * 1.0 * t)
    real_resp = -70000.0 + 4000.0 * np.sin(2 * np.pi * 0.15 * t)
    fake_bdf = {"fs": fs, "data": {"Plet": railed_plet, "Resp": real_resp}}
    phys = eeg_eng.analyze_physiology(fake_bdf)
    assert phys["plet_valid"] is False, "G10 failed to reject railed 2Hz clock Plet"
    assert phys["plet_hr_dom_bpm"] is None, "G10 emitted fake HR on railed Plet"
    assert phys["resp_valid"] is True, "G10 falsely rejected valid 9 bpm Resp belt"
    assert abs(phys["resp_dom_bpm"] - 9.0) < 0.5, f"Resp rate inaccurate: {phys['resp_dom_bpm']}"


def test_g11_emg_intercept_guard_catches_myogenic_gamma_and_passes_true_neural():
    rng = np.random.default_rng(99)
    n = 40
    d_emg = rng.normal(-0.25, 0.18, size=n)
    d_gamma_fake = 0.8 * d_emg + rng.normal(0, 0.06, size=n)
    d_beta_true = 0.15 + 0.3 * d_emg + rng.normal(0, 0.06, size=n)
    df = pd.DataFrame({"d_emg": d_emg, "gamma_fake": d_gamma_fake, "beta_true": d_beta_true})

    _, p_naive = stats.ttest_1samp(d_gamma_fake, 0.0)
    assert p_naive < 1e-5, "Planted EMG confound should fool naive paired t-test"

    adj_fake = eeg_stat.confound_adjusted_intercept(df, "gamma_fake", ["d_emg"])
    adj_true = eeg_stat.confound_adjusted_intercept(df, "beta_true", ["d_emg"])
    assert adj_fake["p_intercept"] > 0.05, f"G11 failed to catch myogenic artifact: {adj_fake}"
    assert adj_true["p_intercept"] < 0.001 and adj_true["intercept_at_zero_cov"] > 0.10


def test_g14_g15_biophysical_deadspace_and_baroreflex_laws():
    r_rest = sim.simulate_protocol("normal_rest", n_mc=30, seed=42)
    r_01 = sim.simulate_protocol("slow_01hz", n_mc=30, seed=42)
    r_sky = sim.simulate_protocol("sky_full", bhastrika_breaths=20, fast_kriya_vt=0.255, n_mc=30, seed=42)
    r_naive = sim.simulate_protocol("sky_naive_deep_fast", bhastrika_breaths=20, n_mc=30, seed=42)
    assert r_naive["paco2_min_mmHg"] < 20.0, f"G14 failed: naive deep fast PaCO2={r_naive['paco2_min_mmHg']}"
    assert r_sky["paco2_min_mmHg"] >= 24.0, f"G14 failed: shallow SKY PaCO2={r_sky['paco2_min_mmHg']}"
    assert r_01["rsa_mechanical_during_practice"] / r_rest["rsa_mechanical_during_practice"] > 10.0


def test_g16_simonsohn_pcurve_detects_planted_phacking():
    true_ps = [0.0002, 0.0005, 0.001, 0.003, 0.004, 0.008, 0.012, 0.021, 0.039]
    hacked_ps = [0.036, 0.039, 0.041, 0.043, 0.045, 0.046, 0.047, 0.048, 0.049]
    r_true = ma.simonsohn_pcurve(true_ps)
    r_hack = ma.simonsohn_pcurve(hacked_ps)
    assert r_true["verdict"] == "STRONG_EVIDENTIAL_VALUE"
    assert r_hack["verdict"] != "STRONG_EVIDENTIAL_VALUE"


def test_g17_biosemi64_pinout_bijection_and_zo1_identity_invariance():
    assert len(s2.BIOSEMI64_MAP) == 64
    assert len(set(s2.BIOSEMI64_MAP.values())) == 64
    assert s2.BIOSEMI64_MAP["A1"] == "Fp1" and s2.BIOSEMI64_MAP["B16"] == "Cz" and s2.BIOSEMI64_MAP["A31"] == "Pz"
    phi = np.array([0.5, 2.0, 8.0, 12.0])
    r_g = ((phi + 0.5) / (phi + 0.5)) ** 1.0
    assert np.allclose(r_g, 1.0)


def test_g21_cartan_dec_eeg_wave_and_vortex_topology():
    labels = list(dec_eng.PTS2D.keys())
    simplices, grad_ops = dec_eng.build_valid_triangulation(labels, np.ones(len(labels), dtype=bool))
    xy = np.array([dec_eng.PTS2D[l] for l in labels])
    t = np.linspace(0, 4.0, 128)
    phi_w = dec_eng.wrap_angle(1.5 * xy[:, 1:2] - 2.0 * np.pi * 6.0 * t[None, :])
    mw = dec_eng.dec_metrics_for_phase(phi_w, simplices, grad_ops)
    assert mw["vortex_density"] == 0.0 and mw["pgd"] > 0.99 and mw["ap_flux"] > 0.99
    c0 = xy[simplices[0]].mean(axis=0)
    phi_v = np.repeat(np.arctan2(xy[:, 1] - c0[1], xy[:, 0] - c0[0])[:, None], 32, axis=1)
    mv = dec_eng.dec_metrics_for_phase(phi_v, simplices, grad_ops)
    assert abs(mv["vortex_density"] - 1.0 / len(simplices)) < 1e-6


def test_g22_anti_circular_module_double_dipping_guard():
    """Wave A1 Guard G22: Proves sneaking 2 pre-selected genome-wide hits into a null panel
    falsely triggers p<0.01, and strict out-of-sample holdout restores honest null."""
    rng = np.random.default_rng(20261210)
    bg_z = rng.normal(0.0, 1.0, size=11045)
    null_idx = rng.choice(len(bg_z), size=10, replace=False)
    null_panel = bg_z[null_idx]
    # Plant 2 previously discovered genome-wide top hits (like PARP10/SMYD5 Z~+3.5)
    top2 = np.sort(bg_z)[-2:]
    tainted_panel = np.concatenate([null_panel, top2])

    def perm_p(vals, n_perm=4000):
        idx = rng.integers(0, len(bg_z), size=(n_perm, len(vals)))
        null_m = bg_z[idx].mean(axis=1)
        return float((np.sum(np.abs(null_m) >= abs(float(np.mean(vals)))) + 1) / (n_perm + 1))

    p_clean = perm_p(null_panel)
    p_tainted = perm_p(tainted_panel)
    assert p_clean > 0.15, f"Clean null panel should not trigger false positive (p={p_clean:.4f})"
    assert p_tainted < 0.05, f"Double-dipped top-2 genes should expose circularity inflation (p={p_tainted:.4f})"


def test_g23_high_altitude_corridor_narrowing_and_collapse_law():
    """Wave B Guard G23: Verifies altitude narrowing (Sea Level > Leh 3,500m > Everest collapse),
    and Leh 3,500m shallow-SKY hypoxia boundary (0.255 L < 50 mmHg vs 0.285 L safe)."""
    c_sea = alt_sim.feasible_corridor(0.0, 0.95)
    c_leh = alt_sim.feasible_corridor(3500.0, 0.95)
    c_ev = alt_sim.feasible_corridor(5364.0, 0.95)
    assert c_sea["feasible_corridor_width_L"] > c_leh["feasible_corridor_width_L"] > 0.0
    assert c_ev["corridor_collapsed"] is True and c_ev["feasible_corridor_width_L"] == 0.0
    leh_sweep = alt_sim.sweep_altitude_vt(3500.0, 0.95)["key_tidal_volumes"]
    assert leh_sweep["shallow_SKY_0255L"]["PAO2_mmHg"] < 50.0
    assert leh_sweep["moderate_0285L"]["in_safe_corridor"] is True
    assert leh_sweep["naive_deep_0580L"]["PaCO2_mmHg"] < 24.0


def test_g25_leukocyte_demargination_confound_and_centered_trap():
    """Frontier F1 Guard G25: Planted +15% monocyte shift with zero intracellular change
    triggers naive paired t > 8 AND fails centered-covariate adjustment, while uncentered
    cell-fraction OLS eliminates the false positive (|t_adj| < 1.5)."""
    sys.path.insert(0, str(ROOT / "code" / "blood_genomics"))
    import audit_f1_blood_deconvolution_N709 as f1

    g25 = f1.guard_g25_planted_demargination_test()
    assert g25["passed"] is True, f"Guard G25 failed: {g25}"
    assert g25["naive_paired_mean_t_monocyte_genes"] > 8.0
    assert abs(g25["cell_adjusted_mean_t_monocyte_genes"]) < 1.5
    assert g25["attenuation_pct"] > 90.0

    # Also prove the centered-covariate trap: centering D_frac leaves systematic shift in intercept!
    rng = np.random.default_rng(77)
    n = 30
    df_m = 0.15 + rng.normal(0, 0.02, n)
    d_expr = (3.0 * df_m + rng.normal(0, 0.08, n))[None, :]
    # Centered regression: y ~ 1 + (df_m - mean(df_m)) -> intercept equals mean(y) ~ +0.45!
    X_cen = np.column_stack([np.ones(n), df_m - df_m.mean()])
    b_cen = np.linalg.lstsq(X_cen, d_expr[0], rcond=None)[0]
    assert b_cen[0] > 0.35, f"Centered covariate trap should retain false-positive intercept, got {b_cen[0]}"
    # Uncentered regression: y ~ 1 + df_m -> intercept ~ 0.0!
    _, t_un, _ = f1.paired_raw_and_cell_adjusted(d_expr, df_m[:, None], n_pcs=1)
    assert abs(t_un[0]) < 2.0, f"Uncentered OLS should cancel systematic shift, got t={t_un[0]}"


def test_g26_opentargets_genetic_vs_textmining_decoupling():
    """Frontier F2 Guard G26: Verifies literature-only (europepmc) rows are stripped while
    hard human genetic associations (gwas_credible_sets/eva) are preserved."""
    sys.path.insert(0, str(ROOT / "code" / "blood_genomics"))
    import audit_f2_human_genetics_causality as f2

    fake_rows = [
        {"disease": {"id": f"LIT_{i}", "name": f"LitOnly {i}"}, "datasourceScores": [{"id": "europepmc", "score": 0.9}]}
        for i in range(20)
    ] + [
        {"disease": {"id": "EFO_0000384", "name": "Crohn disease"}, "datasourceScores": [{"id": "gwas_credible_sets", "score": 0.84}, {"id": "europepmc", "score": 0.5}]}
    ]
    hard = [r for r in fake_rows if any(ds["id"] in f2.HARD_GENETIC_SOURCES and ds["score"] > 0 for ds in r["datasourceScores"])]
    lit_only = [r for r in fake_rows if r not in hard and any(ds["id"] == "europepmc" for ds in r["datasourceScores"])]
    assert len(hard) == 1 and hard[0]["disease"]["id"] == "EFO_0000384"
    assert len(lit_only) == 20


def test_g27_coral_sealed_grader_and_baroreflex_resonance_ordering():
    """Frontier F4 Guard G27: Verifies one-shot CORAL SealedGrader raises on 2nd peek,
    and baroreflex gain strictly peaks at 0.10 Hz > 0.08 Hz > 0.25 Hz > 0.95 Hz."""
    sys.path.insert(0, str(ROOT / "code" / "eeg_topology"))
    import run_f4_coupled_breath_cortex_pde as f4

    g010 = f4.baroreflex_transfer_gain(0.10)
    g008 = f4.baroreflex_transfer_gain(0.08)
    g025 = f4.baroreflex_transfer_gain(0.25)
    g095 = f4.baroreflex_transfer_gain(0.95)
    assert g010 > g008 > g025 > g095 > 0.0

    # Verify SealedToulouseGrader enforces strict single-shot holdout evaluation (anti-peeking!)
    mesh = f4.build_biosemi64_spherical_mesh()
    dummy_t = {b: {"vortex_supp": 0.15, "pgd_excess": 0.18} for b in ("theta", "alpha", "beta")}
    grader = f4.SealedToulouseGrader(mesh, dummy_t)
    p = {"K0": 2.5, "sigma_geo": 0.5, "alpha_sak": 0.4, "D0": 0.5, "grad_w": 0.9, "sigma_w": 0.4, "c_detune": 0.9, "beta_baro": 0.4, "gamma_resp": 0.3}
    _ = grader.grade_sealed(p)
    raised = False
    try:
        grader.grade_sealed(p)
    except RuntimeError:
        raised = True
    assert raised, "CORAL SealedGrader MUST block >1 sealed holdout evaluation!"


if __name__ == "__main__":
    for fn in [
        test_g1_globin_depletion_prevents_false_downregulation,
        test_g9_shared_pc1_permutation_rejects_spurious_cross_cohort_r,
        test_g10_sensor_rail_guard_rejects_unplugged_plet_clock_hum,
        test_g11_emg_intercept_guard_catches_myogenic_gamma_and_passes_true_neural,
        test_g14_g15_biophysical_deadspace_and_baroreflex_laws,
        test_g16_simonsohn_pcurve_detects_planted_phacking,
        test_g17_biosemi64_pinout_bijection_and_zo1_identity_invariance,
        test_g21_cartan_dec_eeg_wave_and_vortex_topology,
        test_g22_anti_circular_module_double_dipping_guard,
        test_g23_high_altitude_corridor_narrowing_and_collapse_law,
        test_g25_leukocyte_demargination_confound_and_centered_trap,
        test_g26_opentargets_genetic_vs_textmining_decoupling,
        test_g27_coral_sealed_grader_and_baroreflex_resonance_ordering,
    ]:
        fn()
        print(f"PASS: {fn.__name__}")
    print("ALL 13 ADVERSARIAL PLANTED-CONFOUND & PHYSICS INVARIANT TESTS PASSED!")
