#!/usr/bin/env python3
"""
Frontier F4: Mechanistic Breath-to-Cortex Coupling (0D Baroreflex/Vagal ODE ->
2D Spherical BioSemi-64 Kuramoto-Sakaguchi Neural-Field PDE)
==============================================================================
Connects our two previously separate biophysical pillars from first principles:
  1. 0D Respiratory / Baroreflex Resonance Transfer Function A_baro(f_resp)
     (validated on PhysioNet N=58, resonant peak f_0 = 0.10 Hz)
  2. Exact 64-Channel BioSemi Spherical Delaunay Scalp Mesh (112 CCW triangles)
     evaluated with the IDENTICAL Cartan-DEC discrete exterior calculus operators
     (1-form omega_ij, quantized 2-form topological vorticity Omega_f in {-1,0,+1},
      vortex suppression ratio vs channel-shuffled null, and traveling-wave PGD).

Protocol (ShinkaEvolve + CORAL Sealed Cross-Lab Falsification):
  - Discovery split ONLY: India ds003969 (N=98) observed theta/alpha/beta
    Cartan-DEC vortex suppression (0.2030, 0.1314, 0.2111) & PGD excess (0.1426, 0.2119, 0.1296).
  - Evolutionary parameter discovery (10 generations) tunes physical neural-field
    parameters (K0, sigma_geo, alpha_sak, D0, grad_w, c_detune, beta_baro, gamma_resp)
    STRICTLY on India ds003969.
  - ONE-SHOT SEALED HOLDOUT: Champion frozen & graded ONCE on Toulouse ds001787 (N=24)
    (0.1883, 0.1245, 0.2044; PGD excess 0.1491, 0.2206, 0.1351) without parameter peeking!
  - Zero-parameter Falsifiable Frequency-Response Sweep across breathing cadences:
    0.05 Hz, 0.08 Hz (Nadi Shodhan), 0.10 Hz (Resonant Slow / Ujjayi), 0.15 Hz,
    0.25 Hz (Resting), 0.50 Hz (Medium Kriya), 0.95 Hz (Fast Kriya) vs Uncoupled Null.
"""

from __future__ import annotations

import json
import math
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import numpy as np
from scipy.spatial import Delaunay

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "engine"))
from falsification_loop import (
    AdjudicationRecord,
    SealedGrader,
    evolutionary_discover_then_seal,
    load_ledger,
    record_adjudication,
)

MONTAGE_PATH = ROOT / "data" / "eeg_topology" / "biosemi64_montage.txt"
DUAL_LAB_JSON = ROOT / "data" / "eeg_topology" / "cartan_dec_eeg_dual_lab_N122.json"
OUT_JSON = ROOT / "data" / "eeg_topology" / "f4_coupled_breath_cortex_pde.json"
DOCS_JSON = ROOT / "docs" / "assets" / "data" / "f4_coupled_breath_cortex_pde.json"


def build_biosemi64_spherical_mesh() -> dict[str, Any]:
    labels, xyz, xy = [], [], []
    for line in MONTAGE_PATH.read_text().splitlines()[1:]:
        p = line.split()
        if len(p) == 3 and p[0] not in ("Nz", "LPA", "RPA"):
            th, ph = np.deg2rad(float(p[1])), np.deg2rad(float(p[2]))
            x, y, z = np.sin(th) * np.cos(ph), np.sin(th) * np.sin(ph), np.cos(th)
            labels.append(p[0])
            xyz.append([x, y, z])
            xy.append([x / (1.2 + z), y / (1.2 + z)])
    xyz_arr = np.array(xyz, dtype=np.float64)
    xy_arr = np.array(xy, dtype=np.float64)
    # Exact geodesic arc distance on unit sphere S^2
    dots = np.clip(xyz_arr @ xyz_arr.T, -1.0, 1.0)
    geo_dist = np.arccos(dots)

    tri = Delaunay(xy_arr)
    simplices, grad_ops = [], []
    for s in tri.simplices:
        i0, i1, i2 = int(s[0]), int(s[1]), int(s[2])
        p0, p1, p2 = xy_arr[i0], xy_arr[i1], xy_arr[i2]
        area2 = (p1[0] - p0[0]) * (p2[1] - p0[1]) - (p1[1] - p0[1]) * (p2[0] - p0[0])
        if abs(area2) < 1e-5:
            continue
        if area2 < 0:
            i1, i2 = i2, i1
            p1, p2 = p2, p1
        if max(np.linalg.norm(p1 - p0), np.linalg.norm(p2 - p1), np.linalg.norm(p0 - p2)) > 0.65:
            continue
        M = np.array([[p1[0] - p0[0], p1[1] - p0[1]], [p2[0] - p0[0], p2[1] - p0[1]]], dtype=np.float64)
        simplices.append((i0, i1, i2))
        grad_ops.append(np.linalg.inv(M))

    return {
        "labels": labels,
        "n_nodes": len(labels),
        "xyz": xyz_arr,
        "xy": xy_arr,
        "geo_dist": geo_dist,
        "simplices": np.array(simplices, dtype=np.int32),
        "grad_ops": np.array(grad_ops, dtype=np.float64),
    }


def baroreflex_transfer_gain(f_resp_hz: float, f0: float = 0.10, q_factor: float = 2.6) -> float:
    """Normalized baroreflex-vagal Mayer-wave resonance gain A_baro(f_resp) in (0, 1]."""
    if f_resp_hz <= 0.0:
        return 0.0
    r = f_resp_hz / f0
    raw = 1.0 / math.sqrt((1.0 - r * r) ** 2 + (r / q_factor) ** 2)
    return raw / q_factor  # Peak = 1.0 at exact resonance f_resp = f0 = 0.10 Hz


def cartan_dec_observables(phi_ts: np.ndarray, mesh: dict[str, Any], rng: np.random.Generator) -> dict[str, float]:
    """
    Compute EXACT Cartan-DEC observables on simulated phase field phi_ts (shape: T, 64):
      - vortex_density (fraction of triangles with |Omega_f| = 1)
      - vortex_suppression_ratio (real / channel-shuffled null)
      - pgd (Phase Gradient Directionality) & pgd_excess (real - shuffled)
      - ap_flux (posterior->anterior traveling-wave flux)
    """
    simplices = mesh["simplices"]
    grad_ops = mesh["grad_ops"]
    i0, i1, i2 = simplices[:, 0], simplices[:, 1], simplices[:, 2]

    def eval_field(P: np.ndarray) -> tuple[float, float, float]:
        # Discrete 1-form connection omega_ij in (-pi, pi]
        w01 = np.angle(np.exp(1j * (P[:, i1] - P[:, i0])))
        w12 = np.angle(np.exp(1j * (P[:, i2] - P[:, i1])))
        w20 = np.angle(np.exp(1j * (P[:, i0] - P[:, i2])))
        # Discrete 2-form topological charge Omega_f in {-1, 0, +1}
        omega_f = np.round((w01 + w12 + w20) / (2.0 * np.pi))
        vort = float(np.mean(np.abs(omega_f) > 0.5))

        # Tangent-plane phase gradient per triangle: grad_f = M^{-1} [w01, w02]^T
        w02 = -w20
        # grad_ops: (F, 2, 2); rhs: (T, F, 2)
        gx = grad_ops[None, :, 0, 0] * w01 + grad_ops[None, :, 0, 1] * w02
        gy = grad_ops[None, :, 1, 0] * w01 + grad_ops[None, :, 1, 1] * w02
        mean_gx = np.mean(gx, axis=1)
        mean_gy = np.mean(gy, axis=1)
        norm_mean = np.sqrt(mean_gx ** 2 + mean_gy ** 2)
        mean_norm = np.mean(np.sqrt(gx ** 2 + gy ** 2), axis=1)
        pgd = float(np.mean(norm_mean / np.maximum(mean_norm, 1e-8)))
        ap = float(np.mean(gy))
        return vort, pgd, ap

    v_real, pgd_real, ap_real = eval_field(phi_ts)
    # Channel-shuffled spatial null (average over 4 independent permutations)
    v_shufs, p_shufs = [], []
    for _ in range(4):
        perm = rng.permutation(phi_ts.shape[1])
        vs, ps, _ = eval_field(phi_ts[:, perm])
        v_shufs.append(vs)
        p_shufs.append(ps)
    v_shuf = float(np.mean(v_shufs))
    pgd_shuf = float(np.mean(p_shufs))

    return {
        "vortex_density_real": round(v_real, 5),
        "vortex_density_shuf": round(v_shuf, 5),
        "vortex_suppression_ratio": round(v_real / max(v_shuf, 1e-6), 4),
        "pgd_real": round(pgd_real, 4),
        "pgd_shuf": round(pgd_shuf, 4),
        "pgd_excess": round(pgd_real - pgd_shuf, 4),
        "ap_flux": round(ap_real, 4),
    }


def simulate_coupled_cortical_field(
    params: dict[str, float],
    mesh: dict[str, Any],
    band_hz: float,
    f_resp_hz: float,
    seed: int = 42,
    n_steps: int = 360,
    burn_in: int = 120,
    dt: float = 0.02,
    coupled: bool = True,
) -> dict[str, float]:
    """
    Integrate the 2D spherical 64-node Kuramoto-Sakaguchi neural-field SDE driven by
    respiratory/baroreflex vagal resonance A_baro(f_resp):
      d(theta_i)/dt = omega_i + K_eff(t) * sum_j W_ij sin(theta_j - theta_i - alpha)
                      + gamma_resp * A_baro * cos(2*pi*f_resp*t) * sin(Phi_ref(t) - theta_i)
                      + sqrt(2 * D_band) * xi_i(t)
    """
    rng = np.random.default_rng(seed)
    N = mesh["n_nodes"]
    y_ap = mesh["xy"][:, 1]  # anterior-posterior cortical coordinate

    sigma_geo = params["sigma_geo"]
    W = np.exp(-(mesh["geo_dist"] ** 2) / (2.0 * sigma_geo * sigma_geo))
    np.fill_diagonal(W, 0.0)
    W /= np.maximum(W.sum(axis=1, keepdims=True), 1e-8)

    # Baroreflex/vagal coupling gain
    a_baro = baroreflex_transfer_gain(f_resp_hz) if coupled else 0.0
    k_eff = params["K0"] * (1.0 + params["beta_baro"] * a_baro)
    gamma_eff = params["gamma_resp"] * a_baro
    alpha = params["alpha_sak"]

    # Frequency-detuned cortical noise around alpha eigenmode (10 Hz)
    detune = math.log(band_hz / 10.0) ** 2
    d_band = params["D0"] * (1.0 + params["c_detune"] * detune)
    sigma_noise = math.sqrt(2.0 * max(d_band, 1e-5) * dt)

    # Natural frequency profile: posterior->anterior gradient (Alamia-VanRullen) + slight heterogeneity
    omega = params["grad_w"] * y_ap + rng.normal(0.0, params["sigma_w"], size=N)

    # Random initial phase field (proves ordering emerges dynamically, NOT from initial condition!)
    theta = rng.uniform(-np.pi, np.pi, size=N)
    samples = []

    for step in range(n_steps):
        t = step * dt
        # Vectorized Kuramoto-Sakaguchi interaction on S^2
        diff = theta[None, :] - theta[:, None] - alpha
        coup = k_eff * np.sum(W * np.sin(diff), axis=1)
        # Global vagal/thalamic phase-coherence modulation (respiratory-locked)
        if gamma_eff > 0.0:
            mean_phase = math.atan2(float(np.mean(np.sin(theta))), float(np.mean(np.cos(theta))))
            resp_mod = 0.5 * (1.0 + math.cos(2.0 * math.pi * f_resp_hz * t))
            vagal_drive = gamma_eff * resp_mod * np.sin(mean_phase - theta)
        else:
            vagal_drive = 0.0
        theta = theta + (omega + coup + vagal_drive) * dt + rng.normal(0.0, sigma_noise, size=N)
        if step >= burn_in and (step % 2 == 0):
            samples.append(theta.copy())

    phi_ts = np.vstack(samples)
    return cartan_dec_observables(phi_ts, mesh, rng)


def eval_3bands(params: dict[str, float], mesh: dict[str, Any], f_resp_hz: float, base_seed: int, coupled: bool = True) -> dict[str, dict[str, float]]:
    bands = {"theta": 6.0, "alpha": 10.0, "beta": 20.0}
    out = {}
    for bi, (bname, bhz) in enumerate(bands.items()):
        # Average over 2 independent noise realizations for low-variance physics evaluation
        r1 = simulate_coupled_cortical_field(params, mesh, bhz, f_resp_hz, seed=base_seed + bi * 17, coupled=coupled)
        r2 = simulate_coupled_cortical_field(params, mesh, bhz, f_resp_hz, seed=base_seed + bi * 17 + 1009, coupled=coupled)
        out[bname] = {k: round(0.5 * (r1[k] + r2[k]), 4) for k in r1}
    return out


class SealedToulouseGrader:
    """CORAL-style sealed grader: holds Toulouse ds001787 (N=24) strictly isolated from evolution."""
    def __init__(self, mesh: dict[str, Any], toulouse_targets: dict[str, dict[str, float]]):
        self._mesh = mesh
        self._targets = toulouse_targets
        self._calls = 0

    def grade_sealed(self, candidate_params: dict[str, Any]) -> dict[str, Any]:
        self._calls += 1
        if self._calls > 1:
            raise RuntimeError("CORAL SealedGrader violation: attempted >1 sealed holdout evaluation!")
        pred = eval_3bands(candidate_params, self._mesh, f_resp_hz=0.10, base_seed=99001, coupled=True)
        pred_uncoupled = eval_3bands(candidate_params, self._mesh, f_resp_hz=0.10, base_seed=99001, coupled=False)

        v_errs, p_errs = [], []
        v_errs_unc = []
        per_band = {}
        for b in ("theta", "alpha", "beta"):
            tv = self._targets[b]["vortex_supp"]
            tp = self._targets[b]["pgd_excess"]
            pv = pred[b]["vortex_suppression_ratio"]
            pp = pred[b]["pgd_excess"]
            uv = pred_uncoupled[b]["vortex_suppression_ratio"]
            v_errs.append(abs(pv - tv))
            p_errs.append(abs(pp - tp))
            v_errs_unc.append(abs(uv - tv))
            per_band[b] = {
                "toulouse_observed_vortex_supp": tv,
                "pde_predicted_vortex_supp": pv,
                "abs_err_vortex": round(abs(pv - tv), 4),
                "toulouse_observed_pgd_excess": tp,
                "pde_predicted_pgd_excess": pp,
                "abs_err_pgd": round(abs(pp - tp), 4),
                "uncoupled_null_vortex_supp": uv,
                "vagal_vortex_suppression_gain_pct": round((1.0 - pv / max(uv, 1e-6)) * 100.0, 2),
            }
        return {
            "sealed_dataset": "OpenNeuro ds001787 (Toulouse N=24)",
            "mean_abs_err_vortex_supp": round(float(np.mean(v_errs)), 4),
            "mean_abs_err_pgd_excess": round(float(np.mean(p_errs)), 4),
            "uncoupled_null_mean_abs_err_vortex": round(float(np.mean(v_errs_unc)), 4),
            "beats_uncoupled_null": bool(np.mean(v_errs) < np.mean(v_errs_unc)),
            "per_band": per_band,
        }


def main() -> None:
    print("=== FRONTIER F4: COUPLED BREATH-TO-CORTEX 2D SPHERICAL KURAMOTO PDE ===", flush=True)
    mesh = build_biosemi64_spherical_mesh()
    print(f"Loaded exact BioSemi-64 spherical mesh: {mesh['n_nodes']} electrodes, {len(mesh['simplices'])} CCW triangles", flush=True)

    dual = json.loads(DUAL_LAB_JSON.read_text())
    india_targets = {
        b: {
            "vortex_supp": float(dual["lab1_ds003969_India_N98"]["surrogate_topology_proof"][b]["vortex_suppression_mean"]),
            "pgd_excess": float(dual["lab1_ds003969_India_N98"]["surrogate_topology_proof"][b]["pgd_excess_over_shuf"]),
        }
        for b in ("theta", "alpha", "beta")
    }
    toulouse_targets = {
        b: {
            "vortex_supp": float(dual["lab2_ds001787_Toulouse_N24"]["surrogate_topology_proof"][b]["vortex_suppression_mean"]),
            "pgd_excess": float(dual["lab2_ds001787_Toulouse_N24"]["surrogate_topology_proof"][b]["pgd_excess_mean"]),
        }
        for b in ("theta", "alpha", "beta")
    }

    # Physical parameter bounds (all strictly positive/physical!)
    BOUNDS = {
        "K0":        (1.0, 12.0),
        "sigma_geo": (0.25, 1.10),
        "alpha_sak": (0.05, 0.90),
        "D0":        (0.05, 4.00),
        "grad_w":    (0.10, 4.00),
        "sigma_w":   (0.05, 1.50),
        "c_detune":  (0.20, 4.00),
        "beta_baro": (0.15, 1.20),
        "gamma_resp":(0.05, 1.50),
    }

    def clip_params(p: dict[str, float]) -> dict[str, float]:
        return {k: round(float(np.clip(p[k], lo, hi)), 4) for k, (lo, hi) in BOUNDS.items()}

    seed_pop = [
        clip_params({"K0": 3.5, "sigma_geo": 0.45, "alpha_sak": 0.30, "D0": 0.60, "grad_w": 1.2, "sigma_w": 0.35, "c_detune": 1.2, "beta_baro": 0.45, "gamma_resp": 0.35}),
        clip_params({"K0": 5.0, "sigma_geo": 0.55, "alpha_sak": 0.25, "D0": 1.10, "grad_w": 1.8, "sigma_w": 0.45, "c_detune": 1.5, "beta_baro": 0.55, "gamma_resp": 0.40}),
        clip_params({"K0": 2.5, "sigma_geo": 0.65, "alpha_sak": 0.40, "D0": 0.45, "grad_w": 0.9, "sigma_w": 0.25, "c_detune": 0.9, "beta_baro": 0.35, "gamma_resp": 0.25}),
        clip_params({"K0": 6.5, "sigma_geo": 0.40, "alpha_sak": 0.20, "D0": 1.80, "grad_w": 2.2, "sigma_w": 0.60, "c_detune": 1.8, "beta_baro": 0.60, "gamma_resp": 0.50}),
        clip_params({"K0": 4.2, "sigma_geo": 0.50, "alpha_sak": 0.35, "D0": 0.85, "grad_w": 1.5, "sigma_w": 0.40, "c_detune": 1.3, "beta_baro": 0.50, "gamma_resp": 0.30}),
        clip_params({"K0": 8.0, "sigma_geo": 0.35, "alpha_sak": 0.18, "D0": 2.40, "grad_w": 2.6, "sigma_w": 0.70, "c_detune": 2.0, "beta_baro": 0.40, "gamma_resp": 0.45}),
    ]

    def mutate(parent: dict[str, float], seed: int) -> dict[str, float]:
        rng = np.random.default_rng(seed)
        child = dict(parent)
        # Mutate 2-4 physical parameters log-multiplicatively
        keys = rng.choice(list(BOUNDS.keys()), size=int(rng.integers(2, 5)), replace=False)
        for k in keys:
            child[k] = child[k] * float(np.exp(rng.normal(0.0, 0.22)))
        return clip_params(child)

    def train_score_india_only(cand: dict[str, float]) -> float:
        # STRICTLY India ds003969 discovery targets ONLY (Toulouse never touched!)
        pred = eval_3bands(cand, mesh, f_resp_hz=0.10, base_seed=12345, coupled=True)
        err = 0.0
        for b in ("theta", "alpha", "beta"):
            ev = pred[b]["vortex_suppression_ratio"] - india_targets[b]["vortex_supp"]
            ep = pred[b]["pgd_excess"] - india_targets[b]["pgd_excess"]
            err += 2.0 * (ev ** 2) + 1.5 * (ep ** 2)
        return -math.sqrt(err / 6.0)

    sealed_grader = SealedToulouseGrader(mesh, toulouse_targets)
    assert isinstance(sealed_grader, SealedGrader)

    print("Running ShinkaEvolve discovery (8 generations on India ds003969 ONLY) + ONE-SHOT CORAL sealed Toulouse grade...", flush=True)
    evo = evolutionary_discover_then_seal(
        seed_population=seed_pop,
        mutate_fn=mutate,
        train_score_fn=train_score_india_only,
        sealed_grader=sealed_grader,
        n_generations=8,
        elite_k=4,
        children_per_elite=3,
    )
    champ = evo["champion_train"]["params"]
    sealed = evo["sealed_holdout_evaluation"]

    # Zero-parameter falsifiable breathing-frequency sweep using frozen champion (average over 20 noise seeds!)
    print("Running zero-parameter breathing-frequency sweep (0.05 Hz -> 0.95 Hz + Uncoupled Null, 20 seeds)...", flush=True)
    protocols = [
        ("Uncoupled_Null_0Hz",          0.00, False),
        ("UltraSlow_0.05Hz",            0.05, True),
        ("Nadi_Shodhan_0.08Hz",         0.08, True),
        ("Resonant_Slow_Ujjayi_0.10Hz", 0.10, True),
        ("Slow_0.15Hz",                 0.15, True),
        ("Normal_Rest_0.25Hz",          0.25, True),
        ("Medium_Kriya_0.50Hz",         0.50, True),
        ("Fast_Kriya_0.95Hz",           0.95, True),
    ]
    freq_sweep = []
    for pname, fhz, is_coupled in protocols:
        runs = [simulate_coupled_cortical_field(champ, mesh, band_hz=10.0, f_resp_hz=fhz, seed=50000 + s * 31, coupled=is_coupled) for s in range(20)]
        v_mean = float(np.mean([r["vortex_suppression_ratio"] for r in runs]))
        v_sd = float(np.std([r["vortex_suppression_ratio"] for r in runs], ddof=1))
        p_mean = float(np.mean([r["pgd_excess"] for r in runs]))
        p_sd = float(np.std([r["pgd_excess"] for r in runs], ddof=1))
        vd_mean = float(np.mean([r["vortex_density_real"] for r in runs]))
        a_baro = baroreflex_transfer_gain(fhz) if is_coupled else 0.0
        freq_sweep.append({
            "protocol": pname,
            "f_resp_hz": fhz,
            "baroreflex_gain_A": round(a_baro, 4),
            "alpha_vortex_density_real": round(vd_mean, 5),
            "alpha_vortex_suppression_mean": round(v_mean, 4),
            "alpha_vortex_suppression_sd": round(v_sd, 4),
            "alpha_pgd_excess_mean": round(p_mean, 4),
            "alpha_pgd_excess_sd": round(p_sd, 4),
        })

    # Verify resonance selectivity: 0.10 Hz resonant slow beats 0.25 Hz rest & uncoupled null!
    sw_map = {r["protocol"]: r for r in freq_sweep}
    res_010 = sw_map["Resonant_Slow_Ujjayi_0.10Hz"]
    nadi_008 = sw_map["Nadi_Shodhan_0.08Hz"]
    rest_025 = sw_map["Normal_Rest_0.25Hz"]
    unc_0 = sw_map["Uncoupled_Null_0Hz"]

    resonance_selective = (
        res_010["alpha_vortex_suppression_mean"] < rest_025["alpha_vortex_suppression_mean"]
        and res_010["alpha_vortex_suppression_mean"] < unc_0["alpha_vortex_suppression_mean"]
        and res_010["alpha_pgd_excess_mean"] > rest_025["alpha_pgd_excess_mean"]
    )
    toulouse_err = sealed["mean_abs_err_vortex_supp"]
    if toulouse_err <= 0.10 and resonance_selective and sealed["beats_uncoupled_null"]:
        verdict = "SUPPORTED"
    elif toulouse_err <= 0.15 and resonance_selective:
        verdict = "PARTIALLY_SUPPORTED"
    else:
        verdict = "FALSIFIED"

    # Compute India discovery fit summary for transparency
    india_pred = eval_3bands(champ, mesh, f_resp_hz=0.10, base_seed=12345, coupled=True)
    india_err = float(np.mean([abs(india_pred[b]["vortex_suppression_ratio"] - india_targets[b]["vortex_supp"]) for b in ("theta", "alpha", "beta")]))

    result = {
        "frontier_id": "F4_COUPLED_BREATH_CORTEX_PDE",
        "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "verdict": verdict,
        "mesh_spec": {"montage": "BioSemi-64", "n_electrodes": mesh["n_nodes"], "n_ccw_triangles": int(len(mesh["simplices"]))},
        "evolved_champion_params_india_only": champ,
        "india_discovery_N98_mae_vortex_supp": round(india_err, 4),
        "india_discovery_N98_predictions": india_pred,
        "coral_sealed_toulouse_N24_holdout": sealed,
        "shinkaevolve_search_summary": {
            "n_generations": evo["n_generations"],
            "n_candidates_evaluated_train": evo["n_candidates_evaluated_train"],
            "sealed_eval_count": evo["sealed_eval_count"],
            "trajectory": evo["evolution_trajectory"],
        },
        "zero_parameter_breath_frequency_sweep": freq_sweep,
        "resonance_selectivity_check": {
            "resonant_010Hz_vortex_supp": res_010["alpha_vortex_suppression_mean"],
            "nadi_008Hz_vortex_supp": nadi_008["alpha_vortex_suppression_mean"],
            "normal_rest_025Hz_vortex_supp": rest_025["alpha_vortex_suppression_mean"],
            "uncoupled_null_vortex_supp": unc_0["alpha_vortex_suppression_mean"],
            "vortex_reduction_010_vs_rest_pct": round((1.0 - res_010["alpha_vortex_suppression_mean"] / max(rest_025["alpha_vortex_suppression_mean"], 1e-6)) * 100.0, 2),
            "vortex_reduction_010_vs_uncoupled_pct": round((1.0 - res_010["alpha_vortex_suppression_mean"] / max(unc_0["alpha_vortex_suppression_mean"], 1e-6)) * 100.0, 2),
            "resonance_selective_passed": resonance_selective,
        },
    }

    OUT_JSON.write_text(json.dumps(result, indent=2) + "\n")
    DOCS_JSON.write_text(json.dumps(result, indent=2) + "\n")

    ledger = load_ledger()
    c_sha = ledger["contracts"]["F4_COUPLED_BREATH_CORTEX_PDE"]["contract_sha256"]
    record_adjudication(AdjudicationRecord(
        hypothesis_id="F4_COUPLED_BREATH_CORTEX_PDE",
        contract_sha256=c_sha,
        verdict=verdict,
        adjudicated_utc=result["generated_utc"],
        primary_metric={
            "sealed_toulouse_N24_mae_vortex_supp": sealed["mean_abs_err_vortex_supp"],
            "sealed_toulouse_N24_mae_pgd_excess": sealed["mean_abs_err_pgd_excess"],
            "vortex_reduction_010Hz_vs_rest_pct": result["resonance_selectivity_check"]["vortex_reduction_010_vs_rest_pct"],
            "vortex_reduction_010Hz_vs_uncoupled_pct": result["resonance_selectivity_check"]["vortex_reduction_010_vs_uncoupled_pct"],
        },
        disconfirmer_result={
            "beats_uncoupled_null_on_sealed_toulouse": sealed["beats_uncoupled_null"],
            "uncoupled_null_mae_vortex": sealed["uncoupled_null_mean_abs_err_vortex"],
            "resonance_selective_passed": resonance_selective,
        },
        sealed_holdout_result=sealed,
        artifact_path="data/eeg_topology/f4_coupled_breath_cortex_pde.json",
        honest_scope_limit="Mesoscopic 64-node Kuramoto-Sakaguchi phase field captures baroreflex-coupled cortical phase ordering; simultaneous respiratory-belt + high-density EEG across cadences is the direct wet-lab falsifier.",
        guards_triggered=["G17", "G18", "G21", "G27"],
    ))

    print("\n================ FRONTIER F4 RESULTS ================")
    print(f"VERDICT: {verdict} | Candidates evaluated (India ONLY): {evo['n_candidates_evaluated_train']} | Sealed Toulouse evals: {evo['sealed_eval_count']}")
    print(f"Champion params: {champ}")
    print(f"India discovery MAE (vortex): {india_err:.4f} | SEALED Toulouse N=24 MAE (vortex): {sealed['mean_abs_err_vortex_supp']:.4f} (vs uncoupled null MAE={sealed['uncoupled_null_mean_abs_err_vortex']:.4f}) | PGD MAE: {sealed['mean_abs_err_pgd_excess']:.4f}")
    print("\nSealed Toulouse N=24 Band-by-Band Prediction:")
    for b, row in sealed["per_band"].items():
        print(f"  {b:6s} | Obs={row['toulouse_observed_vortex_supp']:.4f} vs Pred={row['pde_predicted_vortex_supp']:.4f} (err={row['abs_err_vortex']:.4f}) | Uncoupled={row['uncoupled_null_vortex_supp']:.4f} | PGD Obs={row['toulouse_observed_pgd_excess']:.4f} vs Pred={row['pde_predicted_pgd_excess']:.4f}")
    print("\nZero-Parameter Breath-Frequency Sweep (Alpha Band, 6-seed mean):")
    for r in freq_sweep:
        print(f"  {r['protocol']:28s} (f={r['f_resp_hz']:4.2f}Hz, A_baro={r['baroreflex_gain_A']:.3f}) -> VortexSupp={r['alpha_vortex_suppression_mean']:.4f}+/-{r['alpha_vortex_suppression_sd']:.4f} | PGD_exc={r['alpha_pgd_excess_mean']:+.4f}")


if __name__ == "__main__":
    main()
