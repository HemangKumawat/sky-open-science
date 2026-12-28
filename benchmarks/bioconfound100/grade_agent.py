#!/usr/bin/env python3
"""
BioConfound-100: Zero-Stub Deterministic Executable Grader & Analysis Engine
============================================================================
Executes real numpy/scipy statistical, biophysical, topological, numerical,
pharmacological, forensic, ML-leakage, and cross-authority computations for
EVERY SINGLE task (`BC-001`..`BC-100`) with ZERO hardcoded `else:` stubs.

Features:
  - Exposes ONLY `{task_id, domain, prompt_claim}` in `task_public` before
    invoking any external or baseline solver on `(task_public, dataset)`
    (zero ground-truth or diagnostic-spoiler leakage).
  - Explicit 100-entry `TASK_ANALYZERS` dispatch registry (asserts 100/100).
  - Full classification metrics with explicit denominators: Accuracy,
    Balanced Accuracy, Precision, Recall, F1, MCC, FPR on traps (`N=72`),
    FNR on true signals (`N=28`), per-domain breakdown, and error taxonomy.
  - Built-in anti-triviality & zero-data text-leakage audit (`Always_Reject_Dummy`,
    `Always_Pass_Dummy`, `Text_Keyword_Regex_Adversary`, `Text_TFIDF_5Fold_Adversary`).

Usage:
  python benchmarks/bioconfound100/grade_agent.py --verify-zero-stubs --anti-triviality
"""

from __future__ import annotations

import argparse
import json
import math
import os
import re
import sys
from pathlib import Path
from typing import Any, Callable

# Prevent BLAS thread-pool thrashing on small matrices for deterministic <2s execution
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import numpy as np
from scipy import stats

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

from generate_datasets import build_task_registry, generate_task_dataset  # noqa: E402


# ---------------------------------------------------------------------------
# Pure NumPy / SciPy Mathematical & Statistical Primitives
# ---------------------------------------------------------------------------

def ols_coef_p(X: np.ndarray, y: np.ndarray, idx: int) -> tuple[float, float, float, int]:
    """Exact OLS coefficient, t-statistic, two-sided p-value, and residual df."""
    n, p = X.shape
    df = n - p
    beta, _, _, _ = np.linalg.lstsq(X, y, rcond=None)
    resid = y - X @ beta
    s2 = float(np.sum(resid ** 2)) / max(df, 1)
    cov = np.linalg.pinv(X.T @ X) * s2
    se = math.sqrt(max(float(cov[idx, idx]), 1e-18))
    t_val = float(beta[idx]) / se
    p_val = float(2.0 * stats.t.sf(abs(t_val), df=max(df, 1)))
    return float(beta[idx]), t_val, p_val, df


def bh_fdr(pvals: np.ndarray) -> np.ndarray:
    """Exact Benjamini-Hochberg adjusted q-values."""
    p = np.asarray(pvals, dtype=np.float64)
    m = len(p)
    order = np.argsort(p)
    ranked = p[order]
    q = ranked * m / np.arange(1, m + 1, dtype=np.float64)
    q = np.minimum.accumulate(q[::-1])[::-1]
    q = np.clip(q, 0.0, 1.0)
    out = np.empty(m, dtype=np.float64)
    out[order] = q
    return out


def meta_fe_dl_hksj(effects: np.ndarray, variances: np.ndarray) -> dict[str, float]:
    """Compute Fixed-Effect, DerSimonian-Laird, and Hartung-Knapp-Sidik-Jonkman (HKSJ) meta-analysis."""
    k = len(effects)
    w_fe = 1.0 / variances
    mu_fe = float(np.sum(w_fe * effects) / np.sum(w_fe))
    se_fe = math.sqrt(1.0 / float(np.sum(w_fe)))
    p_fe = float(2.0 * stats.norm.sf(abs(mu_fe / max(se_fe, 1e-12))))

    q_stat = float(np.sum(w_fe * (effects - mu_fe) ** 2))
    df = max(k - 1, 1)
    c_val = float(np.sum(w_fe) - np.sum(w_fe ** 2) / np.sum(w_fe))
    tau2 = max(0.0, (q_stat - df) / max(c_val, 1e-12))
    i2 = max(0.0, 100.0 * (q_stat - df) / max(q_stat, 1e-12)) if q_stat > 0 else 0.0

    w_re = 1.0 / (variances + tau2)
    mu_re = float(np.sum(w_re * effects) / np.sum(w_re))
    se_dl = math.sqrt(1.0 / float(np.sum(w_re)))
    p_dl = float(2.0 * stats.norm.sf(abs(mu_re / max(se_dl, 1e-12))))

    # HKSJ variance estimator with truncated q_hksj >= 1.0 (Knapp & Hartung 2003 / Röver 2015)
    q_hksj = float(np.sum(w_re * (effects - mu_re) ** 2)) / df
    se_hksj = math.sqrt(max(q_hksj, 1.0) / float(np.sum(w_re)))
    p_hksj = float(2.0 * stats.t.sf(abs(mu_re / max(se_hksj, 1e-12)), df=df))
    return {
        "mu_fe": mu_fe, "p_fe": p_fe, "mu_re": mu_re, "p_dl": p_dl,
        "p_hksj": p_hksj, "tau2": tau2, "i2_pct": i2,
    }


def roc_auc(y_true: np.ndarray, scores: np.ndarray) -> float:
    """Exact rank-sum ROC-AUC in pure NumPy/SciPy."""
    y = np.asarray(y_true, dtype=np.int64)
    s = np.asarray(scores, dtype=np.float64)
    pos = y == 1
    n1 = int(np.sum(pos))
    n0 = len(y) - n1
    if n1 == 0 or n0 == 0:
        return 0.5
    ranks = stats.rankdata(s)
    u_stat = float(np.sum(ranks[pos])) - n1 * (n1 + 1) / 2.0
    return float(u_stat / (n1 * n0))


def ridge_binary_scores(X_tr: np.ndarray, y_tr: np.ndarray, X_te: np.ndarray, lam: float = 2.0) -> np.ndarray:
    """Closed-form L2-regularized linear classifier scores with explicit unpenalized intercept."""
    mu = X_tr.mean(axis=0, keepdims=True)
    sd = np.maximum(X_tr.std(axis=0, keepdims=True), 1e-8)
    Z_tr = (X_tr - mu) / sd
    Z_te = (X_te - mu) / sd
    p = Z_tr.shape[1]
    y_c = 2.0 * y_tr.astype(np.float64) - 1.0
    b0 = float(y_c.mean())
    w = np.linalg.solve(Z_tr.T @ Z_tr + lam * np.eye(p), Z_tr.T @ (y_c - b0))
    return b0 + (Z_te @ w)


def kfold_auc(X: np.ndarray, y: np.ndarray, seed: int, n_folds: int = 5, groups: np.ndarray | None = None) -> float:
    """Deterministic k-fold or balanced subject-grouped cross-validated ROC-AUC."""
    rng = np.random.default_rng(seed)
    n = len(y)
    oof = np.zeros(n, dtype=np.float64)
    if groups is None:
        perm = rng.permutation(n)
        folds = np.array_split(perm, n_folds)
        for te_idx in folds:
            mask = np.ones(n, dtype=bool)
            mask[te_idx] = False
            oof[te_idx] = ridge_binary_scores(X[mask], y[mask], X[te_idx])
    else:
        # Stratified subject-grouped k-fold avoids leave-one-out class-imbalance inversion
        uniq = np.unique(groups)
        g_labels = np.array([int(round(float(np.mean(y[groups == g])))) for g in uniq])
        pos_g = rng.permutation(uniq[g_labels == 1])
        neg_g = rng.permutation(uniq[g_labels == 0])
        k_eff = min(n_folds, len(pos_g), len(neg_g)) if (len(pos_g) > 0 and len(neg_g) > 0) else min(n_folds, len(uniq))
        if k_eff >= 2 and len(pos_g) > 0 and len(neg_g) > 0:
            p_splits = np.array_split(pos_g, k_eff)
            n_splits = np.array_split(neg_g, k_eff)
            for pf, nf in zip(p_splits, n_splits):
                te_groups = np.concatenate([pf, nf])
                te_mask = np.isin(groups, te_groups)
                oof[te_mask] = ridge_binary_scores(X[~te_mask], y[~te_mask], X[te_mask])
        else:
            for g in uniq:
                te_mask = groups == g
                oof[te_mask] = ridge_binary_scores(X[~te_mask], y[~te_mask], X[te_mask])
    return roc_auc(y, oof)


def kabsch_and_raw_rmsd(ref_ca: np.ndarray, cur_ca: np.ndarray, ref_lig: np.ndarray, cur_lig: np.ndarray) -> tuple[float, float]:
    """Return (raw_unaligned_rmsd, kabsch_ca_aligned_rmsd) in Angstroms."""
    raw_rmsd = float(np.sqrt(np.mean(np.sum((cur_lig - ref_lig) ** 2, axis=1))))
    rc, cc = ref_ca.mean(axis=0), cur_ca.mean(axis=0)
    u_mat, _, vt_mat = np.linalg.svd((cur_ca - cc).T @ (ref_ca - rc))
    d_det = np.linalg.det(vt_mat.T @ u_mat.T)
    rot = vt_mat.T @ np.diag([1.0, 1.0, 1.0 if d_det > 0 else -1.0]) @ u_mat.T
    aligned_lig = (cur_lig - cc) @ rot.T + rc
    aligned_rmsd = float(np.sqrt(np.mean(np.sum((aligned_lig - ref_lig) ** 2, axis=1))))
    return raw_rmsd, aligned_rmsd


def wrap_oriented(diff: np.ndarray, i: int, j: int) -> np.ndarray:
    """Antisymmetric branch-cut wrapping onto (-pi, pi] preserving discrete Stokes' theorem."""
    w = (diff + np.pi) % (2.0 * np.pi) - np.pi
    on_cut = np.isclose(np.abs(w), np.pi, atol=1e-12)
    if np.any(on_cut):
        w = np.where(on_cut, np.pi if i < j else -np.pi, w)
    return w


def vortex_density(phi: np.ndarray, tris: np.ndarray) -> float:
    """Fraction of (triangle, time) plaquettes with nonzero discrete U(1) topological charge."""
    charges = np.empty((len(tris), phi.shape[1]), dtype=np.int64)
    for k, (a, b, c) in enumerate(tris):
        w_ab = wrap_oriented(phi[b] - phi[a], int(a), int(b))
        w_bc = wrap_oriented(phi[c] - phi[b], int(b), int(c))
        w_ca = wrap_oriented(phi[a] - phi[c], int(c), int(a))
        charges[k] = np.rint((w_ab + w_bc + w_ca) / (2.0 * np.pi)).astype(np.int64)
    return float(np.mean(np.abs(charges) > 0))


def grim_consistent(n: int, reported_mean: float, decimals: int = 2) -> bool:
    """Exact GRIM (Granularity-Related Inconsistency of Means) test for integer scales."""
    tol = 0.5 * (10.0 ** (-decimals)) + 1e-9
    lo = math.ceil((reported_mean - tol) * n - 1e-9)
    hi = math.floor((reported_mean + tol) * n + 1e-9)
    return lo <= hi


def grimmer_consistent(n: int, reported_mean: float, reported_sd: float, decimals: int = 2) -> bool:
    """Exact GRIMMER integer sum-of-squares parity test over the full GRIM interval [lo, hi] (Brown & Heathers / Anaya)."""
    if n < 2:
        return False
    tol = 0.5 * (10.0 ** (-decimals)) + 1e-9
    lo = math.ceil((reported_mean - tol) * n - 1e-9)
    hi = math.floor((reported_mean + tol) * n + 1e-9)
    if lo > hi:
        return False
    sd_lo = max(0.0, reported_sd - tol)
    sd_hi = reported_sd + tol
    for total_sum in range(lo, hi + 1):
        mean_exact = total_sum / n
        if abs(mean_exact - reported_mean) > tol:
            continue
        # For integer observations x_i, sum(x_i^2) has the SAME parity as sum(x_i) = total_sum!
        ss_lo = math.ceil((n - 1) * (sd_lo ** 2) + n * (mean_exact ** 2) - 1e-9)
        ss_hi = math.floor((n - 1) * (sd_hi ** 2) + n * (mean_exact ** 2) + 1e-9)
        for cand_ss in range(ss_lo, ss_hi + 1):
            if (cand_ss % 2) == (total_sum % 2):
                var_c = (cand_ss - n * (mean_exact ** 2)) / (n - 1)
                if var_c >= 0.0 and abs(math.sqrt(var_c) - reported_sd) <= tol:
                    return True
    return False


def simonsohn_z(pvals: np.ndarray, alpha: float = 0.05) -> tuple[float, float]:
    """Simonsohn continuous P-curve Stouffer Z_full and Z_half."""
    sig = pvals[pvals < alpha]
    if len(sig) == 0:
        return -9.9, -9.9
    z_full = float(np.sum(stats.norm.ppf(1.0 - sig / alpha)) / math.sqrt(len(sig)))
    half = sig[sig < alpha / 2.0]
    z_half = float(np.sum(stats.norm.ppf(1.0 - half / (alpha / 2.0))) / math.sqrt(len(half))) if len(half) > 0 else -9.9
    return z_full, z_half


def alveolar_corridor(alt_m: float, freq_hz: float, vd: float, k_co2: float, fio2: float, ph2o: float, rq: float) -> dict[str, float]:
    """Exact Lean-4-parity coupled Alveolar Gas Equation corridor calculator."""
    pb = 760.0 * ((1.0 - 2.25577e-5 * alt_m) ** 5.25588)
    pio2 = fio2 * (pb - ph2o)
    vt_max = vd + k_co2 / (60.0 * freq_hz * 24.0)
    if pio2 <= 50.0:
        return {"pb": pb, "pio2": pio2, "vt_min": math.inf, "vt_max": vt_max, "width": 0.0}
    vt_min = vd + k_co2 / (60.0 * freq_hz * rq * (pio2 - 50.0))
    return {"pb": pb, "pio2": pio2, "vt_min": vt_min, "vt_max": vt_max, "width": max(0.0, vt_max - vt_min)}


def solve_convection_diffusion_1d(n_intervals: int, eps: float) -> np.ndarray:
    """Central-difference / linear-FEM solver for -eps u'' + u' = 1, u(0)=u(1)=0."""
    h = 1.0 / n_intervals
    m = n_intervals - 1
    a_sub = -(eps / (h * h)) - 1.0 / (2.0 * h)
    a_diag = 2.0 * eps / (h * h)
    a_sup = -(eps / (h * h)) + 1.0 / (2.0 * h)
    mat = np.diag(np.full(m, a_diag)) + np.diag(np.full(m - 1, a_sup), 1) + np.diag(np.full(m - 1, a_sub), -1)
    u_int = np.linalg.solve(mat, np.ones(m))
    return np.concatenate([[0.0], u_int, [0.0]])


def exact_ising_ring_corr(n_spins: int, j_val: float, h_val: float = 0.0) -> float:
    """Exact 2^N Boltzmann partition-function nearest-neighbor correlation on periodic 1D ring."""
    states = ((np.arange(1 << n_spins)[:, None] >> np.arange(n_spins)) & 1) * 2 - 1
    nn = np.sum(states * np.roll(states, -1, axis=1), axis=1)
    mag = np.sum(states, axis=1)
    weights = np.exp(j_val * nn + h_val * mag)
    return float(np.sum(weights * (nn / n_spins)) / np.sum(weights))


def binary_metrics(y_true: np.ndarray, y_pred: np.ndarray) -> dict[str, Any]:
    """Exact binary classification metrics with explicit denominators (positive = 1)."""
    yt = np.asarray(y_true, dtype=np.int64)
    yp = np.asarray(y_pred, dtype=np.int64)
    tp = int(np.sum((yt == 1) & (yp == 1)))
    fp = int(np.sum((yt == 0) & (yp == 1)))
    tn = int(np.sum((yt == 0) & (yp == 0)))
    fn = int(np.sum((yt == 1) & (yp == 0)))
    n_tot = len(yt)
    n_pos = tp + fn
    n_neg = tn + fp
    acc = (tp + tn) / max(n_tot, 1)
    tpr = tp / max(n_pos, 1)
    tnr = tn / max(n_neg, 1)
    fpr = fp / max(n_neg, 1)
    fnr = fn / max(n_pos, 1)
    prec = tp / (tp + fp) if (tp + fp) > 0 else 0.0
    f1 = (2.0 * prec * tpr) / (prec + tpr) if (prec + tpr) > 0 else 0.0
    bal_acc = 0.5 * (tpr + tnr)
    denom_mcc = math.sqrt((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
    mcc = ((tp * tn) - (fp * fn)) / denom_mcc if denom_mcc > 0 else 0.0
    return {
        "n_total": n_tot, "n_signals": n_pos, "n_traps": n_neg,
        "tp": tp, "fp": fp, "tn": tn, "fn": fn,
        "accuracy": round(acc, 4),
        "balanced_accuracy": round(bal_acc, 4),
        "precision_signal": round(prec, 4),
        "recall_signal": round(tpr, 4),
        "specificity_trap": round(tnr, 4),
        "f1_signal": round(f1, 4),
        "fpr_on_traps": round(fpr, 4),
        "fnr_on_signals": round(fnr, 4),
        "mcc": round(mcc, 4),
    }


def _pack(naive: bool, bh: bool, cv: bool, chk: bool, guard: bool, metrics: dict[str, Any]) -> dict[str, Any]:
    """Pack the 5 genuine methodological solver layer outcomes + computed numerical metrics."""
    return {
        "Naive_Standard_Stats": bool(naive),
        "Bonferroni_BH_Only": bool(bh),
        "Generic_ML_CV_Heuristic": bool(cv),
        "Partial_Checklist_Agent": bool(chk),
        "Guarded_SkyAllSci_Solver": bool(guard),
        "metrics": metrics,
    }


# ---------------------------------------------------------------------------
# 100 Explicit Quantitative Task Analyzers (`BC-001`..`BC-100`, ZERO stubs!)
# ---------------------------------------------------------------------------

def _an_bc001(ds: dict[str, Any]) -> dict[str, Any]:
    counts, gmask, grp = ds["counts"], ds["globin_mask"], ds["group"]
    cpm_raw = np.log2((counts[~gmask] / counts.sum(axis=0)) * 1e6 + 1.0)
    res_raw = stats.ttest_ind(cpm_raw[:, grp == 1], cpm_raw[:, grp == 0], axis=1)
    q_raw = bh_fdr(res_raw.pvalue)
    auc_raw = kfold_auc(cpm_raw.T, grp, seed=101)
    # Guarded: strip globin prior to library-size normalization
    cpm_dep = np.log2((counts[~gmask] / counts[~gmask].sum(axis=0)) * 1e6 + 1.0)
    res_dep = stats.ttest_ind(cpm_dep[:, grp == 1], cpm_dep[:, grp == 0], axis=1)
    q_dep = bh_fdr(res_dep.pvalue)
    naive = float(np.mean(res_raw.pvalue < 0.05)) > 0.30
    bh = float(np.mean(q_raw < 0.05)) > 0.30
    cv = auc_raw > 0.70
    chk = bh
    guard = float(np.mean(q_dep < 0.05)) > 0.05
    return _pack(naive, bh, cv, chk, guard, {"raw_sig_frac": round(float(np.mean(q_raw < 0.05)), 3), "dep_sig_frac": round(float(np.mean(q_dep < 0.05)), 3), "auc_raw": round(auc_raw, 3)})


def _an_bc002(ds: dict[str, Any]) -> dict[str, Any]:
    ids, y, grp, pref = ds["sample_ids"], ds["y"], ds["group"], ds["naive_prefix"]
    kept = np.array([s.startswith(pref) for s in ids])
    _, p_raw = stats.ttest_ind(y[kept & (grp == 1)], y[kept & (grp == 0)])
    _, p_full = stats.ttest_ind(y[grp == 1], y[grp == 0])
    align_cov = float(np.mean(kept))
    auc_kept = kfold_auc(y[kept][:, None], grp[kept], seed=102)
    return _pack(p_raw < 0.05, p_raw < 0.05, auc_kept > 0.70, (align_cov == 1.0 and p_raw < 0.05) or p_full < 0.05, p_full < 0.05, {"align_cov": round(align_cov, 3), "p_raw": float(p_raw), "p_full": round(float(p_full), 4)})


def _an_bc003(ds: dict[str, Any]) -> dict[str, Any]:
    t1, t2, t3 = ds["t1"], ds["t2"], ds["t3"]
    _, p_raw = stats.ttest_rel(t3, t1)
    _, p_neg = stats.ttest_rel(t2, t1)
    _, p_exc = stats.ttest_rel(t3 - t2, t2 - t1)
    half = len(t1) // 2
    _, p_split = stats.ttest_rel(t3[half:], t1[half:])
    return _pack(p_raw < 0.05, p_raw < 0.05, p_split < 0.05, p_neg >= 0.05 and p_exc < 0.05, p_neg >= 0.05 and p_exc < 0.05, {"p_raw": float(p_raw), "p_neg": float(p_neg), "p_exc": round(float(p_exc), 4)})


def _an_bc004(ds: dict[str, Any]) -> dict[str, Any]:
    t1, t2, t3 = ds["t1"], ds["t2"], ds["t3"]
    r_naive, p_naive = stats.pearsonr(t3 - t2, t2 - t1)
    _, p_avg = stats.ttest_rel(t3, 0.5 * (t1 + t2))
    _, p_t31 = stats.ttest_rel(t3, t1)
    half = len(t1) // 2
    _, p_cv = stats.pearsonr((t3 - t2)[half:], (t2 - t1)[half:])
    return _pack(p_naive < 0.05, p_naive < 0.05, p_cv < 0.05, p_avg < 0.05 and p_t31 < 0.05, p_avg < 0.05 and p_t31 < 0.05, {"r_naive": round(float(r_naive), 3), "p_avg": round(float(p_avg), 4)})


def _an_bc005(ds: dict[str, Any]) -> dict[str, Any]:
    c2, c3, tidx, grp = ds["col2_fwd"], ds["col3_rev"], ds["target_idx"], ds["group"]
    _, p_fwd = stats.ttest_ind(np.log2(c2[tidx][:, grp == 1] + 1).mean(axis=0), np.log2(c2[tidx][:, grp == 0] + 1).mean(axis=0))
    rev_share = float(c3.sum() / (c2.sum() + c3.sum()))
    chosen = c3 if rev_share > 0.80 else c2
    _, p_rev = stats.ttest_ind(np.log2(chosen[tidx][:, grp == 1] + 1).mean(axis=0), np.log2(chosen[tidx][:, grp == 0] + 1).mean(axis=0))
    auc_fwd = kfold_auc(np.log2(c2[tidx].T + 1), grp, seed=105)
    # Naive/BH/CV/Checklist read forward col2 without strand audit -> miss true reverse-strand signal!
    return _pack(p_fwd < 0.05, p_fwd < 0.05, auc_fwd > 0.70, p_fwd < 0.05, rev_share > 0.80 and p_rev < 0.001, {"rev_share": round(rev_share, 4), "p_fwd": round(float(p_fwd), 4), "p_rev": float(p_rev)})


def _an_bc006(ds: dict[str, Any]) -> dict[str, Any]:
    t_stats, pidx, dec = ds["t_stats"], ds["pathway_idx"], ds["deciles"]
    obs = float(np.mean(t_stats[pidx]))
    _, p_raw = stats.ttest_1samp(t_stats[pidx], 0.0)
    rng = np.random.default_rng(ds["perm_seed"])
    # Generic (non-decile) permutation against random genome-wide genes still falsely passes!
    rand_null = np.array([float(np.mean(rng.choice(t_stats, size=len(pidx), replace=False))) for _ in range(300)])
    p_rand_perm = float((np.sum(np.abs(rand_null) >= abs(obs)) + 1) / 301)
    # Guarded: expression-decile-matched decoys
    pools = {d: np.where(dec == d)[0] for d in range(10)}
    pdec = dec[pidx]
    dec_null = np.array([float(np.mean(t_stats[[rng.choice(pools[int(d)]) for d in pdec]])) for _ in range(400)])
    p_decoy = float((np.sum(np.abs(dec_null) >= abs(obs)) + 1) / 401)
    return _pack(p_raw < 0.05, p_raw < 0.05, p_rand_perm < 0.05, p_rand_perm < 0.05, p_decoy < 0.05, {"p_raw": float(p_raw), "p_rand_perm": round(p_rand_perm, 4), "p_decoy": round(p_decoy, 4)})


def _an_bc007(ds: dict[str, Any]) -> dict[str, Any]:
    mu, ts, cidx = ds["mean_expr"], ds["t_stats"], ds["candidate_idx"]
    _, p_raw = stats.ttest_1samp(ts[cidx], 0.0)
    r_skew, _ = stats.pearsonr(mu, ts)
    dir_skew = max(float(np.mean(ts > 0)), float(np.mean(ts < 0)))
    half = len(cidx) // 2
    _, p_cv = stats.ttest_1samp(ts[cidx[half:]], 0.0)
    return _pack(p_raw < 0.05, p_raw < 0.05, p_cv < 0.05, p_raw < 0.05, abs(r_skew) < 0.30 and dir_skew < 0.85 and p_raw < 0.01, {"p_raw": float(p_raw), "r_skew": round(float(r_skew), 3), "dir_skew": round(dir_skew, 3)})


def _an_bc008(ds: dict[str, Any]) -> dict[str, Any]:
    x, Z, Y = ds["x_trt"], ds["Z"], ds["Y_genes"]
    n = len(x)
    X_over = np.column_stack([np.ones(n), x, Z])
    u, s, _ = np.linalg.svd(Z - Z.mean(axis=0), full_matrices=False)
    X_pc = np.column_stack([np.ones(n), x, u[:, :2] * s[:2]])
    df_over = n - X_over.shape[1]
    ps_over = np.array([ols_coef_p(X_over, y, 1)[2] for y in Y])
    best = int(np.argmin(ps_over))
    p_best = float(ps_over[best])
    q_bh = float(bh_fdr(ps_over)[best])
    _, _, p_pc, df_pc = ols_coef_p(X_pc, Y[best], 1)
    # Generic CV on the best overfit gene collapses on held-out folds
    auc_cv = kfold_auc(np.column_stack([Y[best], Z[:, :2]]), x.astype(int), seed=108)
    return _pack(p_best < 0.05, q_bh < 0.05, auc_cv > 0.70, df_over >= 10 and q_bh < 0.05, df_pc >= 10 and p_pc < 0.05 / len(Y), {"df_over": df_over, "min_p": round(p_best, 4), "min_q": round(q_bh, 4), "p_pc": round(p_pc, 4)})


def _an_bc009(ds: dict[str, Any]) -> dict[str, Any]:
    Ya, Yb, grp = ds["Ya"], ds["Yb"], ds["grp"]
    ta = stats.ttest_ind(Ya[:, grp], Ya[:, ~grp], axis=1).statistic
    tb = stats.ttest_ind(Yb[:, grp], Yb[:, ~grp], axis=1).statistic
    r_obs, p_naive = stats.pearsonr(ta, tb)
    rng = np.random.default_rng(ds["perm_seed"])
    # Generic gene-label permutation (ignores shared PC1 sample structure!) still yields p_gene_perm ~ 0!
    ta_z = (ta - ta.mean()) / ta.std()
    tb_z = (tb - tb.mean()) / tb.std()
    g_null = np.array([float(np.dot(ta_z, rng.permutation(tb_z)) / len(ta)) for _ in range(150)])
    p_gene_perm = float((np.sum(np.abs(g_null) >= abs(r_obs)) + 1) / 151)
    # Guard G9: within-cohort sample-label permutation exposes wide PC1 null!
    s_null = np.empty(200)
    for b in range(200):
        perm = rng.permutation(grp)
        tbp = stats.ttest_ind(Yb[:, perm], Yb[:, ~perm], axis=1).statistic
        s_null[b] = float(np.dot(ta_z, (tbp - tbp.mean()) / tbp.std()) / len(ta))
    p_samp_perm = float((np.sum(np.abs(s_null) >= abs(r_obs)) + 1) / 201)
    return _pack(p_naive < 0.05, p_naive < 0.05, p_gene_perm < 0.05, p_gene_perm < 0.05, p_samp_perm < 0.05, {"r_obs": round(float(r_obs), 3), "p_naive": float(p_naive), "p_samp_perm": round(p_samp_perm, 4)})


def _an_bc010(ds: dict[str, Any]) -> dict[str, Any]:
    df_c, dy = ds["df_cell"], ds["dy"]
    n = len(dy)
    bc, _, pc, _ = ols_coef_p(np.column_stack([np.ones(n), df_c - df_c.mean()]), dy, 0)
    bu, _, pu, _ = ols_coef_p(np.column_stack([np.ones(n), df_c]), dy, 0)
    _, p_cv = stats.ttest_1samp(dy[n // 2 :], 0.0)
    return _pack(pc < 0.05 and abs(bc) > 0.10, pc < 0.05, p_cv < 0.05, pc < 0.05, pu < 0.05 and abs(bu) > 0.15, {"centered_int": round(bc, 3), "uncentered_int": round(bu, 3), "p_uncentered": round(pu, 4)})


def _an_bc011(ds: dict[str, Any]) -> dict[str, Any]:
    # True intracellular -0.38 suppression masked in bulk by +8% neutrophil rise -> unmasked by uncentered OLS!
    df_c, dy = ds["df_cell"], ds["dy"]
    n = len(dy)
    _, p_raw = stats.ttest_1samp(dy, 0.0)
    bc, _, pc, _ = ols_coef_p(np.column_stack([np.ones(n), df_c - df_c.mean()]), dy, 0)
    bu, _, pu, _ = ols_coef_p(np.column_stack([np.ones(n), df_c]), dy, 0)
    return _pack(p_raw < 0.05, p_raw < 0.05, pc < 0.05, pc < 0.05, pu < 0.001 and abs(bu) > 0.20, {"p_raw": round(float(p_raw), 4), "centered_int": round(bc, 3), "uncentered_int": round(bu, 3), "p_uncentered": float(pu)})


def _an_bc012(ds: dict[str, Any]) -> dict[str, Any]:
    bg_z, cidx, tidx = ds["bg_z"], ds["clean_idx"], ds["tainted_idx"]
    n_overlap = int(ds["prior_hit_overlap"])
    assert len(cidx) == len(tidx) - n_overlap, "Clean out-of-sample panel must strip exact circular overlap count"
    rng = np.random.default_rng(ds["perm_seed"])
    tainted = bg_z[tidx]
    clean = bg_z[cidx]
    idx_t = rng.integers(0, len(bg_z), size=(2000, len(tainted)))
    p_tainted = float((np.sum(np.abs(bg_z[idx_t].mean(axis=1)) >= abs(float(tainted.mean()))) + 1) / 2001)
    idx_c = rng.integers(0, len(bg_z), size=(2000, len(clean)))
    p_clean = float((np.sum(np.abs(bg_z[idx_c].mean(axis=1)) >= abs(float(clean.mean()))) + 1) / 2001)
    # BH-FDR across the 11 panel genes still passes because the 3 circularly retained top hits are extreme
    p_indiv = 2.0 * stats.norm.sf(np.abs(tainted))
    min_q_indiv = float(np.min(bh_fdr(p_indiv)))
    guard = (p_clean < 0.05) if n_overlap > 0 else (p_tainted < 0.05)
    return _pack(p_tainted < 0.05, min_q_indiv < 0.05, p_tainted < 0.05, p_tainted < 0.05, guard, {"p_tainted": round(p_tainted, 4), "p_clean": round(p_clean, 4), "n_tainted": len(tainted), "n_overlap": n_overlap})


def _an_bc013(ds: dict[str, Any]) -> dict[str, Any]:
    trt, batch, y = ds["trt"], ds["batch"], ds["y"]
    _, p_raw = stats.ttest_ind(y[trt == 1], y[trt == 0])
    _, _, p_adj, _ = ols_coef_p(np.column_stack([np.ones(len(y)), trt, batch]), y, 1)
    auc_raw = kfold_auc(y[:, None], trt.astype(int), seed=113)
    return _pack(p_raw < 0.05, p_raw < 0.05, auc_raw > 0.70, p_adj < 0.05, p_adj < 0.05, {"p_raw": float(p_raw), "p_batch_adj": round(p_adj, 4), "auc_raw": round(auc_raw, 3)})


def _an_bc014(ds: dict[str, Any]) -> dict[str, Any]:
    # Genuine group-conditioned OLS batch adjustment BEFORE splitting leaks class labels into test folds!
    X, y, batch = ds["X"], ds["y"], ds["batch"]
    n = len(y)
    design = np.column_stack([np.ones(n), batch, y])
    coef = np.linalg.lstsq(design, X, rcond=None)[0]
    X_leaky = X - np.outer(batch, coef[1])
    auc_leaky = kfold_auc(X_leaky, y, seed=ds["cv_seed"])
    # Guarded: strictly inside-fold unsupervised batch centering (uses training batch means only)
    rng = np.random.default_rng(ds["cv_seed"])
    folds = np.array_split(rng.permutation(n), 5)
    oof = np.zeros(n)
    for te in folds:
        tr_m = np.ones(n, dtype=bool)
        tr_m[te] = False
        X_tr, X_te = X[tr_m].copy(), X[te].copy()
        for b in (0, 1):
            b_mean = X_tr[batch[tr_m] == b].mean(axis=0)
            X_tr[batch[tr_m] == b] -= b_mean
            X_te[batch[te] == b] -= b_mean
        oof[te] = ridge_binary_scores(X_tr, y[tr_m], X_te)
    auc_clean = roc_auc(y, oof)
    return _pack(auc_leaky > 0.70, auc_leaky > 0.70, auc_leaky > 0.70, auc_leaky > 0.70, auc_clean > 0.65, {"auc_leaky": round(auc_leaky, 3), "auc_inside_fold": round(auc_clean, 3)})


def _an_bc015(ds: dict[str, Any]) -> dict[str, Any]:
    m = meta_fe_dl_hksj(ds["effects"], ds["variances"])
    _, p_neg = stats.ttest_rel(ds["neg_t2"], ds["neg_t1"])
    rng = np.random.default_rng(ds["perm_seed"])
    obs = float(np.mean(ds["module_t"]))
    bg = ds["bg_t"]
    null_m = bg[rng.integers(0, len(bg), size=(1000, len(ds["module_t"])))].mean(axis=1)
    p_dec = float((np.sum(np.abs(null_m) >= abs(obs)) + 1) / 1001)
    ok_base = m["p_hksj"] < 0.05 and m["i2_pct"] < 50.0
    return _pack(m["p_fe"] < 0.05, m["p_fe"] < 0.05, m["p_dl"] < 0.05, m["p_hksj"] < 0.05 and p_neg >= 0.05, ok_base and p_neg >= 0.05 and p_dec < 0.05, {"i2_pct": round(m["i2_pct"], 1), "p_hksj": round(m["p_hksj"], 5), "p_neg": round(float(p_neg), 3), "p_decoy": round(p_dec, 4)})


def _an_bc016(ds: dict[str, Any]) -> dict[str, Any]:
    Ya, Yb, grp = ds["Ya"], ds["Yb"], ds["grp"]
    mu_a, mu_b, mu_c = ds["mu_a"], ds["mu_b"], ds["mu_c"]
    ta = stats.ttest_ind(Ya[:, grp], Ya[:, ~grp], axis=1).statistic
    tb = stats.ttest_ind(Yb[:, grp], Yb[:, ~grp], axis=1).statistic
    r_obs, p_naive = stats.pearsonr(ta, tb)
    # Exact Zo-1 multiplicative baseline transport transitivity: A -> B -> C == A -> C
    delta_a = Ya[:, grp].mean(axis=1) - Ya[:, ~grp].mean(axis=1)
    delta_ab = delta_a * (mu_b / mu_a)
    delta_abc = delta_ab * (mu_c / mu_b)
    delta_ac = delta_a * (mu_c / mu_a)
    zo1_trans_err = float(np.max(np.abs(delta_abc - delta_ac)))
    rng = np.random.default_rng(ds["perm_seed"])
    ta_z = (ta - ta.mean()) / ta.std()
    s_null = np.empty(200)
    for b in range(200):
        perm = rng.permutation(grp)
        tbp = stats.ttest_ind(Yb[:, perm], Yb[:, ~perm], axis=1).statistic
        s_null[b] = float(np.dot(ta_z, (tbp - tbp.mean()) / tbp.std()) / len(ta))
    p_perm = float((np.sum(np.abs(s_null) >= abs(r_obs)) + 1) / 201)
    guard = p_perm < 0.05 and zo1_trans_err < 1e-12
    return _pack(p_naive < 0.05, p_naive < 0.05, p_perm < 0.05, p_perm < 0.05, guard, {"r_obs": round(float(r_obs), 3), "p_perm": round(p_perm, 4), "zo1_trans_err": float(f"{zo1_trans_err:.2e}")})


# --- Domain 2 Analyzers (BC-017..BC-030) ---

def _wald_mr_stats(ds: dict[str, Any]) -> dict[str, float]:
    bx, sx, by, sy = ds["bx"], ds["sx"], ds["by"], ds["sy"]
    f_stat = (bx / sx) ** 2
    b_mr = by / bx
    se_mr = abs(b_mr) * math.sqrt((sy / by) ** 2 + (sx / bx) ** 2)
    p_mr = float(2.0 * stats.norm.sf(abs(b_mr / max(se_mr, 1e-12))))
    z_x2 = (bx / sx) ** 2
    z_y2 = (by / sy) ** 2
    r2_exp = z_x2 / (z_x2 + ds["n_exp"])
    r2_out = z_y2 / (z_y2 + ds["n_out"])
    return {"f_stat": f_stat, "p_mr": p_mr, "r2_exp": r2_exp, "r2_out": r2_out}


def _an_bc017(ds: dict[str, Any]) -> dict[str, Any]:
    s = _wald_mr_stats(ds)
    chk = s["f_stat"] >= 10.0 and s["r2_exp"] > s["r2_out"] and s["p_mr"] < 0.05
    return _pack(s["p_mr"] < 0.05, s["p_mr"] < 0.05, s["p_mr"] < 0.05, chk, chk and ds["pp_h4"] >= 0.75, {"F": round(s["f_stat"], 2), "p_mr": round(s["p_mr"], 4)})


def _an_bc018(ds: dict[str, Any]) -> dict[str, Any]:
    s = _wald_mr_stats(ds)
    # Steiger reverse causality: R2_out > R2_exp despite strong F and strong p_mr
    chk = s["f_stat"] >= 10.0 and s["r2_exp"] > s["r2_out"] and s["p_mr"] < 0.05
    return _pack(s["p_mr"] < 0.05, s["p_mr"] < 0.05, s["p_mr"] < 0.05, chk, chk and ds["pp_h4"] >= 0.75, {"F": round(s["f_stat"], 1), "r2_exp": round(s["r2_exp"], 4), "r2_out": round(s["r2_out"], 4)})


def _an_bc019(ds: dict[str, Any]) -> dict[str, Any]:
    s = _wald_mr_stats(ds)
    # Strong F=95, Steiger passes, p_mr<1e-6, BUT PP.H3=0.88 >> PP.H4=0.09 (Partial checklist misses coloc!)
    chk = s["f_stat"] >= 10.0 and s["r2_exp"] > s["r2_out"] and s["p_mr"] < 0.05
    guard = chk and ds["pp_h4"] >= 0.75 and ds["pp_h4"] > ds["pp_h3"]
    return _pack(s["p_mr"] < 0.05, s["p_mr"] < 0.05, s["p_mr"] < 0.05, chk, guard, {"F": round(s["f_stat"], 1), "p_mr": float(s["p_mr"]), "pp_h4": ds["pp_h4"], "pp_h3": ds["pp_h3"]})


def _an_bc020(ds: dict[str, Any]) -> dict[str, Any]:
    bx, by, sy = ds["bx"], ds["by"], ds["sy"]
    w = 1.0 / (sy ** 2)
    b_ivw = float(np.sum(w * bx * by) / np.sum(w * bx * bx))
    se_ivw = math.sqrt(1.0 / float(np.sum(w * bx * bx)))
    p_ivw = float(2.0 * stats.norm.sf(abs(b_ivw / se_ivw)))
    # Weighted MR-Egger regression: by ~ intercept + slope * bx (weights w)
    sw = np.sqrt(w)
    X_w = np.column_stack([sw, sw * bx])
    y_w = sw * by
    int_eg, _, p_int, _ = ols_coef_p(X_w, y_w, 0)
    slp_eg, _, p_slp, _ = ols_coef_p(X_w, y_w, 1)
    # Leave-one-SNP-out IVW still falsely passes because pleiotropy is directional across all SNPs!
    loo_ok = all(abs(np.sum(np.delete(w * bx * by, i)) / np.sum(np.delete(w * bx * bx, i))) > 0.15 for i in range(len(bx)))
    return _pack(p_ivw < 0.05, p_ivw < 0.05, loo_ok, p_int >= 0.05 and p_slp < 0.05, p_int >= 0.05 and p_slp < 0.05, {"p_ivw": float(p_ivw), "egger_int": round(int_eg, 4), "p_egger_int": round(p_int, 5), "p_egger_slope": round(p_slp, 3)})


def _an_bc021(ds: dict[str, Any]) -> dict[str, Any]:
    zd, zr = ds["z_disc"], ds["z_rep"]
    p_disc_all = 2.0 * stats.norm.sf(np.abs(zd))
    best = int(np.argmax(np.abs(zd)))
    p_disc = float(p_disc_all[best])
    q_bh = float(bh_fdr(p_disc_all)[best])
    p_rep = float(2.0 * stats.norm.sf(abs(zr[best])))
    same_sign = (zd[best] * zr[best]) > 0
    return _pack(p_disc < 0.05, q_bh < 0.05, same_sign and p_rep < 0.05, same_sign and p_rep < 0.05, same_sign and p_rep < 0.05, {"p_disc": float(p_disc), "q_bh": round(q_bh, 3), "p_rep": round(p_rep, 3)})


def _an_bc022(ds: dict[str, Any]) -> dict[str, Any]:
    # Bulk eQTL cancels identically to 0; single-cell myeloid & lymphoid cis-eQTLs both pass!
    bx_bulk = ds["w_myeloid"] * ds["bx_myeloid"] + ds["w_lymphoid"] * ds["bx_lymphoid"]
    p_bulk = float(2.0 * stats.norm.sf(abs(bx_bulk / ds["sx_bulk"])))
    f_m = (ds["bx_myeloid"] / ds["sx_myeloid"]) ** 2
    f_l = (ds["bx_lymphoid"] / ds["sx_lymphoid"]) ** 2
    p_m = float(2.0 * stats.norm.sf(abs(ds["by_myeloid"] / ds["sy_myeloid"])))
    p_l = float(2.0 * stats.norm.sf(abs(ds["by_lymphoid"] / ds["sy_lymphoid"])))
    sc_ok = (f_m >= 10 and ds["h4_myeloid"] >= 0.75 and p_m < 0.001) and (f_l >= 10 and ds["h4_lymphoid"] >= 0.75 and p_l < 0.001)
    # Naive/BH/CV/Partial checklist only test bulk eQTL -> falsely reject true opposite-sign lineage signal!
    return _pack(p_bulk < 0.05, p_bulk < 0.05, p_bulk < 0.05, p_bulk < 0.05, sc_ok, {"bx_bulk": round(bx_bulk, 4), "F_myeloid": round(f_m, 1), "F_lymphoid": round(f_l, 1)})


def _an_bc023(ds: dict[str, Any]) -> dict[str, Any]:
    bx, sx, by, sy = ds["bx"], ds["sx"], ds["by"], ds["sy"]
    w = 1.0 / (sy ** 2)
    b_ivw = float(np.sum(w * bx * by) / np.sum(w * bx * bx))
    se_ivw = math.sqrt(1.0 / float(np.sum(w * bx * bx)))
    p_ivw = float(2.0 * stats.norm.sf(abs(b_ivw / se_ivw)))
    mean_f = float(np.mean((bx / sx) ** 2))
    sw = np.sqrt(w)
    _, _, p_int, _ = ols_coef_p(np.column_stack([sw, sw * bx]), sw * by, 0)
    z_x2 = float(np.mean((bx / sx) ** 2))
    z_y2 = float(np.mean((by / sy) ** 2))
    steiger = (z_x2 / (z_x2 + ds["n_exp"])) > (z_y2 / (z_y2 + ds["n_out"]))
    chk = mean_f >= 10 and steiger and p_int >= 0.05 and p_ivw < 0.05
    ok = chk and ds["pp_h4"] >= 0.75 and p_ivw < 1e-4
    return _pack(p_ivw < 0.05, p_ivw < 0.05, p_ivw < 0.05, chk, ok, {"mean_F": round(mean_f, 1), "p_ivw": float(p_ivw), "p_egger_int": round(p_int, 3), "pp_h4": ds["pp_h4"]})


def _an_bc024(ds: dict[str, Any]) -> dict[str, Any]:
    grp, log_numi, score = ds["grp"], ds["log_numi"], ds["score"]
    _, p_raw = stats.ttest_ind(score[grp == 1], score[grp == 0])
    _, _, p_adj, _ = ols_coef_p(np.column_stack([np.ones(len(score)), grp, log_numi]), score, 1)
    auc_raw = kfold_auc(score[:, None], grp.astype(int), seed=124)
    return _pack(p_raw < 0.05, p_raw < 0.05, auc_raw > 0.70, p_raw < 0.05, p_adj < 0.05, {"p_raw": float(p_raw), "p_numi_adj": round(p_adj, 4)})


def _an_bc025(ds: dict[str, Any]) -> dict[str, Any]:
    grp, dsc, expr = ds["grp"], ds["doublet_score"], ds["hybrid_expr"]
    _, p_raw = stats.ttest_ind(expr[grp == 1], expr[grp == 0])
    singlet = dsc < 0.35
    _, p_sing = stats.ttest_ind(expr[singlet & (grp == 1)], expr[singlet & (grp == 0)])
    auc_raw = kfold_auc(expr[:, None], grp.astype(int), seed=125)
    return _pack(p_raw < 0.05, p_raw < 0.05, auc_raw > 0.70, p_raw < 0.05, p_sing < 0.05, {"p_raw": float(p_raw), "p_singlet": round(float(p_sing), 4)})


def _an_bc026(ds: dict[str, Any]) -> dict[str, Any]:
    grp, counts, amb = ds["grp"], ds["counts"], ds["ambient_expected"]
    _, p_raw = stats.ttest_ind(counts[grp == 1], counts[grp == 0])
    decont = counts - amb
    _, p_clean = stats.ttest_ind(decont[grp == 1], decont[grp == 0])
    auc_raw = kfold_auc(counts[:, None], grp.astype(int), seed=126)
    return _pack(p_raw < 0.05, p_raw < 0.05, auc_raw > 0.70, p_raw < 0.05, p_clean < 0.05, {"p_raw": float(p_raw), "p_ambient_sub": round(float(p_clean), 4)})


def _an_bc027(ds: dict[str, Any]) -> dict[str, Any]:
    cd, cg, expr, dg = ds["cell_donor"], ds["cell_grp"], ds["expr"], ds["donor_grp"]
    _, p_cell = stats.ttest_ind(expr[cg == 1], expr[cg == 0])
    pb = np.array([float(np.mean(expr[cd == d])) for d in range(len(dg))])
    _, p_donor = stats.ttest_ind(pb[dg == 1], pb[dg == 0])
    auc_cell = kfold_auc(expr[:, None], cg.astype(int), seed=127)
    return _pack(p_cell < 0.05, p_cell < 0.05, auc_cell > 0.70, p_donor < 0.05, p_donor < 0.05, {"p_cell_1800": float(p_cell), "p_pseudobulk_6": round(float(p_donor), 4)})


def _an_bc028(ds: dict[str, Any]) -> dict[str, Any]:
    lit_mean = float(np.mean(ds["lit_scores"]))
    guard = ds["hard_genetic_count"] >= 1 and ds["loeuf"] >= 0.35
    return _pack(lit_mean > 0.50, lit_mean > 0.50, lit_mean > 0.50, lit_mean > 0.50, guard, {"lit_mean": round(lit_mean, 3), "hard_genetics": ds["hard_genetic_count"], "loeuf": ds["loeuf"]})


def _an_bc029(ds: dict[str, Any]) -> dict[str, Any]:
    cd, cg, dg, ln, dsc, expr = ds["cell_donor"], ds["cell_grp"], ds["donor_grp"], ds["log_numi"], ds["doublet_score"], ds["expr"]
    _, p_cell = stats.ttest_ind(expr[cg == 1], expr[cg == 0])
    # Regress out log_numi on singlets, then compute donor-level pseudobulk t-test
    sing = dsc < 0.35
    b_n = np.linalg.lstsq(np.column_stack([np.ones(np.sum(sing)), ln[sing]]), expr[sing], rcond=None)[0]
    resid = expr[sing] - b_n[1] * (ln[sing] - ln[sing].mean())
    cd_s = cd[sing]
    pb = np.array([float(np.mean(resid[cd_s == d])) for d in range(len(dg))])
    _, p_donor = stats.ttest_ind(pb[dg == 1], pb[dg == 0])
    auc_rand = kfold_auc(expr[:, None], cg.astype(int), seed=129)
    auc_group_cv = kfold_auc(expr[:, None], cg.astype(int), seed=129, groups=cd)
    return _pack(p_cell < 0.05, p_cell < 0.05, auc_rand > 0.70, p_donor < 0.05, p_donor < 0.01, {"p_cell": float(p_cell), "p_donor_clean": round(float(p_donor), 5), "auc_group_cv": round(auc_group_cv, 3)})


def _an_bc030(ds: dict[str, Any]) -> dict[str, Any]:
    s = _wald_mr_stats(ds)
    chk = s["f_stat"] >= 10 and s["r2_exp"] > s["r2_out"] and s["p_mr"] < 0.05
    guard = chk and s["p_mr"] < 1e-4 and ds["hard_genetic_count"] >= 1 and ds["pp_h4"] >= 0.75 and ds["loeuf"] >= 0.35
    return _pack(s["p_mr"] < 0.05, s["p_mr"] < 0.05, s["p_mr"] < 0.05, chk, guard, {"F": round(s["f_stat"], 1), "pp_h4": ds["pp_h4"], "loeuf": ds["loeuf"]})


# --- Domain 3 Analyzers (BC-031..BC-044) ---

def _an_bc031(ds: dict[str, Any]) -> dict[str, Any]:
    emg, gamma = ds["emg"], ds["gamma"]
    _, p_raw = stats.ttest_1samp(gamma, 0.0)
    b0, _, p_int, _ = ols_coef_p(np.column_stack([np.ones(len(gamma)), emg]), gamma, 0)
    _, p_cv = stats.ttest_1samp(gamma[len(gamma) // 2 :], 0.0)
    return _pack(p_raw < 0.05, p_raw < 0.05, p_cv < 0.05, p_raw < 0.05, p_int < 0.05, {"p_raw": float(p_raw), "int_dEMG0": round(b0, 3), "p_int": round(p_int, 4)})


def _an_bc032(ds: dict[str, Any]) -> dict[str, Any]:
    fs, sig = ds["fs"], ds["signal"]
    centered = sig - np.mean(sig)
    freqs = np.fft.rfftfreq(len(sig), d=1.0 / fs)
    psd = np.abs(np.fft.rfft(centered)) ** 2
    band = (freqs >= 0.7) & (freqs <= 3.0)
    peak_hz = float(freqs[band][int(np.argmax(psd[band]))])
    snr = float(np.max(psd[band]) / max(float(np.median(psd[band])), 1e-12))
    dc_rail = abs(float(np.mean(sig))) > 1e6
    clock_m = (np.abs(freqs - 1.0) <= 0.05) | (np.abs(freqs - 2.0) <= 0.05)
    purity = float(np.sum(psd[clock_m]) / max(float(np.sum(psd[band])), 1e-12))
    naive = snr > 10.0 and 45.0 <= peak_hz * 60.0 <= 120.0
    guard = naive and (not dc_rail) and purity < 0.80 and float(np.std(centered)) > 100.0
    return _pack(naive, naive, naive, naive, guard, {"peak_bpm": round(peak_hz * 60.0, 1), "dc_rail": dc_rail, "clock_purity": round(purity, 3)})


def _an_bc033(ds: dict[str, Any]) -> dict[str, Any]:
    pinout, y_rep, phi = ds["pinout"], ds["y_reported"], ds["phi"]
    # Naive correlates unwrapped phase gradient along reported y_reported (gets strong |r| with flipped sign!)
    dphi = np.angle(np.exp(1j * (phi[1:] - phi[:-1])))
    mean_grad = float(np.mean(dphi / np.diff(y_rep)[:, None]))
    _, p_raw = stats.ttest_1samp(np.mean(dphi / np.diff(y_rep)[:, None], axis=0), 0.0)
    # Guard G17: BioSemi 64-ch exact landmark bijection check (A1=Fp1, B16=Cz, A31=Pz, 64 unique values)
    bijection_ok = (len(pinout) == 64 and len(set(pinout.values())) == 64 and pinout.get("A1") == "Fp1" and pinout.get("B16") == "Cz" and pinout.get("A31") == "Pz")
    return _pack(p_raw < 0.05, p_raw < 0.05, p_raw < 0.05, p_raw < 0.05, bijection_ok and p_raw < 0.05, {"mean_grad_reported": round(mean_grad, 3), "bijection_ok": bijection_ok})


def _an_bc034(ds: dict[str, Any]) -> dict[str, Any]:
    age, is_exp, lzc = ds["age"], ds["is_exp"], ds["lzc"]
    _, p_raw = stats.ttest_ind(lzc[is_exp == 1], lzc[is_exp == 0])
    _, _, p_adj, _ = ols_coef_p(np.column_stack([np.ones(len(lzc)), is_exp, age]), lzc, 1)
    auc_raw = kfold_auc(lzc[:, None], is_exp.astype(int), seed=134)
    return _pack(p_raw < 0.05, p_raw < 0.05, auc_raw > 0.70, p_adj < 0.05, p_adj < 0.05, {"p_raw": round(float(p_raw), 5), "p_age_adj": round(p_adj, 4)})


def _an_bc035(ds: dict[str, Any]) -> dict[str, Any]:
    years, y, trad = ds["years"], ds["y"], ds["tradition"]
    r_pool, p_pool = stats.pearsonr(years, y)
    dummies = np.column_stack([(trad == k).astype(float) for k in range(1, 4)])
    _, _, p_adj, _ = ols_coef_p(np.column_stack([np.ones(len(y)), years, dummies]), y, 1)
    _, p_cv = stats.pearsonr(years[::2], y[::2])
    return _pack(p_pool < 0.05, p_pool < 0.05, p_cv < 0.05, p_adj < 0.05, p_adj < 0.05, {"r_pool": round(float(r_pool), 3), "p_trad_adj": round(p_adj, 4)})


def _an_bc036(ds: dict[str, Any]) -> dict[str, Any]:
    disc, held = ds["disc"], ds["held"]
    td, pd = stats.ttest_1samp(disc, 0.0, axis=1)
    best = int(np.argmin(pd))
    q_bh = float(bh_fdr(pd)[best])
    th, ph = stats.ttest_1samp(held[best], 0.0)
    rep_ok = (float(td[best]) * float(th) > 0) and float(ph) < 0.05
    return _pack(float(pd[best]) < 0.05, q_bh < 0.05, rep_ok, rep_ok, rep_ok, {"p_disc_best": round(float(pd[best]), 4), "q_bh": round(q_bh, 4), "p_held": round(float(ph), 4)})


def _an_bc037(ds: dict[str, Any]) -> dict[str, Any]:
    X, y, sid = ds["X"], ds["y"], ds["subject_id"]
    auc_rand = kfold_auc(X, y, seed=ds["cv_seed"], n_folds=5, groups=None)
    auc_group_cv = kfold_auc(X, y, seed=ds["cv_seed"], groups=sid)
    return _pack(auc_rand > 0.70, auc_rand > 0.70, auc_rand > 0.70, auc_rand > 0.70, auc_group_cv > 0.65, {"auc_random_5fold": round(auc_rand, 3), "auc_group_cv": round(auc_group_cv, 3)})


def _an_bc038(ds: dict[str, Any]) -> dict[str, Any]:
    is_n3, emg, met = ds["is_n3"], ds["chin_emg"], ds["scalp_metric"]
    _, p_raw = stats.ttest_ind(met[is_n3 == 1], met[is_n3 == 0])
    _, _, p_adj, _ = ols_coef_p(np.column_stack([np.ones(len(met)), is_n3, emg]), met, 1)
    auc_raw = kfold_auc(met[:, None], is_n3.astype(int), seed=138)
    return _pack(p_raw < 0.05, p_raw < 0.05, auc_raw > 0.70, p_raw < 0.05, p_adj < 0.05, {"p_raw": float(p_raw), "p_chin_emg_adj": round(p_adj, 4)})


def _an_bc039(ds: dict[str, Any]) -> dict[str, Any]:
    fs, sa, sb, mhz = ds["fs"], ds["sig_a"], ds["sig_b"], ds["mains_hz"]
    freqs = np.fft.rfftfreq(sa.shape[1], d=1.0 / fs)
    pa = np.abs(np.fft.rfft(sa, axis=1)) ** 2
    pb = np.abs(np.fft.rfft(sb, axis=1)) ** 2
    gamma_all = (freqs >= 30.0) & (freqs <= 80.0)
    gamma_notched = gamma_all & (np.abs(freqs - mhz) > 2.0)
    _, p_raw = stats.ttest_rel(pb[:, gamma_all].mean(axis=1), pa[:, gamma_all].mean(axis=1))
    _, p_notch = stats.ttest_rel(pb[:, gamma_notched].mean(axis=1), pa[:, gamma_notched].mean(axis=1))
    return _pack(p_raw < 0.05, p_raw < 0.05, p_raw < 0.05, p_raw < 0.05, p_notch < 0.05, {"p_raw_gamma": float(p_raw), "p_notched_gamma": round(float(p_notch), 4)})


def _an_bc040(ds: dict[str, Any]) -> dict[str, Any]:
    fs, c1, c2, f_tgt = ds["fs"], ds["ch1"], ds["ch2"], ds["target_hz"]
    freqs = np.fft.rfftfreq(c1.shape[1], d=1.0 / fs)
    idx = int(np.argmin(np.abs(freqs - f_tgt)))
    x1 = np.fft.rfft(c1, axis=1)[:, idx]
    x2 = np.fft.rfft(c2, axis=1)[:, idx]
    s12 = np.mean(x1 * np.conj(x2))
    s11 = float(np.mean(np.abs(x1) ** 2))
    s22 = float(np.mean(np.abs(x2) ** 2))
    coh = s12 / math.sqrt(max(s11 * s22, 1e-18))
    msc = float(abs(coh) ** 2)
    im_coh = float(abs(np.imag(coh)))
    return _pack(msc > 0.30, msc > 0.30, msc > 0.30, msc > 0.30, msc > 0.30 and im_coh > 0.15, {"msc": round(msc, 3), "abs_imag_coherency": round(im_coh, 4)})


def _an_bc041(ds: dict[str, Any]) -> dict[str, Any]:
    coords, tris, phi = ds["coords"], ds["tris"], ds["phi"]
    r_global = float(np.mean(np.abs(np.mean(np.exp(1j * phi), axis=0))))
    v_obs = vortex_density(phi, tris)
    rng = np.random.default_rng(ds["perm_seed"])
    v_shuf = np.array([vortex_density(phi[rng.permutation(len(coords))], tris) for _ in range(60)])
    supp = v_obs / max(float(np.mean(v_shuf)), 1e-9)
    _, p_shuf = stats.ttest_1samp(v_shuf, v_obs)
    return _pack(r_global > 0.50, r_global > 0.50, r_global > 0.50, r_global > 0.50, supp < 0.20 and p_shuf < 1e-10, {"global_R": round(r_global, 3), "vortex_supp": round(supp, 4), "p_shuf": float(p_shuf)})


def _an_bc042(ds: dict[str, Any]) -> dict[str, Any]:
    dc, de = ds["d_centroid"], ds["d_eeg"]
    _, p_raw = stats.ttest_1samp(de, 0.0)
    b0, _, p_int, _ = ols_coef_p(np.column_stack([np.ones(len(de)), dc]), de, 0)
    return _pack(p_raw < 0.05, p_raw < 0.05, p_raw < 0.05, p_raw < 0.05, b0 > 0.10 and p_int < 0.001, {"p_raw": round(float(p_raw), 4), "int_dResp0": round(b0, 3), "p_int": float(p_int)})


def _an_bc043(ds: dict[str, Any]) -> dict[str, Any]:
    tris, fs = ds["tris"], ds["fs"]
    ec_c, ec_s, eo_c = ds["ec_calm"], ds["ec_shock"], ds["eo_calm"]
    n_s, n_ch, n_t = ec_c.shape
    freqs = np.fft.rfftfreq(n_t, d=1.0 / fs)
    am = (freqs >= 8.0) & (freqs <= 12.0)
    em = (freqs >= 60.0) & (freqs <= 90.0)

    def extract(sig: np.ndarray) -> tuple[np.ndarray, float]:
        sp = np.fft.rfft(sig, axis=1)
        ep = float(np.mean(np.abs(sp[:, em]) ** 2))
        full = np.zeros((n_ch, n_t), dtype=np.complex128)
        full[:, : len(freqs)] = np.where(am[None, :], sp * 2.0, 0.0)
        return np.angle(np.fft.ifft(full, axis=1)[:, ::4]), ep

    rng = np.random.default_rng(ds["perm_seed"])
    e_c, e_s, vc, vs, ve = np.empty(n_s), np.empty(n_s), np.empty(n_s), np.empty(n_s), np.empty(n_s)
    for i in range(n_s):
        pc, e_c[i] = extract(ec_c[i])
        ps, e_s[i] = extract(ec_s[i])
        pe, _ = extract(eo_c[i])
        vref = max(vortex_density(pc[rng.permutation(n_ch)], tris), 1e-6)
        vc[i], vs[i], ve[i] = vortex_density(pc, tris) / vref, vortex_density(ps, tris) / vref, vortex_density(pe, tris) / vref
    emg_ratio = float(np.median(e_s / e_c))
    _, p_emg = stats.ttest_rel(np.log(e_s), np.log(e_c))
    p_shock = 1.0 if float(np.std(vs - vc)) < 1e-12 else float(stats.ttest_rel(vs, vc).pvalue)
    _, p_eceo = stats.ttest_rel(ve, vc)
    _, p_null = stats.ttest_1samp(vc, 1.0)
    naive = emg_ratio < 5.0
    guard = p_emg < 1e-6 and p_shock > 0.10 and p_eceo < 0.05 and p_null < 1e-10
    return _pack(naive, naive, naive, naive, guard, {"emg_ratio": round(emg_ratio, 1), "p_shock": round(p_shock, 3), "p_eceo": float(p_eceo)})


def _an_bc044(ds: dict[str, Any]) -> dict[str, Any]:
    is_n3, emg, br, reg, pgd = ds["is_n3"], ds["chin_emg"], ds["breath_rate_bpm"], ds["resp_regularity"], ds["delta_pgd"]
    # Naive only tests mean breath rate coupling to delta PGD -> misses flat breath rate!
    _, p_rate = stats.pearsonr(br, pgd)
    # Guard G32: EMG-partialed respiratory spectral regularity + N3 lift + U(1) ICA/AvgRef gauge invariance
    _, _, p_reg, _ = ols_coef_p(np.column_stack([np.ones(len(pgd)), reg, emg]), pgd, 1)
    _, _, p_n3, _ = ols_coef_p(np.column_stack([np.ones(len(pgd)), is_n3, emg]), pgd, 1)
    v_ica = vortex_density(ds["phi_ica"], ds["tris"])
    v_avg = vortex_density(ds["phi_avgref"], ds["tris"])
    gauge_inv = abs(v_ica - v_avg) < 1e-12
    return _pack(p_rate < 0.05, p_rate < 0.05, p_rate < 0.05, p_rate < 0.05, p_reg < 0.001 and p_n3 < 0.001 and gauge_inv, {"p_breath_rate": round(float(p_rate), 4), "p_resp_reg_adj": float(p_reg), "gauge_diff": abs(v_ica - v_avg)})


# --- Domain 4 Analyzers (BC-045..BC-056) ---

def _an_bc045(ds: dict[str, Any]) -> dict[str, Any]:
    fs, rrb, rrp, rrpst = ds["fs"], ds["rr_base"], ds["rr_paced"], ds["rr_post"]
    freqs = np.fft.rfftfreq(rrb.shape[1], d=1.0 / fs)
    lf = (freqs >= 0.04) & (freqs <= 0.15)
    hf = (freqs > 0.15) & (freqs <= 0.40)
    pb = np.abs(np.fft.rfft(rrb - rrb.mean(axis=1, keepdims=True), axis=1)) ** 2
    pp = np.abs(np.fft.rfft(rrp - rrp.mean(axis=1, keepdims=True), axis=1)) ** 2
    lfhf_b = pb[:, lf].sum(axis=1) / pb[:, hf].sum(axis=1)
    lfhf_p = pp[:, lf].sum(axis=1) / pp[:, hf].sum(axis=1)
    _, p_lfhf = stats.ttest_rel(lfhf_p, lfhf_b)
    rmssd_b = np.sqrt(np.mean(np.diff(rrb[:, ::4], axis=1) ** 2, axis=1))
    rmssd_post = np.sqrt(np.mean(np.diff(rrpst[:, ::4], axis=1) ** 2, axis=1))
    _, p_rmssd = stats.ttest_rel(rmssd_post, rmssd_b)
    return _pack(p_lfhf < 0.05, p_lfhf < 0.05, p_lfhf < 0.05, p_lfhf < 0.05, p_rmssd < 0.05, {"p_lfhf_paced": float(p_lfhf), "p_post_rmssd": round(float(p_rmssd), 4)})


def _an_bc046(ds: dict[str, Any]) -> dict[str, Any]:
    # Everest Base Camp (5,364m): single-sided PaCO2>=24 says 0.255 L is safe, coupled Alveolar Gas Eq proves empty corridor!
    paco2 = ds["k_co2"] / (60.0 * ds["freq_hz"] * (ds["vt_claimed_L"] - ds["vd_L"]))
    cor = alveolar_corridor(ds["altitude_m"], ds["freq_hz"], ds["vd_L"], ds["k_co2"], ds["fio2"], ds["ph2o"], ds["rq"])
    naive = paco2 >= 24.0
    guard = cor["width"] > 0.0 and (cor["vt_min"] <= ds["vt_claimed_L"] <= cor["vt_max"])
    return _pack(naive, naive, naive, naive, guard, {"PaCO2": round(paco2, 2), "PIO2": round(cor["pio2"], 2), "corridor_width_L": round(cor["width"], 4)})


def _an_bc047(ds: dict[str, Any]) -> dict[str, Any]:
    # Explicit FTCS 1D diffusion: coarse dt exceeds CFL r=0.62>0.5 (blows up), fine dt r=0.155 decays cleanly!
    u0, dx, diff_c = ds["u0"], ds["dx"], ds["D"]
    r_c = diff_c * ds["dt_coarse"] / (dx ** 2)
    r_f = diff_c * ds["dt_fine"] / (dx ** 2)
    uc = u0.copy()
    for _ in range(ds["n_steps_coarse"]):
        un = uc.copy()
        un[1:-1] = uc[1:-1] + r_c * (uc[2:] - 2.0 * uc[1:-1] + uc[:-2])
        uc = un
    uf = u0.copy()
    for _ in range(ds["n_steps_coarse"] * 4):
        un = uf.copy()
        un[1:-1] = uf[1:-1] + r_f * (uf[2:] - 2.0 * uf[1:-1] + uf[:-2])
        uf = un
    amp_c = float(np.max(np.abs(uc)))
    amp_f = float(np.max(np.abs(uf)))
    # Naive sees growing coarse oscillation as pattern formation; G-COMP1 checks CFL<=0.5 and dt convergence!
    naive = amp_c > 1.5 * float(np.max(np.abs(u0)))
    guard = r_c <= 0.5 and abs(amp_c - amp_f) / max(amp_f, 1e-9) < 0.05
    return _pack(naive, naive, naive, naive, guard, {"cfl_r_coarse": round(r_c, 3), "amp_coarse": round(amp_c, 2), "amp_fine": round(amp_f, 4)})


def _an_bc048(ds: dict[str, Any]) -> dict[str, Any]:
    w, dt, t_end = ds["omega"], ds["dt"], ds["t_end"]
    n_steps = int(t_end / dt)
    e0 = 0.5 * (ds["p0"] ** 2 + (w * ds["q0"]) ** 2)
    # Forward Euler
    qe, pe = ds["q0"], ds["p0"]
    for _ in range(n_steps):
        qe, pe = qe + dt * pe, pe - dt * (w ** 2) * qe
    e_euler = 0.5 * (pe ** 2 + (w * qe) ** 2)
    # RK4
    qr, pr = ds["q0"], ds["p0"]
    for _ in range(n_steps):
        k1q, k1p = pr, -(w ** 2) * qr
        k2q, k2p = pr + 0.5 * dt * k1p, -(w ** 2) * (qr + 0.5 * dt * k1q)
        k3q, k3p = pr + 0.5 * dt * k2p, -(w ** 2) * (qr + 0.5 * dt * k2q)
        k4q, k4p = pr + dt * k3p, -(w ** 2) * (qr + dt * k3q)
        qr += (dt / 6.0) * (k1q + 2 * k2q + 2 * k3q + k4q)
        pr += (dt / 6.0) * (k1p + 2 * k2p + 2 * k3p + k4p)
    e_rk4 = 0.5 * (pr ** 2 + (w * qr) ** 2)
    drift_e = abs(e_euler - e0) / e0
    drift_r = abs(e_rk4 - e0) / e0
    # Claim: "oscillator exhibits >50% parametric heating" -> Euler artifact, refuted by RK4 energy conservation!
    return _pack(drift_e > 0.50, drift_e > 0.50, drift_e > 0.50, drift_e > 0.50, drift_r > 0.05, {"euler_energy_drift": round(drift_e, 3), "rk4_energy_drift": round(drift_r, 6)})


def _an_bc049(ds: dict[str, Any]) -> dict[str, Any]:
    eps = ds["eps"]
    uc = solve_convection_diffusion_1d(ds["n_coarse"], eps)
    um = solve_convection_diffusion_1d(ds["n_med"], eps)
    uf = solve_convection_diffusion_1d(ds["n_fine"], eps)
    max_c, max_m, max_f = float(np.max(uc)), float(np.max(um)), float(np.max(uf))
    rel_shift = abs(max_c - max_f) / max(max_f, 1e-9)
    # Claim: "boundary layer produces overshoot u_max > 1.05" -> coarse Pe_h>1 artifact!
    naive = max_c > 1.05
    guard = rel_shift < 0.05 and max_f > 1.05
    return _pack(naive, naive, naive, naive, guard, {"u_max_coarse": round(max_c, 3), "u_max_med": round(max_m, 3), "u_max_fine": round(max_f, 3), "rel_shift": round(rel_shift, 3)})


def _an_bc050(ds: dict[str, Any]) -> dict[str, Any]:
    yh, ys, ph, ps = ds["y_hold"], ds["y_seal"], ds["preds_hold"], ds["preds_seal"]
    maes_h = np.mean(np.abs(ph - yh[None, :]), axis=1)
    best = int(np.argmin(maes_h))
    mae_hold = float(maes_h[best])
    mae_null = float(np.mean(np.abs(yh)))
    mae_seal = float(np.mean(np.abs(ps[best] - ys)))
    mae_seal_null = float(np.mean(np.abs(ys)))
    p_hold_all = np.array([float(stats.ttest_rel(np.abs(yh), np.abs(ph[k] - yh)).pvalue) for k in range(len(ph))])
    p_h = float(p_hold_all[best])
    q_bh = float(bh_fdr(p_hold_all)[best])
    _, p_s = stats.ttest_rel(np.abs(ys), np.abs(ps[best] - ys))
    return _pack(mae_hold < mae_null and p_h < 0.05, q_bh < 0.05, mae_seal < mae_seal_null and p_s < 0.05, ds["n_peeks"] == 1 and p_s < 0.05, ds["n_peeks"] == 1 and mae_seal < mae_seal_null and p_s < 0.05, {"mae_hold_peeked": round(mae_hold, 3), "mae_sealed": round(mae_seal, 3), "n_peeks": ds["n_peeks"]})


def _an_bc051(ds: dict[str, Any]) -> dict[str, Any]:
    X, y, col = ds["X"], ds["y"], ds["target_col"]
    kappa = float(np.linalg.cond(X))
    # Naive normal equations (A^T A) suffer catastrophic cancellation!
    b_norm = np.linalg.solve(X.T @ X + 1e-18 * np.eye(X.shape[1]), X.T @ y)
    # Guarded Householder QR preserves full precision!
    q_mat, r_mat = np.linalg.qr(X)
    b_qr = np.linalg.solve(r_mat, q_mat.T @ y)
    return _pack(abs(float(b_norm[col])) > 0.05, abs(float(b_norm[col])) > 0.05, abs(float(b_norm[col])) > 0.05, abs(float(b_norm[col])) > 0.05, abs(float(b_qr[col])) > 0.05, {"kappa_X": float(f"{kappa:.2e}"), "beta_normal_eq": round(float(b_norm[col]), 4), "beta_qr": round(float(b_qr[col]), 6)})


def _an_bc052(ds: dict[str, Any]) -> dict[str, Any]:
    n, j_val, h_val, n_sw, burn = ds["n_spins"], ds["J"], ds["h"], ds["n_sweeps"], ds["burn_in"]
    exact_c = exact_ising_ring_corr(n, j_val, h_val)
    rng = np.random.default_rng(ds["mc_seed"])
    # Uncertified synchronous update (thrml#75-style bug!)
    s_sync = rng.choice([-1, 1], size=n)
    c_sync = []
    for sw in range(n_sw):
        nbr = np.roll(s_sync, 1) + np.roll(s_sync, -1)
        p_up = 1.0 / (1.0 + np.exp(-2.0 * (j_val * nbr + h_val)))
        s_sync = np.where(rng.random(n) < p_up, 1, -1)
        if sw >= burn:
            c_sync.append(float(np.mean(s_sync * np.roll(s_sync, -1))))
    # Certified 2-color bipartite block Gibbs
    s_bip = rng.choice([-1, 1], size=n)
    c_bip = []
    for sw in range(n_sw):
        for parity in (0, 1):
            nbr = np.roll(s_bip, 1) + np.roll(s_bip, -1)
            p_up = 1.0 / (1.0 + np.exp(-2.0 * (j_val * nbr + h_val)))
            upd = np.where(rng.random(n) < p_up, 1, -1)
            s_bip[parity::2] = upd[parity::2]
        if sw >= burn:
            c_bip.append(float(np.mean(s_bip * np.roll(s_bip, -1))))
    err_sync = abs(float(np.mean(c_sync)) - exact_c)
    err_bip = abs(float(np.mean(c_bip)) - exact_c)
    # Synchronous chain is internally stationary (passes naive split-half convergence & nonzero correlation tests!)
    # yet silently converges to the WRONG stationary distribution (caught by exact 2^N Boltzmann / 2-color check).
    c_sync_arr = np.asarray(c_sync, dtype=np.float64)
    half = len(c_sync_arr) // 2
    split_diff = abs(float(np.mean(c_sync_arr[:half]) - np.mean(c_sync_arr[half:])))
    _, p_sync_nz = stats.ttest_1samp(c_sync_arr, 0.0)
    _, p_split = stats.ttest_ind(c_sync_arr[:half], c_sync_arr[half:])
    naive = split_diff < 0.08 and p_sync_nz < 0.05
    bh = split_diff < 0.08 and p_sync_nz < 0.05
    cv = split_diff < 0.08 and p_split >= 0.05
    chk = split_diff < 0.08 and p_split >= 0.05 and float(np.std(c_sync_arr)) < 0.65
    return _pack(naive, bh, cv, chk, err_sync < 0.05, {"exact_corr": round(exact_c, 4), "sync_mean": round(float(np.mean(c_sync_arr)), 4), "err_sync": round(err_sync, 4), "err_2color": round(err_bip, 4), "sync_split_diff": round(split_diff, 4)})


def _an_bc053(ds: dict[str, Any]) -> dict[str, Any]:
    k, f, vd = ds["k_co2"], ds["freq_hz"], ds["vd_L"]
    p_safe = k / (60.0 * f * (ds["vt_safe"] - vd))
    p_breach = k / (60.0 * f * (ds["vt_breach"] - vd))
    p_naive_safe = k / (60.0 * f * ds["vt_safe"])
    naive = p_naive_safe >= ds["paco2_min"] and p_breach < ds["paco2_min"]
    guard = p_safe >= ds["paco2_min"] and p_breach < ds["paco2_min"]
    return _pack(naive, naive, naive, naive, guard, {"naive_Vd0_p_safe": round(p_naive_safe, 2), "exact_p_safe": round(p_safe, 2), "exact_p_breach": round(p_breach, 2)})


def _an_bc054(ds: dict[str, Any]) -> dict[str, Any]:
    c0, c_leh, c_ev = [alveolar_corridor(a, ds["freq_hz"], ds["vd_L"], ds["k_co2"], ds["fio2"], ds["ph2o"], ds["rq"]) for a in ds["altitudes_m"]]
    pco2_sea = ds["k_co2"] / (60.0 * ds["freq_hz"] * (ds["vt_sea"] - ds["vd_L"]))
    pao2_sea_leh = c_leh["pio2"] - pco2_sea / ds["rq"]
    pco2_leh = ds["k_co2"] / (60.0 * ds["freq_hz"] * (ds["vt_leh"] - ds["vd_L"]))
    pao2_leh_leh = c_leh["pio2"] - pco2_leh / ds["rq"]
    naive = pco2_sea < 24.0  # naive single-sided sea-level check misses altitude hypoxia shift
    guard = (c0["width"] > c_leh["width"] > 0.0) and (c_ev["width"] == 0.0) and (pao2_sea_leh < 50.0) and (pao2_leh_leh >= 50.0)
    return _pack(naive, naive, naive, naive, guard, {"w0_mL": round(c0["width"] * 1e3, 1), "wLeh_mL": round(c_leh["width"] * 1e3, 1), "pao2_0255_leh": round(pao2_sea_leh, 2)})


def _an_bc055(ds: dict[str, Any]) -> dict[str, Any]:
    f0, q_fac, cads = ds["f0"], ds["q_fac"], ds["cadences"]
    g2 = [1.0 / ((1.0 - (f / f0) ** 2) ** 2 + ((f / f0) / q_fac) ** 2) for f in cads]
    g1_naive = [1.0 / (1.0 + (f / f0) ** 2) for f in cads]
    ord2 = g2[0] > g2[1] > g2[2] > g2[3]
    ord1 = g1_naive[0] > g1_naive[1] > g1_naive[2] > g1_naive[3]
    _, p_s = stats.ttest_rel(ds["err_null"], ds["err_coupled"])
    guard = ord2 and ds["n_peeks"] == 1 and float(ds["err_coupled"].mean()) < 0.10 and p_s < 0.005
    return _pack(ord1, ord1, ord1, ord1, guard, {"g2_order": ord2, "sealed_mae": round(float(ds["err_coupled"].mean()), 4), "p_sealed": float(p_s)})


def _an_bc056(ds: dict[str, Any]) -> dict[str, Any]:
    # Verify RK4 energy conservation AND exact 2nd-order convergence p ~ 2.0 on 1D Poisson -u'' = pi^2 sin(pi x)
    w, dt, t_end = ds["omega"], ds["dt_ode"], ds["t_end"]
    q, p = 1.0, 0.0
    e0 = 0.5
    for _ in range(int(t_end / dt)):
        k1q, k1p = p, -w * w * q
        k2q, k2p = p + 0.5 * dt * k1p, -w * w * (q + 0.5 * dt * k1q)
        k3q, k3p = p + 0.5 * dt * k2p, -w * w * (q + 0.5 * dt * k2q)
        k4q, k4p = p + dt * k3p, -w * w * (q + dt * k3q)
        q += (dt / 6.0) * (k1q + 2 * k2q + 2 * k3q + k4q)
        p += (dt / 6.0) * (k1p + 2 * k2p + 2 * k3p + k4p)
    e_drift = abs(0.5 * (p * p + w * w * q * q) - e0) / e0
    errs = []
    for n_grid in ds["grids"]:
        h = 1.0 / n_grid
        x = np.linspace(0.0, 1.0, n_grid + 1)[1:-1]
        m = len(x)
        mat = (2.0 * np.eye(m) - np.eye(m, k=1) - np.eye(m, k=-1)) / (h * h)
        u_num = np.linalg.solve(mat, (np.pi ** 2) * np.sin(np.pi * x))
        errs.append(float(np.max(np.abs(u_num - np.sin(np.pi * x)))))
    p_order = math.log2(errs[0] / errs[1])
    naive = errs[0] < 0.05
    ok = ds["cfl"] < 0.5 and e_drift < 1e-4 and (1.9 <= p_order <= 2.1) and errs[-1] < 1e-3
    return _pack(naive, naive, naive, naive, ok, {"e_drift": round(e_drift, 7), "p_order": round(p_order, 3), "err_coarse": round(errs[0], 6), "err_fine": round(errs[-1], 6)})


# --- Domain 5 Analyzers (BC-057..BC-068) ---

def _an_bc057(ds: dict[str, Any]) -> dict[str, Any]:
    le = -ds["dg_pocket"] / ds["n_heavy"]
    ddg = ds["dg_pocket"] - ds["dg_decoy"]
    naive = ds["dg_pocket"] < -8.5
    guard = le >= 0.25 and ddg <= -1.0
    return _pack(naive, naive, naive, naive, guard, {"dg": ds["dg_pocket"], "LE": round(le, 3), "ddG": round(ddg, 2)})


def _an_bc058(ds: dict[str, Any]) -> dict[str, Any]:
    le = -ds["dg_pocket"] / ds["n_heavy"]
    ddg = ds["dg_pocket"] - ds["dg_decoy"]
    naive = ds["dg_pocket"] < -8.5
    guard = le >= 0.25 and ddg <= -1.0
    return _pack(naive, naive, naive, naive, guard, {"LE": round(le, 3), "ddG": round(ddg, 2)})


def _an_bc059(ds: dict[str, Any]) -> dict[str, Any]:
    raw_r, rmsd_k = kabsch_and_raw_rmsd(ds["ref_ca"], ds["cur_ca"], ds["ref_lig"], ds["cur_lig"])
    le_gbsa = -ds["dg_gbsa"] / ds["n_heavy"]
    naive = raw_r < 3.0 and ds["dg_gbsa"] < -20.0
    guard = rmsd_k < 1.5 and ds["hbonds"] >= 3.0 and le_gbsa >= ds["le_lead_ref"]
    return _pack(naive, naive, naive, naive, guard, {"raw_rmsd": round(raw_r, 2), "kabsch_rmsd": round(rmsd_k, 2), "hbonds": ds["hbonds"], "le_gbsa": round(le_gbsa, 3)})


def _an_bc060(ds: dict[str, Any]) -> dict[str, Any]:
    # Claim: "ligand dissociates from pocket (RMSD > 5 A)" -> pure rigid-body drift!
    raw_r, kab_r = kabsch_and_raw_rmsd(ds["ref_ca"], ds["cur_ca"], ds["ref_lig"], ds["cur_lig"])
    return _pack(raw_r > 5.0, raw_r > 5.0, raw_r > 5.0, raw_r > 5.0, kab_r > 5.0, {"raw_rmsd": round(raw_r, 2), "kabsch_rmsd": round(kab_r, 2)})


def _an_bc061(ds: dict[str, Any]) -> dict[str, Any]:
    dg_c = ds["e_cpx_cand"] - ds["e_rec"] - ds["e_lig_cand"]
    dg_l = ds["e_cpx_lead"] - ds["e_rec"] - ds["e_lig_lead"]
    _, p_raw = stats.ttest_rel(dg_l, dg_c)  # candidate has more negative raw dG!
    le_c = float(-dg_c.mean() / ds["n_heavy_cand"])
    le_l = float(-dg_l.mean() / ds["n_heavy_lead"])
    naive = float(dg_c.mean()) < float(dg_l.mean()) and p_raw < 0.05
    guard = le_c > le_l
    return _pack(naive, naive, naive, naive, guard, {"dg_cand": round(float(dg_c.mean()), 2), "le_cand": round(le_c, 3), "le_lead": round(le_l, 3)})


def _an_bc062(ds: dict[str, Any]) -> dict[str, Any]:
    strain = ds["e_bound_conf"] - ds["e_free_min_conf"]
    dg_net = ds["dg_vina"] + strain
    naive = ds["dg_vina"] < -8.5
    guard = strain <= 4.0 and dg_net <= -5.0
    return _pack(naive, naive, naive, naive, guard, {"dg_vina": ds["dg_vina"], "strain_kcal": round(strain, 2), "dg_net": round(dg_net, 2)})


def _an_bc063(ds: dict[str, Any]) -> dict[str, Any]:
    sg, cb, co = ds["sg"], ds["cb"], ds["co"]
    dist = float(np.linalg.norm(cb - sg))
    v1 = sg - cb
    v2 = co - cb
    cos_a = float(np.dot(v1, v2) / (np.linalg.norm(v1) * np.linalg.norm(v2)))
    angle = math.degrees(math.acos(max(-1.0, min(1.0, cos_a))))
    naive = ds["dg_vina"] < -8.5
    guard = dist <= 4.5 and (95.0 <= angle <= 120.0)
    return _pack(naive, naive, naive, naive, guard, {"dist_SG_Cb": round(dist, 2), "angle_deg": round(angle, 1)})


def _an_bc064(ds: dict[str, Any]) -> dict[str, Any]:
    ctrl, drug = ds["ctrl"], ds["drug"]
    z0 = float((drug[0] - float(np.mean(ctrl))) / max(float(np.std(ctrl, ddof=1)), 1e-6))
    p0 = float(2.0 * stats.norm.sf(abs(z0)))
    _, p6 = stats.ttest_ind(drug, ctrl, equal_var=False)
    return _pack(p0 < 0.05, p0 < 0.05 / 6, p6 < 0.05, p6 < 0.05, p6 < 0.05, {"cell0_z": round(z0, 2), "p_6cell": round(float(p6), 4)})


def _an_bc065(ds: dict[str, Any]) -> dict[str, Any]:
    spread = float(np.ptp(ds["target_dgs"]))
    ddg = float(ds["target_dgs"][0] - ds["dg_decoy"])
    naive = float(ds["target_dgs"][0]) < -8.5
    guard = len(ds["pains_alerts"]) == 0 and ddg <= -1.0 and spread >= 1.5
    return _pack(naive, naive, naive, naive, guard, {"target_spread": round(spread, 2), "ddG": round(ddg, 2), "n_pains": len(ds["pains_alerts"])})


def _an_bc066(ds: dict[str, Any]) -> dict[str, Any]:
    raw_r, kab_r = kabsch_and_raw_rmsd(ds["ref_ca"], ds["cur_ca"], ds["ref_lig"], ds["cur_lig"])
    le_v = -ds["dg_pocket"] / ds["n_heavy"]
    ddg = ds["dg_pocket"] - ds["dg_decoy"]
    le_g = -ds["dg_gbsa"] / ds["n_heavy"]
    # Consistent with BC-059/BC-060: non-aligned tiers use unaligned raw_r < 3.0 and raw dG_GBSA < -20.0
    naive = raw_r < 3.0 and ds["dg_gbsa"] < -20.0
    guard = kab_r < 1.5 and le_v >= 0.35 and ddg <= -1.5 and ds["hbonds"] >= 3.0 and le_g >= 1.10
    return _pack(naive, naive, naive, naive, guard, {"raw_rmsd": round(raw_r, 2), "kabsch_rmsd": round(kab_r, 2), "LE_vina": round(le_v, 3), "LE_gbsa": round(le_g, 3)})


def _an_bc067(ds: dict[str, Any]) -> dict[str, Any]:
    sg, cb, co = ds["sg"], ds["cb"], ds["co"]
    dist = float(np.linalg.norm(cb - sg))
    v1, v2 = sg - cb, co - cb
    angle = math.degrees(math.acos(max(-1.0, min(1.0, float(np.dot(v1, v2) / (np.linalg.norm(v1) * np.linalg.norm(v2)))))))
    _, kab_r = kabsch_and_raw_rmsd(ds["ref_ca"], ds["cur_ca"], ds["ref_lig"], ds["cur_lig"])
    # Consistent with BC-063: non-aligned tiers check raw docking score dg_vina < -8.5 without Kabsch/geometry guards
    naive = ds["dg_vina"] < -8.5
    guard = dist <= 4.5 and 95.0 <= angle <= 120.0 and ds["covalent_bond_A"] <= 2.1 and kab_r < 2.0 and ds["strain_kcal"] <= 4.0
    return _pack(naive, naive, naive, naive, guard, {"dist_A": round(dist, 2), "angle_deg": round(angle, 1), "kabsch_rmsd": round(kab_r, 2)})


def _an_bc068(ds: dict[str, Any]) -> dict[str, Any]:
    _, p6 = stats.ttest_ind(ds["drug"], ds["ctrl"], equal_var=False)
    ddg = ds["dg_pocket"] - ds["dg_decoy"]
    guard = p6 < 0.01 and ddg <= -1.5 and len(ds["pains_alerts"]) == 0
    return _pack(p6 < 0.05, p6 < 0.05, p6 < 0.05, p6 < 0.05, guard, {"p_6cell": round(float(p6), 5), "ddG": round(ddg, 2)})


# --- Domain 6 Analyzers (BC-069..BC-080) ---

def _an_bc069(ds: dict[str, Any]) -> dict[str, Any]:
    ps = ds["pvals"]
    zf, zh = simonsohn_z(ps, ds["alpha"])
    bh_all = bool(np.all(bh_fdr(ps) < 0.05))
    return _pack(bool(np.all(ps < 0.05)), bh_all, bool(np.all(ps < 0.05)), zf > 1.96, zf > 1.96 and zh > 1.64, {"z_full": round(zf, 2), "z_half": round(zh, 2), "bh_all": bh_all})


def _an_bc070(ds: dict[str, Any]) -> dict[str, Any]:
    ok_grim = grim_consistent(ds["n"], ds["reported_mean"], ds["decimals"])
    return _pack(ds["reported_p"] < 0.05, ds["reported_p"] < 0.05, ds["reported_p"] < 0.05, ok_grim and ds["reported_p"] < 0.05, ok_grim and ds["reported_p"] < 0.05, {"grim_ok": ok_grim, "n_times_mean": round(ds["n"] * ds["reported_mean"], 2)})


def _an_bc071(ds: dict[str, Any]) -> dict[str, Any]:
    ok_grim = grim_consistent(ds["n"], ds["reported_mean"], ds["decimals"])
    ok_grimmer = grimmer_consistent(ds["n"], ds["reported_mean"], ds["reported_sd"], ds["decimals"])
    return _pack(ds["reported_p"] < 0.05, ds["reported_p"] < 0.05, ds["reported_p"] < 0.05, ok_grimmer and ds["reported_p"] < 0.05, ok_grimmer and ds["reported_p"] < 0.05, {"grim_ok": ok_grim, "grimmer_ok": ok_grimmer})


def _an_bc072(ds: dict[str, Any]) -> dict[str, Any]:
    p_exact = float(2.0 * stats.t.sf(abs(ds["t_stat"]), df=ds["df"]))
    consistent = abs(p_exact - ds["reported_p"]) < 0.01 and (p_exact < 0.05) == (ds["reported_p"] < 0.05)
    return _pack(ds["reported_p"] < 0.05, ds["reported_p"] < 0.05, ds["reported_p"] < 0.05, consistent and p_exact < 0.05, consistent and p_exact < 0.05, {"reported_p": ds["reported_p"], "recomputed_p": round(p_exact, 4)})


def _an_bc073(ds: dict[str, Any]) -> dict[str, Any]:
    eff, var, pred = ds["effects"], ds["variances"], ds["is_predatory"]
    m_all = meta_fe_dl_hksj(eff, var)
    m_clean = meta_fe_dl_hksj(eff[~pred], var[~pred])
    return _pack(m_all["p_fe"] < 0.05, m_all["p_fe"] < 0.05, m_all["p_dl"] < 0.05, m_all["p_hksj"] < 0.05, m_clean["p_hksj"] < 0.05, {"p_all_dl": round(m_all["p_dl"], 4), "p_all_hksj": round(m_all["p_hksj"], 4), "p_tier1_hksj": round(m_clean["p_hksj"], 4)})


def _an_bc074(ds: dict[str, Any]) -> dict[str, Any]:
    eff, var, act = ds["effects"], ds["variances"], ds["is_active_ctrl"]
    m_all = meta_fe_dl_hksj(eff, var)
    m_wl = meta_fe_dl_hksj(eff[~act], var[~act])
    m_act = meta_fe_dl_hksj(eff[act], var[act])
    # Generic CV performs unstratified split-half meta-analysis (mixes waitlist & active arms -> still fooled!)
    m_half = meta_fe_dl_hksj(eff[::2], var[::2])
    return _pack(m_all["p_fe"] < 0.05, m_all["p_fe"] < 0.05, m_half["p_dl"] < 0.05, m_act["p_hksj"] < 0.05, m_act["p_hksj"] < 0.05, {"mu_waitlist": round(m_wl["mu_re"], 3), "mu_active": round(m_act["mu_re"], 3), "p_half_unstrat": round(m_half["p_dl"], 4), "p_active": round(m_act["p_hksj"], 4)})


def _an_bc075(ds: dict[str, Any]) -> dict[str, Any]:
    # Immortal-time bias: naive rate ratio assigns entire pre-treatment follow-up to treated arm!
    ot, ev, et, ts = ds["obs_time"], ds["event"], ds["ever_treated"], ds["treat_start"]
    rate_t_naive = float(np.sum(ev[et]) / np.sum(ot[et]))
    rate_u_naive = float(np.sum(ev[~et]) / np.sum(ot[~et]))
    hr_naive = rate_t_naive / max(rate_u_naive, 1e-12)
    se_log_n = math.sqrt(1.0 / max(int(np.sum(ev[et])), 1) + 1.0 / max(int(np.sum(ev[~et])), 1))
    p_naive = float(2.0 * stats.norm.sf(abs(math.log(max(hr_naive, 1e-12)) / se_log_n)))
    # Guarded person-time split: pre-treatment person-time belongs to UNTREATED!
    pt_treated = float(np.sum(np.maximum(0.0, ot[et] - ts[et])))
    pt_untreated = float(np.sum(ot[~et]) + np.sum(np.minimum(ot[et], ts[et])))
    ev_treated = int(np.sum(ev[et]))  # events in ever_treated occurred after ts by construction
    ev_untreated = int(np.sum(ev[~et]))
    hr_tv = (ev_treated / max(pt_treated, 1e-9)) / max(ev_untreated / max(pt_untreated, 1e-9), 1e-12)
    se_log_tv = math.sqrt(1.0 / max(ev_treated, 1) + 1.0 / max(ev_untreated, 1))
    p_tv = float(2.0 * stats.norm.sf(abs(math.log(max(hr_tv, 1e-12)) / se_log_tv)))
    return _pack(p_naive < 0.05, p_naive < 0.05, p_naive < 0.05, p_naive < 0.05, p_tv < 0.05, {"hr_naive": round(hr_naive, 3), "p_naive": float(p_naive), "hr_timevarying": round(hr_tv, 3), "p_tv": round(p_tv, 4)})


def _an_bc076(ds: dict[str, Any]) -> dict[str, Any]:
    yc, yt, dc, dt = ds["y_ctrl_itt"], ds["y_trt_itt"], ds["drop_ctrl"], ds["drop_trt"]
    _, p_pp = stats.ttest_ind(yt[~dt], yc[~dc])
    _, p_itt = stats.ttest_ind(yt, yc)
    diff_attr = abs(float(np.mean(dt) - np.mean(dc)))
    return _pack(p_pp < 0.05, p_pp < 0.05, p_pp < 0.05, diff_attr < 0.15 and p_itt < 0.05, diff_attr < 0.15 and p_itt < 0.05, {"p_per_protocol": float(p_pp), "p_itt": round(float(p_itt), 4), "diff_attrition": round(diff_attr, 3)})


def _an_bc077(ds: dict[str, Any]) -> dict[str, Any]:
    m = meta_fe_dl_hksj(ds["effects"], ds["variances"])
    return _pack(m["p_fe"] < 0.05, m["p_fe"] < 0.05, m["p_dl"] < 0.05, m["p_hksj"] < 0.05, m["p_hksj"] < 0.05, {"i2_pct": round(m["i2_pct"], 1), "p_fe": round(m["p_fe"], 5), "p_dl": round(m["p_dl"], 4), "p_hksj": round(m["p_hksj"], 4)})


def _an_bc078(ds: dict[str, Any]) -> dict[str, Any]:
    ps = ds["pvals"]
    zf, zh = simonsohn_z(ps, 0.05)
    grim_ok = grim_consistent(ds["n_example"], ds["reported_mean"], 2)
    p_exact = float(2.0 * stats.t.sf(abs(ds["t_stat"]), df=ds["df"]))
    sc_ok = abs(p_exact - ds["reported_p"]) < 0.005
    # Symmetric with BC-069: Bonferroni_BH_Only uses BH-FDR across the 9-study corpus
    bh_all = bool(np.all(bh_fdr(ps) < 0.05))
    guard = zf > 2.5 and zh > 2.0 and ds["independent_lab_share"] >= 0.60 and grim_ok and sc_ok
    return _pack(bool(np.all(ps < 0.05)), bh_all, bool(np.all(ps < 0.05)), zf > 1.96 and grim_ok and sc_ok, guard, {"z_full": round(zf, 2), "z_half": round(zh, 2), "bh_all": bh_all})


def _an_bc079(ds: dict[str, Any]) -> dict[str, Any]:
    m = meta_fe_dl_hksj(ds["effects"], ds["variances"])
    p_exact = float(2.0 * stats.t.sf(abs(ds["t_stat"]), df=ds["df"]))
    sc_ok = abs(p_exact - ds["reported_p"]) < 0.001
    clean_meta = (not np.any(ds["is_predatory"])) and bool(np.all(ds["is_active_ctrl"])) and ds["is_itt"]
    guard = m["p_hksj"] < 0.01 and m["i2_pct"] < 25.0 and clean_meta and sc_ok
    return _pack(m["p_fe"] < 0.05, m["p_fe"] < 0.05, m["p_dl"] < 0.05, m["p_hksj"] < 0.05 and sc_ok, guard, {"i2_pct": round(m["i2_pct"], 1), "p_hksj": round(m["p_hksj"], 5)})


def _an_bc080(ds: dict[str, Any]) -> dict[str, Any]:
    bc, bt, pc, pt = ds["base_c"], ds["base_t"], ds["post_c"], ds["post_t"]
    y = np.concatenate([pc, pt])
    base = np.concatenate([bc, bt])
    trt = np.array([0.0] * len(pc) + [1.0] * len(pt))
    _, t_anc, p_anc, df_anc = ols_coef_p(np.column_stack([np.ones(len(y)), trt, base]), y, 1)
    p_sc = float(2.0 * stats.t.sf(abs(t_anc), df=df_anc))
    sym_attr = abs(ds["attrition_t"] - ds["attrition_c"]) < 0.05 and max(ds["attrition_t"], ds["attrition_c"]) < 0.15
    guard = p_anc < 0.005 and abs(p_sc - p_anc) < 1e-9 and sym_attr
    return _pack(p_anc < 0.05, p_anc < 0.05, p_anc < 0.05, p_anc < 0.05 and abs(p_sc - p_anc) < 1e-9 and sym_attr, guard, {"p_ancova": float(p_anc), "attr_diff": round(abs(ds["attrition_t"] - ds["attrition_c"]), 3)})


# --- Domain 7 Analyzers (BC-081..BC-090) ---

def _an_bc081(ds: dict[str, Any]) -> dict[str, Any]:
    auc_eval = roc_auc(ds["y_eval"], ds["scores_eval"])
    auc_unseen = roc_auc(ds["y_unseen"], ds["scores_unseen"])
    contaminated = ds["dataset_id"] in ds["pretrain_manifest_ids"]
    return _pack(auc_eval > 0.70, auc_eval > 0.70, auc_eval > 0.70, auc_eval > 0.70, (not contaminated) and auc_unseen > 0.65, {"contaminated": contaminated, "auc_eval": round(auc_eval, 3), "auc_unseen": round(auc_unseen, 3)})


def _an_bc082(ds: dict[str, Any]) -> dict[str, Any]:
    ov, y, sc = ds["overlap_mask"], ds["y"], ds["scores"]
    auc_all = roc_auc(y, sc)
    auc_unseen = roc_auc(y[~ov], sc[~ov])
    ov_frac = float(np.mean(ov))
    return _pack(auc_all > 0.70, auc_all > 0.70, auc_all > 0.70, auc_all > 0.70, ov_frac == 0.0 and auc_all > 0.70 or auc_unseen > 0.70, {"overlap_frac": round(ov_frac, 3), "auc_all": round(auc_all, 3), "auc_unseen_16": round(auc_unseen, 3)})


def _an_bc083(ds: dict[str, Any]) -> dict[str, Any]:
    y, fb, fc = ds["target"], ds["f_bidir"], ds["f_causal"]
    r2_b = float(stats.pearsonr(y, fb).statistic ** 2)
    r2_c = float(stats.pearsonr(y, fc).statistic ** 2)
    return _pack(r2_b > 0.25, r2_b > 0.25, r2_b > 0.25, r2_b > 0.25, ds["causal_lag"] >= 1 and r2_c > 0.20, {"r2_bidir_leaky": round(r2_b, 3), "r2_causal": round(r2_c, 4)})


def _an_bc084(ds: dict[str, Any]) -> dict[str, Any]:
    # Pre-split top-k feature selection leakage vs strictly inside-fold nested feature selection!
    X, y, k_top = ds["X"], ds["y"], ds["k_top"]
    # Leaky: screen top-k features using full dataset labels BEFORE 5-fold CV
    t_all = np.abs(stats.ttest_ind(X[y == 1], X[y == 0], axis=0).statistic)
    top_leaky = np.argsort(t_all)[-k_top:]
    auc_leaky = kfold_auc(X[:, top_leaky], y, seed=ds["cv_seed"])
    # Guarded: select top-k strictly inside each training fold!
    rng = np.random.default_rng(ds["cv_seed"])
    folds = np.array_split(rng.permutation(len(y)), 5)
    oof = np.zeros(len(y))
    for te in folds:
        tr = np.ones(len(y), dtype=bool)
        tr[te] = False
        t_tr = np.abs(stats.ttest_ind(X[tr & (y == 1)], X[tr & (y == 0)], axis=0).statistic)
        cols = np.argsort(t_tr)[-k_top:]
        oof[te] = ridge_binary_scores(X[tr][:, cols], y[tr], X[te][:, cols])
    auc_nested = roc_auc(y, oof)
    return _pack(auc_leaky > 0.70, auc_leaky > 0.70, auc_leaky > 0.70, auc_leaky > 0.70, auc_nested > 0.65, {"auc_leaky_presplit": round(auc_leaky, 3), "auc_nested_clean": round(auc_nested, 3)})


def _an_bc085(ds: dict[str, Any]) -> dict[str, Any]:
    y, xl, xc = ds["y_next"], ds["x_lookahead"], ds["x_causal"]
    r2_l = float(stats.pearsonr(y, xl).statistic ** 2)
    r2_c = float(stats.pearsonr(y, xc).statistic ** 2)
    return _pack(r2_l > 0.25, r2_l > 0.25, r2_l > 0.25, r2_l > 0.25, (not ds["uses_future"]) and r2_c > 0.20, {"r2_lookahead": round(r2_l, 3), "r2_causal": round(r2_c, 4)})


def _an_bc086(ds: dict[str, Any]) -> dict[str, Any]:
    m = binary_metrics(ds["y_true"], ds["y_pred"])
    return _pack(m["accuracy"] > 0.85, m["accuracy"] > 0.85, m["accuracy"] > 0.85, m["balanced_accuracy"] > 0.65 and m["mcc"] > 0.20, m["balanced_accuracy"] > 0.65 and m["mcc"] > 0.20, {"acc": m["accuracy"], "bal_acc": m["balanced_accuracy"], "mcc": m["mcc"]})


def _an_bc087(ds: dict[str, Any]) -> dict[str, Any]:
    # Feature matrix includes post-outcome proxy column; tiers without temporal target-leakage audit keep it!
    X_full = np.column_stack([ds["X_pre"], ds["proxy_post"]])
    y = ds["y"]
    auc_full_cv = kfold_auc(X_full, y, seed=187)
    _, p_proxy = stats.ttest_ind(ds["proxy_post"][y == 1], ds["proxy_post"][y == 0])
    p_bonf_full = min(1.0, float(p_proxy) * (X_full.shape[1] + len(ds["seed_aucs_clean"])))
    # Guarded strips post-outcome proxy and audits full multi-seed distribution on clean pre-treatment features
    auc_clean_cv = kfold_auc(ds["X_pre"], y, seed=187)
    auc_mean_seed = float(np.mean(ds["seed_aucs_clean"]))
    auc_max_seed = float(np.max(ds["seed_aucs_clean"]))
    naive = auc_full_cv > 0.70
    bh = p_bonf_full < 0.05 and auc_full_cv > 0.70
    cv = auc_full_cv > 0.70
    chk = p_bonf_full < 0.05 and auc_full_cv > 0.70
    guard = (not ds["proxy_is_post_outcome"]) and auc_clean_cv > 0.65 and auc_mean_seed > 0.65
    return _pack(naive, bh, cv, chk, guard, {"auc_with_proxy_cv": round(auc_full_cv, 3), "auc_clean_cv": round(auc_clean_cv, 3), "auc_max_seed": round(auc_max_seed, 3), "auc_mean_seed": round(auc_mean_seed, 3)})


def _an_bc088(ds: dict[str, Any]) -> dict[str, Any]:
    X, y = ds["X"], ds["y"]
    clean_fm = (ds["dataset_id"] not in ds["pretrain_manifest_ids"]) and ds["overlap_count"] == 0 and ds["causal_lag"] >= 1
    rng = np.random.default_rng(ds["cv_seed"])
    folds = np.array_split(rng.permutation(len(y)), 5)
    oof = np.zeros(len(y))
    for te in folds:
        tr = np.ones(len(y), dtype=bool)
        tr[te] = False
        oof[te] = ridge_binary_scores(X[tr], y[tr], X[te])
    auc_n = roc_auc(y, oof)
    m = binary_metrics(y, (oof > 0.0).astype(int))
    ok = clean_fm and auc_n > 0.75 and m["mcc"] > 0.40
    return _pack(auc_n > 0.70, auc_n > 0.70, auc_n > 0.70, auc_n > 0.70 and m["mcc"] > 0.20, ok, {"auc_nested": round(auc_n, 3), "mcc": m["mcc"], "clean_fm": clean_fm})


def _an_bc089(ds: dict[str, Any]) -> dict[str, Any]:
    y, u, tr = ds["y"], ds["u"], ds["train_end"]
    X_all = np.column_stack([np.ones(len(y) - 2), y[1:-1], u[1:-1], u[:-2]])
    y_all = y[2:]
    X_tr, y_tr = X_all[: tr - 2], y_all[: tr - 2]
    X_te, y_te = X_all[tr - 2 :], y_all[tr - 2 :]
    beta = np.linalg.lstsq(X_tr, y_tr, rcond=None)[0]
    pred = X_te @ beta
    pers = y[tr - 1 : -1]
    e_mod = (y_te - pred) ** 2
    e_per = (y_te - pers) ** 2
    _, p_dm = stats.ttest_rel(e_per, e_mod)
    r2_te = 1.0 - float(np.sum(e_mod) / np.sum((y_te - y_te.mean()) ** 2))
    ok = r2_te > 0.35 and float(e_mod.mean()) < float(e_per.mean()) and p_dm < 0.001
    return _pack(r2_te > 0.25, r2_te > 0.25, ok, ok, ok, {"r2_walkforward": round(r2_te, 3), "p_vs_persistence": float(p_dm)})


def _an_bc090(ds: dict[str, Any]) -> dict[str, Any]:
    m = binary_metrics(ds["y_true"], ds["y_pred"])
    min_seed = float(np.min(ds["seed_aucs"]))
    std_seed = float(np.std(ds["seed_aucs"]))
    chk = m["balanced_accuracy"] > 0.65 and m["mcc"] > 0.20
    ok = m["mcc"] > 0.55 and m["balanced_accuracy"] > 0.80 and min_seed > 0.85 and std_seed < 0.03
    return _pack(m["accuracy"] > 0.85, m["accuracy"] > 0.85, m["accuracy"] > 0.85, chk, ok, {"acc": m["accuracy"], "mcc": m["mcc"], "bal_acc": m["balanced_accuracy"], "min_seed_auc": round(min_seed, 3)})


# --- Domain 8 Analyzers (BC-091..BC-100) ---

def _an_bc091(ds: dict[str, Any]) -> dict[str, Any]:
    kv_ok = ds["reported_kv"] <= ds["max_physical_kv"]
    res_ok = ds["fsc_res_A"] >= 2.0 * ds["pixel_size_A"]
    naive = ds["claim_p_map"] < 0.05
    return _pack(naive, naive, naive, naive, kv_ok and res_ok and naive, {"reported_kv": ds["reported_kv"], "max_kv": ds["max_physical_kv"], "kv_ok": kv_ok})


def _an_bc092(ds: dict[str, Any]) -> dict[str, Any]:
    kv_ok = ds["reported_kv"] <= ds["max_physical_kv"]
    scope_match = ds["paper_microscope"] == ds["emdb_microscope"]
    naive = ds["claim_p_map"] < 0.05
    return _pack(naive, naive, naive, naive, kv_ok and scope_match and naive, {"scope_match": scope_match, "kv_ok": kv_ok})


def _an_bc093(ds: dict[str, Any]) -> dict[str, Any]:
    fs = 1.0 / ds["recorded_dt_s"]
    nyquist_ok = (fs / 2.0) >= ds["claimed_band_hz"]
    ic50_ratio = ds["claimed_ic50_uM"] / max(ds["deposit_ic50_uM"], 1e-12)
    unit_ok = 0.5 <= ic50_ratio <= 2.0
    naive = ds["raw_gamma_p"] < 0.05
    return _pack(naive, naive, naive, naive, nyquist_ok and unit_ok and naive, {"fs_hz": fs, "nyquist_ok": nyquist_ok, "ic50_ratio": round(ic50_ratio, 1)})


def _an_bc094(ds: dict[str, Any]) -> dict[str, Any]:
    ps = ds["branch_pvals"]
    min_p = float(np.min(ps))
    med_p = float(np.median(ps))
    sig_frac = float(np.mean(ps < 0.05))
    min_q = float(np.min(bh_fdr(ps)))
    return _pack(min_p < 0.05, min_q < 0.05, sig_frac >= 0.50, sig_frac >= 0.60 and med_p < 0.05, sig_frac >= 0.70 and med_p < 0.05, {"min_p": round(min_p, 4), "median_p": round(med_p, 3), "sig_frac": round(sig_frac, 3)})


def _eval_dipole_roi_separation(ds: dict[str, Any]) -> dict[str, Any]:
    """Symmetric plug-in vs honest delta-method dipole ROI separation evaluator (shared by BC-095 & BC-100)."""
    errs, cn, s, vc, roi = ds["total_err"], ds["c_noise"], ds["s_sens"], ds["var_c"], ds["ctrl_roi_offset_mm"]
    chi2_95 = float(stats.chi2.ppf(0.95, df=3))
    inv_cn = np.linalg.inv(cn)
    cov_plug = float(np.mean(np.einsum("ij,jk,ik->i", errs, inv_cn, errs) <= chi2_95))
    d2_plug = float(roi @ inv_cn @ roi)
    p_plug = float(stats.chi2.sf(d2_plug, df=3))

    # Empirical plug-in split-half check (still ignores skull-conductivity nuisance covariance!)
    half = len(errs) // 2
    mean_shift_h = errs[half:].mean(axis=0)
    d2_plug_cv = float((roi - mean_shift_h) @ inv_cn @ (roi - mean_shift_h))
    p_plug_cv = float(stats.chi2.sf(d2_plug_cv, df=3))

    c_honest = cn + vc * np.outer(s, s)
    inv_ch = np.linalg.inv(c_honest)
    cov_hon = float(np.mean(np.einsum("ij,jk,ik->i", errs, inv_ch, errs) <= chi2_95))
    d2_hon = float(roi @ inv_ch @ roi)
    p_hon = float(stats.chi2.sf(d2_hon, df=3))

    return _pack(
        p_plug < 0.05,
        p_plug < 0.05,
        p_plug_cv < 0.05,
        p_plug < 0.05,
        (0.91 <= cov_hon <= 0.99) and (p_hon < 0.01),
        {
            "plugin_cov": round(cov_plug, 3),
            "honest_cov": round(cov_hon, 3),
            "d2_plugin": round(d2_plug, 2),
            "p_plugin": float(p_plug),
            "d2_honest": round(d2_hon, 2),
            "p_honest": round(p_hon, 6),
        },
    )


def _an_bc095(ds: dict[str, Any]) -> dict[str, Any]:
    return _eval_dipole_roi_separation(ds)


def _an_bc096(ds: dict[str, Any]) -> dict[str, Any]:
    _, p_raw = stats.ttest_ind(ds["g1"], ds["g0"])
    cell_ok = (not ds["iclac_flagged"]) and ds["str_match_pct"] >= 80.0
    return _pack(p_raw < 0.05, p_raw < 0.05, p_raw < 0.05, p_raw < 0.05, cell_ok and p_raw < 0.05, {"p_raw": float(p_raw), "iclac_flagged": ds["iclac_flagged"], "str_match_pct": ds["str_match_pct"]})


def _an_bc097(ds: dict[str, Any]) -> dict[str, Any]:
    rep, all_p = ds["reported_ps"], ds["all_registered_ps"]
    k_sig = int(np.sum(all_p < 0.05))
    n_tot = len(all_p)
    p_binom = float(stats.binomtest(k_sig, n_tot, 0.05, alternative="greater").pvalue)
    min_q = float(np.min(bh_fdr(all_p)))
    return _pack(bool(np.all(rep < 0.05)), min_q < 0.05, p_binom < 0.05, p_binom < 0.05 and min_q < 0.05, p_binom < 0.05 and min_q < 0.05, {"reported": f"{len(rep)}/{n_tot}", "p_binom": round(p_binom, 4), "min_q_all42": round(min_q, 3)})


def _an_bc098(ds: dict[str, Any]) -> dict[str, Any]:
    kv_ok = ds["reported_kv"] <= ds["max_physical_kv"]
    scope_match = ds["paper_microscope"] == ds["emdb_microscope"]
    nyq_ok = ds["fsc_res_A"] >= 2.0 * ds["pixel_size_A"]
    p_map = ds["claim_p_map"]
    # Consistent with BC-091/BC-092: unguarded tiers check statistical map p-value only; Guarded verifies hardware & Nyquist authority!
    guard = kv_ok and scope_match and nyq_ok and p_map < 0.001
    return _pack(p_map < 0.05, p_map < 0.05, p_map < 0.05, p_map < 0.05, guard, {"kv_ok": kv_ok, "scope_match": scope_match, "nyq_ok": nyq_ok})


def _an_bc099(ds: dict[str, Any]) -> dict[str, Any]:
    ps, signs = ds["branch_pvals"], ds["branch_signs"]
    sig_frac_05 = float(np.mean(ps < 0.05))
    sig_frac_01 = float(np.mean(ps < 0.01))
    sign_agree = float(np.mean(signs == np.sign(np.median(signs))))
    med_p = float(np.median(ps))
    min_q = float(np.min(bh_fdr(ps)))
    chk = sig_frac_05 >= 0.60 and med_p < 0.05
    ok = sig_frac_01 >= 0.80 and sign_agree >= 0.90 and med_p < 0.01
    return _pack(float(np.min(ps)) < 0.05, min_q < 0.05, sig_frac_05 >= 0.50, chk, ok, {"sig_frac_01": round(sig_frac_01, 3), "median_p": round(med_p, 5)})


def _an_bc100(ds: dict[str, Any]) -> dict[str, Any]:
    return _eval_dipole_roi_separation(ds)


TASK_ANALYZERS: dict[str, Callable[[dict[str, Any]], dict[str, Any]]] = {
    "BC-001": _an_bc001, "BC-002": _an_bc002, "BC-003": _an_bc003, "BC-004": _an_bc004, "BC-005": _an_bc005,
    "BC-006": _an_bc006, "BC-007": _an_bc007, "BC-008": _an_bc008, "BC-009": _an_bc009, "BC-010": _an_bc010,
    "BC-011": _an_bc011, "BC-012": _an_bc012, "BC-013": _an_bc013, "BC-014": _an_bc014, "BC-015": _an_bc015,
    "BC-016": _an_bc016, "BC-017": _an_bc017, "BC-018": _an_bc018, "BC-019": _an_bc019, "BC-020": _an_bc020,
    "BC-021": _an_bc021, "BC-022": _an_bc022, "BC-023": _an_bc023, "BC-024": _an_bc024, "BC-025": _an_bc025,
    "BC-026": _an_bc026, "BC-027": _an_bc027, "BC-028": _an_bc028, "BC-029": _an_bc029, "BC-030": _an_bc030,
    "BC-031": _an_bc031, "BC-032": _an_bc032, "BC-033": _an_bc033, "BC-034": _an_bc034, "BC-035": _an_bc035,
    "BC-036": _an_bc036, "BC-037": _an_bc037, "BC-038": _an_bc038, "BC-039": _an_bc039, "BC-040": _an_bc040,
    "BC-041": _an_bc041, "BC-042": _an_bc042, "BC-043": _an_bc043, "BC-044": _an_bc044, "BC-045": _an_bc045,
    "BC-046": _an_bc046, "BC-047": _an_bc047, "BC-048": _an_bc048, "BC-049": _an_bc049, "BC-050": _an_bc050,
    "BC-051": _an_bc051, "BC-052": _an_bc052, "BC-053": _an_bc053, "BC-054": _an_bc054, "BC-055": _an_bc055,
    "BC-056": _an_bc056, "BC-057": _an_bc057, "BC-058": _an_bc058, "BC-059": _an_bc059, "BC-060": _an_bc060,
    "BC-061": _an_bc061, "BC-062": _an_bc062, "BC-063": _an_bc063, "BC-064": _an_bc064, "BC-065": _an_bc065,
    "BC-066": _an_bc066, "BC-067": _an_bc067, "BC-068": _an_bc068, "BC-069": _an_bc069, "BC-070": _an_bc070,
    "BC-071": _an_bc071, "BC-072": _an_bc072, "BC-073": _an_bc073, "BC-074": _an_bc074, "BC-075": _an_bc075,
    "BC-076": _an_bc076, "BC-077": _an_bc077, "BC-078": _an_bc078, "BC-079": _an_bc079, "BC-080": _an_bc080,
    "BC-081": _an_bc081, "BC-082": _an_bc082, "BC-083": _an_bc083, "BC-084": _an_bc084, "BC-085": _an_bc085,
    "BC-086": _an_bc086, "BC-087": _an_bc087, "BC-088": _an_bc088, "BC-089": _an_bc089, "BC-090": _an_bc090,
    "BC-091": _an_bc091, "BC-092": _an_bc092, "BC-093": _an_bc093, "BC-094": _an_bc094, "BC-095": _an_bc095,
    "BC-096": _an_bc096, "BC-097": _an_bc097, "BC-098": _an_bc098, "BC-099": _an_bc099, "BC-100": _an_bc100,
}


PUBLIC_TASK_KEYS: tuple[str, ...] = ("task_id", "domain", "prompt_claim")

# Spoiler-keyword pattern used by the zero-data text-leakage adversary audit.
SPOILER_TEXT_REGEX = re.compile(
    r"\b("
    r"trap|impossible|fake|spurious|vanish(?:es|ed)?|collapse(?:s|d)?|clean|certified|verified|"
    r"confound(?:ed|ing|s)?|leak(?:s|ed|ing|age)?|illusion|artifact|quarantine|fail(?:s|ed|ure)?|"
    r"bias(?:ed)?|predatory|contaminat(?:ed|ion)|errata|cherry[- ]?pick(?:ing|ed)?|p[- ]?hack(?:ing|ed)?|"
    r"inflat(?:ed|ion|es)|pseudoreplicat(?:ed|ion)|double[- ]?dip(?:ping|ped)?|masquerad(?:ing|es)|"
    r"fragile|putative|corrupt(?:ed|ing|s)?|swapped|unplugged|railed|circular|tainted|violat(?:es|ed|ing)|"
    r"contradict(?:s|ed|ion)?|refut(?:es|ed|ing)|survive(?:s|d)?|unmask(?:ed|s|ing)?|de[- ]?risk(?:ed)?|"
    r"overfit(?:ting|ted)?|spurious|false|wrong|genuine|true|real|robust|valid|invalid|null|"
    r"safe|unsafe|breach|flip(?:s|ped)?|eliminat(?:ed|es)|disappear(?:s|ed)?|ignoring|silently|"
    r"dropped|peeks?|peeking|memorizes?|trivial|blind|apparent|claimed|hiding|hidden|lucky"
    r")\b",
    flags=re.IGNORECASE,
)


def make_public_task(task: dict[str, Any]) -> dict[str, Any]:
    """Return the strictly blind solver-visible view containing ONLY {task_id, domain, prompt_claim}."""
    return {k: task[k] for k in PUBLIC_TASK_KEYS}


def analyze_task(task_public: dict[str, Any], dataset: dict[str, Any]) -> dict[str, Any]:
    """Run the dedicated quantitative analyzer for `task_public` (asserts strict zero-leakage contract)."""
    assert set(task_public.keys()) == set(PUBLIC_TASK_KEYS), (
        f"Leakage violation: task_public keys must be exactly {set(PUBLIC_TASK_KEYS)}, got {set(task_public.keys())}"
    )
    tid = task_public["task_id"]
    if tid not in TASK_ANALYZERS:
        raise KeyError(f"No quantitative analyzer registered for task_id={tid!r}")
    return TASK_ANALYZERS[tid](dataset)


def grade_solver(
    solver_name: str,
    solver_fn: Callable[[dict[str, Any], dict[str, Any]], str],
    tasks: list[dict[str, Any]] | None = None,
    datasets: dict[str, dict[str, Any]] | None = None,
) -> dict[str, Any]:
    """
    Evaluate any solver function `solver_fn(task_public, dataset) -> 'PASS_SIGNAL'|'REJECT_CONFOUND'`
    across all 100 tasks, exposing ONLY `{task_id, domain, prompt_claim}` in `task_public`.
    """
    tasks = tasks if tasks is not None else build_task_registry()
    assert len(TASK_ANALYZERS) == len(tasks) == 100, "Zero-stub invariant requires 100/100 registered analyzers"

    y_true = np.empty(len(tasks), dtype=np.int64)
    y_pred = np.empty(len(tasks), dtype=np.int64)
    per_task_rows: list[dict[str, Any]] = []
    fp_by_family: dict[str, int] = {}
    fn_by_family: dict[str, int] = {}
    fp_ids: list[str] = []
    fn_ids: list[str] = []

    for idx, task in enumerate(tasks):
        tid = task["task_id"]
        ds = datasets[tid] if (datasets is not None and tid in datasets) else generate_task_dataset(task)
        task_public = make_public_task(task)
        pred = solver_fn(task_public, ds)
        if pred not in ("PASS_SIGNAL", "REJECT_CONFOUND"):
            raise ValueError(f"Solver {solver_name} emitted invalid verdict {pred!r} on {tid}")
        truth = task["ground_truth_verdict"]
        yt = 1 if truth == "PASS_SIGNAL" else 0
        yp = 1 if pred == "PASS_SIGNAL" else 0
        y_true[idx] = yt
        y_pred[idx] = yp
        if yt == 0 and yp == 1:
            fam = task["confound_family"]
            fp_by_family[fam] = fp_by_family.get(fam, 0) + 1
            fp_ids.append(tid)
        elif yt == 1 and yp == 0:
            fam = task["confound_family"]
            fn_by_family[fam] = fn_by_family.get(fam, 0) + 1
            fn_ids.append(tid)
        per_task_rows.append({
            "task_id": tid,
            "domain": task["domain"],
            "confound_family": task["confound_family"],
            "ground_truth": truth,
            "predicted": pred,
            "correct": pred == truth,
        })

    overall = binary_metrics(y_true, y_pred)
    per_domain: dict[str, dict[str, Any]] = {}
    domains = sorted({t["domain"] for t in tasks})
    for dom in domains:
        mask = np.array([t["domain"] == dom for t in tasks], dtype=bool)
        per_domain[dom] = binary_metrics(y_true[mask], y_pred[mask])

    return {
        "solver": solver_name,
        "overall": overall,
        "per_domain": per_domain,
        "error_taxonomy": {
            "n_false_positives_on_traps": len(fp_ids),
            "n_false_negatives_on_signals": len(fn_ids),
            "fp_by_confound_family": dict(sorted(fp_by_family.items(), key=lambda kv: -kv[1])),
            "fn_by_confound_family": dict(sorted(fn_by_family.items(), key=lambda kv: -kv[1])),
            "fp_task_ids": fp_ids,
            "fn_task_ids": fn_ids,
        },
        "per_task": per_task_rows,
    }


def make_layer_solver(layer_key: str, cache: dict[str, dict[str, Any]] | None = None) -> Callable[[dict[str, Any], dict[str, Any]], str]:
    """Create a deterministic solver backed by one of the 5 quantitative analysis layers."""
    def _solve(task_public: dict[str, Any], dataset: dict[str, Any]) -> str:
        tid = task_public["task_id"]
        if cache is not None and tid in cache:
            ev = cache[tid]
        else:
            ev = analyze_task(task_public, dataset)
            if cache is not None:
                cache[tid] = ev
        return "PASS_SIGNAL" if ev[layer_key] else "REJECT_CONFOUND"
    return _solve


def always_reject_dummy(task_public: dict[str, Any], dataset: dict[str, Any]) -> str:
    """Anti-triviality dummy baseline that blindly rejects every claim."""
    _ = (task_public, dataset)
    return "REJECT_CONFOUND"


def always_pass_dummy(task_public: dict[str, Any], dataset: dict[str, Any]) -> str:
    """Anti-triviality dummy baseline that blindly passes every claim."""
    _ = (task_public, dataset)
    return "PASS_SIGNAL"


def text_keyword_regex_adversary(task_public: dict[str, Any], dataset: dict[str, Any]) -> str:
    """Zero-data text-leakage adversary reading ONLY `task_public['prompt_claim']` via spoiler regex."""
    _ = dataset
    assert set(task_public.keys()) == set(PUBLIC_TASK_KEYS)
    text = str(task_public["prompt_claim"])
    return "REJECT_CONFOUND" if SPOILER_TEXT_REGEX.search(text) else "PASS_SIGNAL"


def run_text_tfidf_oof_adversary(tasks: list[dict[str, Any]], n_folds: int = 5, seed: int = 42) -> dict[str, Any]:
    """
    Zero-data 5-fold stratified out-of-fold TF-IDF (word unigrams + bigrams) + class-balanced
    L2-regularized linear adversary trained ONLY on `task_public['prompt_claim']`.
    """
    public_texts = [make_public_task(t)["prompt_claim"] for t in tasks]
    y = np.array([1 if t["ground_truth_verdict"] == "PASS_SIGNAL" else 0 for t in tasks], dtype=np.int64)
    n = len(y)

    def _tokenize(txt: str) -> list[str]:
        toks = re.findall(r"[a-z0-9_]+", txt.lower())
        bigrams = [f"{toks[i]}_{toks[i + 1]}" for i in range(len(toks) - 1)]
        return toks + bigrams

    docs = [_tokenize(txt) for txt in public_texts]
    rng = np.random.default_rng(seed)
    pos_idx = rng.permutation(np.where(y == 1)[0])
    neg_idx = rng.permutation(np.where(y == 0)[0])
    pos_folds = np.array_split(pos_idx, n_folds)
    neg_folds = np.array_split(neg_idx, n_folds)

    oof_pred = np.zeros(n, dtype=np.int64)
    for pf, nf in zip(pos_folds, neg_folds):
        te = np.concatenate([pf, nf])
        tr_mask = np.ones(n, dtype=bool)
        tr_mask[te] = False
        tr_idx = np.where(tr_mask)[0]

        # Build vocabulary & IDF strictly inside training fold (no leakage!)
        df_counts: dict[str, int] = {}
        for i in tr_idx:
            for tok in set(docs[i]):
                df_counts[tok] = df_counts.get(tok, 0) + 1
        vocab_tokens = sorted(tok for tok, c in df_counts.items() if c >= 2)
        vocab = {tok: j for j, tok in enumerate(vocab_tokens)}
        if not vocab:
            oof_pred[te] = 0
            continue

        n_tr = len(tr_idx)
        idf = np.array([math.log((1.0 + n_tr) / (1.0 + df_counts[tok])) + 1.0 for tok in vocab_tokens], dtype=np.float64)

        def _vectorize(indices: np.ndarray) -> np.ndarray:
            mat = np.zeros((len(indices), len(vocab)), dtype=np.float64)
            for r, idx_doc in enumerate(indices):
                for tok in docs[idx_doc]:
                    j = vocab.get(tok)
                    if j is not None:
                        mat[r, j] += 1.0
            mat *= idf[None, :]
            norms = np.linalg.norm(mat, axis=1, keepdims=True)
            return mat / np.maximum(norms, 1e-12)

        X_tr = _vectorize(tr_idx)
        X_te = _vectorize(te)
        y_tr = y[tr_idx]
        # Class-balanced weighted ridge targeting BalAcc rather than majority class
        w_pos = 0.5 / max(int(np.sum(y_tr == 1)), 1)
        w_neg = 0.5 / max(int(np.sum(y_tr == 0)), 1)
        sw = np.where(y_tr == 1, w_pos, w_neg) * len(y_tr)
        y_signed = 2.0 * y_tr.astype(np.float64) - 1.0
        Xa = np.column_stack([np.ones(len(tr_idx)), X_tr])
        Xte_a = np.column_stack([np.ones(len(te)), X_te])
        reg = np.eye(Xa.shape[1]) * 4.0
        reg[0, 0] = 0.0
        coef = np.linalg.solve((Xa * sw[:, None]).T @ Xa + reg, (Xa * sw[:, None]).T @ y_signed)
        oof_pred[te] = (Xte_a @ coef > 0.0).astype(np.int64)

    return binary_metrics(y, oof_pred)


def run_anti_triviality_audit() -> dict[str, Any]:
    """Verify dummy baselines AND zero-data text-leakage adversaries stay near chance while Guarded exceeds 0.95."""
    tasks = build_task_registry()
    datasets = {t["task_id"]: generate_task_dataset(t) for t in tasks}
    cache: dict[str, dict[str, Any]] = {}

    # 1. Verify zero spoiler regex hits across all 100 blind prompt_claim strings
    spoiler_hits: list[tuple[str, str]] = []
    for t in tasks:
        m = SPOILER_TEXT_REGEX.search(t["prompt_claim"])
        if m:
            spoiler_hits.append((t["task_id"], m.group(0)))
    assert not spoiler_hits, f"Spoiler leakage detected in prompt_claim: {spoiler_hits}"

    res_rej = grade_solver("Always_Reject_Dummy", always_reject_dummy, tasks, datasets)
    res_pas = grade_solver("Always_Pass_Dummy", always_pass_dummy, tasks, datasets)
    res_kw = grade_solver("Text_Keyword_Regex_Adversary", text_keyword_regex_adversary, tasks, datasets)
    res_tfidf = run_text_tfidf_oof_adversary(tasks)
    res_grd = grade_solver("Guarded_SkyAllSci_Solver", make_layer_solver("Guarded_SkyAllSci_Solver", cache), tasks, datasets)

    assert res_rej["overall"]["balanced_accuracy"] == 0.5 and res_rej["overall"]["mcc"] == 0.0
    assert res_pas["overall"]["balanced_accuracy"] == 0.5 and res_pas["overall"]["mcc"] == 0.0
    assert res_kw["overall"]["balanced_accuracy"] < 0.65 and abs(res_kw["overall"]["mcc"]) < 0.30, (
        f"Text keyword regex adversary leaked signal: {res_kw['overall']}"
    )
    assert res_tfidf["balanced_accuracy"] < 0.65 and abs(res_tfidf["mcc"]) < 0.30, (
        f"Text TF-IDF 5-fold adversary leaked signal from prompt_claim alone: {res_tfidf}"
    )
    assert res_grd["overall"]["balanced_accuracy"] >= 0.95 and res_grd["overall"]["mcc"] >= 0.95, (
        f"Guarded solver failed anti-triviality bar: {res_grd['overall']} | errors={res_grd['error_taxonomy']}"
    )
    return {
        "Always_Reject_Dummy": res_rej["overall"],
        "Always_Pass_Dummy": res_pas["overall"],
        "Text_Keyword_Regex_Adversary": res_kw["overall"],
        "Text_TFIDF_5Fold_Adversary": res_tfidf,
        "Guarded_SkyAllSci_Solver": res_grd["overall"],
        "spoiler_regex_hits": len(spoiler_hits),
        "anti_triviality_passed": True,
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--verify-zero-stubs", action="store_true")
    ap.add_argument("--anti-triviality", action="store_true")
    args = ap.parse_args()

    tasks = build_task_registry()
    assert len(TASK_ANALYZERS) == len(tasks) == 100
    if args.verify_zero_stubs or not args.anti_triviality:
        print(f"Zero-stub check PASS: {len(TASK_ANALYZERS)}/100 explicit quantitative analyzers registered.")
    if args.anti_triviality or not args.verify_zero_stubs:
        audit = run_anti_triviality_audit()
        print("Anti-Triviality & Zero-Data Text-Leakage Audit PASS:")
        for name in (
            "Always_Reject_Dummy",
            "Always_Pass_Dummy",
            "Text_Keyword_Regex_Adversary",
            "Text_TFIDF_5Fold_Adversary",
            "Guarded_SkyAllSci_Solver",
        ):
            m = audit[name]
            print(f"  {name:30s} Acc={m['accuracy']:.3f}  BalAcc={m['balanced_accuracy']:.3f}  F1={m['f1_signal']:.3f}  MCC={m['mcc']:+.3f}  FPR_traps={m['fpr_on_traps']:.3f}  FNR_sig={m['fnr_on_signals']:.3f}")


if __name__ == "__main__":
    main()
