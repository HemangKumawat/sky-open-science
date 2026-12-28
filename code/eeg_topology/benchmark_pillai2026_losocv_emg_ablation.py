#!/usr/bin/env python3
"""
Wave D1: Leakage-Free LOSO-CV EMG-Ablation & Cartan-DEC Benchmark (Auditing Pillai et al. 2026)
===============================================================================================
Directly benchmarks the subject-independent EEG machine-learning paradigm of Pillai et al. 2026
(bioRxiv 10.64898/2026.03.09.710276: ~89% LOSO-CV STFT MLP accuracy on pre/post SKY EEG)
across N = 122 real human EEG recordings (OpenNeuro ds003969 N=98, 392 blocks = 79.6 h;
OpenNeuro ds001787 N=24 Toulouse experts vs novices) under strict Guard G11/G18 controls:

  Feature Ablation Arms (all scaled strictly inside each LOSO-CV training fold — zero leakage):
    1. Full_Spectral_With_Gamma_EMG (1-90 Hz + coherence)   [Pillai-style broadband STFT proxy]
    2. EMG_Ablated_Cortical_Sub30Hz (1-30 Hz only, G18)     [Strips 30-90 Hz facial/jaw EMG]
    3. HighFreq_Gamma_EMG_Only (30-90 Hz only)              [Measures pure peripheral/EMG signal]
    4. Cartan_DEC_Topology_Only (PGD, vortex, flux, E_dir)  [Reference-gauge-invariant waves]
    5. Combined_Cortical_Plus_Cartan_DEC (<30 Hz + DEC)     [EMG-free cortical + topology]

  Evaluated on TWO tasks:
    - Task A (Within-Subject Meditation vs Mind-Wandering State, ds003969 N=98, 392 blocks,
      LOSO-CV by participant_id, stratified into Meditator group vs Control group!)
    - Task B (Between-Subject Expert vs Novice/Control Group, ds003969 N=98 & ds001787 N=24,
      with age-confound audit on ds001787 where age alone separates groups by 8.9 years!)
"""
from __future__ import annotations

import json
import sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
from sklearn.impute import SimpleImputer
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import balanced_accuracy_score, roc_auc_score
from sklearn.model_selection import LeaveOneGroupOut, StratifiedGroupKFold, StratifiedKFold
from sklearn.neural_network import MLPClassifier
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler

ROOT = Path(__file__).resolve().parents[2]
OUT_JSON = ROOT / "data" / "eeg_topology" / "pillai2026_losocv_emg_ablation_N122.json"

FEAT_SETS = {
    "1_full_spectral_incl_gamma_emg": [
        "log_delta_cpo", "log_theta_cpo", "log_alpha_cpo", "log_beta_cpo",
        "log_gamma_cpo", "log_gamma_midline", "log_gamma_ft",
        "log_emg_60_90_cpo", "log_emg_60_90_midline", "log_emg_60_90_ft",
        "interhemi_coh_alpha", "interhemi_coh_theta", "lzc_1_45_cpo", "aperiodic_beta_cpo",
    ],
    "2_emg_ablated_cortical_sub30hz": [
        "log_delta_cpo", "log_theta_cpo", "log_alpha_cpo", "log_beta_cpo",
        "interhemi_coh_alpha", "interhemi_coh_theta", "lzc_1_30_cpo",
        "spectral_entropy_cpo", "iaf_hz_cpo", "osc_alpha_peak_cpo",
    ],
    "3_highfreq_gamma_emg_only_30_90hz": [
        "log_gamma_cpo", "log_gamma_midline", "log_gamma_ft",
        "log_emg_60_90_cpo", "log_emg_60_90_midline", "log_emg_60_90_ft",
    ],
    "4_cartan_dec_topology_only": [
        "vortex_density_theta", "vortex_chirality_theta", "dec_dirichlet_energy_theta", "pgd_theta", "ap_flux_theta", "lr_flux_theta",
        "vortex_density_alpha", "vortex_chirality_alpha", "dec_dirichlet_energy_alpha", "pgd_alpha", "ap_flux_alpha", "lr_flux_alpha",
        "vortex_density_beta", "vortex_chirality_beta", "dec_dirichlet_energy_beta", "pgd_beta", "ap_flux_beta", "lr_flux_beta",
    ],
    "5_emg_free_cortical_plus_cartan_dec": [
        "log_delta_cpo", "log_theta_cpo", "log_alpha_cpo", "log_beta_cpo",
        "interhemi_coh_alpha", "interhemi_coh_theta", "lzc_1_30_cpo",
        "vortex_density_theta", "pgd_theta", "ap_flux_theta",
        "vortex_density_alpha", "pgd_alpha", "ap_flux_alpha",
        "vortex_density_beta", "pgd_beta", "ap_flux_beta",
    ],
}


def load_merged_ds003969(feat_p: Path, dec_p: Path) -> list[dict]:
    feats = {}
    for ln in feat_p.read_text().splitlines():
        r = json.loads(ln)
        if r.get("ok"):
            feats[(r["participant_id"], r["task"])] = r
    merged = []
    for ln in dec_p.read_text().splitlines():
        d = json.loads(ln)
        if not d.get("ok"):
            continue
        k = (d["participant_id"], d["task"])
        if k in feats:
            m = dict(feats[k])
            m.update(d)
            merged.append(m)
    return merged


def load_merged_ds001787(feat_p: Path, dec_p: Path) -> list[dict]:
    feats = {}
    for ln in feat_p.read_text().splitlines():
        r = json.loads(ln)
        if r.get("status") == "ok" or r.get("ok"):
            feats[r["participant_id"]] = r
    merged = []
    for ln in dec_p.read_text().splitlines():
        d = json.loads(ln)
        if not d.get("ok"):
            continue
        pid = d["participant_id"]
        if pid in feats:
            m = dict(feats[pid])
            m.update(d)
            merged.append(m)
    return merged


def eval_loso_task(rows: list[dict], cols: list[str], y: np.ndarray, groups: np.ndarray) -> dict:
    X = np.array([[float(r.get(c)) if r.get(c) is not None else np.nan for c in cols] for r in rows], dtype=float)
    logo = LeaveOneGroupOut()
    out = {}
    for mname, clf in [
        ("logistic_L2", LogisticRegression(C=0.5, max_iter=1000, class_weight="balanced", random_state=20261210)),
        ("mlp_pillai_style", MLPClassifier(hidden_layer_sizes=(32, 16), alpha=0.5, max_iter=400, random_state=20261210)),
    ]:
        preds = np.zeros(len(y), dtype=int)
        probs = np.zeros(len(y), dtype=float)
        for tr, te in logo.split(X, y, groups):
            pipe = Pipeline([
                ("imp", SimpleImputer(strategy="median")),
                ("sc", StandardScaler()),
                ("clf", clf),
            ])
            pipe.fit(X[tr], y[tr])
            preds[te] = pipe.predict(X[te])
            probs[te] = pipe.predict_proba(X[te])[:, 1]
        out[mname] = {
            "balanced_accuracy": round(float(balanced_accuracy_score(y, preds)), 4),
            "roc_auc": round(float(roc_auc_score(y, probs)), 4),
        }
    return out


def eval_cv_between_subject(rows: list[dict], cols: list[str], y: np.ndarray, groups: np.ndarray) -> dict:
    """Subject-disjoint cross-validation for between-subject classification.

    Uses StratifiedGroupKFold whenever any participant contributes multiple blocks (e.g., ds003969
    196 meditation blocks across 98 participants) and asserts zero participant overlap between
    train and test folds on every split.
    """
    X = np.array([[float(r.get(c)) if r.get(c) is not None else np.nan for c in cols] for r in rows], dtype=float)
    n_unique_groups = len(set(groups.tolist()))
    if n_unique_groups < len(groups):
        min_cls_groups = int(min(len(set(groups[y == 0].tolist())), len(set(groups[y == 1].tolist()))))
        splitter = StratifiedGroupKFold(n_splits=min(6, min_cls_groups), shuffle=True, random_state=20261210)
        splits = list(splitter.split(X, y, groups))
    else:
        splitter = StratifiedKFold(
            n_splits=min(6, int(min(np.sum(y == 0), np.sum(y == 1)))),
            shuffle=True,
            random_state=20261210,
        )
        splits = list(splitter.split(X, y))

    for tr, te in splits:
        overlap = set(groups[tr].tolist()) & set(groups[te].tolist())
        if overlap:
            raise AssertionError(f"Subject leakage detected across CV folds: {sorted(overlap)[:5]}")

    out = {}
    for mname, clf in [
        ("logistic_L2", LogisticRegression(C=0.5, max_iter=1000, class_weight="balanced", random_state=20261210)),
        ("mlp_pillai_style", MLPClassifier(hidden_layer_sizes=(32, 16), alpha=0.5, max_iter=400, random_state=20261210)),
    ]:
        preds = np.zeros(len(y), dtype=int)
        probs = np.zeros(len(y), dtype=float)
        for tr, te in splits:
            pipe = Pipeline([
                ("imp", SimpleImputer(strategy="median")),
                ("sc", StandardScaler()),
                ("clf", clf),
            ])
            pipe.fit(X[tr], y[tr])
            preds[te] = pipe.predict(X[te])
            probs[te] = pipe.predict_proba(X[te])[:, 1]
        out[mname] = {
            "balanced_accuracy": round(float(balanced_accuracy_score(y, preds)), 4),
            "roc_auc": round(float(roc_auc_score(y, probs)), 4),
        }
    return out


def main() -> None:
    eeg_dir = Path(sys.argv[1])
    rows98 = load_merged_ds003969(eeg_dir / "ds003969_features_ALL98.jsonl", eeg_dir / "ds003969_cartan_dec_ALL98.jsonl")
    rows24 = load_merged_ds001787(eeg_dir / "ds001787_features_N24.jsonl", eeg_dir / "ds001787_cartan_dec_N24.jsonl")
    print(f"Loaded merged EEG+Cartan-DEC tables: ds003969={len(rows98)} blocks ({len({r['participant_id'] for r in rows98})} subj), ds001787={len(rows24)} subj")

    # Inspect distinct task & group names
    tasks = sorted({r["task"] for r in rows98})
    groups_set = sorted({r["group"] for r in rows98})
    print("  ds003969 tasks:", tasks, "| groups:", groups_set)

    # Task A1: Within-subject Meditation (`med`) vs Instructed Mind-Wandering (`think1`/`think2`/`think3`) across ALL 98 subjects (LOSO-CV!)
    # Identify meditation task robustly (`med` in task name)
    y_state_all = np.array([1 if "med" in r["task"].lower() else 0 for r in rows98], dtype=int)
    g_subj_all = np.array([r["participant_id"] for r in rows98])

    # Also split by tradition: Experienced Meditators vs Control subjects (exact Pillai 2026 intervention vs control check!)
    med_rows = [r for r in rows98 if r["group"].lower() != "ctr"]
    ctr_rows = [r for r in rows98 if r["group"].lower() == "ctr"]
    y_med = np.array([1 if "med" in r["task"].lower() else 0 for r in med_rows], dtype=int)
    g_med = np.array([r["participant_id"] for r in med_rows])
    y_ctr = np.array([1 if "med" in r["task"].lower() else 0 for r in ctr_rows], dtype=int)
    g_ctr = np.array([r["participant_id"] for r in ctr_rows])

    task_a_all = {}
    task_a_med_only = {}
    task_a_ctr_only = {}
    for fname, cols in FEAT_SETS.items():
        task_a_all[fname] = eval_loso_task(rows98, cols, y_state_all, g_subj_all)
        task_a_med_only[fname] = eval_loso_task(med_rows, cols, y_med, g_med)
        task_a_ctr_only[fname] = eval_loso_task(ctr_rows, cols, y_ctr, g_ctr)

    # Task B: Between-subject Expert vs Novice on ds001787 (N=24, 1 row/subject) WITH explicit Age-only baseline
    y24 = np.array([1 if str(r["group"]).lower().startswith("exp") else 0 for r in rows24], dtype=int)
    g24_sub = np.array([r["participant_id"] for r in rows24])
    task_b_toulouse = {}
    for fname, cols in FEAT_SETS.items():
        task_b_toulouse[fname] = eval_cv_between_subject(rows24, cols, y24, g24_sub)
    task_b_toulouse["0_age_only_confound_baseline"] = eval_cv_between_subject(rows24, ["age"], y24, g24_sub)

    # Task B2: Between-subject Experienced Meditators vs Controls during meditation blocks on ds003969 (N=98, 196 blocks)
    # Strictly grouped by participant_id via StratifiedGroupKFold so the 2 blocks/subject never leak across folds!
    med_block_98 = [r for r in rows98 if "med" in r["task"].lower()]
    y98_grp = np.array([1 if r["group"].lower() != "ctr" else 0 for r in med_block_98], dtype=int)
    g98_sub = np.array([r["participant_id"] for r in med_block_98])
    task_b_india = {}
    for fname, cols in FEAT_SETS.items():
        task_b_india[fname] = eval_cv_between_subject(med_block_98, cols, y98_grp, g98_sub)
    task_b_india["0_age_only_confound_baseline"] = eval_cv_between_subject(med_block_98, ["age"], y98_grp, g98_sub)

    out = {
        "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "benchmark_target": "Auditing Pillai et al. 2026 (bioRxiv 10.64898/2026.03.09.710276) LOSO-CV STFT MLP EEG classification under Guard G11/G18 EMG & age ablations",
        "cv_protocol": {
            "task_A": "LeaveOneGroupOut(groups=participant_id)",
            "task_B_india": "StratifiedGroupKFold(n_splits=6, groups=participant_id, zero_subject_overlap_asserted=True)",
            "task_B_toulouse": "StratifiedKFold(n_splits=6, 1_row_per_subject, zero_subject_overlap_asserted=True)",
        },
        "datasets": {
            "lab1_ds003969_India": {"n_blocks": len(rows98), "n_subjects": len(set(g_subj_all)), "n_meditators": len(set(g_med)), "n_controls": len(set(g_ctr))},
            "lab2_ds001787_Toulouse": {"n_subjects": len(rows24), "n_experts": int(np.sum(y24 == 1)), "n_novices": int(np.sum(y24 == 0))},
        },
        "task_A_within_subject_state_LOSO_CV_all98": task_a_all,
        "task_A_within_subject_state_LOSO_CV_meditators_only": task_a_med_only,
        "task_A_within_subject_state_LOSO_CV_controls_only": task_a_ctr_only,
        "task_B_between_subject_ds003969_India_N98": task_b_india,
        "task_B_between_subject_ds001787_Toulouse_N24": task_b_toulouse,
    }
    OUT_JSON.write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")

    print("\n=== TASK A: WITHIN-SUBJECT MEDITATION vs CONTROL STATE (LOSO-CV, ds003969 N=98) ===")
    for k in FEAT_SETS:
        a_lr = task_a_all[k]["logistic_L2"]
        a_mlp = task_a_all[k]["mlp_pillai_style"]
        m_mlp = task_a_med_only[k]["mlp_pillai_style"]
        c_mlp = task_a_ctr_only[k]["mlp_pillai_style"]
        print(f"  {k:38s} | All98 LR={a_lr['balanced_accuracy']:.3f}(AUC={a_lr['roc_auc']:.3f}) MLP={a_mlp['balanced_accuracy']:.3f}(AUC={a_mlp['roc_auc']:.3f}) | MedMLP={m_mlp['balanced_accuracy']:.3f} vs CtrMLP={c_mlp['balanced_accuracy']:.3f}")

    print("\n=== TASK B: BETWEEN-SUBJECT MEDITATOR vs CONTROL / EXPERT vs NOVICE ===")
    print("  [India ds003969 N=98]:")
    for k, v in task_b_india.items():
        print(f"    {k:38s} | LR bal_acc={v['logistic_L2']['balanced_accuracy']:.3f} (AUC={v['logistic_L2']['roc_auc']:.3f}) | MLP bal_acc={v['mlp_pillai_style']['balanced_accuracy']:.3f} (AUC={v['mlp_pillai_style']['roc_auc']:.3f})")
    print("  [Toulouse ds001787 N=24 — note 8.9y age gap!]:")
    for k, v in task_b_toulouse.items():
        print(f"    {k:38s} | LR bal_acc={v['logistic_L2']['balanced_accuracy']:.3f} (AUC={v['logistic_L2']['roc_auc']:.3f}) | MLP bal_acc={v['mlp_pillai_style']['balanced_accuracy']:.3f} (AUC={v['mlp_pillai_style']['roc_auc']:.3f})")
    print(f"Saved: {OUT_JSON}")


if __name__ == "__main__":
    main()
