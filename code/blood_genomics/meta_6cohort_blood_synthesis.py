#!/usr/bin/env python3
"""
6-Cohort (N=709 Human Blood Samples) Confound-Audited Meta-Analysis of Mind-Body & Breathwork Genomics
======================================================================================================
Combines exact 1,000-decoy-calibrated module statistics across 6 independent cohorts / labs:
  1. GSE174083 (UF/Indiana, N=388, 106 paired subjects: Intensive 8d Retreat T3-avg + 3-Month T4-avg + NegCtrl T2-T1)
  2. GSE44777  (Oslo, N=78, 10 crossover subjects: Acute 2h SKY vs Nature Walk DiD)
  3. GSE10041  (Harvard MGH, N=72: 8-week paired N2-N1 + Chronic daily M vs N1 leukocyte-adj)
  4. GSE66824  (Harvard MGH Clinical IBS+IBD, N=66, 33 paired patients: 9-week intervention)
  5. GSE252632 (UCSD Twins, N=47, 11 paired subjects: 7-day retreat)
  6. GSE348248 (SSIAR/NIMHANS/Delhi, N=58 QC-clean: Chronic 10-26 yr daily SSM+SKY vs controls, Model 2b)
"""
import pathlib
import json
import os
import numpy as np
from scipy import stats

RES_DIR = str(pathlib.Path(__file__).resolve().parents[2] / "data" / "blood_genomics")

c4 = json.load(open(os.path.join(RES_DIR, "4cohort_blood_triangulation_v2.json")))
c5 = json.load(open(os.path.join(RES_DIR, "gse10041_harvard_5th_cohort.json")))
c6 = json.load(open(os.path.join(RES_DIR, "gse66824_ibs_ibd_6th_cohort.json")))

MODULES = list(c4["modules_1000_decoys"]["G174_retreat_T3avg_FULL388"].keys())


def t_to_z(t_val, df):
    p = stats.t.sf(abs(t_val), df=df)
    z = stats.norm.isf(max(p, 1e-300))
    return float(np.sign(t_val) * z)


def stouffer(z_list, w_list=None):
    z = np.asarray(z_list, dtype=float)
    w = np.ones_like(z) if w_list is None else np.asarray(w_list, dtype=float)
    Z = float(np.sum(w * z) / np.sqrt(np.sum(w ** 2)))
    p = float(2.0 * stats.norm.sf(abs(Z)))
    return round(Z, 3), float(f"{p:.4g}")


arms = {
    "G174_retreat_8d":    (c4["modules_1000_decoys"]["G174_retreat_T3avg_FULL388"], 94, 95, "t_stat"),
    "G447_SKY_2h_RCT":    (c4["modules_1000_decoys"]["G447_acute_SKY_DiD"],         9, 10, "t_stat"),
    "G10041_8wk_paired":  (c5["modules"]["paired_8wk_N2_N1"],                      22, 23, "t"),
    "G66824_9wk_IBS_IBD": (c6["all"],                                              32, 33, "t"),
    "G252_twins_7d":      (c4["modules_1000_decoys"]["G252_twins_Day7_vs_Day0"],   10, 11, "t_stat"),
    "G174_3mo_carryover": (c4["modules_1000_decoys"]["G174_3month_T4avg_FULL388"], 74, 75, "t_stat"),
    "G10041_chronic_M":   (c5["modules"]["chronic_M_vs_N1_leuk_adj"],              40, 48, "t"),
    "G348_chronic_SKY":   (c4["modules_1000_decoys"]["G348_chronic_SKY_m2b"],      43, 58, "t"),
    "G174_NEGCTRL_T2T1":  (c4["modules_1000_decoys"]["G174_NEGCTRL_T2T1_FULL388"], 95, 96, "t_stat"),
}

LONGITUDINAL_ARMS = ["G174_retreat_8d", "G447_SKY_2h_RCT", "G10041_8wk_paired", "G66824_9wk_IBS_IBD", "G252_twins_7d"]
SUSTAINED_ARMS = ["G174_3mo_carryover", "G10041_8wk_paired", "G10041_chronic_M", "G66824_9wk_IBS_IBD"]
SUSTAINED_PLUS_348 = SUSTAINED_ARMS + ["G348_chronic_SKY"]

meta_out = {}
print("================ 6-COHORT (N=709) CONFOUND-AUDITED META-ANALYSIS ================")
hdr = f"{'Module':29s} | {'Longit(5) Z (p)':>18s} | {'Sust(4) Z (p)':>18s} | {'Sust+348 Z (p)':>18s} | {'NegCtrl(T2-T1)':>14s}"
print(hdr)
print("-" * len(hdr))
for mn in MODULES:
    def meta_group(arm_names):
        zs, ws, ts = [], [], []
        for a in arm_names:
            d, df, n_eff, tkey = arms[a]
            tv = float(d[mn][tkey])
            zs.append(t_to_z(tv, df))
            ws.append(np.sqrt(n_eff))
            ts.append(tv)
        zu, pu = stouffer(zs)
        zw, pw = stouffer(zs, ws)
        pos_frac = f"{sum(x > 0 for x in ts)}/{len(ts)}+"
        return {"Z_unweighted": zu, "p_unweighted": pu, "Z_n_weighted": zw, "p_n_weighted": pw, "signs": pos_frac, "per_arm_t": {a: round(t, 2) for a, t in zip(arm_names, ts)}}

    g_long = meta_group(LONGITUDINAL_ARMS)
    g_sust = meta_group(SUSTAINED_ARMS)
    g_s348 = meta_group(SUSTAINED_PLUS_348)
    neg = arms["G174_NEGCTRL_T2T1"][0][mn]
    meta_out[mn] = {
        "longitudinal_5_cohorts": g_long,
        "sustained_4_arms_excl_348": g_sust,
        "sustained_5_arms_incl_348": g_s348,
        "negative_control_T2_T1": {"t": neg["t_stat"], "decoy_p": neg["decoy_emp_p"]},
    }
    print(f"{mn:29s} | {g_long['Z_unweighted']:+5.2f}({g_long['p_unweighted']:8.3g}) | {g_sust['Z_unweighted']:+5.2f}({g_sust['p_unweighted']:8.3g}) | {g_s348['Z_unweighted']:+5.2f}({g_s348['p_unweighted']:8.3g}) | t={neg['t_stat']:+5.2f}({neg['decoy_emp_p']:.3f})")

out_path = os.path.join(RES_DIR, "6cohort_meta_N709.json")
with open(out_path, "w") as f:
    json.dump({"total_N_samples": 709, "n_cohorts": 6, "modules": meta_out}, f, indent=2)
print("\nSaved:", out_path)
