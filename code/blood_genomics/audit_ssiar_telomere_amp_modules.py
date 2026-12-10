#!/usr/bin/env python3
"""
Wave A1: Blind 6-Laboratory (N = 709) Audit of Newly Cataloged SSIAR Molecular Claims
=====================================================================================
Independently tests the molecular/pathway claims surfaced by the SSIAR 258-study audit
against our portable 11,045-gene 5-cohort longitudinal REML + 6th chronic SSM+SKY cohort
(`data/blood_genomics/gene_level_5cohort_REML_meta.csv.gz`), using 10,000-draw matched-size
gene-set permutations from the 11,045-gene background (preventing global-shift inflation)
and Benjamini-Hochberg FDR across tested modules.

Modules tested:
  1. Telomere Maintenance & Shelterin Complex (Mony et al. 2024, PMID 39715566)
  2. Antioxidant / SOD / Glutathione / NRF2 Axis (Bhaskar 2023 PMID 37546047; Sharma 2008 PMID 18222135; Sethi 2026 PMID 42874820)
  3. Pro-Inflammatory NF-kB / TLR / Inflammasome Axis (Bhaskar 2023 PMID 37546047; Ramamoorthy 2020 PMID 32064220)
  4. Anti-Inflammatory Resolution & PPAR-gamma / NF-kB Brakes (Ramamoorthy 2020 PMID 32064220)
  5. Cytoskeletal Reorganization Module (Mony et al. 2025, 10.1016/j.bbii.2025.100109 Day-30 pathway)
  6. Gut-Brain Mucosal Barrier & IBS/IBD Axis (PMID 33583685 & JAPI 2025 <-> GSE66824 IBS/IBD cohort)
  7. Positive Calibration Control: Canonical Type-I IFN Antiviral Axis
"""
from __future__ import annotations

import csv
import gzip
import json
import math
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
REML_CSV = ROOT / "data" / "blood_genomics" / "gene_level_5cohort_REML_meta.csv.gz"
OUT_JSON = ROOT / "data" / "blood_genomics" / "ssiar_molecular_modules_audit_N709.json"

MODULES = {
    "telomere_shelterin_Mony2024": {
        "source_claim": "Mony et al. 2024 (PMID 39715566, N=11 pilot): telomere elongation & telomere maintenance gene shifts after SKY",
        "expected_direction": "UP",
        "genes": [
            "TERT", "TERF1", "TERF2", "POT1", "TINF2", "ACD", "TERF2IP", "DKC1",
            "NHP2", "NOP10", "GAR1", "PARP1", "WRN", "BLM", "ATM", "ATR",
            "SIRT1", "SIRT6", "NBN", "MRE11", "RAD50", "XRCC5", "XRCC6", "PINX1",
            "CTC1", "STN1", "TEN1", "RTEL1",
        ],
    },
    "antioxidant_sod_nrf2_Bhaskar2023_Sharma2008": {
        "source_claim": "Bhaskar 2023 (PMID 37546047, N=97 SKY+AMP), Sharma 2008 (PMID 18222135), Sethi 2026 (PMID 42874820): antioxidant / SOD / glutathione upregulation",
        "expected_direction": "UP",
        "genes": [
            "SOD1", "SOD2", "CAT", "GPX1", "GPX4", "GSR", "GCLC", "GCLM",
            "TXN", "TXNRD1", "PRDX1", "PRDX2", "PRDX5", "HMOX1", "NQO1",
            "NFE2L2", "KEAP1", "BCL2", "GSTP1", "GSTA4", "GSTM1", "SQSTM1",
        ],
    },
    "proinflammatory_nfkb_tlr_Bhaskar2023_Ramamoorthy2020": {
        "source_claim": "Bhaskar 2023 (PMID 37546047) & Ramamoorthy 2020 (PMID 32064220, N=90): NF-kB & pro-inflammatory cytokine downregulation",
        "expected_direction": "DOWN",
        "genes": [
            "IL1B", "IL6", "TNF", "NFKB1", "NFKB2", "RELA", "RELB", "PTGS2",
            "CXCL8", "CCL2", "TLR2", "TLR4", "NLRP3", "CASP1", "MYD88", "IL1R1",
            "FOS", "JUN", "EGR1", "MMP9",
        ],
    },
    "pparg_nfkb_brakes_strict_out_of_sample": {
        "source_claim": "Ramamoorthy 2020 (PMID 32064220): strict out-of-sample PPAR-gamma & canonical NF-kB brake panel (EXCLUDING prior hits PARP10 & SMYD5 to prevent circularity)",
        "expected_direction": "UP",
        "genes": [
            "PPARG", "PPARA", "PPARD", "RXRA", "NFKBIA", "NFKBIB", "NFKBIE",
            "TNFAIP3", "SOCS1", "SOCS3", "IL10", "CYLD",
        ],
    },
    "pparg_nfkb_brakes_incl_PARP10_SMYD5": {
        "source_claim": "Extended NF-kB brake panel combining Ramamoorthy 2020 PPAR-gamma/IkB brakes with our prior REML hits PARP10 & SMYD5",
        "expected_direction": "UP",
        "genes": [
            "PPARG", "PPARA", "PPARD", "RXRA", "NFKBIA", "NFKBIB", "NFKBIE",
            "TNFAIP3", "SOCS1", "SOCS3", "IL10", "CYLD", "PARP10", "SMYD5",
        ],
    },
    "cytoskeletal_reorg_Mony2025_Day30": {
        "source_claim": "Mony et al. 2025 (10.1016/j.bbii.2025.100109): Day-30 SKY novice blood transcriptome cytoskeletal reorganization (44 DEGs)",
        "expected_direction": "SHIFT",
        "genes": [
            "ACTB", "ACTG1", "ACTN1", "ACTN4", "ARPC2", "ARPC3", "CFL1", "PFN1",
            "VCL", "TLN1", "MYH9", "MYL12A", "RHOA", "RAC1", "CDC42", "ROCK1",
            "ROCK2", "TUBA1B", "TUBB", "VIM", "FLNA", "MSN", "EZR", "RDX",
        ],
    },
    "gut_brain_mucosal_VAM2021_FD2025": {
        "source_claim": "Gut-Health Meditation (PMID 33583685 GIQLI & JAPI 2025 FD RCT) bridged to GSE66824 IBS/IBD blood transcriptome",
        "expected_direction": "DOWN_INFLAM_UP_BARRIER",
        "genes": [
            "TLR2", "TLR4", "NOD2", "NFKB1", "IL1B", "TNF", "S100A8", "S100A9",
            "S100A12", "LCN2", "MPO", "DEFA4", "IL10", "TGFB1", "FOXP3", "PPARG",
            "TJP1", "OCLN", "CLDN1", "CRH", "NR3C1",
        ],
    },
    "positive_control_type1_ifn": {
        "source_claim": "Internal calibration control: canonical Type-I IFN antiviral module (must score strongly UP)",
        "expected_direction": "UP",
        "genes": [
            "XAF1", "ISG15", "IFITM3", "IFI44", "IFI44L", "IFIT1", "IFIT2", "IFIT3",
            "MX1", "MX2", "OAS1", "OAS2", "OAS3", "STAT1", "IRF7", "RSAD2",
        ],
    },
}


def bh_fdr(pvals: list[float]) -> list[float]:
    n = len(pvals)
    order = np.argsort(pvals)
    q = np.empty(n, dtype=float)
    prev = 1.0
    for rank in range(n - 1, -1, -1):
        idx = order[rank]
        val = min(prev, pvals[idx] * n / (rank + 1))
        q[idx] = val
        prev = val
    return [float(x) for x in q]


def main() -> None:
    rows = {}
    all_z = []
    all_g = []
    all_t668 = []
    all_t447 = []
    all_t348 = []
    with gzip.open(REML_CSV, "rt") as f:
        for r in csv.DictReader(f):
            sym = r["symbol"].strip().upper()
            entry = {
                "symbol": sym,
                "hedges_g_RE": float(r["hedges_g_RE"]),
                "se_RE": float(r["se_RE"]),
                "Z_RE": float(r["Z_RE"]),
                "p_RE": float(r["p_RE"]),
                "fdr_RE": float(r["fdr_RE"]),
                "I2_pct": float(r["I2_pct"]),
                "cohorts_same_sign_of_5": int(r["cohorts_same_sign_of_5"]),
                "loco_max_p": float(r["loco_max_p"]),
                "loco_sign_stable": r["loco_sign_stable"] == "True",
                "t_G174": float(r["t_G174"]),
                "t_G447_SKY": float(r["t_G447_SKY"]),
                "t_G10041": float(r["t_G10041"]),
                "t_G66824": float(r["t_G66824"]),
                "t_G252_twins": float(r["t_G252_twins"]),
                "t_G348_chronic": float(r["t_G348_chronic"]) if r["t_G348_chronic"] not in ("", "NA", "nan", "None") else None,
            }
            rows[sym] = entry
            all_z.append(entry["Z_RE"])
            all_g.append(entry["hedges_g_RE"])
            all_t668.append(entry["t_G66824"])
            all_t447.append(entry["t_G447_SKY"])
            if entry["t_G348_chronic"] is not None:
                all_t348.append(entry["t_G348_chronic"])

    bg_z = np.array(all_z, dtype=float)
    bg_g = np.array(all_g, dtype=float)
    bg_t668 = np.array(all_t668, dtype=float)
    bg_t447 = np.array(all_t447, dtype=float)
    bg_t348 = np.array(all_t348, dtype=float)
    rng = np.random.default_rng(20261210)
    n_perm = 10000

    results = {}
    perm_p_list = []
    mod_keys = list(MODULES.keys())

    for key in mod_keys:
        spec = MODULES[key]
        found = [rows[g] for g in spec["genes"] if g in rows]
        missing = [g for g in spec["genes"] if g not in rows]
        k = len(found)
        zs = np.array([x["Z_RE"] for x in found], dtype=float)
        gs = np.array([x["hedges_g_RE"] for x in found], dtype=float)
        t668 = np.array([x["t_G66824"] for x in found], dtype=float)
        t447 = np.array([x["t_G447_SKY"] for x in found], dtype=float)
        t348 = np.array([x["t_G348_chronic"] for x in found if x["t_G348_chronic"] is not None], dtype=float)

        obs_mean_z = float(np.mean(zs))
        obs_stouffer_z = float(np.sum(zs) / math.sqrt(k))
        obs_mean_g = float(np.mean(gs))
        obs_mean_t668 = float(np.mean(t668))
        obs_mean_t447 = float(np.mean(t447))
        obs_mean_t348 = float(np.mean(t348)) if len(t348) else None

        # 10,000 matched-size random gene-set permutations from the 11,045-gene background
        idx = rng.integers(0, len(bg_z), size=(n_perm, k))
        null_mean_z = bg_z[idx].mean(axis=1)
        null_t668 = bg_t668[idx].mean(axis=1)
        null_t447 = bg_t447[idx].mean(axis=1)
        p_two_sided = float((np.sum(np.abs(null_mean_z - bg_z.mean()) >= abs(obs_mean_z - bg_z.mean())) + 1) / (n_perm + 1))
        p_t668 = float((np.sum(np.abs(null_t668 - bg_t668.mean()) >= abs(obs_mean_t668 - bg_t668.mean())) + 1) / (n_perm + 1))
        p_t447 = float((np.sum(np.abs(null_t447 - bg_t447.mean()) >= abs(obs_mean_t447 - bg_t447.mean())) + 1) / (n_perm + 1))
        if obs_mean_t348 is not None and len(t348) > 0:
            idx3 = rng.integers(0, len(bg_t348), size=(n_perm, len(t348)))
            null_t348 = bg_t348[idx3].mean(axis=1)
            p_t348 = float((np.sum(np.abs(null_t348 - bg_t348.mean()) >= abs(obs_mean_t348 - bg_t348.mean())) + 1) / (n_perm + 1))
        else:
            p_t348 = None

        perm_p_list.append(p_two_sided)

        # Classify honest verdict
        exp_dir = spec["expected_direction"]
        sig = p_two_sided < 0.05
        if exp_dir == "UP":
            verdict = "CONFIRMED_UP" if (sig and obs_mean_z > 0) else ("OPPOSITE_SIGN" if (sig and obs_mean_z < 0) else "NULL_IN_N709_BLOOD")
        elif exp_dir == "DOWN":
            verdict = "CONFIRMED_DOWN" if (sig and obs_mean_z < 0) else ("OPPOSITE_SIGN" if (sig and obs_mean_z > 0) else "NULL_IN_N709_BLOOD")
        else:
            verdict = "SIGNIFICANT_SHIFT" if sig else "NULL_IN_N709_BLOOD"

        genes_sorted = sorted(found, key=lambda x: abs(x["Z_RE"]), reverse=True)
        results[key] = {
            "source_claim": spec["source_claim"],
            "expected_direction": exp_dir,
            "verdict": verdict,
            "n_genes_in_panel": len(spec["genes"]),
            "n_genes_measured_in_11045": k,
            "missing_from_11045": missing,
            "mean_REML_hedges_g": round(obs_mean_g, 4),
            "mean_REML_Z": round(obs_mean_z, 4),
            "stouffer_Z": round(obs_stouffer_z, 3),
            "perm_p_two_sided_10k": round(p_two_sided, 5),
            "n_genes_up_REML": int(np.sum(zs > 0)),
            "n_genes_down_REML": int(np.sum(zs < 0)),
            "n_genes_nominal_p05": int(sum(1 for x in found if x["p_RE"] < 0.05)),
            "cohort_GSE66824_IBS_mean_t": round(obs_mean_t668, 4),
            "cohort_GSE66824_IBS_perm_p": round(p_t668, 5),
            "cohort_GSE44777_Oslo_SKY_mean_t": round(obs_mean_t447, 4),
            "cohort_GSE44777_Oslo_SKY_perm_p": round(p_t447, 5),
            "cohort_GSE348248_chronic_SKY_mean_t": round(obs_mean_t348, 4) if obs_mean_t348 is not None else None,
            "cohort_GSE348248_chronic_SKY_perm_p": round(p_t348, 5) if p_t348 is not None else None,
            "top_genes": [
                {
                    "symbol": x["symbol"],
                    "hedges_g_RE": round(x["hedges_g_RE"], 4),
                    "Z_RE": round(x["Z_RE"], 3),
                    "p_RE": round(x["p_RE"], 6),
                    "I2_pct": round(x["I2_pct"], 1),
                    "cohorts_same_sign_of_5": x["cohorts_same_sign_of_5"],
                    "t_G447_SKY": round(x["t_G447_SKY"], 2),
                    "t_G66824_IBS": round(x["t_G66824"], 2),
                    "t_G348_chronic": round(x["t_G348_chronic"], 2) if x["t_G348_chronic"] is not None else None,
                }
                for x in genes_sorted[:8]
            ],
        }

    # BH-FDR across the 6 SSIAR hypothesis modules (excluding calibration positive control)
    hyp_keys = [k for k in mod_keys if k != "positive_control_type1_ifn"]
    fdrs = bh_fdr([results[k]["perm_p_two_sided_10k"] for k in hyp_keys])
    for k, q in zip(hyp_keys, fdrs):
        results[k]["bh_fdr_across_6_ssiar_modules"] = round(q, 5)

    out = {
        "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "background_n_shared_genes": len(rows),
        "background_mean_Z_RE": round(float(bg_z.mean()), 4),
        "background_mean_t_GSE66824": round(float(bg_t668.mean()), 4),
        "background_mean_t_GSE44777": round(float(bg_t447.mean()), 4),
        "background_mean_t_GSE348248": round(float(bg_t348.mean()), 4),
        "n_permutations": n_perm,
        "modules": results,
    }
    OUT_JSON.write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")

    print("=== WAVE A1: BLIND N=709 AUDIT OF NEW SSIAR MOLECULAR CLAIMS ===")
    for k, v in results.items():
        fdr_str = f"FDR={v.get('bh_fdr_across_6_ssiar_modules', 'ctrl')}"
        print(
            f"  {k:50s} | k={v['n_genes_measured_in_11045']:2d} | meanZ={v['mean_REML_Z']:+.3f} "
            f"| StoufferZ={v['stouffer_Z']:+.2f} | perm_p={v['perm_p_two_sided_10k']:.5f} ({fdr_str}) "
            f"| G668_IBS={v['cohort_GSE66824_IBS_mean_t']:+.2f}(p={v['cohort_GSE66824_IBS_perm_p']:.4f}) "
            f"| G348_chr={v['cohort_GSE348248_chronic_SKY_mean_t']}(p={v['cohort_GSE348248_chronic_SKY_perm_p']}) "
            f"=> {v['verdict']}"
        )
        top3 = ", ".join(f"{g['symbol']}(Z={g['Z_RE']:+.2f},p={g['p_RE']:.4f})" for g in v["top_genes"][:4])
        print(f"      top4: {top3}")
    print(f"Saved: {OUT_JSON}")


if __name__ == "__main__":
    main()
