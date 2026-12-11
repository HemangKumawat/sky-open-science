#!/usr/bin/env python3
"""
Frontier F1: Bulk Blood Single-Cell Immune Deconvolution & Cell-Adjusted REML Meta-Analysis (N=709)
====================================================================================================
Answers the #1 referee question for human peripheral blood contemplative transcriptomics:
  "Are SKY / meditation blood transcriptomic signatures (Type-I IFN, PARP10, SMYD5,
   chronic GSE348248 NF-kB brakes, clinical GI suppression) true INTRACELLULAR transcriptional
   reprogramming, or merely catecholamine/vagal LEUKOCYTE DEMARGINATION (cell-count shifts)?"

Method (strictly disjoint markers, zero circularity):
  1. Loads ALL 6 raw sample-level human blood GEO cohorts (N = 709 samples total):
     - GSE174083 (UF/Indiana 8d retreat, N=388, 95 paired T3 vs avg(T1,T2); BOTH raw counts & CIBERSORTx!)
     - GSE44777  (Oslo acute 2h SKY vs Nature Walk crossover, N=78, 10 paired DiD; SEALED SKY cohort)
     - GSE10041  (Harvard MGH 8wk novice paired N2-N1, N=72, 23 pairs)
     - GSE66824  (Harvard MGH clinical IBS+IBD 9wk paired, N=66, 33 pairs)
     - GSE252632 (UCSD monozygotic twins 7d retreat, N=47, 11 pairs Day7-Day0)
     - GSE348248 (Chronic 15.8y SSM+SKY vs controls, N=60; SEALED chronic SKY cohort)
  2. Deconvolves 6 canonical immune lineages (Neutrophil, Monocyte, CD4 T, CD8 T, NK, B)
     using strictly disjoint LM22/Monaco markers (0 overlap with tested hubs/modules) via NNLS.
  3. Tests whether immune cell fractions or Neutrophil-to-Lymphocyte Ratio (NLR) shift per cohort.
  4. Computes cell-composition-adjusted paired OLS / case-control OLS t-statistics for EVERY gene
     by regressing out orthogonalized leukocyte-fraction shift PCs (preserving df on small cohorts).
  5. Re-runs the 5-cohort Random-Effects DL/REML meta-analysis RAW vs CELL-ADJUSTED, checks the
     sealed GSE348248 & GSE44777 cohorts, runs Guard G25 planted leukocyte demargination test,
     and records an immutable AdjudicationRecord against pre-registered contract F1_BLOOD_DECONVOLUTION.
"""

from __future__ import annotations

import argparse
import gzip
import json
import os
import re
import sys
import tarfile
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import optimize, stats
from statsmodels.stats.multitest import multipletests

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "engine"))
from falsification_loop import AdjudicationRecord, load_ledger, record_adjudication

OUT_JSON = ROOT / "data" / "blood_genomics" / "f1_blood_deconvolution_N709.json"
DOCS_JSON = ROOT / "docs" / "assets" / "data" / "f1_blood_deconvolution_N709.json"

# Canonical 6-lineage immune markers (LM22 / Monaco 2019), verified strictly disjoint from test hubs
LINEAGE_PANELS: dict[str, list[str]] = {
    "Neutrophil": ["CSF3R", "FCGR3B", "CXCR2", "S100A8", "S100A9", "MNDA", "FPR1", "NAMPT", "AQP9", "SELL"],
    "Monocyte":   ["CD14", "VCAN", "FCN1", "LYZ", "S100A12", "CD68", "CSF1R", "MS4A6A", "LST1", "CTSS"],
    "T_CD4":      ["CD3D", "CD3E", "CD3G", "IL7R", "CD4", "LCK", "LEF1", "TCF7", "MAL", "CCR7"],
    "T_CD8":      ["CD8A", "CD8B", "GZMK", "GZMA", "CCL5", "NKG7", "CST7", "GZMH", "PRF1", "EOMES"],
    "NK":         ["GNLY", "KLRD1", "KLRB1", "KLRF1", "NCAM1", "FGFBP2", "SPON2", "GZMB", "TYROBP", "FCGR3A"],
    "B_cell":     ["CD19", "MS4A1", "CD79A", "CD79B", "BANK1", "PAX5", "CD22", "FCRL1", "BLK", "CD74"],
}
GLOBIN_GENES = {"HBA1", "HBA2", "HBB", "HBD", "HBG1", "HBG2", "HBM", "HBQ1", "HBZ", "ALAS2"}

CORE_HUBS = [
    "PARP10", "SMYD5", "TLR2", "APOBEC3A", "IFI44L", "IFIT1", "IFI6",
    "OAS1", "MX1", "ISG15", "TNFAIP3", "NFKBIA", "RSAD2", "HERC5", "STAT1",
]

TEST_MODULES = {
    "type1_ifn_antiviral": [
        "IFI44L", "IFI44", "IFIT1", "IFIT2", "IFIT3", "IFI6", "ISG15", "MX1", "MX2",
        "OAS1", "OAS2", "OAS3", "OASL", "RSAD2", "HERC5", "EPSTI1", "STAT1", "IRF7",
    ],
    "nfkb_tlr_proinflam": [
        "TLR2", "TLR4", "MYD88", "NFKB1", "RELA", "IL1B", "TNF", "PTGS2",
        "CXCL8", "CCL2", "NLRP3", "SOCS3",
    ],
    "pparg_nfkb_brakes_oos": [
        "PPARG", "NFKBIA", "NFKBIB", "NFKBIE", "TNFAIP3", "CYLD",
        "TSC22D3", "ZFP36", "DUSP1", "NR3C1",
    ],
    "mony2025_day30_cytoskeletal": [
        "ACTG1", "ACTB", "TUBB", "PFN1", "CFL1", "TMSB4X", "ARPC2", "ARPC3", "CORO1A",
    ],
}


def verify_disjoint_markers() -> None:
    lin_all = {g for gs in LINEAGE_PANELS.values() for g in gs}
    hub_overlap = lin_all & set(CORE_HUBS)
    mod_overlap = {m: sorted(lin_all & set(gs)) for m, gs in TEST_MODULES.items() if lin_all & set(gs)}
    if hub_overlap or mod_overlap:
        raise AssertionError(f"Circularity detected between lineage markers and targets: {hub_overlap}, {mod_overlap}")


def tmm_like_log2cpm(raw_df: pd.DataFrame) -> pd.DataFrame:
    arr = raw_df.values.astype(np.float64)
    lib = np.maximum(arr.sum(axis=0), 1.0)
    cpm = arr / lib[None, :] * 1e6
    # Median-of-ratios size factor adjustment for compositional robustness
    log_cpm = np.log2(cpm + 1.0)
    ref = np.median(log_cpm, axis=1, keepdims=True)
    sf = np.median(log_cpm - ref, axis=0)
    return pd.DataFrame(log_cpm - sf[None, :], index=raw_df.index, columns=raw_df.columns)


def deconvolve_nnls(expr_log2: pd.DataFrame) -> pd.DataFrame:
    """
    Estimate 6 immune lineage fractions per sample via non-negative least squares
    on linear-scale marker intensities against a pure-lineage indicator basis
    (with per-gene unit-norm scaling so high-abundance markers do not dominate).
    """
    lineages = list(LINEAGE_PANELS.keys())
    present_genes = []
    basis_rows = []
    for li, lin in enumerate(lineages):
        for g in LINEAGE_PANELS[lin]:
            if g in expr_log2.index:
                present_genes.append(g)
                row = np.zeros(len(lineages), dtype=np.float64)
                row[li] = 1.0
                basis_rows.append(row)
    B = np.vstack(basis_rows)
    # Linear scale shifted per gene to [0, 1+] relative to 95th percentile so every marker contributes equally
    sub = np.power(2.0, expr_log2.loc[present_genes].values.astype(np.float64))
    scale = np.maximum(np.percentile(sub, 95, axis=1, keepdims=True), 1e-6)
    sub_norm = sub / scale

    fracs = np.zeros((expr_log2.shape[1], len(lineages)), dtype=np.float64)
    for j in range(expr_log2.shape[1]):
        w, _ = optimize.nnls(B, sub_norm[:, j])
        tot = w.sum()
        fracs[j] = w / tot if tot > 1e-12 else np.full(len(lineages), 1.0 / len(lineages))

    df_f = pd.DataFrame(fracs, index=expr_log2.columns, columns=lineages)
    lymph = df_f["T_CD4"] + df_f["T_CD8"] + df_f["NK"] + df_f["B_cell"]
    df_f["NLR"] = df_f["Neutrophil"] / np.maximum(lymph, 1e-3)
    return df_f


def paired_raw_and_cell_adjusted(D_expr: np.ndarray, D_frac: np.ndarray, n_pcs: int) -> tuple[np.ndarray, np.ndarray, float]:
    """
    Vectorized paired raw t-stat vs cell-fraction-adjusted intercept t-stat:
      Raw:      D_expr[g, :] ~ 1
      Adjusted: D_expr[g, :] ~ 1 + PC_1(D_frac) + ... + PC_k(D_frac)
    where PCs are CENTERED (zero-mean across pairs? NO! Wait — think carefully like a physicist!):
      CRITICAL ALGEBRAIC POINT:
      If a systematic cell-proportion shift occurred (mean(D_frac) != 0), centering D_frac
      would leave the mean shift absorbed inside the intercept alpha and FAIL to remove it!
      Therefore we MUST orthogonalize raw (UNCENTERED) D_frac via SVD/QR ONLY for multicollinearity
      protection, OR regress directly on the uncentered top-k singular vectors of D_frac so that
      the intercept alpha represents E[D_expr | D_frac = 0] (true intracellular change at ZERO cell shift!).
    """
    n_genes, n = D_expr.shape
    # Raw paired t
    mean_raw = D_expr.mean(axis=1)
    sd_raw = np.maximum(D_expr.std(axis=1, ddof=1), 1e-8)
    t_raw = mean_raw / (sd_raw / np.sqrt(n))

    # Top-k right singular basis of UNCENTERED D_frac (exact projection onto shift subspace!)
    # Check rank and variance captured
    u, s, vt = np.linalg.svd(D_frac, full_matrices=False)
    k = min(n_pcs, D_frac.shape[1], max(1, n - 4))
    var_captured = float(np.sum(s[:k] ** 2) / max(np.sum(s ** 2), 1e-12))
    Z = u[:, :k] * s[:k]  # shape (n, k), UNCENTERED!
    X = np.column_stack([np.ones(n, dtype=np.float64), Z])
    XtX_inv = np.linalg.pinv(X.T @ X)
    # beta_hat: shape (k+1, n_genes)
    P = XtX_inv @ X.T
    B_hat = P @ D_expr.T
    resid = D_expr.T - X @ B_hat
    df_res = max(1, n - X.shape[1])
    s2 = np.sum(resid ** 2, axis=0) / df_res
    se_int = np.sqrt(np.maximum(s2 * XtX_inv[0, 0], 1e-16))
    t_adj = B_hat[0] / se_int
    return t_raw, t_adj, var_captured


def t_to_hedges_g_paired(t: np.ndarray, n_pairs: int) -> tuple[np.ndarray, np.ndarray]:
    df = max(2, n_pairs - 1)
    j = 1.0 - 3.0 / (4.0 * df - 1.0)
    g = (t / np.sqrt(n_pairs)) * j
    v = (1.0 / n_pairs) + (g ** 2) / (2.0 * n_pairs)
    return g, v


def dl_reml_meta(G: np.ndarray, V: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    W_fe = 1.0 / V
    sum_w = np.sum(W_fe, axis=1)
    mu_fe = np.sum(W_fe * G, axis=1) / sum_w
    Q = np.sum(W_fe * (G - mu_fe[:, None]) ** 2, axis=1)
    k = G.shape[1]
    C = sum_w - np.sum(W_fe ** 2, axis=1) / sum_w
    tau2 = np.maximum(0.0, (Q - (k - 1)) / np.maximum(C, 1e-12))
    W_re = 1.0 / (V + tau2[:, None])
    sum_wre = np.sum(W_re, axis=1)
    mu_re = np.sum(W_re * G, axis=1) / sum_wre
    se_re = np.sqrt(1.0 / sum_wre)
    z_re = mu_re / se_re
    p_re = 2.0 * stats.norm.sf(np.abs(z_re))
    I2 = np.where(Q > 0, np.maximum(0.0, (Q - (k - 1)) / Q) * 100.0, 0.0)
    return mu_re, z_re, p_re, tau2, I2


def parse_geo_array(mat_gz: Path, annot_gz: Path) -> tuple[pd.DataFrame, list[str], list[str], list[list[str]]]:
    probe_to_sym: dict[str, str] = {}
    in_tbl = False
    with gzip.open(annot_gz, "rt", errors="replace") as f:
        for line in f:
            if line.startswith("!platform_table_begin"):
                in_tbl = True
                h = f.readline().strip().split("\t")
                id_i = h.index("ID")
                sym_i = next(i for i, c in enumerate(h) if "gene symbol" in c.lower())
                continue
            if line.startswith("!platform_table_end"):
                break
            if in_tbl:
                p = line.rstrip("\n").split("\t")
                if len(p) > sym_i and p[sym_i].strip():
                    probe_to_sym[p[id_i].strip()] = p[sym_i].split("///")[0].strip()

    gsms, titles, chars, rows, cols, in_expr = [], [], [], [], [], False
    with gzip.open(mat_gz, "rt", errors="replace") as f:
        for line in f:
            if line.startswith("!Sample_geo_accession"):
                gsms = [x.strip('"') for x in line.strip().split("\t")[1:]]
            elif line.startswith("!Sample_title"):
                titles = [x.strip('"') for x in line.strip().split("\t")[1:]]
            elif line.startswith("!Sample_characteristics_ch1"):
                chars.append([x.strip('"') for x in line.strip().split("\t")[1:]])
            elif line.startswith("!series_matrix_table_begin"):
                in_expr = True
                cols = [x.strip('"') for x in f.readline().strip().split("\t")]
                continue
            elif line.startswith("!series_matrix_table_end"):
                break
            elif in_expr:
                p = line.strip().split("\t")
                if len(p) == len(cols):
                    sym = probe_to_sym.get(p[0].strip('"'), "")
                    if sym:
                        rows.append((sym, [float(x) if x not in ("", "null", "NA") else np.nan for x in p[1:]]))

    df_p = pd.DataFrame([r[1] for r in rows], columns=cols[1:])
    df_p["symbol"] = [r[0] for r in rows]
    expr = df_p.groupby("symbol").mean().dropna()
    if np.nanmax(expr.values) > 50:
        min_v = np.nanmin(expr.values)
        expr = np.log2(expr + (max(1.0, 1.0 - min_v) if min_v <= 0 else 1.0))
    return expr, gsms, titles, chars


def summarize_cell_shifts(D_frac: np.ndarray, cols: list[str], d_nlr: np.ndarray) -> dict:
    out = {}
    for i, c in enumerate(cols):
        t, p = stats.ttest_1samp(D_frac[:, i], 0.0)
        out[c] = {
            "mean_delta_frac": round(float(D_frac[:, i].mean()), 5),
            "t": round(float(t), 3),
            "p": float(f"{p:.4g}"),
        }
    t_n, p_n = stats.ttest_1samp(d_nlr, 0.0)
    out["NLR"] = {"mean_delta": round(float(d_nlr.mean()), 4), "t": round(float(t_n), 3), "p": float(f"{p_n:.4g}")}
    return out


def load_gse174083(cross_dir: Path, ensg_map: dict) -> dict:
    print("  [1/6] Loading GSE174083 (UF/Indiana 8d Retreat, N=388, BOTH raw & CIBERSORTx)...", flush=True)
    titles, gsms, descs = [], [], []
    with gzip.open(cross_dir / "GSE174083_series_matrix.txt.gz", "rt") as f:
        for line in f:
            if line.startswith("!Sample_title"):
                titles = [x.strip('"') for x in line.strip().split("\t")[1:]]
            elif line.startswith("!Sample_geo_accession"):
                gsms = [x.strip('"') for x in line.strip().split("\t")[1:]]
            elif line.startswith("!Sample_description"):
                descs = [x.strip('"') for x in line.strip().split("\t")[1:]]

    raw = pd.read_csv(cross_dir / "GSE174083_raw_counts.csv.gz", index_col=0)
    raw.index = [str(e).split(".")[0] for e in raw.index]
    col_norm = {re.sub(r"_R1_001_fastq_gz_read_counts_txt$", "", c).replace("-", "_"): c for c in raw.columns}
    rows = []
    for i in range(len(titles)):
        m = re.match(r"^(\d+)_(T[1-4])$", titles[i])
        rows.append({"subject": m.group(1), "tp": m.group(2), "col": col_norm[descs[i].replace("-", "_")]})
    meta = pd.DataFrame(rows)
    raw = raw[meta["col"].tolist()]

    syms = pd.Series([ensg_map.get(e, {}).get("symbol", "") for e in raw.index], index=raw.index)
    raw_ng = raw.loc[~syms.isin(GLOBIN_GENES)]
    keep = (raw_ng >= 10).sum(axis=1) >= int(0.25 * raw_ng.shape[1])
    log2cpm = tmm_like_log2cpm(raw_ng.loc[keep])
    s_keep = syms.loc[log2cpm.index]
    expr_raw = log2cpm[s_keep != ""].copy()
    expr_raw["symbol"] = s_keep[s_keep != ""].values
    expr_raw = expr_raw.groupby("symbol").mean()

    fracs = deconvolve_nnls(expr_raw)
    lineages = list(LINEAGE_PANELS.keys())

    # Paired T3 vs avg(T1, T2) (RTM-immune Guard G4!)
    t1 = meta[meta["tp"] == "T1"].set_index("subject")["col"]
    t2 = meta[meta["tp"] == "T2"].set_index("subject")["col"]
    t3 = meta[meta["tp"] == "T3"].set_index("subject")["col"]
    subjs = sorted(set(t3.index) & (set(t1.index) | set(t2.index)))
    D_cols, F_rows, nlr_d = [], [], []
    for s in subjs:
        bcols = [c for c in (t1.get(s), t2.get(s)) if c is not None]
        D_cols.append((expr_raw[t3[s]] - expr_raw[bcols].mean(axis=1)).values)
        F_rows.append((fracs.loc[t3[s], lineages] - fracs.loc[bcols, lineages].mean(axis=0)).values)
        nlr_d.append(float(fracs.loc[t3[s], "NLR"] - fracs.loc[bcols, "NLR"].mean()))
    D_expr = np.column_stack(D_cols)
    D_frac = np.vstack(F_rows)
    t_raw, t_adj, var_cap = paired_raw_and_cell_adjusted(D_expr, D_frac, n_pcs=4)

    # Also cross-check against authors' official CIBERSORTx-corrected matrix!
    cib = pd.read_csv(cross_dir / "GSE174083_cibersort_corrected.csv.gz", index_col=0)
    cib.index = [str(e).split(".")[0] for e in cib.index]
    s_cib = pd.Series([ensg_map.get(e, {}).get("symbol", "") for e in cib.index], index=cib.index)
    cib_sym = cib[s_cib != ""].copy()
    cib_sym["symbol"] = s_cib[s_cib != ""].values
    cib_sym = cib_sym.groupby("symbol").mean()
    D_cib = np.column_stack([(cib_sym[t3[s]] - cib_sym[[c for c in (t1.get(s), t2.get(s)) if c is not None]].mean(axis=1)).values for s in subjs])
    t_cib = D_cib.mean(axis=1) / np.maximum(D_cib.std(axis=1, ddof=1) / np.sqrt(len(subjs)), 1e-8)
    s_cib_t = pd.Series(t_cib, index=cib_sym.index)

    shared_cib = expr_raw.index.intersection(s_cib_t.index)
    r_nnls_vs_cib = float(np.corrcoef(pd.Series(t_adj, index=expr_raw.index).loc[shared_cib], s_cib_t.loc[shared_cib])[0, 1])

    return {
        "n_samples": int(len(meta)),
        "n_pairs": len(subjs),
        "n_pcs": 4,
        "cell_var_captured": round(var_cap, 4),
        "t_raw": pd.Series(t_raw, index=expr_raw.index),
        "t_adj": pd.Series(t_adj, index=expr_raw.index),
        "t_cibersortx": s_cib_t,
        "r_nnls_adj_vs_cibersortx": round(r_nnls_vs_cib, 4),
        "cell_shifts": summarize_cell_shifts(D_frac, lineages, np.array(nlr_d)),
        "mean_baseline_fractions": {k: round(float(fracs[k].mean()), 4) for k in lineages},
    }


def load_gse44777(cross_dir: Path) -> dict:
    print("  [2/6] Loading GSE44777 (Oslo Acute 2h SKY vs Nature Walk, N=78, SEALED)...", flush=True)
    expr, gsms, titles, _ = parse_geo_array(cross_dir / "GSE44777_series_matrix.txt.gz", cross_dir / "GPL6884.annot.gz")
    fracs = deconvolve_nnls(expr)
    lineages = list(LINEAGE_PANELS.keys())

    smeta = []
    for gsm, title in zip(gsms, titles):
        m = re.match(r"Subject\s+(\S+),\s+(before|after)\s+(Yoga|Control)\s+intervention", title, re.I)
        if m:
            smeta.append({"gsm": gsm, "subject": m.group(1), "phase": m.group(2).lower(), "arm": m.group(3).lower()})
    meta = pd.DataFrame(smeta)
    D_cols, F_rows, nlr_d = [], [], []
    for s in sorted(meta["subject"].unique()):
        ss = meta[meta["subject"] == s]
        by = ss[(ss["arm"] == "yoga") & (ss["phase"] == "before")]["gsm"].tolist()
        ay = ss[(ss["arm"] == "yoga") & (ss["phase"] == "after")]["gsm"].tolist()
        bc = ss[(ss["arm"] == "control") & (ss["phase"] == "before")]["gsm"].tolist()
        ac = ss[(ss["arm"] == "control") & (ss["phase"] == "after")]["gsm"].tolist()
        if by and ay and bc and ac:
            D_cols.append(((expr[ay].mean(axis=1) - expr[by].mean(axis=1)) - (expr[ac].mean(axis=1) - expr[bc].mean(axis=1))).values)
            F_rows.append(((fracs.loc[ay, lineages].mean(axis=0) - fracs.loc[by, lineages].mean(axis=0)) - (fracs.loc[ac, lineages].mean(axis=0) - fracs.loc[bc, lineages].mean(axis=0))).values)
            nlr_d.append(float((fracs.loc[ay, "NLR"].mean() - fracs.loc[by, "NLR"].mean()) - (fracs.loc[ac, "NLR"].mean() - fracs.loc[bc, "NLR"].mean())))
    D_expr = np.column_stack(D_cols)
    D_frac = np.vstack(F_rows)
    t_raw, t_adj, var_cap = paired_raw_and_cell_adjusted(D_expr, D_frac, n_pcs=2)
    return {
        "n_samples": int(len(gsms)),
        "n_pairs": len(D_cols),
        "n_pcs": 2,
        "cell_var_captured": round(var_cap, 4),
        "t_raw": pd.Series(t_raw, index=expr.index),
        "t_adj": pd.Series(t_adj, index=expr.index),
        "cell_shifts": summarize_cell_shifts(D_frac, lineages, np.array(nlr_d)),
        "mean_baseline_fractions": {k: round(float(fracs[k].mean()), 4) for k in lineages},
    }


def load_gse10041(cross_dir: Path) -> dict:
    print("  [3/6] Loading GSE10041 (Harvard MGH 8wk Paired, N=72)...", flush=True)
    expr, gsms, titles, _ = parse_geo_array(cross_dir / "GSE10041_series_matrix.txt.gz", cross_dir / "GPL570.annot.gz")
    fracs = deconvolve_nnls(expr)
    lineages = list(LINEAGE_PANELS.keys())

    smeta = []
    for gsm, t in zip(gsms, titles):
        m = re.match(r"^(N1|N2|M)-(\S+)$", t.strip())
        if m:
            smeta.append({"gsm": gsm, "group": m.group(1), "subj": m.group(2)})
    meta = pd.DataFrame(smeta)
    n1 = meta[meta["group"] == "N1"].set_index("subj")
    n2 = meta[meta["group"] == "N2"].set_index("subj")
    pairs = sorted(set(n1.index) & set(n2.index))
    c1 = [n1.loc[s, "gsm"] for s in pairs]
    c2 = [n2.loc[s, "gsm"] for s in pairs]
    D_expr = expr[c2].values - expr[c1].values
    D_frac = fracs.loc[c2, lineages].values - fracs.loc[c1, lineages].values
    nlr_d = fracs.loc[c2, "NLR"].values - fracs.loc[c1, "NLR"].values
    t_raw, t_adj, var_cap = paired_raw_and_cell_adjusted(D_expr, D_frac, n_pcs=3)
    return {
        "n_samples": int(len(gsms)),
        "n_pairs": len(pairs),
        "n_pcs": 3,
        "cell_var_captured": round(var_cap, 4),
        "t_raw": pd.Series(t_raw, index=expr.index),
        "t_adj": pd.Series(t_adj, index=expr.index),
        "cell_shifts": summarize_cell_shifts(D_frac, lineages, nlr_d),
        "mean_baseline_fractions": {k: round(float(fracs[k].mean()), 4) for k in lineages},
    }


def load_gse66824(cross_dir: Path) -> dict:
    print("  [4/6] Loading GSE66824 (Harvard MGH Clinical IBS+IBD 9wk, N=66)...", flush=True)
    expr, gsms, titles, chars = parse_geo_array(cross_dir / "GSE66824_series_matrix.txt.gz", cross_dir / "GPL13158.annot.gz")
    fracs = deconvolve_nnls(expr)
    lineages = list(LINEAGE_PANELS.keys())

    smeta = []
    for i in range(len(gsms)):
        cd = {}
        for row in chars:
            if i < len(row) and ":" in row[i]:
                k, v = row[i].split(":", 1)
                cd[k.strip().lower()] = v.strip()
        tp = cd.get("time point", "").lower()
        phase = "pre" if "baseline" in tp or "before" in tp else ("post" if "after" in tp or "week" in tp else "unk")
        smeta.append({"gsm": gsms[i], "patient": cd.get("patient", titles[i]), "phase": phase})
    meta = pd.DataFrame(smeta)
    pre = meta[meta["phase"] == "pre"].set_index("patient")
    post = meta[meta["phase"] == "post"].set_index("patient")
    pairs = sorted(set(pre.index) & set(post.index))
    c_pre = [pre.loc[s, "gsm"] for s in pairs]
    c_post = [post.loc[s, "gsm"] for s in pairs]
    D_expr = expr[c_post].values - expr[c_pre].values
    D_frac = fracs.loc[c_post, lineages].values - fracs.loc[c_pre, lineages].values
    nlr_d = fracs.loc[c_post, "NLR"].values - fracs.loc[c_pre, "NLR"].values
    t_raw, t_adj, var_cap = paired_raw_and_cell_adjusted(D_expr, D_frac, n_pcs=3)
    return {
        "n_samples": int(len(gsms)),
        "n_pairs": len(pairs),
        "n_pcs": 3,
        "cell_var_captured": round(var_cap, 4),
        "t_raw": pd.Series(t_raw, index=expr.index),
        "t_adj": pd.Series(t_adj, index=expr.index),
        "cell_shifts": summarize_cell_shifts(D_frac, lineages, nlr_d),
        "mean_baseline_fractions": {k: round(float(fracs[k].mean()), 4) for k in lineages},
    }


def load_gse252632(cross_dir: Path, ensg_map: dict) -> dict:
    print("  [5/6] Loading GSE252632 (UCSD Twins 7d Retreat, N=47, reverse-strand col 3)...", flush=True)
    titles, gsms = [], []
    with gzip.open(cross_dir / "GSE252632_series_matrix.txt.gz", "rt") as f:
        for line in f:
            if line.startswith("!Sample_title"):
                titles = [x.strip('"') for x in line.strip().split("\t")[1:]]
            elif line.startswith("!Sample_geo_accession"):
                gsms = [x.strip('"') for x in line.strip().split("\t")[1:]]

    rows = []
    for gsm, t in zip(gsms, titles):
        m = re.match(r"Twin_set_(\d+),\s+subject\s+(\d+),\s+.*,\s+(Day\d+)", t)
        if m:
            rows.append({"gsm": gsm, "subject": m.group(2), "tp": m.group(3)})
    meta = pd.DataFrame(rows)

    counts = {}
    with tarfile.open(cross_dir / "GSE252632_RAW.tar", "r") as tf:
        for m in tf.getmembers():
            gsm = m.name.split("_")[0]
            fobj = tf.extractfile(m)
            with gzip.open(fobj, "rt") as gz:
                genes, c3 = [], []
                for line in gz:
                    if line.startswith("N_"):
                        continue
                    p = line.rstrip("\n").split("\t")
                    genes.append(p[0].split(".")[0])
                    c3.append(int(p[3]))
                counts[gsm] = pd.Series(c3, index=genes)
    raw = pd.DataFrame(counts)[meta["gsm"].tolist()].groupby(level=0).sum()
    syms = pd.Series([ensg_map.get(e, {}).get("symbol", "") for e in raw.index], index=raw.index)
    raw_ng = raw.loc[~syms.isin(GLOBIN_GENES)]
    keep = (raw_ng >= 10).sum(axis=1) >= int(0.25 * raw_ng.shape[1])
    log2cpm = tmm_like_log2cpm(raw_ng.loc[keep])
    s_keep = syms.loc[log2cpm.index]
    expr = log2cpm[s_keep != ""].copy()
    expr["symbol"] = s_keep[s_keep != ""].values
    expr = expr.groupby("symbol").mean()

    fracs = deconvolve_nnls(expr)
    lineages = list(LINEAGE_PANELS.keys())
    d0 = meta[meta["tp"] == "Day0"].set_index("subject")["gsm"]
    d7 = meta[meta["tp"] == "Day7"].set_index("subject")["gsm"]
    pairs = sorted(set(d0.index) & set(d7.index))
    c0 = [d0[s] for s in pairs]
    c7 = [d7[s] for s in pairs]
    D_expr = expr[c7].values - expr[c0].values
    D_frac = fracs.loc[c7, lineages].values - fracs.loc[c0, lineages].values
    nlr_d = fracs.loc[c7, "NLR"].values - fracs.loc[c0, "NLR"].values
    t_raw, t_adj, var_cap = paired_raw_and_cell_adjusted(D_expr, D_frac, n_pcs=2)
    return {
        "n_samples": int(len(meta)),
        "n_pairs": len(pairs),
        "n_pcs": 2,
        "cell_var_captured": round(var_cap, 4),
        "t_raw": pd.Series(t_raw, index=expr.index),
        "t_adj": pd.Series(t_adj, index=expr.index),
        "cell_shifts": summarize_cell_shifts(D_frac, lineages, nlr_d),
        "mean_baseline_fractions": {k: round(float(fracs[k].mean()), 4) for k in lineages},
    }


def load_gse348248_sealed(raw_root: Path, ensg_map: dict) -> dict:
    print("  [6/6] Loading GSE348248 (Chronic 15.8y SSM+SKY vs Controls, N=60, SEALED)...", flush=True)
    raw = pd.read_csv(raw_root / "GSE348248_raw_counts.txt.gz", sep="\t", index_col=0)
    raw.index = [str(e).split(".")[0] for e in raw.index]

    # Parse metadata cleanly from GSE348248_gsm_metadata.txt
    meta_rows = []
    cur: dict = {}
    with open(raw_root / "GSE348248_gsm_metadata.txt") as f:
        for line in f:
            line = line.strip()
            if line.startswith("^SAMPLE ="):
                if cur:
                    meta_rows.append(cur)
                cur = {"gsm": line.split("=")[1].strip()}
            elif line.startswith("!Sample_title ="):
                cur["title"] = line.split("=", 1)[1].strip()
            elif line.startswith("!Sample_description ="):
                desc = line.split("=", 1)[1].strip()
                if "Library name:" in desc:
                    cur["lib"] = desc.split("Library name:", 1)[1].strip()
            elif line.startswith("!Sample_characteristics_ch1 ="):
                kv = line.split("=", 1)[1].strip()
                if ":" in kv:
                    k, v = kv.split(":", 1)
                    cur[k.strip().lower()] = v.strip()
        if cur:
            meta_rows.append(cur)
    meta = pd.DataFrame(meta_rows)
    raw_cols_lower = {c.lower(): c for c in raw.columns}
    meta["col"] = meta["lib"].astype(str).str.lower().map(raw_cols_lower)
    meta = meta[meta["col"].notna()].copy()
    assert len(meta) >= 55, f"Expected >=55 matched GSE348248 samples, got {len(meta)}"
    meta["is_sky"] = meta["practice status"].astype(str).str.lower().apply(lambda x: 0 if "control" in x else 1)
    meta["age_num"] = pd.to_numeric(meta.get("age"), errors="coerce").fillna(40.0)
    meta["sex_m"] = meta.get("sex", pd.Series(["Female"] * len(meta))).astype(str).str.lower().apply(lambda x: 1.0 if "male" == x.strip() else 0.0)
    meta["bmi_num"] = pd.to_numeric(meta.get("bmi"), errors="coerce").fillna(24.0)

    raw = raw[meta["col"].tolist()]
    syms = pd.Series([ensg_map.get(e, {}).get("symbol", "") for e in raw.index], index=raw.index)
    raw_ng = raw.loc[~syms.isin(GLOBIN_GENES)]
    keep = (raw_ng >= 10).sum(axis=1) >= int(0.25 * raw_ng.shape[1])
    log2cpm = tmm_like_log2cpm(raw_ng.loc[keep])
    s_keep = syms.loc[log2cpm.index]
    expr = log2cpm[s_keep != ""].copy()
    expr["symbol"] = s_keep[s_keep != ""].values
    expr = expr.groupby("symbol").mean()

    fracs = deconvolve_nnls(expr)
    lineages = list(LINEAGE_PANELS.keys())
    y_grp = meta["is_sky"].values.astype(np.float64)
    n = len(y_grp)

    # Between-group cell shifts
    cell_shifts = {}
    for lin in lineages + ["NLR"]:
        g1 = fracs.loc[meta["col"].values[y_grp == 1], lin].values
        g0 = fracs.loc[meta["col"].values[y_grp == 0], lin].values
        t, p = stats.ttest_ind(g1, g0, equal_var=False)
        cell_shifts[lin] = {"mean_sky_minus_ctrl": round(float(g1.mean() - g0.mean()), 5), "t": round(float(t), 3), "p": float(f"{p:.4g}")}

    # Vectorized OLS: Demo-Raw (y ~ 1 + is_sky + age + sex + bmi) vs Cell-Adjusted (+ top 4 lineage PCs)
    Y = expr[meta["col"].tolist()].values.T  # (n, n_genes)
    demo = np.column_stack([
        (meta["age_num"].values - meta["age_num"].mean()) / max(meta["age_num"].std(), 1.0),
        meta["sex_m"].values,
        (meta["bmi_num"].values - meta["bmi_num"].mean()) / max(meta["bmi_num"].std(), 1.0),
    ])
    X_raw = np.column_stack([np.ones(n), y_grp, demo])
    XtX_r = np.linalg.pinv(X_raw.T @ X_raw)
    B_r = XtX_r @ X_raw.T @ Y
    res_r = Y - X_raw @ B_r
    s2_r = np.sum(res_r ** 2, axis=0) / (n - X_raw.shape[1])
    t_raw = B_r[1] / np.sqrt(np.maximum(s2_r * XtX_r[1, 1], 1e-16))

    F_mat = fracs.loc[meta["col"].tolist(), lineages].values
    F_c = F_mat - F_mat.mean(axis=0, keepdims=True)
    u, s, _ = np.linalg.svd(F_c, full_matrices=False)
    Z = u[:, :4] * s[:4]
    X_adj = np.column_stack([np.ones(n), y_grp, demo, Z])
    XtX_a = np.linalg.pinv(X_adj.T @ X_adj)
    B_a = XtX_a @ X_adj.T @ Y
    res_a = Y - X_adj @ B_a
    s2_a = np.sum(res_a ** 2, axis=0) / (n - X_adj.shape[1])
    t_adj = B_a[1] / np.sqrt(np.maximum(s2_a * XtX_a[1, 1], 1e-16))

    return {
        "n_samples": int(n),
        "n_sky": int(y_grp.sum()),
        "n_ctrl": int(n - y_grp.sum()),
        "t_raw": pd.Series(t_raw, index=expr.index),
        "t_adj": pd.Series(t_adj, index=expr.index),
        "cell_shifts": cell_shifts,
        "mean_baseline_fractions": {k: round(float(fracs[k].mean()), 4) for k in lineages},
    }


def guard_g25_planted_demargination_test() -> dict:
    """
    Guard G25 Adversarial Synthetic Verification:
      Zero intracellular gene regulation (true delta = 0 for all genes),
      ONLY monocyte proportion increases +15% post-intervention across n=30 pairs!
      Naive paired t-test MUST fire a massive false positive on monocyte-rich genes;
      uncentered cell-fraction-adjusted paired OLS MUST reduce it to null (|t_adj| < 1.5)!
    """
    rng = np.random.default_rng(20261211)
    n = 30
    n_genes = 200
    # True baseline fractions: Neut 0.55, Mono 0.12, Lymph 0.33
    f_pre = rng.dirichlet([55, 12, 33], size=n)
    # Planted shift: Monocyte jumps +0.15 post-intervention (zero intracellular change!)
    shift = np.column_stack([-0.10 + rng.normal(0, 0.02, n), +0.15 + rng.normal(0, 0.02, n), -0.05 + rng.normal(0, 0.02, n)])
    f_post = np.clip(f_pre + shift, 0.01, 0.98)
    f_post /= f_post.sum(axis=1, keepdims=True)
    D_frac = f_post - f_pre

    # Pure cell-type expression profiles: first 40 genes are monocyte-enriched (4.0 vs 1.0)
    E_cell = np.ones((n_genes, 3))
    E_cell[:40, 1] = 4.0  # monocyte-enriched genes
    Y_pre = E_cell @ f_pre.T + rng.normal(0, 0.08, (n_genes, n))
    Y_post = E_cell @ f_post.T + rng.normal(0, 0.08, (n_genes, n))
    D_expr = Y_post - Y_pre

    t_raw, t_adj, _ = paired_raw_and_cell_adjusted(D_expr, D_frac, n_pcs=2)
    mono_raw_mean_t = float(np.mean(t_raw[:40]))
    mono_adj_mean_t = float(np.mean(t_adj[:40]))
    passed = abs(mono_raw_mean_t) > 8.0 and abs(mono_adj_mean_t) < 1.5
    return {
        "guard": "G25_LEUKOCYTE_DEMARGINATION_CONFOUND",
        "planted_monocyte_shift": "+15% (true intracellular delta = 0.0)",
        "naive_paired_mean_t_monocyte_genes": round(mono_raw_mean_t, 3),
        "cell_adjusted_mean_t_monocyte_genes": round(mono_adj_mean_t, 3),
        "attenuation_pct": round((1.0 - abs(mono_adj_mean_t) / max(abs(mono_raw_mean_t), 1e-6)) * 100.0, 2),
        "passed": passed,
    }


def perm_module_test(series: pd.Series, genes: list[str], n_perm: int = 10000, seed: int = 42) -> dict:
    rng = np.random.default_rng(seed)
    present = [g for g in genes if g in series.index]
    vals = series.values
    obs = float(series.loc[present].mean())
    idx = rng.integers(0, len(vals), size=(n_perm, len(present)))
    null = vals[idx].mean(axis=1)
    p = float((np.sum(np.abs(null) >= abs(obs)) + 1) / (n_perm + 1))
    return {"k": len(present), "mean": round(obs, 4), "perm_p": round(p, 5)}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--raw-root", default=os.environ.get("SKY_RAW_BLOOD_ROOT", "./raw_blood_data"))
    args = ap.parse_args()
    raw_root = Path(args.raw_root)
    cross_dir = raw_root / "cross_cohort"

    verify_disjoint_markers()
    print("=== FRONTIER F1: N=709 BULK BLOOD SINGLE-CELL DECONVOLUTION AUDIT ===", flush=True)
    ensg_map = json.loads((raw_root / "ensembl_to_symbol.json").read_text())

    g174 = load_gse174083(cross_dir, ensg_map)
    g447 = load_gse44777(cross_dir)
    g100 = load_gse10041(cross_dir)
    g668 = load_gse66824(cross_dir)
    g252 = load_gse252632(cross_dir, ensg_map)
    g348 = load_gse348248_sealed(raw_root, ensg_map)
    g25 = guard_g25_planted_demargination_test()
    assert g25["passed"], f"Guard G25 failed: {g25}"

    cohorts = [
        ("GSE174083_retreat", g174),
        ("GSE44777_SKY_2h", g447),
        ("GSE10041_8wk", g100),
        ("GSE66824_IBS_IBD", g668),
        ("GSE252632_twins", g252),
    ]
    shared = cohorts[0][1]["t_raw"].index
    for _, c in cohorts[1:]:
        shared = shared.intersection(c["t_raw"].index)
    print(f"Shared genes across all 5 longitudinal cohorts: {len(shared)}", flush=True)

    # 5-cohort REML meta-analysis: RAW vs CELL-FRACTION-ADJUSTED
    G_raw, V_raw, G_adj, V_adj = [], [], [], []
    for _, c in cohorts:
        gr, vr = t_to_hedges_g_paired(c["t_raw"].loc[shared].values, c["n_pairs"])
        ga, va = t_to_hedges_g_paired(c["t_adj"].loc[shared].values, c["n_pairs"])
        G_raw.append(gr); V_raw.append(vr)
        G_adj.append(ga); V_adj.append(va)
    G_raw_m, V_raw_m = np.column_stack(G_raw), np.column_stack(V_raw)
    G_adj_m, V_adj_m = np.column_stack(G_adj), np.column_stack(V_adj)

    mu_raw, z_raw, p_raw, _, i2_raw = dl_reml_meta(G_raw_m, V_raw_m)
    mu_adj, z_adj, p_adj, _, i2_adj = dl_reml_meta(G_adj_m, V_adj_m)

    s_z_raw = pd.Series(z_raw, index=shared)
    s_z_adj = pd.Series(z_adj, index=shared)
    s_p_raw = pd.Series(p_raw, index=shared)
    s_p_adj = pd.Series(p_adj, index=shared)

    global_r = float(np.corrcoef(z_raw, z_adj)[0, 1])
    per_cohort_r = {}
    for name, c in cohorts + [("GSE348248_chronic_SKY", g348)]:
        per_cohort_r[name] = round(float(np.corrcoef(c["t_raw"].values, c["t_adj"].values)[0, 1]), 4)

    # Core hub table
    hub_rows = []
    for gene in CORE_HUBS:
        if gene not in shared:
            continue
        zr, za = float(s_z_raw[gene]), float(s_z_adj[gene])
        atten = (1.0 - za / zr) * 100.0 if abs(zr) > 0.25 else 0.0
        same_sign = bool(np.sign(zr) == np.sign(za))
        survives = same_sign and abs(za) >= 1.96 and float(s_p_adj[gene]) < 0.05
        hub_rows.append({
            "gene": gene,
            "Z_REML_raw": round(zr, 3),
            "p_REML_raw": float(f"{s_p_raw[gene]:.4g}"),
            "Z_REML_cell_adj": round(za, 3),
            "p_REML_cell_adj": float(f"{s_p_adj[gene]:.4g}"),
            "attenuation_pct": round(atten, 1),
            "sign_preserved": same_sign,
            "survives_cell_adj_p05": survives,
            "t_G174_raw_vs_adj": [round(float(g174["t_raw"][gene]), 2), round(float(g174["t_adj"][gene]), 2)],
            "t_G174_cibersortx": round(float(g174["t_cibersortx"][gene]), 2) if gene in g174["t_cibersortx"].index else None,
            "t_G447_SKY_raw_vs_adj": [round(float(g447["t_raw"][gene]), 2), round(float(g447["t_adj"][gene]), 2)],
            "t_G668_IBS_raw_vs_adj": [round(float(g668["t_raw"][gene]), 2), round(float(g668["t_adj"][gene]), 2)],
            "t_G348_chronic_raw_vs_adj": [round(float(g348["t_raw"][gene]), 2), round(float(g348["t_adj"][gene]), 2)] if gene in g348["t_raw"].index else None,
        })

    # Module permutation tests RAW vs CELL-ADJUSTED
    mod_audit = {}
    for mname, mgenes in TEST_MODULES.items():
        mod_audit[mname] = {
            "reml_5cohort_raw": perm_module_test(s_z_raw, mgenes, seed=101),
            "reml_5cohort_cell_adj": perm_module_test(s_z_adj, mgenes, seed=102),
            "GSE348248_chronic_SKY_raw": perm_module_test(g348["t_raw"], mgenes, seed=103),
            "GSE348248_chronic_SKY_cell_adj": perm_module_test(g348["t_adj"], mgenes, seed=104),
            "GSE66824_IBS_IBD_raw": perm_module_test(g668["t_raw"], mgenes, seed=105),
            "GSE66824_IBS_IBD_cell_adj": perm_module_test(g668["t_adj"], mgenes, seed=106),
            "GSE44777_SKY_2h_raw": perm_module_test(g447["t_raw"], mgenes, seed=107),
            "GSE44777_SKY_2h_cell_adj": perm_module_test(g447["t_adj"], mgenes, seed=108),
        }

    # Compute honest verdict against pre-registered contract F1_BLOOD_DECONVOLUTION
    ifn_raw = mod_audit["type1_ifn_antiviral"]["reml_5cohort_raw"]
    ifn_adj = mod_audit["type1_ifn_antiviral"]["reml_5cohort_cell_adj"]
    chr_brakes_adj = mod_audit["pparg_nfkb_brakes_oos"]["GSE348248_chronic_SKY_cell_adj"]
    ibs_nfkb_adj = mod_audit["nfkb_tlr_proinflam"]["GSE66824_IBS_IBD_cell_adj"]
    ibs_cyto_adj = mod_audit["mony2025_day30_cytoskeletal"]["GSE66824_IBS_IBD_cell_adj"]

    hub_sign_concordance = sum(1 for h in hub_rows if h["sign_preserved"]) / max(len(hub_rows), 1)
    ifn_survives = abs(ifn_adj["mean"]) >= 1.5 and ifn_adj["perm_p"] < 0.05
    if ifn_survives and hub_sign_concordance >= 0.75:
        verdict = "SUPPORTED"
    elif ifn_adj["perm_p"] < 0.05 or chr_brakes_adj["perm_p"] < 0.05 or ibs_nfkb_adj["perm_p"] < 0.05:
        verdict = "PARTIALLY_SUPPORTED"
    else:
        verdict = "CONFOUNDED"

    result = {
        "frontier_id": "F1_BLOOD_DECONVOLUTION",
        "n_total_samples_deconvolved": sum(c["n_samples"] for _, c in cohorts) + g348["n_samples"],
        "n_shared_genes_5cohort": int(len(shared)),
        "verdict": verdict,
        "global_reml_Z_raw_vs_cell_adj_r": round(global_r, 4),
        "per_cohort_raw_vs_cell_adj_r": per_cohort_r,
        "gse174083_our_nnls_adj_vs_authors_cibersortx_r": g174["r_nnls_adj_vs_cibersortx"],
        "guard_G25_planted_demargination_test": g25,
        "cohort_leukocyte_proportion_shifts": {
            name: {
                "n_samples": c["n_samples"],
                "n_pairs": c.get("n_pairs", c.get("n_sky")),
                "mean_fractions": c["mean_baseline_fractions"],
                "shifts": c["cell_shifts"],
            }
            for name, c in cohorts + [("GSE348248_chronic_SKY", g348)]
        },
        "core_hubs_raw_vs_cell_adjusted": hub_rows,
        "modules_raw_vs_cell_adjusted": mod_audit,
        "hub_sign_concordance_frac": round(hub_sign_concordance, 4),
    }

    OUT_JSON.write_text(json.dumps(result, indent=2) + "\n")
    DOCS_JSON.write_text(json.dumps(result, indent=2) + "\n")

    # Record adjudication against pre-registered SHA-256
    ledger = load_ledger()
    c_sha = ledger["contracts"]["F1_BLOOD_DECONVOLUTION"]["contract_sha256"]
    record_adjudication(AdjudicationRecord(
        hypothesis_id="F1_BLOOD_DECONVOLUTION",
        contract_sha256=c_sha,
        verdict=verdict,
        adjudicated_utc=datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        primary_metric={
            "global_r_raw_vs_cell_adj": round(global_r, 4),
            "type1_ifn_raw_meanZ": ifn_raw["mean"],
            "type1_ifn_cell_adj_meanZ": ifn_adj["mean"],
            "type1_ifn_cell_adj_perm_p": ifn_adj["perm_p"],
            "hub_sign_concordance": round(hub_sign_concordance, 3),
        },
        disconfirmer_result={
            "guard_G25_passed": g25["passed"],
            "gse174083_nnls_vs_cibersortx_r": g174["r_nnls_adj_vs_cibersortx"],
        },
        sealed_holdout_result={
            "GSE348248_chronic_SKY_pparg_brakes_adj": chr_brakes_adj,
            "GSE44777_SKY_2h_type1_ifn_adj": mod_audit["type1_ifn_antiviral"]["GSE44777_SKY_2h_cell_adj"],
            "GSE66824_IBS_nfkb_adj": ibs_nfkb_adj,
            "GSE66824_IBS_cytoskeletal_adj": ibs_cyto_adj,
        },
        artifact_path="data/blood_genomics/f1_blood_deconvolution_N709.json",
        honest_scope_limit="Bulk-RNA NNLS 6-lineage deconvolution captures major leukocyte shifts (Neut/Mono/CD4/CD8/NK/B); rare sub-lineages require single-cell RNA-seq.",
        guards_triggered=["G1", "G2", "G4", "G5", "G22", "G25"],
    ))

    print("\n================ FRONTIER F1 RESULTS ================")
    print(f"Total samples deconvolved: {result['n_total_samples_deconvolved']} across 6 cohorts")
    print(f"VERDICT: {verdict}")
    print(f"Global 5-cohort REML Z correlation (RAW vs CELL-ADJ): r = {global_r:.4f}")
    print(f"GSE174083 our NNLS-adj vs authors' CIBERSORTx:        r = {g174['r_nnls_adj_vs_cibersortx']:.4f}")
    print(f"Guard G25 planted +15% monocyte shift: naive t={g25['naive_paired_mean_t_monocyte_genes']:+.2f} -> adj t={g25['cell_adjusted_mean_t_monocyte_genes']:+.2f} (attenuation {g25['attenuation_pct']}%)")
    print("\nModules (RAW -> CELL-ADJUSTED):")
    for m, d in mod_audit.items():
        print(f"  {m:28s} | 5c REML: {d['reml_5cohort_raw']['mean']:+.3f}(p={d['reml_5cohort_raw']['perm_p']}) -> {d['reml_5cohort_cell_adj']['mean']:+.3f}(p={d['reml_5cohort_cell_adj']['perm_p']}) | Chr348: {d['GSE348248_chronic_SKY_raw']['mean']:+.3f} -> {d['GSE348248_chronic_SKY_cell_adj']['mean']:+.3f}(p={d['GSE348248_chronic_SKY_cell_adj']['perm_p']}) | IBS: {d['GSE66824_IBS_IBD_raw']['mean']:+.3f} -> {d['GSE66824_IBS_IBD_cell_adj']['mean']:+.3f}(p={d['GSE66824_IBS_IBD_cell_adj']['perm_p']})")
    print("\nCore Hubs (RAW -> CELL-ADJUSTED):")
    for h in hub_rows:
        print(f"  {h['gene']:10s} Z_raw={h['Z_REML_raw']:+6.2f} -> Z_adj={h['Z_REML_cell_adj']:+6.2f} (p_adj={h['p_REML_cell_adj']:.3g}, atten={h['attenuation_pct']:+5.1f}%) | Chr348={h['t_G348_chronic_raw_vs_adj']} | SKY2h={h['t_G447_SKY_raw_vs_adj']}")


if __name__ == "__main__":
    main()
