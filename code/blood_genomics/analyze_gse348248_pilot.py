#!/usr/bin/env python3
"""
Confound-First Exploratory Whole-Blood Transcriptomics Pilot on GSE348248
(Long-Term Sahaj Samadhi Meditation + Sudarshan Kriya Yoga vs Matched Controls, N=60).

Follows prior anti-confound audit framework discipline:
1. QC + molecular sex check + hemoglobin fraction + GEO low-complexity flag audit.
2. Leukocyte lineage composition scoring BEFORE differential expression.
3. Nested models: Model 0 (raw), Model 1 (demographic+technical), Model 2 (leukocyte-composition-adjusted),
   plus Model 3 (within-practitioner years_of_practice dose-response, n=30).
4. Pre-registered biological/DNA axes evaluated against 1,000 expression-matched decoy gene sets.
5. Strictly labeled EXPLORATORY CROSS-SECTIONAL ASSOCIATION (never causal proof).
"""
import pathlib
import gzip
import json
import os
import re
import urllib.request
import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy import stats
from statsmodels.stats.multitest import multipletests

BASE = str(pathlib.Path(__file__).resolve().parents[2] / "data" / "blood_genomics")
DATA_DIR = os.path.join(BASE, "data")
RES_DIR = os.path.join(BASE, "results")
os.makedirs(RES_DIR, exist_ok=True)

COUNTS_PATH = os.path.join(DATA_DIR, "GSE348248_raw_counts.txt.gz")
META_PATH = os.path.join(DATA_DIR, "GSE348248_gsm_metadata.txt")
MAP_CACHE = os.path.join(DATA_DIR, "ensembl_to_symbol.json")

GEO_LOW_COMPLEXITY_IDS = {"LSKY25021", "LSKY25044"}

LINEAGE_MARKERS = {
    "globin": ["HBA1", "HBA2", "HBB", "HBD", "HBG1", "HBG2", "HBM", "HBQ1", "ALAS2"],
    "neutrophil": ["CSF3R", "FCGR3B", "CXCR2", "S100A8", "S100A9", "PROK2", "FPR1", "MME"],
    "t_cell": ["CD3D", "CD3E", "CD3G", "CD2", "IL7R", "BCL11B", "TCF7", "LCK"],
    "b_cell": ["CD79A", "CD79B", "MS4A1", "CD19", "PAX5", "BANK1", "BLK"],
    "nk_cell": ["NKG7", "GNLY", "KLRD1", "KLRB1", "PRF1", "GZMB", "NCAM1", "FGFBP2"],
    "monocyte": ["CD14", "LYZ", "VCAN", "S100A12", "CSF1R", "FCGR3A", "MPEG1", "MS4A7"],
    "platelet": ["PPBP", "PF4", "ITGA2B", "GP9", "TUBB1", "TREML1"],
}

BIO_MODULES = {
    "ctra_proinflammatory": [
        "IL1B", "IL6", "TNF", "PTGS2", "NFKB1", "NFKB2", "RELA", "RELB",
        "FOS", "FOSB", "JUN", "JUNB", "EGR1", "CXCL8", "CCL3", "CCL4", "IL1A", "TNFAIP3"
    ],
    "ctra_type1_ifn": [
        "IFI44", "IFI44L", "IFIT1", "IFIT2", "IFIT3", "MX1", "MX2",
        "OAS1", "OAS2", "OAS3", "ISG15", "STAT1", "IRF7", "RSAD2", "IFI6", "HERC5"
    ],
    "antioxidant_nrf2": [
        "NFE2L2", "SOD1", "SOD2", "CAT", "GPX1", "GPX4", "GSR", "GCLC",
        "GCLM", "TXN", "TXNRD1", "HMOX1", "NQO1", "PRDX1", "PRDX2", "KEAP1"
    ],
    "dna_repair_telomere": [
        "OGG1", "APEX1", "XRCC1", "PARP1", "ATM", "ATR", "TP53", "BRCA1", "RAD51",
        "TERF1", "TERF2", "POT1", "TINF2", "DKC1", "SIRT1", "SIRT6", "FOXO3", "ERCC1", "MUTYH"
    ],
    "mitochondrial_cgas_sting": [
        "TFAM", "MFN1", "MFN2", "OPA1", "DNM1L", "PINK1", "PRKN",
        "NDUFA1", "COX4I1", "ATP5F1A", "SOD2", "CGAS", "STING1", "TBK1", "IRF3", "NLRP3"
    ],
    "hpa_glucocorticoid_vagal": [
        "NR3C1", "FKBP5", "TSC22D3", "SGK1", "PER1", "ADRB2", "CHRNA7", "NFKBIA", "DUSP1", "ZFP36"
    ],
    "circadian_epigenetic": [
        "CLOCK", "BMAL1", "ARNTL", "PER1", "PER2", "PER3", "CRY1", "CRY2",
        "NR1D1", "NR1D2", "DNMT1", "DNMT3A", "TET2", "HDAC1", "HDAC2", "KDM6B", "SIRT1"
    ],
    "senescence_sasp": [
        "CDKN1A", "TP53", "LMNB1", "SERPINE1", "MMP9", "IGFBP7", "GDF15", "IL1B", "CXCL8", "CCL2"
    ],
}


def parse_metadata(path):
    txt = open(path).read()
    rows = []
    for block in txt.split("^SAMPLE = ")[1:]:
        gsm = re.search(r"!Sample_geo_accession = (\S+)", block).group(1)
        title = re.search(r"!Sample_title = ([^\r\n]+)", block).group(1)
        m_id = re.search(r"(LSKY\d+)", title, re.I)
        sid = m_id.group(1).upper()
        chars = dict(re.findall(r"!Sample_characteristics_ch1 = ([^:]+): ([^\r\n]+)", block))
        chars = {k.strip().lower(): v.strip() for k, v in chars.items()}
        prac = 1 if "practitioner" in chars.get("practice status", "").lower() else 0
        yrs_raw = chars.get("years of_practice", "")
        yrs = float(yrs_raw) if re.match(r"^\d+(\.\d+)?$", yrs_raw) else np.nan
        ses = chars.get("socioeconomic status", "").lower()
        rows.append({
            "gsm": gsm,
            "sample_key": sid,
            "practitioner": prac,
            "age": float(chars["age"]),
            "sex_male": 1 if chars.get("sex", "").lower() == "male" else 0,
            "bmi": float(chars["bmi"]),
            "years_of_practice": yrs,
            "ses": ses,
            "ses_upper": 1 if "upper" in ses else 0,
            "geo_low_complexity": 1 if sid in GEO_LOW_COMPLEXITY_IDS else 0,
        })
    return pd.DataFrame(rows).set_index("sample_key")


def map_ensembl_ids(ensg_list):
    if os.path.exists(MAP_CACHE):
        cached = json.load(open(MAP_CACHE))
        if len(cached) >= len(ensg_list) * 0.8:
            return cached
    mapping = {}
    base_ids = sorted({e.split(".")[0] for e in ensg_list})
    for i in range(0, len(base_ids), 1000):
        chunk = base_ids[i:i + 1000]
        payload = json.dumps({"ids": chunk, "scopes": "ensembl.gene", "fields": "symbol,type_of_gene"}).encode("utf-8")
        req = urllib.request.Request(
            "https://mygene.info/v3/gene",
            data=payload,
            headers={"Content-Type": "application/json", "User-Agent": "AoL-Research-Pilot/1.0"},
        )
        with urllib.request.urlopen(req, timeout=30) as r:
            res = json.loads(r.read().decode("utf-8"))
        for item in res:
            q = item.get("query")
            sym = item.get("symbol")
            if q and sym and q not in mapping:
                mapping[q] = {"symbol": sym, "biotype": item.get("type_of_gene", "")}
    with open(MAP_CACHE, "w") as f:
        json.dump(mapping, f)
    return mapping


def tmm_like_log2cpm(counts_df):
    """Upper-quartile / median-ratio (DESeq2-style) normalized log2(CPM + 1)."""
    mat = counts_df.values.astype(np.float64)
    # Geometric-mean median-of-ratios size factors (DESeq2 standard)
    pos = np.all(mat > 0, axis=1)
    if pos.sum() >= 500:
        log_mat = np.log(mat[pos])
        geo_mean = np.mean(log_mat, axis=1, keepdims=True)
        size_factors = np.exp(np.median(log_mat - geo_mean, axis=0))
    else:
        lib = mat.sum(axis=0)
        size_factors = lib / np.median(lib)
    norm_counts = mat / size_factors[None, :]
    lib_norm = norm_counts.sum(axis=0)
    cpm = norm_counts / lib_norm[None, :] * 1e6
    return pd.DataFrame(np.log2(cpm + 1.0), index=counts_df.index, columns=counts_df.columns), size_factors


def fit_ols_matrix(Y_df, X_df, target_col):
    """Vectorized OLS across all genes simultaneously with exact t-stats & BH-FDR."""
    X = sm.add_constant(X_df.astype(np.float64))
    Xv = X.values
    n, p = Xv.shape
    df_resid = n - p
    XtX_inv = np.linalg.pinv(Xv.T @ Xv)
    col_idx = list(X.columns).index(target_col)
    se_scale = np.sqrt(XtX_inv[col_idx, col_idx])

    Y = Y_df.values.astype(np.float64)  # genes x samples
    B = Y @ Xv @ XtX_inv
    Y_hat = B @ Xv.T
    resid = Y - Y_hat
    s2 = np.sum(resid ** 2, axis=1) / df_resid
    # Empirical-Bayes-style mild variance floor (prevents tiny-variance noise blowup)
    s2_floor = np.maximum(s2, 1e-8)
    beta = B[:, col_idx]
    se = np.sqrt(s2_floor) * se_scale
    tval = beta / se
    pval = 2.0 * stats.t.sf(np.abs(tval), df=df_resid)
    _, fdr, _, _ = multipletests(pval, method="fdr_bh")
    return pd.DataFrame({
        "beta": beta,
        "se": se,
        "t": tval,
        "pval": pval,
        "fdr": fdr,
        "mean_log2cpm": Y.mean(axis=1),
    }, index=Y_df.index)


def module_score(log2cpm_sym, genes):
    present = [g for g in genes if g in log2cpm_sym.index]
    if not present:
        return pd.Series(np.nan, index=log2cpm_sym.columns), []
    sub = log2cpm_sym.loc[present]
    # z-score each gene across samples, then mean
    z = sub.sub(sub.mean(axis=1), axis=0).div(sub.std(axis=1).replace(0, np.nan), axis=0)
    return z.mean(axis=0), present


def test_module_with_decoys(log2cpm_sym, meta_sub, design_cols, target_col, genes, rng, n_decoy=1000):
    present = [g for g in genes if g in log2cpm_sym.index]
    if len(present) < 3:
        return None
    score, _ = module_score(log2cpm_sym, present)
    X = sm.add_constant(meta_sub[design_cols].astype(np.float64))
    fit = sm.OLS(score.loc[meta_sub.index].values, X.values).fit()
    idx = list(X.columns).index(target_col)
    obs_t = float(fit.tvalues[idx])
    obs_b = float(fit.params[idx])
    obs_p = float(fit.pvalues[idx])

    # Expression-matched decoy gene sets (match mean log2CPM decile of each gene)
    means = log2cpm_sym.mean(axis=1)
    deciles = pd.qcut(means, 10, labels=False, duplicates="drop")
    by_dec = {d: deciles.index[deciles == d].tolist() for d in deciles.unique()}
    # Precompute gene-level standardized matrix & projection vector for fast 1000-decoy test
    Z = log2cpm_sym.loc[:, meta_sub.index]
    Z = Z.sub(Z.mean(axis=1), axis=0).div(Z.std(axis=1).replace(0, np.nan), axis=0).fillna(0.0)
    Xv = X.values
    XtX_inv = np.linalg.pinv(Xv.T @ Xv)
    proj = (Xv @ XtX_inv)[:, idx]  # length n
    H = Xv @ XtX_inv @ Xv.T
    I_minus_H = np.eye(len(meta_sub)) - H
    se_scale = np.sqrt(XtX_inv[idx, idx])
    df_resid = len(meta_sub) - Xv.shape[1]

    gene_to_row = {g: i for i, g in enumerate(Z.index)}
    Zv = Z.values
    target_deciles = [int(deciles[g]) for g in present]
    decoy_ts = np.empty(n_decoy)
    for k in range(n_decoy):
        picks = [gene_to_row[rng.choice(by_dec[d])] for d in target_deciles]
        sc = Zv[picks].mean(axis=0)
        b = float(sc @ proj)
        r = I_minus_H @ sc
        s2 = float((r @ r) / df_resid)
        decoy_ts[k] = b / (np.sqrt(max(s2, 1e-12)) * se_scale)
    emp_p = float((np.sum(np.abs(decoy_ts) >= abs(obs_t)) + 1) / (n_decoy + 1))
    return {
        "n_genes_present": len(present),
        "genes_present": present,
        "beta_z": round(obs_b, 4),
        "t_stat": round(obs_t, 3),
        "ols_p": float(f"{obs_p:.4g}"),
        "decoy_emp_p": float(f"{emp_p:.4g}"),
    }


def main():
    print("Loading GSE348248 counts & metadata...")
    raw = pd.read_csv(COUNTS_PATH, sep="\t", index_col=0)
    # Normalize column names to LSKY25xxx
    col_map = {c: c.split("-")[0].upper() for c in raw.columns}
    raw.columns = [col_map[c] for c in raw.columns]
    meta = parse_metadata(META_PATH)
    common = [c for c in meta.index if c in raw.columns]
    raw = raw[common]
    meta = meta.loc[common].copy()
    print(f"Aligned samples: {len(common)} (Practitioners={int(meta['practitioner'].sum())}, Controls={int((1-meta['practitioner']).sum())})")

    # Basic QC metrics BEFORE filtering
    lib_sizes = raw.sum(axis=0)
    detected_genes = (raw >= 10).sum(axis=0)
    meta["lib_size"] = lib_sizes
    meta["log_libsize"] = np.log10(lib_sizes)
    meta["detected_genes_ge10"] = detected_genes

    # Keep expressed genes: count >= 10 in at least 15 samples (~25% of cohort)
    keep = (raw >= 10).sum(axis=1) >= 15
    expr_raw = raw.loc[keep].copy()
    print(f"Expressed genes (>=10 counts in >=15 samples): {len(expr_raw)} / {len(raw)}")

    # Map Ensembl IDs to HGNC symbols
    ens_map = map_ensembl_ids(expr_raw.index.tolist())
    ens_base = [e.split(".")[0] for e in expr_raw.index]
    symbols = [ens_map.get(b, {}).get("symbol", b) for b in ens_base]
    biotypes = [ens_map.get(b, {}).get("biotype", "") for b in ens_base]
    expr_raw["symbol"] = symbols
    # Deduplicate by symbol keeping highest total count
    expr_raw["_tot"] = expr_raw.drop(columns=["symbol"]).sum(axis=1)
    expr_sym = expr_raw.sort_values("_tot", ascending=False).drop_duplicates("symbol").set_index("symbol").drop(columns=["_tot"])

    # Compute globin read fraction directly on raw counts BEFORE in-silico globin depletion
    globin_present = [g for g in LINEAGE_MARKERS["globin"] if g in expr_sym.index]
    meta["globin_frac"] = expr_sym.loc[globin_present].sum(axis=0) / lib_sizes

    # CRITICAL WHOLE-BLOOD FIX: In-silico globin depletion BEFORE median-of-ratios normalization
    # (PAXgene whole blood has 35-68% globin reads; normalizing WITH globin shifts every leukocyte gene!)
    non_globin_all = [g for g in expr_sym.index if g not in set(LINEAGE_MARKERS["globin"])]
    meta["non_globin_lib_size"] = expr_sym.loc[non_globin_all].sum(axis=0)
    meta["log_libsize"] = np.log10(meta["non_globin_lib_size"])
    log2cpm_sym, size_factors = tmm_like_log2cpm(expr_sym.loc[non_globin_all])
    meta["size_factor"] = size_factors

    # Molecular sex check (XIST vs RPS4Y1)
    sex_mismatch = []
    if "XIST" in log2cpm_sym.index and "RPS4Y1" in log2cpm_sym.index:
        xist = log2cpm_sym.loc["XIST"]
        rps = log2cpm_sym.loc["RPS4Y1"]
        for sid in meta.index:
            inferred_male = 1 if (rps[sid] > 2.0 and xist[sid] < 2.0) else 0
            if inferred_male != int(meta.loc[sid, "sex_male"]):
                sex_mismatch.append((sid, int(meta.loc[sid, "sex_male"]), float(xist[sid]), float(rps[sid])))
    print(f"Molecular sex check mismatches: {len(sex_mismatch)} {sex_mismatch}")

    # QC comparison for flagged low-complexity controls
    qc_summary = {
        "n_total": len(meta),
        "n_expressed_genes": int(len(expr_raw)),
        "n_unique_symbols": int(len(expr_sym)),
        "sex_mismatches": sex_mismatch,
        "lib_size_median_M": round(float(meta["lib_size"].median() / 1e6), 2),
        "lib_size_min_M": round(float(meta["lib_size"].min() / 1e6), 2),
        "lib_size_max_M": round(float(meta["lib_size"].max() / 1e6), 2),
        "globin_frac_practitioner_median": round(float(meta.loc[meta["practitioner"] == 1, "globin_frac"].median()), 4),
        "globin_frac_control_median": round(float(meta.loc[meta["practitioner"] == 0, "globin_frac"].median()), 4),
        "globin_frac_mw_p": float(f"{stats.mannwhitneyu(meta.loc[meta['practitioner']==1, 'globin_frac'], meta.loc[meta['practitioner']==0, 'globin_frac']).pvalue:.4g}"),
        "geo_flagged_samples": {},
    }
    for sid in sorted(GEO_LOW_COMPLEXITY_IDS):
        if sid in meta.index:
            qc_summary["geo_flagged_samples"][sid] = {
                "lib_size_M": round(float(meta.loc[sid, "lib_size"] / 1e6), 2),
                "detected_genes": int(meta.loc[sid, "detected_genes_ge10"]),
                "globin_frac": round(float(meta.loc[sid, "globin_frac"]), 4),
            }

    # Leukocyte lineage scores on QC-clean cohort (N=58)
    meta_qc = meta.loc[meta["geo_low_complexity"] == 0].copy()
    log2_qc = log2cpm_sym[meta_qc.index].copy()

    lineage_stats = {}
    for lin, genes in LINEAGE_MARKERS.items():
        if lin == "globin":
            continue
        sc, pres = module_score(log2_qc, genes)
        meta_qc[f"lin_{lin}"] = sc
        p_vals = sc.loc[meta_qc["practitioner"] == 1]
        c_vals = sc.loc[meta_qc["practitioner"] == 0]
        u_stat, mw_p = stats.mannwhitneyu(p_vals, c_vals)
        d = (p_vals.mean() - c_vals.mean()) / np.sqrt(0.5 * (p_vals.var() + c_vals.var()))
        lineage_stats[lin] = {
            "markers_present": len(pres),
            "practitioner_mean_z": round(float(p_vals.mean()), 3),
            "control_mean_z": round(float(c_vals.mean()), 3),
            "cohens_d": round(float(d), 3),
            "mw_p": float(f"{mw_p:.4g}"),
        }
    # NLR proxy = neutrophil - mean(T, B, NK)
    meta_qc["nlr_proxy"] = meta_qc["lin_neutrophil"] - meta_qc[["lin_t_cell", "lin_b_cell", "lin_nk_cell"]].mean(axis=1)
    p_nlr = meta_qc.loc[meta_qc["practitioner"] == 1, "nlr_proxy"]
    c_nlr = meta_qc.loc[meta_qc["practitioner"] == 0, "nlr_proxy"]
    lineage_stats["nlr_proxy"] = {
        "practitioner_mean_z": round(float(p_nlr.mean()), 3),
        "control_mean_z": round(float(c_nlr.mean()), 3),
        "cohens_d": round(float((p_nlr.mean() - c_nlr.mean()) / np.sqrt(0.5 * (p_nlr.var() + c_nlr.var()))), 3),
        "mw_p": float(f"{stats.mannwhitneyu(p_nlr, c_nlr).pvalue:.4g}"),
    }

    print("\n=== QC & LEUKOCYTE LINEAGE CONFOUND CHECK (N=58 QC-clean) ===")
    print(json.dumps(qc_summary, indent=2))
    print("\nLineage differences (Practitioner vs Control):")
    for k, v in lineage_stats.items():
        print(f"  {k:12s}: d={v['cohens_d']:+.3f} | p={v['mw_p']}")

    # Run Nested Differential Expression Models (N=58)
    # Remove globin genes from DE testing to avoid globin-dominated ranks
    non_globin = [g for g in log2_qc.index if g not in set(LINEAGE_MARKERS["globin"])]
    Y_qc = log2_qc.loc[non_globin]

    cols_m0 = ["practitioner"]
    cols_m1 = ["practitioner", "age", "sex_male", "bmi", "ses_upper", "log_libsize", "globin_frac"]
    cols_m2 = cols_m1 + ["lin_neutrophil", "lin_t_cell", "lin_b_cell", "lin_nk_cell", "lin_monocyte", "lin_platelet"]

    de_m0 = fit_ols_matrix(Y_qc, meta_qc[cols_m0], "practitioner")
    de_m1 = fit_ols_matrix(Y_qc, meta_qc[cols_m1], "practitioner")
    de_m2 = fit_ols_matrix(Y_qc, meta_qc[cols_m2], "practitioner")

    # Also Model 1 & Model 2 on ALL N=60 samples (sensitivity check!)
    meta_60 = meta.copy()
    for lin, genes in LINEAGE_MARKERS.items():
        if lin == "globin":
            continue
        sc, _ = module_score(log2cpm_sym, genes)
        meta_60[f"lin_{lin}"] = sc
    de_m2_n60 = fit_ols_matrix(log2cpm_sym.loc[non_globin], meta_60[cols_m2], "practitioner")

    # Model 3: Within-practitioner years_of_practice dose-response (n=30)
    meta_prac = meta_qc.loc[meta_qc["practitioner"] == 1].copy()
    Y_prac = Y_qc[meta_prac.index]
    cols_m3 = ["years_of_practice", "age", "sex_male", "bmi", "log_libsize", "globin_frac", "lin_neutrophil", "lin_t_cell", "lin_monocyte"]
    de_m3 = fit_ols_matrix(Y_prac, meta_prac[cols_m3], "years_of_practice")

    de_counts = {
        "m0_raw_fdr05": int((de_m0["fdr"] < 0.05).sum()),
        "m0_raw_fdr10": int((de_m0["fdr"] < 0.10).sum()),
        "m0_raw_p001": int((de_m0["pval"] < 0.001).sum()),
        "m1_demo_tech_fdr05": int((de_m1["fdr"] < 0.05).sum()),
        "m1_demo_tech_fdr10": int((de_m1["fdr"] < 0.10).sum()),
        "m1_demo_tech_p001": int((de_m1["pval"] < 0.001).sum()),
        "m2_comp_adj_fdr05": int((de_m2["fdr"] < 0.05).sum()),
        "m2_comp_adj_fdr10": int((de_m2["fdr"] < 0.10).sum()),
        "m2_comp_adj_p001": int((de_m2["pval"] < 0.001).sum()),
        "m2_comp_adj_p005": int((de_m2["pval"] < 0.005).sum()),
        "m2_n60_fdr05": int((de_m2_n60["fdr"] < 0.05).sum()),
        "m2_n60_fdr10": int((de_m2_n60["fdr"] < 0.10).sum()),
        "m3_years_dose_fdr10": int((de_m3["fdr"] < 0.10).sum()),
        "m3_years_dose_p001": int((de_m3["pval"] < 0.001).sum()),
    }
    print("\n=== DIFFERENTIAL EXPRESSION COUNTS ACROSS CONFOUND GATES ===")
    print(json.dumps(de_counts, indent=2))

    # How much of M1 signal survives M2 composition adjustment?
    m1_sig = set(de_m1.index[de_m1["pval"] < 0.005])
    m2_sig = set(de_m2.index[de_m2["pval"] < 0.005])
    overlap_m1_m2 = sorted(m1_sig & m2_sig)
    print(f"Genes at p<0.005: M1={len(m1_sig)}, M2={len(m2_sig)}, Surviving BOTH M1 & M2={len(overlap_m1_m2)} ({100*len(overlap_m1_m2)/max(len(m1_sig),1):.1f}% retention)")

    # Print top 25 Model 2 (composition-adjusted) genes
    top_m2 = de_m2.sort_values("pval").head(40).copy()
    top_m2["beta_m1"] = de_m1.loc[top_m2.index, "beta"]
    top_m2["p_m1"] = de_m1.loc[top_m2.index, "pval"]
    top_m2["beta_m3_yrs"] = de_m3.loc[top_m2.index, "beta"]
    top_m2["p_m3_yrs"] = de_m3.loc[top_m2.index, "pval"]
    top_m2.to_csv(os.path.join(RES_DIR, "gse348248_top40_model2_comp_adj.csv"))
    de_m2.sort_values("pval").head(300).to_csv(os.path.join(RES_DIR, "gse348248_top300_model2_comp_adj.csv"))
    de_m1.sort_values("pval").head(300).to_csv(os.path.join(RES_DIR, "gse348248_top300_model1_demo.csv"))

    print("\n=== TOP 25 COMPOSITION-ADJUSTED GENES (MODEL 2, N=58) ===")
    for g, r in top_m2.head(25).iterrows():
        print(f"  {g:14s} | log2FC_M2={r['beta']:+.3f} (t={r['t']:+.2f}, p={r['pval']:.2e}, FDR={r['fdr']:.3f}) | M1={r['beta_m1']:+.3f} | yrs_beta={r['beta_m3_yrs']:+.4f} (p={r['p_m3_yrs']:.3f})")

    # Test pre-registered biological & DNA modules with 1,000 expression-matched decoys
    rng = np.random.default_rng(20261206)
    module_results = {}
    print("\n=== PRE-REGISTERED BIOLOGICAL & DNA AXES (1,000 MATCHED DECOYS) ===")
    for mod, genes in BIO_MODULES.items():
        r_m1 = test_module_with_decoys(Y_qc, meta_qc, cols_m1, "practitioner", genes, rng)
        r_m2 = test_module_with_decoys(Y_qc, meta_qc, cols_m2, "practitioner", genes, rng)
        r_m3 = test_module_with_decoys(Y_prac, meta_prac, cols_m3, "years_of_practice", genes, rng)
        module_results[mod] = {"model1_demo": r_m1, "model2_comp_adj": r_m2, "model3_years_dose": r_m3}
        if r_m1 and r_m2:
            print(f"  {mod:26s} ({r_m2['n_genes_present']:2d}g): M1 t={r_m1['t_stat']:+.2f} (p={r_m1['ols_p']}, decoy_p={r_m1['decoy_emp_p']}) | M2(comp-adj) t={r_m2['t_stat']:+.2f} (p={r_m2['ols_p']}, decoy_p={r_m2['decoy_emp_p']}) | Yrs t={r_m3['t_stat']:+.2f} (p={r_m3['ols_p']})")

    summary = {
        "dataset": "GSE348248",
        "epistemic_label": "EXPLORATORY_CROSS_SECTIONAL_ASSOCIATION_ONLY",
        "qc": qc_summary,
        "lineage_confounds_n58": lineage_stats,
        "de_counts": de_counts,
        "m1_to_m2_p005_retention_pct": round(100 * len(overlap_m1_m2) / max(len(m1_sig), 1), 1),
        "top25_model2_comp_adj": top_m2.head(25).reset_index().to_dict(orient="records"),
        "preregistered_bio_modules": module_results,
    }
    with open(os.path.join(RES_DIR, "gse348248_pilot_summary.json"), "w") as f:
        json.dump(summary, f, indent=2)
    print("\nSaved full pilot summary to", os.path.join(RES_DIR, "gse348248_pilot_summary.json"))


if __name__ == "__main__":
    main()
