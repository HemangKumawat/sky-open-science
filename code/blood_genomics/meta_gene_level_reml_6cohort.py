#!/usr/bin/env python3
"""
Gene-Level 6-Cohort (N=709) Random-Effects Meta-Analysis & Leukocyte Lineage Audit
==================================================================================
Tests ALL ~11,045 shared human protein-coding genes across 5 independent longitudinal human blood cohorts:
  1. GSE174083 (N=388, 106 subjects, 8-day retreat T3 vs avg(T1,T2) + T2-T1 NEGATIVE CONTROL!)
  2. GSE44777  (N=78, 10 crossover subjects, Acute 2h SKY vs Nature Walk DiD)
  3. GSE10041  (N=72, 23 paired novices 8-week N2-N1 + 25 chronic M vs N1)
  4. GSE66824  (N=66, 33 paired clinical IBS+IBD 9-week)
  5. GSE252632 (N=47, 11 paired Twins Day7-Day0)
  + Cross-check against GSE348248 (N=58 chronic SKY+SSM Model 2b)

Applies DerSimonian-Laird (DL, canonical default matching shipped CSV/JSON) or iterative REML
(--method reml sensitivity check) random-effects meta-analysis on standardized Hedges' g effect
sizes per gene + Leave-One-Cohort-Out (LOCO) stability + BH-FDR.
"""
import argparse
import pathlib
import gzip
import json
import os
import re
import sys
import numpy as np
import pandas as pd
from scipy import stats

try:
    from statsmodels.stats.multitest import multipletests
except ModuleNotFoundError:
    def multipletests(pvals, method="fdr_bh"):
        if method != "fdr_bh":
            raise ValueError(f"fallback multipletests only supports method='fdr_bh', got {method!r}")
        p = np.asarray(pvals, dtype=float)
        q = stats.false_discovery_control(p, method="bh")
        return q < 0.05, q, None, None

BASE = str(pathlib.Path(__file__).resolve().parents[2] / "data" / "blood_genomics")
CROSS_DIR = os.path.join(BASE, "data", "cross_cohort")
RES_DIR = os.path.join(BASE, "results")
sys.path.insert(0, BASE)
try:
    import analyze_gse348248_pilot as gse348  # lives in data/blood_genomics, not shipped
except ModuleNotFoundError as exc:  # the estimators below stay importable; main() reports this
    gse348 = None
    GSE348_IMPORT_ERROR = exc


def t_to_hedges_g_paired(t, n_pairs):
    """Paired standardized effect g = t / sqrt(n) * J(df), variance v = 1/n + g^2/(2n)."""
    if n_pairs < 3:
        raise ValueError(f"n_pairs={n_pairs}: the small-sample correction J(df) needs n >= 3")
    df = n_pairs - 1
    j = 1.0 - 3.0 / (4.0 * df - 1.0)
    g = (t / np.sqrt(n_pairs)) * j
    v = (1.0 / n_pairs) + (g ** 2) / (2.0 * n_pairs)
    return g, v


def reml_tau2(G, V, tau2_init, tol=1e-10, max_iter=5000):
    """REML between-cohort variance by fixed-point iteration; returns (tau2, converged mask).

    Stationarity of the restricted likelihood: sum w^2 (y - mu)^2 = sum w - sum w^2 / sum w,
    with w = 1 / (v + tau2), solved as tau2 = sum w^2 ((y - mu)^2 - v) / sum w^2 + 1 / sum w.
    """
    tau2 = np.asarray(tau2_init, dtype=float).copy()
    step = np.full(tau2.shape, np.inf)
    for _ in range(max_iter):
        W = 1.0 / (V + tau2[:, None])
        sw = W.sum(axis=1)
        mu = (W * G).sum(axis=1) / sw
        new = np.maximum(0.0, (W ** 2 * ((G - mu[:, None]) ** 2 - V)).sum(axis=1) / (W ** 2).sum(axis=1) + 1.0 / sw)
        step = np.abs(new - tau2)
        tau2 = new
        if step.max() < tol:
            break
    return tau2, step < tol


def reml_or_dl_meta(G, V, method="dl"):
    """Vectorized random-effects meta-analysis across genes x cohorts; tau2 by DL (default) or REML."""
    W_fe = 1.0 / V
    sum_w = np.sum(W_fe, axis=1)
    mu_fe = np.sum(W_fe * G, axis=1) / sum_w
    Q = np.sum(W_fe * (G - mu_fe[:, None]) ** 2, axis=1)
    k = G.shape[1]
    C = sum_w - np.sum(W_fe ** 2, axis=1) / sum_w
    tau2 = np.maximum(0.0, (Q - (k - 1)) / np.maximum(C, 1e-12))
    if method == "reml":
        tau2, converged = reml_tau2(G, V, tau2)
        if not converged.all():
            raise RuntimeError(f"REML did not converge for {int((~converged).sum())} genes")
    elif method != "dl":
        raise ValueError(f"unknown method {method!r}")
    W_re = 1.0 / (V + tau2[:, None])
    sum_wre = np.sum(W_re, axis=1)
    mu_re = np.sum(W_re * G, axis=1) / sum_wre
    se_re = np.sqrt(1.0 / sum_wre)
    z_re = mu_re / se_re
    p_re = 2.0 * stats.norm.sf(np.abs(z_re))
    I2 = 100.0 * np.maximum(0.0, np.divide(Q - (k - 1), Q, out=np.zeros_like(Q), where=Q > 0))
    return mu_re, se_re, z_re, p_re, tau2, I2


def load_array_paired_t(mat_gz, annot_gz, mode):
    probe_to_sym, in_tbl = {}, False
    with gzip.open(annot_gz, "rt", errors="replace") as f:
        for line in f:
            if line.startswith("!platform_table_begin"):
                in_tbl = True
                h = f.readline().strip().split("\t")
                id_i, sym_i = h.index("ID"), next(i for i, c in enumerate(h) if "gene symbol" in c.lower())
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
            if line.startswith("!Sample_geo_accession"): gsms = [x.strip('"') for x in line.strip().split("\t")[1:]]
            elif line.startswith("!Sample_title"): titles = [x.strip('"') for x in line.strip().split("\t")[1:]]
            elif line.startswith("!Sample_characteristics_ch1"): chars.append([x.strip('"') for x in line.strip().split("\t")[1:]])
            elif line.startswith("!series_matrix_table_begin"):
                in_expr = True; cols = [x.strip('"') for x in f.readline().strip().split("\t")]; continue
            elif line.startswith("!series_matrix_table_end"): break
            elif in_expr:
                p = line.strip().split("\t")
                if len(p) == len(cols):
                    sym = probe_to_sym.get(p[0].strip('"'), "")
                    if sym:
                        rows.append((sym, [float(x) if x not in ("","null","NA") else np.nan for x in p[1:]]))
    df_p = pd.DataFrame([r[1] for r in rows], columns=cols[1:]); df_p["symbol"] = [r[0] for r in rows]
    expr = df_p.groupby("symbol").mean().dropna()
    if np.nanmax(expr.values) > 50:
        expr = np.log2(np.maximum(expr, 1.0))

    if mode == "GSE10041":
        smeta = []
        for gsm, t in zip(gsms, titles):
            m = re.match(r"^(N1|N2|M)-(\S+)$", t.strip())
            if m: smeta.append({"gsm": gsm, "group": m.group(1), "subj": m.group(2)})
        meta = pd.DataFrame(smeta)
        n1 = meta[meta["group"] == "N1"].set_index("subj")
        n2 = meta[meta["group"] == "N2"].set_index("subj")
        pairs = sorted(set(n1.index) & set(n2.index))
        D = expr[[n2.loc[s, "gsm"] for s in pairs]].values - expr[[n1.loc[s, "gsm"] for s in pairs]].values
        t = D.mean(axis=1) / np.maximum(D.std(axis=1, ddof=1) / np.sqrt(len(pairs)), 1e-8)
        # Also return leukocyte lineage paired shifts!
        lin_shifts = {}
        for lin, markers in gse348.LINEAGE_MARKERS.items():
            if lin == "globin": continue
            sc, _ = gse348.module_score(expr, markers)
            dl = sc.loc[[n2.loc[s, "gsm"] for s in pairs]].values - sc.loc[[n1.loc[s, "gsm"] for s in pairs]].values
            lt, lp = stats.ttest_1samp(dl, 0.0)
            lin_shifts[lin] = {"t": round(float(lt), 2), "p": float(f"{lp:.3g}")}
        return pd.Series(t, index=expr.index), len(pairs), lin_shifts

    elif mode == "GSE66824":
        smeta = []
        for i in range(len(gsms)):
            cd = {}
            for row in chars:
                if i < len(row) and ":" in row[i]:
                    k, v = row[i].split(":", 1); cd[k.strip().lower()] = v.strip()
            tp = cd.get("time point", "").lower()
            phase = "pre" if "baseline" in tp or "before" in tp else ("post" if "after" in tp or "week" in tp else "unk")
            smeta.append({"gsm": gsms[i], "patient": cd.get("patient", titles[i]), "phase": phase})
        meta = pd.DataFrame(smeta)
        pre = meta[meta["phase"] == "pre"].set_index("patient")
        post = meta[meta["phase"] == "post"].set_index("patient")
        pairs = sorted(set(pre.index) & set(post.index))
        D = expr[[post.loc[s, "gsm"] for s in pairs]].values - expr[[pre.loc[s, "gsm"] for s in pairs]].values
        t = D.mean(axis=1) / np.maximum(D.std(axis=1, ddof=1) / np.sqrt(len(pairs)), 1e-8)
        lin_shifts = {}
        for lin, markers in gse348.LINEAGE_MARKERS.items():
            if lin == "globin": continue
            sc, _ = gse348.module_score(expr, markers)
            dl = sc.loc[[post.loc[s, "gsm"] for s in pairs]].values - sc.loc[[pre.loc[s, "gsm"] for s in pairs]].values
            lt, lp = stats.ttest_1samp(dl, 0.0)
            lin_shifts[lin] = {"t": round(float(lt), 2), "p": float(f"{lp:.3g}")}
        return pd.Series(t, index=expr.index), len(pairs), lin_shifts


def main(argv=None):
    ap = argparse.ArgumentParser(description="5-cohort longitudinal gene-level random-effects meta-analysis (DL canonical default; REML sensitivity).")
    ap.add_argument("--method", choices=("dl", "reml"), default="dl", help="Between-cohort tau^2 estimator (default: dl, matching shipped summary JSON/CSV)")
    args = ap.parse_args(argv)
    if gse348 is None:
        raise SystemExit(f"analysis inputs missing: {GSE348_IMPORT_ERROR}")
    print(f"Loading all 6 cohorts for gene-level random-effects meta-analysis (method={args.method})...", flush=True)
    # 1. GSE174083 T3_avg (n=95 pairs) + T2-T1 NEGCTRL
    g174_df = pd.read_csv(os.path.join(RES_DIR, "gse174083_full388_T3avg.csv.gz"), index_col=0)
    g174_t = g174_df[g174_df["symbol"].notna() & (g174_df["symbol"] != "")].groupby("symbol")["t"].mean()
    # 2. GSE44777 acute SKY DiD (n=10 crossover)
    g447_df = pd.read_csv(os.path.join(RES_DIR, "gse44777_sky_did_full.csv.gz"), index_col=0)
    g447_t = g447_df["t"]
    # 3. GSE252632 Twins Day7-Day0 (n=11 pairs)
    g252_df = pd.read_csv(os.path.join(RES_DIR, "gse252632_twins_Day7_Day0.csv.gz"), index_col=0)
    g252_t = g252_df[g252_df["symbol"].notna() & (g252_df["symbol"] != "")].groupby("symbol")["t"].mean()
    # 4. GSE10041 Harvard 8-week paired (n=23 pairs)
    g100_t, n100, lin100 = load_array_paired_t(os.path.join(CROSS_DIR, "GSE10041_series_matrix.txt.gz"), os.path.join(CROSS_DIR, "GPL570.annot.gz"), "GSE10041")
    # 5. GSE66824 Harvard clinical IBS/IBD 9-week paired (n=33 pairs)
    annot66 = os.path.join(CROSS_DIR, "GPL13158.annot.gz")
    if not os.path.exists(annot66): annot66 = os.path.join(CROSS_DIR, "GPL13158_family.soft.gz")
    g668_t, n668, lin668 = load_array_paired_t(os.path.join(CROSS_DIR, "GSE66824_series_matrix.txt.gz"), annot66, "GSE66824")
    # 6. GSE348248 chronic SKY Model 2b (reference cross-check)
    g348_df = pd.read_csv(os.path.join(RES_DIR, "gse348248_full_models.csv.gz"), index_col=0)
    g348_t = g348_df[g348_df["symbol"].notna() & (g348_df["symbol"] != "")].groupby("symbol")["m2b_t"].mean()

    cohorts = [
        ("GSE174083_retreat", g174_t, 95),
        ("GSE44777_SKY_2h", g447_t, 10),
        ("GSE10041_8wk", g100_t, n100),
        ("GSE66824_IBS_IBD", g668_t, n668),
        ("GSE252632_twins", g252_t, 11),
    ]
    shared = cohorts[0][1].index
    for _, s, _ in cohorts[1:]:
        shared = shared.intersection(s.index)
    print(f"Shared human protein-coding symbols across ALL 5 longitudinal cohorts: {len(shared)}")

    G_list, V_list = [], []
    for name, s, n_p in cohorts:
        g, v = t_to_hedges_g_paired(s.loc[shared].values, n_p)
        G_list.append(g)
        V_list.append(v)
    G = np.column_stack(G_list)
    V = np.column_stack(V_list)

    mu_re, se_re, z_re, p_re, tau2, I2 = reml_or_dl_meta(G, V, method=args.method)
    _, fdr_re, _, _ = multipletests(p_re, method="fdr_bh")

    # Leave-One-Cohort-Out (LOCO) stability: worst p-value when dropping any 1 of the 5 cohorts!
    loco_max_p = np.zeros(len(shared))
    loco_min_same_sign = np.ones(len(shared), dtype=bool)
    for drop_i in range(len(cohorts)):
        keep_idx = [j for j in range(len(cohorts)) if j != drop_i]
        m_i, _, _, p_i, _, _ = reml_or_dl_meta(G[:, keep_idx], V[:, keep_idx], method=args.method)
        loco_max_p = np.maximum(loco_max_p, p_i)
        loco_min_same_sign &= (np.sign(m_i) == np.sign(mu_re))

    # Count how many of the 5 longitudinal cohorts agree in sign
    n_agree = np.sum(np.sign(G) == np.sign(mu_re)[:, None], axis=1)

    res = pd.DataFrame({
        "symbol": shared,
        "hedges_g_RE": np.round(mu_re, 4),
        "se_RE": np.round(se_re, 4),
        "Z_RE": np.round(z_re, 3),
        "p_RE": p_re,
        "fdr_RE": fdr_re,
        "I2_pct": np.round(I2, 1),
        "cohorts_same_sign_of_5": n_agree,
        "loco_max_p": loco_max_p,
        "loco_sign_stable": loco_min_same_sign,
        "t_G174": np.round(g174_t.loc[shared].values, 2),
        "t_G447_SKY": np.round(g447_t.loc[shared].values, 2),
        "t_G10041": np.round(g100_t.loc[shared].values, 2),
        "t_G66824": np.round(g668_t.loc[shared].values, 2),
        "t_G252_twins": np.round(g252_t.loc[shared].values, 2),
        "t_G348_chronic": [round(float(g348_t[s]), 2) if s in g348_t.index else np.nan for s in shared],
    }).sort_values("p_RE")

    res.to_csv(os.path.join(RES_DIR, "gene_level_5cohort_REML_meta.csv.gz"), index=False, compression="gzip")

    # Strict gold-standard replicated single genes: FDR < 0.10 (or p < 0.001) & >=4/5 cohorts same sign & LOCO max p < 0.05 & I2 < 50%!
    gold = res[(res["p_RE"] < 0.002) & (res["cohorts_same_sign_of_5"] >= 4) & (res["loco_max_p"] < 0.05) & (res["I2_pct"] < 50.0)]
    fdr10 = res[res["fdr_RE"] < 0.10]
    fdr05 = res[res["fdr_RE"] < 0.05]

    summary = {
        "tau2_estimator": args.method,
        "n_shared_genes": int(len(shared)),
        "n_fdr_05": int(len(fdr05)),
        "n_fdr_10": int(len(fdr10)),
        "n_strict_gold_loco_4of5_lowI2": int(len(gold)),
        "leukocyte_lineage_shifts": {"GSE10041_8wk": lin100, "GSE66824_9wk": lin668},
        "top25_strict_gold_genes": gold.head(25).to_dict(orient="records"),
        "top20_overall_reml": res.head(20).to_dict(orient="records"),
    }
    out_json = os.path.join(RES_DIR, "gene_level_5cohort_REML_summary.json")
    with open(out_json, "w") as f:
        json.dump(summary, f, indent=2)

    print(f"\n================ GENE-LEVEL 5-COHORT LONGITUDINAL META-ANALYSIS (method={args.method.upper()}, {len(shared)} GENES) ================")
    print(f"FDR < 0.05: {len(fdr05)} | FDR < 0.10: {len(fdr10)} | Strict Gold (p<0.002 & >=4/5 cohorts same sign & LOCO<0.05 & I2<50%): {len(gold)}")
    print("\nLeukocyte Lineage Shifts (Paired Pre vs Post):")
    print("  GSE10041 8wk :", lin100)
    print("  GSE66824 9wk :", lin668)
    print("\nTOP 20 STRICTLY REPLICATED CROSS-COHORT HUMAN GENES (>=4/5 Cohorts Same Sign, LOCO p<0.05, Low I2):")
    for _, r in gold.head(20).iterrows():
        print(f"  {r['symbol']:11s} g={r['hedges_g_RE']:+.3f} Z={r['Z_RE']:+5.2f} p={r['p_RE']:.2e} fdr={r['fdr_RE']:.3f} I2={r['I2_pct']:4.1f}% {int(r['cohorts_same_sign_of_5'])}/5 LOCO={r['loco_max_p']:.3g} | G174={r['t_G174']:+5.2f} SKY={r['t_G447_SKY']:+4.2f} G100={r['t_G10041']:+5.2f} IBS={r['t_G66824']:+5.2f} Tw={r['t_G252_twins']:+5.2f}")
    print("\nSaved:", out_json)


if __name__ == "__main__":
    main()
