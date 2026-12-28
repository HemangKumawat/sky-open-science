#!/usr/bin/env python3
"""
Generate 3 publication-grade (300 DPI PNG + vector PDF) multi-panel figures
strictly from the curated JSON/CSV datasets in ./data/.

Reproducible standalone script — zero hardcoded local machine paths.
"""

from __future__ import annotations

import gzip
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
OUT = ROOT / "papers" / "figures"
OUT.mkdir(parents=True, exist_ok=True)

# Archival scientific palette
INK = "#111827"
SLATE = "#64748B"
GRID = "#E2E8F0"
TEAL = "#0F5257"
TEAL_LT = "#2A9D8F"
COBALT = "#1D4ED8"
AMBER = "#B45309"
CRIMSON = "#B91C1C"
PURPLE = "#6D28D9"
BG_SOFT = "#F8FAFC"

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 8.5,
    "axes.titlesize": 9.5,
    "axes.titleweight": "bold",
    "axes.labelsize": 8.5,
    "axes.edgecolor": "#CBD5E1",
    "axes.linewidth": 0.8,
    "xtick.color": INK,
    "ytick.color": INK,
    "text.color": INK,
    "legend.frameon": True,
    "legend.facecolor": "#FFFFFF",
    "legend.edgecolor": "#CBD5E1",
    "legend.fontsize": 7.5,
    "figure.facecolor": "#FFFFFF",
    "axes.facecolor": "#FFFFFF",
    "savefig.dpi": 300,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})


def despine(ax):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)


def panel_label(ax, label: str):
    ax.text(
        -0.14, 1.07, label, transform=ax.transAxes,
        fontsize=11.5, fontweight="bold", va="top", ha="left", color=INK
    )


def build_fig1_blood_genomics_pharma():
    reml_sum = json.loads((DATA / "blood_genomics/gene_level_5cohort_REML_summary.json").read_text())
    reml_df = pd.read_csv(DATA / "blood_genomics/gene_level_5cohort_REML_meta.csv.gz")
    cg = json.loads((DATA / "phytochem_docking/cellgemma_replicated_and_crispr.json").read_text())
    vina = json.loads((DATA / "phytochem_docking/cartan_pocket_vina_docking.json").read_text())

    fig, axes = plt.subplots(1, 3, figsize=(14.2, 4.6))
    plt.subplots_adjust(wspace=0.38, left=0.06, right=0.98, top=0.86, bottom=0.16)

    # --- Panel (a): 5-Cohort Blind 11,045-Gene REML Top Hubs ---
    ax = axes[0]
    panel_label(ax, "a")
    target_genes = [
        "XAF1", "ISG15", "IFITM3", "IFI44L", "OAS2", "PARP10", "SMYD5",
        "TLR2", "STS", "GLDC"
    ]
    sub = reml_df[reml_df["symbol"].isin(target_genes)].copy()
    sub["order"] = sub["symbol"].apply(lambda s: target_genes.index(s))
    sub = sub.sort_values("order", ascending=False)

    y = np.arange(len(sub))
    colors = []
    for _, r in sub.iterrows():
        if r["fdr_RE"] < 0.05:
            colors.append(COBALT)
        elif r["Z_RE"] > 0:
            colors.append(TEAL_LT)
        else:
            colors.append(CRIMSON)

    ci95 = 1.96 * sub["se_RE"]
    ax.axvline(0, color=SLATE, lw=0.9, ls="--", zorder=1)
    ax.barh(y, sub["hedges_g_RE"], xerr=ci95, height=0.62, color=colors,
            alpha=0.9, capsize=2.5, error_kw={"elinewidth": 0.9, "ecolor": INK}, zorder=3)
    ax.set_yticks(y)
    ylabels = []
    for _, r in sub.iterrows():
        star = " **" if r["fdr_RE"] < 0.05 else (" *" if r["p_RE"] < 0.005 else "")
        ylabels.append(f"{r['symbol']}{star}")
    ax.set_yticklabels(ylabels, fontsize=8, fontweight="bold")
    ax.set_xlabel("Random-Effects Hedges' g (± 95% CI)")
    ax.set_title("5-Cohort Blood REML (11,045 Genes, I² = 0%)")
    ax.set_xlim(-0.48, 0.72)
    ax.grid(axis="x", color=GRID, lw=0.6, zorder=0)
    despine(ax)

    handles = [
        mpatches.Patch(color=COBALT, label="FDR < 0.05 (XAF1/ISG15/IFITM3)"),
        mpatches.Patch(color=TEAL_LT, label="6/6 UP Brakes (PARP10/SMYD5)"),
        mpatches.Patch(color=CRIMSON, label="Top Down (TLR2 #1)"),
    ]
    ax.legend(handles=handles, loc="lower right", fontsize=6.5)

    # --- Panel (b): CellGemma 6-Cell Paired Perturbation Matrix ---
    ax = axes[1]
    panel_label(ax, "b")
    arm_a = cg["arm_a_multicell_6cell_replication_tahoe"]
    order_b = [
        "Withaferin A", "Glycyrrhizic acid", "Andrographolide",
        "Costunolide", "6-Gingerol", "Echitamine", "Apigenin", "Eugenol", "Piperine"
    ]
    base = arm_a["D-Glucose"]
    # Relative shift vs D-Glucose baseline
    d_nrf2 = [arm_a[k]["mean_nrf2_z"] - base["mean_nrf2_z"] for k in order_b]
    d_nfkb = [arm_a[k]["mean_nfkb_z"] - base["mean_nfkb_z"] for k in order_b]
    d_ifn  = [arm_a[k]["mean_ifn_z"]  - base["mean_ifn_z"]  for k in order_b]

    yb = np.arange(len(order_b))[::-1]
    h = 0.25
    ax.axvline(0, color=SLATE, lw=0.9, ls="--", zorder=1)
    ax.barh(yb + h, d_nrf2, height=h, color=TEAL, label="Δ NRF2 (Antioxidant)", zorder=3)
    ax.barh(yb,     d_nfkb, height=h, color=CRIMSON, label="Δ NF-κB (Pro-Inflam)", zorder=3)
    ax.barh(yb - h, d_ifn,  height=h, color=COBALT, label="Δ Type-I IFN", zorder=3)

    ax.set_yticks(yb)
    ax.set_yticklabels(order_b, fontsize=7.8)
    ax.set_xlabel("Mean Z-Shift vs D-Glucose (6 Tahoe Cells)")
    ax.set_title("CellGemma-e4b 6-Cell Replicated Perturbations")
    ax.set_xlim(-1.05, 2.75)
    ax.grid(axis="x", color=GRID, lw=0.6, zorder=0)
    despine(ax)
    ax.annotate("Piperine stress hazard\n(NF-κB +2.41 vs ctrl, p=0.006)", xy=(2.41, yb[-1]), xytext=(1.05, yb[-1] + 2.2),
                fontsize=6.8, fontweight="bold", color=CRIMSON,
                arrowprops=dict(arrowstyle="->", color=CRIMSON, lw=0.9))
    ax.legend(loc="upper right", fontsize=6.8)

    # --- Panel (c): AutoDock Vina TLR2 Pocket vs Decoy-Box Selectivity (Guard G20) ---
    ax = axes[2]
    panel_label(ax, "c")
    tlr2 = vina["guard_G20_decoy_box_selectivity"]["TLR2"]
    for item in tlr2:
        dg = item["dG_pocket"]
        ddg = item["selectivity_ddG"]
        le = item["LE_pocket"]
        lig = item["ligand"]
        role = item["role"]
        if role.startswith("POS_CTRL"):
            c, m = PURPLE, "D"
        elif role == "NEG_CONTROL":
            c, m = SLATE, "s"
        elif le >= 0.30 and ddg <= -2.4:
            c, m = COBALT, "o"
        elif ddg > -0.5 or le < 0.15:
            c, m = CRIMSON, "X"
        else:
            c, m = TEAL_LT, "o"
        ax.scatter(dg, ddg, s=max(40, le * 260), color=c, marker=m,
                   edgecolors=INK, linewidths=0.7, alpha=0.92, zorder=4)

        offsets = {
            "Apigenin": (-6, -15),
            "Withaferin A": (8, -3),
            "Curcumin": (-42, 7),
            "Andrographolide": (-58, 9),
            "CU-CPT22": (8, -11),
            "OUL35": (7, 9),
            "Echitamine": (-44, -12),
            "Glycyrrhizic acid": (-42, 13),
            "Costunolide": (7, 4),
            "D-Glucose": (-50, -3),
            "Eugenol": (7, -11),
        }
        if lig in offsets:
            dx, dy = offsets[lig]
            tag = f"{lig}" + (f" (LE={le:.2f})" if lig in {"Apigenin", "Glycyrrhizic acid"} else "")
            ax.annotate(tag, xy=(dg, ddg), xytext=(dx, dy),
                        textcoords="offset points", fontsize=6.5, color=INK)

    ax.axhline(-2.0, color=SLATE, lw=0.8, ls=":")
    ax.axvline(-7.39, color=PURPLE, lw=0.8, ls=":", alpha=0.7)
    ax.text(-7.32, 0.45, "CU-CPT22\nref (-7.39)", fontsize=6.5, color=PURPLE, va="top")
    ax.set_xlabel("TLR2 Pocket Affinity ΔG (kcal/mol; more negative = tighter)")
    ax.set_ylabel("Decoy-Box Selectivity ΔΔG (kcal/mol)")
    ax.set_title("AutoDock Vina 1.2.7 TLR2 Selectivity (Guard G20)")
    ax.set_xlim(-9.6, -4.3)
    ax.set_ylim(-4.15, 0.65)
    ax.grid(color=GRID, lw=0.6, zorder=0)
    despine(ax)

    leg_c = [
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor=COBALT, markeredgecolor=INK, markersize=6, label="Selective High-LE Lead"),
        plt.Line2D([0], [0], marker="D", color="w", markerfacecolor=PURPLE, markeredgecolor=INK, markersize=5.5, label="Known Pos. Control"),
        plt.Line2D([0], [0], marker="X", color="w", markerfacecolor=CRIMSON, markeredgecolor=INK, markersize=6, label="Non-Binder / Low-LE"),
    ]
    ax.legend(handles=leg_c, loc="upper left", fontsize=6.4)

    fig.suptitle(
        "Figure 1. Multi-Cohort Blood Transcriptomics (N = 709), Single-Cell Perturbation Validation & Structural Docking",
        fontsize=10.5, fontweight="bold", y=0.97
    )
    fig.savefig(OUT / "fig1_blood_genomics_pharma.png", dpi=300)
    fig.savefig(OUT / "fig1_blood_genomics_pharma.pdf")
    plt.close(fig)


def build_fig2_biophysics_hrv():
    bio = json.loads((DATA / "biophysics/sky_biophysical_simulation.json").read_text())
    split = json.loads((DATA / "biophysics/barrier_depth_regime_split.json").read_text())
    hrv = json.loads((DATA / "hrv_validation/physionet_meditation_hrv_validation.json").read_text())

    fig, axes = plt.subplots(1, 3, figsize=(14.2, 4.5))
    plt.subplots_adjust(wspace=0.35, left=0.06, right=0.98, top=0.86, bottom=0.16)

    # --- Panel (a): Fast-Kriya Dead-Space Cliff ---
    ax = axes[0]
    panel_label(ax, "a")
    ds = bio["fast_kriya_deadspace_vt_phase_diagram"]
    vt = [r["fast_kriya_vt_L"] for r in ds]
    paco2 = [r["paco2_min_mmHg"] for r in ds]
    cbf = [r["cbf_min_rel"] * 100 for r in ds]

    ax.axhspan(10, 24, color=CRIMSON, alpha=0.10, zorder=0)
    ax.axhline(24.0, color=CRIMSON, lw=1.0, ls="--", zorder=2)
    ax.axvline(0.310, color=AMBER, lw=1.0, ls=":", zorder=2)
    ax.plot(vt, paco2, "o-", color=TEAL, lw=2.0, markersize=5.5, label="Min PaCO₂ (mmHg)", zorder=4)
    ax.set_xlabel("Fast-Kriya Tidal Volume V_T (L)")
    ax.set_ylabel("Minimum Arterial PaCO₂ (mmHg)", color=TEAL)
    ax.set_ylim(14, 42)
    ax.set_xlim(0.165, 0.465)
    ax.grid(color=GRID, lw=0.6)
    despine(ax)

    ax2 = ax.twinx()
    ax2.spines["top"].set_visible(False)
    ax2.plot(vt, cbf, "s--", color=COBALT, lw=1.5, markersize=4.5, alpha=0.85, label="Min Rel. CBF (%)")
    ax2.set_ylabel("Minimum Cerebral Blood Flow (%)", color=COBALT)
    ax2.set_ylim(45, 105)

    ax.text(0.173, 17.0, "24 mmHg alkalosis / tetany hazard floor", fontsize=6.9, color=CRIMSON, fontweight="bold", va="top")
    ax.annotate("Safe shallow SKY\n(0.255 L → 35.6 mmHg)", xy=(0.255, 35.65), xytext=(0.172, 37.8),
                fontsize=7.0, fontweight="bold", color=TEAL,
                arrowprops=dict(arrowstyle="->", color=TEAL, lw=0.9))
    ax.annotate("Dead-space cliff\nV_T = 0.310 L\n(-10.1 mmHg/+0.1 L)", xy=(0.310, 26.2), xytext=(0.33, 33.0),
                fontsize=6.9, fontweight="bold", color=AMBER,
                arrowprops=dict(arrowstyle="->", color=AMBER, lw=0.9))
    ax.set_title("Fast-Kriya Alveolar Dead-Space Safety Cliff")

    # --- Panel (b): Barrier-Depth Regime Crossover ---
    ax = axes[1]
    panel_label(ax, "b")
    ab = [float(k) for k in sorted(split.keys(), key=float)]
    series = [
        ("slow_01hz", "0.1 Hz Slow Coherent", COBALT, "o-", 2.2),
        ("sky_full", "SKY Full Multi-Rate", TEAL, "s-", 2.4),
        ("sky_no_multirate", "SKY No-Multi-Rate Ablation", TEAL_LT, "^--", 1.5),
        ("hypervent_hold", "Hypervent + Hold (Wim Hof)", CRIMSON, "x:", 1.6),
        ("normal_rest", "Normal Rest Control", SLATE, "d:", 1.4),
    ]
    for key, lbl, col, sty, lw in series:
        vals = [split[f"{x:.2f}"][key] for x in ab]
        ax.plot(ab, vals, sty, color=col, lw=lw, markersize=5, label=lbl)

    ax.axvspan(1.15, 1.48, color=TEAL, alpha=0.07)
    ax.text(1.315, 92, "Locked TRD/PTSD\nSKY > 0.1 Hz\n(36–65% vs 0–1%)",
            fontsize=6.9, ha="center", fontweight="bold", color=TEAL)
    ax.text(0.75, 42, "Mild Stress\n0.1 Hz optimal\n(93–95%)",
            fontsize=6.9, ha="center", fontweight="bold", color=COBALT)
    ax.set_xlabel("Baseline Cortical Rumination Barrier Depth (a_base)")
    ax.set_ylabel("Post-Practice Attractor Escape (%)")
    ax.set_title("Stochastic-Resonance Phase Crossover (N = 300 MC)")
    ax.set_ylim(-3, 105)
    ax.set_xlim(0.60, 1.50)
    ax.grid(color=GRID, lw=0.6)
    despine(ax)
    ax.legend(loc="center left", bbox_to_anchor=(0.01, 0.25), fontsize=6.6)

    # --- Panel (c): PhysioNet Meditation HRV Validation (N = 58) ---
    ax = axes[2]
    panel_label(ax, "c")
    gs = hrv["group_summary"]
    groups = ["chi_pre", "chi_med", "yoga_pre", "yoga_med", "metron_025hz", "normal_rest"]
    labels = ["Chi\nPre", "Chi\nMed", "Yoga\nPre", "Yoga\nMed", "Metron.\n0.25 Hz", "Normal\nRest"]
    mayer = [gs[g]["mayer_004_012_median"] for g in groups]
    rmssd = [gs[g]["rmssd_ms"] for g in groups]
    x = np.arange(len(groups))

    bar_cols = [SLATE, TEAL, SLATE, COBALT, AMBER, "#94A3B8"]
    bars = ax.bar(x, mayer, width=0.58, color=bar_cols, alpha=0.9, edgecolor=INK, linewidth=0.6, zorder=3)
    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=7.4)
    ax.set_ylabel("Median Mayer Band Power 0.04–0.12 Hz (ms²)")
    ax.set_ylim(0, 5600)
    ax.set_title("PhysioNet ECG Validation (N = 58 Recordings)")
    ax.grid(axis="y", color=GRID, lw=0.6, zorder=0)
    despine(ax)

    for b, val in zip(bars, mayer):
        ax.text(b.get_x() + b.get_width() / 2, val + 110, f"{val:.0f}",
                ha="center", va="bottom", fontsize=7.0, fontweight="bold")

    ax.text(
        0.03, 0.96,
        "Paired Med vs Pre (N = 12):\n"
        "• Mayer: 3.26× (p = 2.38e-5)\n"
        "• LF/HF: 4.49× (p = 0.00025)\n"
        "• Active RMSSD: flat (p = 0.32)",
        transform=ax.transAxes, ha="left", va="top", fontsize=6.8,
        bbox=dict(boxstyle="round,pad=0.35", facecolor=BG_SOFT, edgecolor="#CBD5E1", lw=0.8)
    )

    fig.suptitle(
        "Figure 2. Coupled Biophysical SKY Dynamics, Severity-Stratified Phase Crossover & PhysioNet HRV Validation",
        fontsize=10.5, fontweight="bold", y=0.97
    )
    fig.savefig(OUT / "fig2_biophysics_hrv.png", dpi=300)
    fig.savefig(OUT / "fig2_biophysics_hrv.pdf")
    plt.close(fig)


def build_fig3_duallab_eeg_metaepi():
    eeg = json.loads((DATA / "eeg_topology/ds003969_REPLICATION_held58_and_full98.json").read_text())
    dec = json.loads((DATA / "eeg_topology/cartan_dec_eeg_dual_lab_N122.json").read_text())
    me = json.loads((DATA / "meta_epidemiology/meta_epidemiology_audit_285.json").read_text())

    fig, axes = plt.subplots(1, 3, figsize=(14.2, 4.5))
    plt.subplots_adjust(wspace=0.36, left=0.06, right=0.98, top=0.86, bottom=0.17)

    # --- Panel (a): Discovery N=40 vs Held-Out N=58 Collapse ---
    ax = axes[0]
    panel_label(ax, "a")
    s_disc = eeg["splits"]["discovery_N40"]
    s_held = eeg["splits"]["held_out_N58"]

    metrics = [
        ("H1: θ Coh.\nvs Years",
         s_disc["H1_interhemi_coh_theta_years_lin"]["t_yrs_no_resp_drop"],
         s_held["H1_interhemi_coh_theta_years_lin"]["t_yrs_no_resp_drop"]),
        ("H2: θ DFA\nvs Years",
         s_disc["H2_dfa_theta_cpo_years_lin"]["t_yrs_no_resp_drop"],
         s_held["H2_dfa_theta_cpo_years_lin"]["t_yrs_no_resp_drop"]),
        ("H3: Shoonya γ\nRaw (r_EMG=.96)",
         s_disc["H3_shoonya_midline_gamma"]["raw_t"],
         s_held["H3_shoonya_midline_gamma"]["raw_t"]),
        ("H3: Shoonya γ\nEMG-Partialed",
         s_disc["H3_shoonya_midline_gamma"]["t_at_dEMG0"],
         s_held["H3_shoonya_midline_gamma"]["t_at_dEMG0"]),
    ]
    x = np.arange(len(metrics))
    w = 0.34
    ax.axhline(0, color=INK, lw=0.8)
    ax.axhline(1.96, color=SLATE, lw=0.7, ls="--")
    ax.axhline(-1.96, color=SLATE, lw=0.7, ls="--")
    ax.bar(x - w / 2, [m[1] for m in metrics], width=w, color=AMBER, alpha=0.88, edgecolor=INK, lw=0.6, label="Discovery (N = 40)")
    ax.bar(x + w / 2, [m[2] for m in metrics], width=w, color=CRIMSON, alpha=0.88, edgecolor=INK, lw=0.6, label="Held-Out Replication (N = 58)")
    ax.set_xticks(x)
    ax.set_xticklabels([m[0] for m in metrics], fontsize=7.1)
    ax.set_ylabel("Test Statistic (t)")
    ax.set_title("EEG Confound Audit: 0/3 Replicated (Guard G13)")
    ax.set_ylim(-4.0, 4.3)
    ax.grid(axis="y", color=GRID, lw=0.6)
    despine(ax)
    ax.legend(loc="lower right", fontsize=7.0)
    ax.text(0.03, 0.95, "All 3 N=40 hits reversed\nor nullified in held-out N=58",
            transform=ax.transAxes, fontsize=6.9, va="top", color=CRIMSON, fontweight="bold")

    # --- Panel (b): Dual-Lab Cartan-DEC Topological Vortex Suppression ---
    ax = axes[1]
    panel_label(ax, "b")
    l2 = dec["lab2_ds001787_Toulouse_N24"]["surrogate_topology_proof"]
    l1 = dec["lab1_ds003969_India_N98"]["surrogate_topology_proof"]
    bands = ["theta", "alpha", "beta"]
    b_labels = ["Theta\n(4–8 Hz)", "Alpha\n(8–13 Hz)", "Beta\n(13–30 Hz)"]
    v_toul = [l2[b]["vortex_suppression_mean"] for b in bands]
    v_ind  = [l1[b]["vortex_suppression_mean"] for b in bands]

    x = np.arange(len(bands))
    w = 0.34
    ax.axhline(1.0, color=SLATE, lw=1.0, ls="--", label="Channel-Shuffled Null (1.0×)")
    b1 = ax.bar(x - w / 2, v_toul, width=w, color=TEAL, edgecolor=INK, lw=0.6, label="Lab 2: Toulouse ds001787 (N = 24)")
    b2 = ax.bar(x + w / 2, v_ind,  width=w, color=COBALT, edgecolor=INK, lw=0.6, label="Lab 1: India ds003969 (N = 98)")
    for bars in (b1, b2):
        for bar in bars:
            h = bar.get_height()
            ax.text(bar.get_x() + bar.get_width() / 2, h + 0.025, f"{h:.3f}×",
                    ha="center", va="bottom", fontsize=7.0, fontweight="bold")
    ax.set_xticks(x)
    ax.set_xticklabels(b_labels, fontsize=8.0)
    ax.set_ylabel("Vortex Density Ratio (Real / Shuffled Null)")
    ax.set_title("Cartan-DEC Cortical Traveling Waves (N = 122)")
    ax.set_ylim(0, 1.15)
    ax.grid(axis="y", color=GRID, lw=0.6)
    despine(ax)
    ax.legend(loc="center right", fontsize=6.7)
    ax.text(0.50, 0.72, "p < 1e-31 across both continents\n(0/49 FDR features differ in silent meditation)",
            transform=ax.transAxes, ha="center", fontsize=6.7,
            bbox=dict(boxstyle="round,pad=0.3", facecolor=BG_SOFT, edgecolor="#CBD5E1", lw=0.8))

    # --- Panel (c): 285-Study Meta-Epidemiology Simonsohn P-Curve ---
    ax = axes[2]
    panel_label(ax, "c")
    pc = me["pcurve_evidential_value"]["primary_one_per_rct_Simonsohn"]
    pc_all = me["pcurve_evidential_value"]["all_exact_rct_pvals_sensitivity"]
    bins_labels = ["<.01", ".01–.02", ".02–.03", ".03–.04", ".04–.05"]
    primary_pct = [100 * c / pc["n_exact_p_under_05"] for c in pc["bins_0.00_to_0.05_by_0.01"]]
    all_pct = [100 * c / pc_all["n_exact_p_under_05"] for c in pc_all["bins_0.00_to_0.05_by_0.01"]]
    x = np.arange(5)

    ax.axhline(20.0, color=SLATE, lw=0.9, ls="--", label="Flat Null Expectation (20%)")
    ax.plot(x, primary_pct, "o-", color=COBALT, lw=2.3, markersize=6, label="Primary 1/RCT (Z=+2.99, p=0.0014)")
    ax.plot(x, all_pct, "s--", color=TEAL_LT, lw=1.6, markersize=5, label="All Exact RCT p (Z=+4.09, p=2.2e-5)")
    for xi, yp in zip(x, primary_pct):
        ax.text(xi, yp + 2.8, f"{yp:.0f}%", ha="center", fontsize=7.0, fontweight="bold", color=COBALT)

    ax.set_xticks(x)
    ax.set_xticklabels(bins_labels, fontsize=7.6)
    ax.set_xlabel("Exact Significant RCT p-Value Bin")
    ax.set_ylabel("Share of Significant RCTs (%)")
    ax.set_title("285-Study Meta-Epi Simonsohn P-Curve")
    ax.set_ylim(-2, 82)
    ax.grid(color=GRID, lw=0.6)
    despine(ax)
    ax.legend(loc="upper right", fontsize=6.4)

    ax.text(
        0.97, 0.72,
        "104 clean PubMed SKY (5 quarantined)\n"
        "• 83.8% RCTs independent (31/37)\n"
        "• 90.4% citations external (5,781/6,398)\n"
        "• Median RCT N = 57 (47.1% power)",
        transform=ax.transAxes, ha="right", va="top", fontsize=6.4,
        bbox=dict(boxstyle="round,pad=0.32", facecolor=BG_SOFT, edgecolor="#CBD5E1", lw=0.8)
    )

    fig.suptitle(
        "Figure 3. Dual-Lab EEG Confound Audit (N = 122), Topological Traveling Waves & 285-Study Meta-Epidemiology",
        fontsize=10.5, fontweight="bold", y=0.97
    )
    fig.savefig(OUT / "fig3_duallab_eeg_metaepi.png", dpi=300)
    fig.savefig(OUT / "fig3_duallab_eeg_metaepi.pdf")
    plt.close(fig)


def build_fig4_frontier_f1_to_f10():
    f9 = json.loads((DATA / "blood_genomics/f9_single_cell_immune_eqtl_mr.json").read_text())
    f8_path = DATA / "phytochem_docking/f8_mmgbsa_binding_free_energy.json"
    f8 = json.loads(f8_path.read_text()) if f8_path.exists() else None
    f6 = json.loads((DATA / "phytochem_docking/f6_explicit_tip3p_and_covalent_md.json").read_text())
    f10 = json.loads((DATA / "eeg_topology/f10_sleep_resp_cartan_dec.json").read_text())

    fig, axes = plt.subplots(1, 3, figsize=(14.4, 4.6))
    plt.subplots_adjust(wspace=0.40, left=0.07, right=0.98, top=0.85, bottom=0.17)

    # --- Panel (a): Frontier F9 Single-Cell & Purified-Lineage Immune eQTL MR ---
    ax = axes[0]
    panel_label(ax, "a")
    gs = [g for g in f9["per_gene_lineage_mr"] if g["n_lineage_coloc_traits"] > 0]
    gs = sorted(gs, key=lambda x: x["n_lineage_coloc_traits"])
    comp_colors = {
        "MYELOID_INNATE": TEAL,
        "ADAPTIVE_T_CELL": COBALT,
        "ADAPTIVE_B_CELL": PURPLE,
        "INNATE_LYMPHOID_NK": AMBER,
    }
    ya = np.arange(len(gs))
    vals = [g["n_lineage_coloc_traits"] for g in gs]
    cols = [comp_colors.get(g["dominant_compartment"], SLATE) for g in gs]
    ax.barh(ya, vals, height=0.62, color=cols, alpha=0.9, zorder=3)
    for yi, g in enumerate(gs):
        ax.text(g["n_lineage_coloc_traits"] + 3.5, yi, f"{g['n_lineage_coloc_traits']} ({g['n_exact_lead_mr']} MR)", va="center", fontsize=6.8, color=INK)
    ax.set_yticks(ya)
    ax.set_yticklabels([g["gene"] for g in gs], fontsize=8, fontweight="bold")
    ax.set_xlim(0, max(vals) * 1.32)
    ax.set_xlabel("Lineage Coloc Hits (PP.H4 ≥ 0.75, Steiger PASS)")
    ax.set_title("F9: Single-Cell Immune eQTL MR (G31)")
    ax.grid(axis="x", color=GRID, lw=0.6, zorder=0)
    despine(ax)
    ax.legend(
        handles=[
            mpatches.Patch(color=TEAL, label="Myeloid Innate"),
            mpatches.Patch(color=COBALT, label="Adaptive T Cell"),
            mpatches.Patch(color=PURPLE, label="Adaptive B Cell"),
        ],
        loc="lower right", fontsize=6.5,
    )

    # --- Panel (b): Frontier F8 Multi-Replica Explicit TIP3P MM-GBSA (or F6 fallback) ---
    ax = axes[1]
    panel_label(ax, "b")
    if f8 is not None:
        cpx = list(reversed(f8["complexes"]))
        yb = np.arange(len(cpx))
        dgs = [-c["dG_mmgbsa_pooled_mean_kcal_mol"] for c in cpx]
        sds = [c["dG_mmgbsa_pooled_sd_kcal_mol"] for c in cpx]
        bcols = [
            PURPLE if "positive" in c["role"] else (CRIMSON if "negative" in c["role"] else (COBALT if "TLR2" in c["complex"] else TEAL))
            for c in cpx
        ]
        ax.barh(yb, dgs, xerr=sds, height=0.58, color=bcols, alpha=0.9, capsize=3, error_kw={"elinewidth": 0.9, "ecolor": INK}, zorder=3)
        for yi, c in enumerate(cpx):
            ax.text(-c["dG_mmgbsa_pooled_mean_kcal_mol"] + c["dG_mmgbsa_pooled_sd_kcal_mol"] + 0.8, yi, f"LE={c['LE_mmgbsa_kcal_per_heavy']:.2f}", va="center", fontsize=7.0, fontweight="bold", color=INK)
        ax.set_yticks(yb)
        ax.set_yticklabels([c["complex"].replace("_", "\n") for c in cpx], fontsize=7.2, fontweight="bold")
        ax.set_xlim(0, max(d + s for d, s in zip(dgs, sds)) * 1.28)
        ax.set_xlabel("−ΔG_bind MM-GBSA (kcal/mol, Higher = Stronger)")
        ax.set_title("F8: Explicit TIP3P MM-GBSA Free Energy")
    else:
        cpx = list(reversed(f6["complexes"]))
        yb = np.arange(len(cpx))
        rmsd = [c["equilibrated_mean_RMSD_A"] for c in cpx]
        ax.barh(yb, rmsd, height=0.58, color=[PURPLE, CRIMSON, COBALT, TEAL], alpha=0.9, zorder=3)
        ax.set_yticks(yb)
        ax.set_yticklabels([c["complex"].replace("_", "\n") for c in cpx], fontsize=7.2, fontweight="bold")
        ax.set_xlabel("Equilibrated Ligand RMSD (Å)")
        ax.set_title("F6: 2.0 ns Explicit TIP3P MD Stability")
    ax.grid(axis="x", color=GRID, lw=0.6, zorder=0)
    despine(ax)

    # --- Panel (c): Frontier F10 4th-Lab Sleep PSG Cartan-DEC Trajectory ---
    ax = axes[2]
    panel_label(ax, "c")
    stages = ["Wake", "N1", "N2", "N3", "REM"]
    traj = f10["sleep_stage_trajectory_emg_adjusted"]
    pgd_vals = [traj[s]["delta_pgd_emg_adj"] for s in stages]
    vs_vals = [traj[s]["delta_vsupp_emg_adj"] for s in stages]
    xc = np.arange(len(stages))
    bars = ax.bar(xc, pgd_vals, width=0.56, color=[SLATE, SLATE, COBALT, TEAL, PURPLE], alpha=0.88, zorder=3)
    for xi, v in enumerate(pgd_vals):
        ax.text(xi, v + 0.006, f"+{v:.3f}", ha="center", fontsize=7.0, fontweight="bold", color=INK)
    ax.set_xticks(xc)
    ax.set_xticklabels(stages, fontsize=8, fontweight="bold")
    ax.set_ylabel("EMG-Adjusted Delta PGD Excess")
    ax.set_ylim(0.14, 0.32)
    ax.set_title(f"F10: 4th-Lab Sleep PSG (N={f10['n_nights']}, {f10['total_sleep_hours']}h)")
    ax.grid(axis="y", color=GRID, lw=0.6, zorder=0)
    despine(ax)
    ctr = f10["paired_sleep_stage_contrasts"]
    resp = f10["within_night_respiratory_coupling_emg_partialed"]
    ax.text(
        0.04, 0.96,
        f"OpenNeuro ds005555 (Spain, CC0)\n"
        f"• N3 > Wake: t={ctr['N3_vs_Wake_delta_pgd_emg_adj']['t']}, p={ctr['N3_vs_Wake_delta_pgd_emg_adj']['p']:.2e}\n"
        f"• N3 > REM:  t={ctr['N3_vs_REM_delta_pgd_emg_adj']['t']}, p={ctr['N3_vs_REM_delta_pgd_emg_adj']['p']:.2e}\n"
        f"• Resp reg → δPGD: r={resp['r_resp_conc_vs_delta_pgd_emg_adj']['mean_r']:+.3f} (p={resp['r_resp_conc_vs_delta_pgd_emg_adj']['p']:.3f})",
        transform=ax.transAxes, ha="left", va="top", fontsize=6.4,
        bbox=dict(boxstyle="round,pad=0.30", facecolor=BG_SOFT, edgecolor="#CBD5E1", lw=0.8),
    )

    fig.suptitle(
        "Figure 4. Frontier F8–F10 Synthesis: Single-Cell Immune eQTL MR, Explicit TIP3P MM-GBSA & 4th-Lab Sleep PSG Topology",
        fontsize=10.5, fontweight="bold", y=0.97,
    )
    fig.savefig(OUT / "fig4_frontier_f1_to_f10.png", dpi=300)
    fig.savefig(OUT / "fig4_frontier_f1_to_f10.pdf")
    docs_assets = ROOT / "docs" / "assets"
    if docs_assets.exists():
        fig.savefig(docs_assets / "fig4_frontier_f1_to_f10.png", dpi=300)
    plt.close(fig)


def build_fig5_v3_forensic_multiverse_6lab():
    t1 = json.loads((DATA / "meta_epidemiology/t1_fulltext_forensic_audit.json").read_text())
    bc100 = json.loads((ROOT / "benchmarks/bioconfound100/leaderboard_results.json").read_text())
    t5 = json.loads((DATA / "replication/t5_multilab_replication.json").read_text())

    fig, axes = plt.subplots(1, 3, figsize=(14.8, 4.8))
    plt.subplots_adjust(wspace=0.44, left=0.125, right=0.98, top=0.84, bottom=0.17)

    # --- Panel (a): T1 Modality- & Comparator-Stratified Forest Plot ---
    ax = axes[0]
    panel_label(ax, "a")
    mm = t1["multi_estimator_meta_analysis"]
    mod = mm["stratified_by_modality"]
    entries = [
        ("Waitlist / TAU\n(All AoL, k=9)", mm["stratified_by_comparator"]["waitlist_or_tau"]["estimators"]["HKSJ"], AMBER),
        ("Overall Pooled\n(All RCTs, k=15)", mm["overall_all_independent_rcts"]["estimators"]["HKSJ"], COBALT),
        ("Active Control\n(Incl. Herbal, k=6)", mm["stratified_by_comparator"]["active_control"]["estimators"]["HKSJ"], TEAL_LT),
        ("Active Control\n(Pure SKY/Cont., k=4)", mod["sky_and_contemplative_only"]["active_control"]["estimators"]["HKSJ"], TEAL),
    ]
    ya = np.arange(len(entries))[::-1]
    ax.axvline(0.0, color=SLATE, lw=1.0, ls="--", zorder=1)
    for yi, (lbl, est, col) in zip(ya, entries):
        g = est["g"]
        lo, hi = est["ci95"]
        ax.errorbar(g, yi, xerr=[[g - lo], [hi - g]], fmt="o", color=col, ecolor=INK,
                    elinewidth=1.4, capsize=3.5, markersize=6.5, zorder=4)
        ax.text(hi + 0.04, yi, f"g={g:+.2f}", va="center", fontsize=7.2, fontweight="bold", color=col)
    ax.set_yticks(ya)
    ax.set_yticklabels([e[0] for e in entries], fontsize=7.4, fontweight="bold")
    ax.set_xlim(-0.55, 1.32)
    ax.set_xlabel("Hedges' g (REML + Conservative HKSJ 95% CI)")
    ax.set_title("T1: Modality & Comparator Shrinkage")
    ax.grid(axis="x", color=GRID, lw=0.6, zorder=0)
    despine(ax)
    sc = t1["statcheck_forensic_audit"]
    gg = t1["grim_grimmer_forensic_audit"]
    ae = t1["adverse_event_reporting_audit"]
    ax.text(
        0.02, 0.72,
        f"231 clean · 72 OA XMLs · 50 RCTs\n"
        f"GRIM: {gg['n_grim_passed']}/{gg['n_grim_cells_tested']} pass (0 strict fail)\n"
        f"Statcheck: {sc['inconsistency_rate_pct']}% incons · AE miss: {ae['missing_adverse_event_rate_pct']}%",
        transform=ax.transAxes, ha="left", va="center", fontsize=6.3,
        bbox=dict(boxstyle="round,pad=0.28", facecolor=BG_SOFT, edgecolor="#CBD5E1", lw=0.8),
    )

    # --- Panel (b): T2 BioConfound-100 Leaderboard (Zero-Stub + Zero-Text-Leakage) ---
    ax = axes[1]
    panel_label(ax, "b")
    lb = bc100["leaderboard"]
    short_map = {
        "Guarded_SkyAllSci_Solver": "Guarded (Sky+AllSci)",
        "Partial_Checklist_Agent": "Partial Checklist",
        "Generic_ML_CV_Heuristic": "Generic ML/CV",
        "Bonferroni_BH_Only": "Bonferroni/BH Only",
        "Naive_Standard_Stats": "Naive Std Stats",
        "Always_Reject_Dummy": "Always-Reject Dummy",
        "Always_Pass_Dummy": "Always-Pass Dummy",
    }
    ordered = [r for r in lb if r["solver"] in short_map]
    yb = np.arange(len(ordered))[::-1]
    mccs = [r["overall"]["mcc"] for r in ordered]
    bcols = [TEAL if r["solver"] == "Guarded_SkyAllSci_Solver" else (SLATE if "Dummy" in r["solver"] else CRIMSON) for r in ordered]
    ax.axvline(0.0, color=INK, lw=0.9, ls="--", zorder=1)
    ax.barh(yb, mccs, height=0.58, color=bcols, alpha=0.88, zorder=3)
    for yi, m in zip(yb, mccs):
        xpos = m + 0.04 if m >= 0 else m - 0.04
        ha = "left" if m >= 0 else "right"
        ax.text(xpos, yi, f"{m:+.2f}", va="center", ha=ha, fontsize=7.0, fontweight="bold", color=INK)
    ax.set_yticks(yb)
    ax.set_yticklabels([short_map[r["solver"]] for r in ordered], fontsize=7.3, fontweight="bold")
    ax.set_xlim(-0.85, 1.28)
    ax.set_xlabel("Matthews Correlation Coefficient (MCC)")
    ax.set_title("T2: BioConfound-100 (72 Traps / 28 Signals)")
    ax.grid(axis="x", color=GRID, lw=0.6, zorder=0)
    despine(ax)
    ax.text(
        0.97, 0.04,
        "Zero-Stub: 100/100 real sims\n"
        "TF-IDF text-only adversary:\n"
        "BalAcc = 0.416 · MCC = −0.165",
        transform=ax.transAxes, ha="right", va="bottom", fontsize=6.4,
        bbox=dict(boxstyle="round,pad=0.28", facecolor=BG_SOFT, edgecolor="#CBD5E1", lw=0.8),
    )

    # --- Panel (c): T5 6-Lab / 6-Country / 4-Hardware N=204 Scalp EEG Replication ---
    ax = axes[2]
    panel_label(ax, "c")
    labs = t5["frontier_F11_unseen_eeg_labs"]["cumulative_6lab_summary"]["labs"]
    yc = np.arange(len(labs))[::-1]
    vs = [l["alpha_vortex_supp"] for l in labs]
    lbls = [f"{l['country']} ({l['dataset']})\nN={l['n_subjects']} · {l['hardware'].split()[0]}" for l in labs]
    ccols = [COBALT if l["dataset"] in ("ds005385", "ds003775") else (PURPLE if l["dataset"] == "ds005555" else TEAL) for l in labs]
    ax.axvline(1.0, color=CRIMSON, lw=1.0, ls="--", label="Shuffled Null (1.0×)", zorder=1)
    ax.barh(yc, vs, height=0.58, color=ccols, alpha=0.88, zorder=3)
    for yi, v in zip(yc, vs):
        ax.text(v + 0.025, yi, f"{v:.3f}×", va="center", fontsize=7.0, fontweight="bold", color=INK)
    ax.set_yticks(yc)
    ax.set_yticklabels(lbls, fontsize=7.0, fontweight="bold")
    ax.set_xlim(0.0, 1.15)
    ax.set_xlabel("Cartan-DEC Alpha Vortex Supp. vs Shuffled Null")
    ax.set_title("T5/F11: 6-Lab, 6-Country Replication (N=204)")
    ax.grid(axis="x", color=GRID, lw=0.6, zorder=0)
    despine(ax)
    ax.legend(loc="lower right", fontsize=6.6)

    fig.suptitle(
        "Figure 5 (v3.0.0). Full-Text Forensic Meta-Epidemiology, BioConfound-100 Zero-Leakage Leaderboard & 6-Lab FM-Clean EEG Replication",
        fontsize=10.3, fontweight="bold", y=0.97,
    )
    fig.savefig(OUT / "fig5_v3_forensic_multiverse_6lab.png", dpi=300)
    fig.savefig(OUT / "fig5_v3_forensic_multiverse_6lab.pdf")
    docs_assets = ROOT / "docs" / "assets"
    if docs_assets.exists():
        fig.savefig(docs_assets / "fig5_v3_forensic_multiverse_6lab.png", dpi=300)
    plt.close(fig)


if __name__ == "__main__":
    build_fig1_blood_genomics_pharma()
    build_fig2_biophysics_hrv()
    build_fig3_duallab_eeg_metaepi()
    build_fig4_frontier_f1_to_f10()
    build_fig5_v3_forensic_multiverse_6lab()
    print("Generated all 5 publication figures in", OUT)
