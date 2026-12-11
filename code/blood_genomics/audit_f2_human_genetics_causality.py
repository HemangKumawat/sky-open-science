#!/usr/bin/env python3
"""
Frontier F2: Human Genetic Causal Validation, Tissue eQTLs & LoF Constraint
===========================================================================
Queries three authoritative human genetics platforms via their official rate-limited
CLI wrappers across the 12 core deconvolution-verified SKY/retreat blood hubs:
  PARP10, SMYD5, TLR2, ISG15, IFI6, RSAD2, HERC5, MX1, APOBEC3A, TNFAIP3, NFKBIA, OAS1

  1. Open Targets Platform (GraphQL):
     - Target-disease associations strictly decoupled into:
       * HARD HUMAN GENETICS (gwas_credible_sets, eva, gene_burden, clingen, genomics_england, orphanet)
       * LITERATURE / TEXT-MINING ONLY (europepmc) -> Guard G26 prevents text-mining inflation!
     - Target tractability (Small Molecule, Antibody, PROTAC, Clinical stage) & Safety Liabilities.
  2. GTEx Portal API V2:
     - Versioned GENCODE ID resolution,
     - Median baseline TPM across Whole Blood, Brain Cortex, Brain Hippocampus, Brain Amygdala,
       Colon Sigmoid, and Spleen,
     - Significant Whole Blood cis-eQTL count & strongest cis-eQTL (verifying genetically regulated
       expression instruments exist for two-sample Mendelian Randomization!).
  3. gnomAD v4 Gene Constraint:
     - pLI, LOEUF (oe_lof_upper), and missense constraint (oe_mis_upper) to assess clinical
       safety of pharmacologic inhibition/modulation (low LOEUF < 0.35 = LoF-intolerant hazard!).

Records an immutable AdjudicationRecord against pre-registered contract F2_HUMAN_GENETIC_CAUSALITY.
"""

from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
import tempfile
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "engine"))
from falsification_loop import AdjudicationRecord, load_ledger, record_adjudication

OUT_JSON = ROOT / "data" / "blood_genomics" / "f2_human_genetics_causality.json"
DOCS_JSON = ROOT / "docs" / "assets" / "data" / "f2_human_genetics_causality.json"

CORE_GENES = [
    ("PARP10",   "ENSG00000178685", "Up in longitudinal REML & chronic SKY; NF-kB/NEMO brake"),
    ("SMYD5",    "ENSG00000135632", "Up in longitudinal REML & chronic SKY; TLR4 H4K20me3 repressor"),
    ("TLR2",     "ENSG00000137462", "Strongest cell-adjusted downregulation (Z_adj=-4.53, p=5.9e-6)"),
    ("ISG15",    "ENSG00000187608", "Strongest cell-adjusted upregulation (Z_adj=+4.12, p=3.7e-5)"),
    ("IFI6",     "ENSG00000126709", "Cell-adjusted Type-I IFN hub (Z_adj=+3.27, p=0.0011)"),
    ("RSAD2",    "ENSG00000134321", "Cell-adjusted antiviral effector (Z_adj=+3.08, p=0.0021)"),
    ("HERC5",    "ENSG00000138646", "Cell-adjusted ISG15 E3 ligase (Z_adj=+2.78, p=0.0054)"),
    ("MX1",      "ENSG00000157601", "Cell-adjusted IFN hub + Oslo acute 2h SKY up (t_adj=+2.94)"),
    ("APOBEC3A", "ENSG00000128383", "LOCO strict-gold cytidine deaminase antiviral hub"),
    ("TNFAIP3",  "ENSG00000118503", "A20 ubiquitin-editing NF-kB brake (G22 OOS chronic SKY panel)"),
    ("NFKBIA",   "ENSG00000100906", "IkappaB-alpha NF-kB inhibitor (chronic SKY t_adj=+3.16)"),
    ("OAS1",     "ENSG00000089127", "2'-5'-oligoadenylate synthetase (attenuated 58.5% after cell-adj)"),
]

HARD_GENETIC_SOURCES = {
    "gwas_credible_sets",
    "eva",
    "gene_burden",
    "clingen",
    "genomics_england",
    "orphanet",
    "uniprot_variants",
    "gene2phenotype",
}


def run_wrapper(cmd: list[str], out_path: Path) -> dict | list | None:
    r = subprocess.run(cmd, capture_output=True, text=True, timeout=60)
    if r.returncode != 0 or not out_path.exists():
        print(f"    [WARN] wrapper rc={r.returncode}: {' '.join(cmd[:3])} -> {r.stderr.strip()[:160]}", flush=True)
        return None
    try:
        return json.loads(out_path.read_text())
    except Exception as e:
        print(f"    [WARN] bad JSON from {out_path.name}: {e}", flush=True)
        return None


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--skills-root", default=os.environ.get("SCI_SKILLS_ROOT", "./science_skills"))
    args = ap.parse_args()
    skills = Path(args.skills_root)

    ot_script = skills / "opentargets_database" / "scripts" / "query_opentargets.py"
    gtex_script = skills / "gtex_database" / "scripts" / "gtex_cli.py"
    gnomad_script = skills / "gnomad_database" / "scripts" / "get_gene_constraint.py"

    for p in (ot_script, gtex_script, gnomad_script):
        if not p.exists():
            raise FileNotFoundError(f"Required science skill wrapper missing: {p}")

    print("=== FRONTIER F2: HUMAN GENETIC CAUSALITY (OPEN TARGETS + GTEX + GNOMAD) ===", flush=True)
    tmp_dir = Path(tempfile.mkdtemp(prefix="sky-f2-genetics-"))
    gene_reports = []

    try:
        for idx, (sym, ensg, role) in enumerate(CORE_GENES, 1):
            print(f"  [{idx:2d}/{len(CORE_GENES)}] Querying {sym} ({ensg})...", flush=True)
            # 1. Open Targets associated diseases (limit 100 so we capture genetic hits past literature hits!)
            ot_dis_p = tmp_dir / f"{sym}_ot_dis.json"
            ot_dis = run_wrapper([
                "uv", "run", str(ot_script), "--output", str(ot_dis_p),
                "--limit", "100", "--page-size", "100",
                "get-associated-diseases", ensg,
            ], ot_dis_p)

            total_ot_assoc = 0
            hard_genetic_hits = []
            lit_only_count = 0
            if ot_dis and isinstance(ot_dis, dict):
                ad = ot_dis.get("target", {}).get("associatedDiseases", {})
                total_ot_assoc = int(ad.get("count", 0))
                for row in ad.get("rows", []):
                    dscores = {ds["id"]: float(ds["score"]) for ds in row.get("datasourceScores", [])}
                    gen_scores = {k: v for k, v in dscores.items() if k in HARD_GENETIC_SOURCES and v > 0}
                    if gen_scores:
                        max_src = max(gen_scores.items(), key=lambda kv: kv[1])
                        hard_genetic_hits.append({
                            "disease_id": row["disease"]["id"],
                            "disease_name": row["disease"]["name"],
                            "max_genetic_source": max_src[0],
                            "max_genetic_score": round(max_src[1], 4),
                            "overall_score": round(float(row.get("score", max_src[1])), 4),
                        })
                    elif "europepmc" in dscores:
                        lit_only_count += 1
                hard_genetic_hits.sort(key=lambda x: x["max_genetic_score"], reverse=True)

            # 2. Open Targets druggability & safety liabilities
            ot_drg_p = tmp_dir / f"{sym}_ot_drug.json"
            ot_drg = run_wrapper([
                "uv", "run", str(ot_script), "--output", str(ot_drg_p),
                "get-target-druggability", ensg,
            ], ot_drg_p)

            sm_tractable, ab_tractable, clinical_stage = False, False, "Preclinical/None"
            safety_liabilities = []
            if ot_drg and isinstance(ot_drg, dict):
                tgt = ot_drg.get("target", {}) or {}
                for tr in tgt.get("tractability", []) or []:
                    if tr.get("value"):
                        mod, lbl = tr.get("modality", ""), tr.get("label", "")
                        if mod == "SM":
                            sm_tractable = True
                        if mod == "AB":
                            ab_tractable = True
                        if "Approved" in lbl:
                            clinical_stage = "Approved Drug"
                        elif "Advanced Clinical" in lbl and clinical_stage != "Approved Drug":
                            clinical_stage = "Phase 2/3 Clinical"
                        elif "Phase 1" in lbl and clinical_stage == "Preclinical/None":
                            clinical_stage = "Phase 1 Clinical"
                for sl in (tgt.get("safetyLiabilities", []) or [])[:5]:
                    ev = sl.get("event") or sl.get("datasource") or "safety_flag"
                    safety_liabilities.append(str(ev))

            # 3. GTEx GENCODE ID + 54-tissue expression + Whole Blood cis-eQTLs
            gtex_id_p = tmp_dir / f"{sym}_gtex_id.json"
            gtex_id_res = run_wrapper([
                "uv", "run", str(gtex_script), "resolve-gencode-id", sym, "--output", str(gtex_id_p),
            ], gtex_id_p)
            gencode_id = gtex_id_res.get("gencode_id") if isinstance(gtex_id_res, dict) else None

            tissue_tpm = {}
            blood_eqtl_count = 0
            top_blood_eqtl = None
            if gencode_id:
                gtex_exp_p = tmp_dir / f"{sym}_gtex_exp.json"
                gtex_exp = run_wrapper([
                    "uv", "run", str(gtex_script), "get-median-expression", gencode_id,
                    "--tissues", "Whole_Blood,Brain_Cortex,Brain_Hippocampus,Brain_Amygdala,Colon_Sigmoid,Spleen",
                    "--output", str(gtex_exp_p),
                ], gtex_exp_p)
                if isinstance(gtex_exp, dict):
                    rows_e = gtex_exp.get("data", gtex_exp.get("median_expression", []))
                    if isinstance(rows_e, list):
                        for r in rows_e:
                            ts = r.get("tissueSiteDetailId") or r.get("tissue")
                            val = r.get("median")
                            if ts is not None and val is not None:
                                tissue_tpm[ts] = round(float(val), 2)
                elif isinstance(gtex_exp, list):
                    for r in gtex_exp:
                        ts = r.get("tissueSiteDetailId") or r.get("tissue")
                        val = r.get("median")
                        if ts is not None and val is not None:
                            tissue_tpm[ts] = round(float(val), 2)

                gtex_eq_p = tmp_dir / f"{sym}_gtex_eqtl.json"
                gtex_eq = run_wrapper([
                    "uv", "run", str(gtex_script), "get-gene-eqtls", gencode_id,
                    "--tissue", "Whole_Blood", "--output", str(gtex_eq_p),
                ], gtex_eq_p)
                eq_rows = []
                if isinstance(gtex_eq, dict):
                    eq_rows = gtex_eq.get("data", gtex_eq.get("eqtls", []))
                elif isinstance(gtex_eq, list):
                    eq_rows = gtex_eq
                if isinstance(eq_rows, list) and eq_rows:
                    blood_eqtl_count = len(eq_rows)
                    best = min(eq_rows, key=lambda x: float(x.get("pValue", 1.0)))
                    top_blood_eqtl = {
                        "variant_id": best.get("variantId") or best.get("snpId"),
                        "rsid": best.get("snpId"),
                        "p_value": best.get("pValue"),
                        "nes": round(float(best.get("nes", 0.0)), 4) if best.get("nes") is not None else None,
                    }

            # 4. gnomAD v4 Gene Constraint (pLI, LOEUF)
            gn_p = tmp_dir / f"{sym}_gnomad.json"
            gn_res = run_wrapper([
                "uv", "run", str(gnomad_script), "--gene", sym, "--output", str(gn_p),
            ], gn_p)
            pli, loeuf, oe_mis_u = None, None, None
            if isinstance(gn_res, dict):
                gc = (gn_res.get("data", {}).get("gene") or {}).get("gnomad_constraint") or {}
                if gc.get("pli") is not None:
                    pli = round(float(gc["pli"]), 4)
                if gc.get("oe_lof_upper") is not None:
                    loeuf = round(float(gc["oe_lof_upper"]), 3)
                if gc.get("oe_mis_upper") is not None:
                    oe_mis_u = round(float(gc["oe_mis_upper"]), 3)

            safety_tier = (
                "HIGH_LOF_INTOLERANCE_HAZARD (LOEUF<0.35)"
                if (loeuf is not None and loeuf < 0.35)
                else ("MODERATE_CONSTRAINT (0.35<=LOEUF<0.6)" if (loeuf is not None and loeuf < 0.60)
                      else ("LOF_TOLERANT_DRUGGABLE (LOEUF>=0.6)" if loeuf is not None else "UNAVAILABLE"))
            )

            gene_reports.append({
                "symbol": sym,
                "ensembl_id": ensg,
                "gencode_id": gencode_id,
                "sky_f1_role": role,
                "opentargets_total_associations": total_ot_assoc,
                "opentargets_hard_genetic_hits_in_top100": len(hard_genetic_hits),
                "opentargets_lit_only_in_top100": lit_only_count,
                "top5_hard_genetic_diseases": hard_genetic_hits[:5],
                "tractability": {
                    "small_molecule": sm_tractable,
                    "antibody": ab_tractable,
                    "clinical_stage": clinical_stage,
                    "n_safety_liabilities": len(safety_liabilities),
                    "safety_events_sample": safety_liabilities[:3],
                },
                "gtex_v10_median_tpm": tissue_tpm,
                "gtex_whole_blood_cis_eqtl_count": blood_eqtl_count,
                "gtex_top_whole_blood_eqtl": top_blood_eqtl,
                "gnomad_constraint": {
                    "pLI": pli,
                    "LOEUF_oe_lof_upper": loeuf,
                    "oe_mis_upper": oe_mis_u,
                    "safety_tier": safety_tier,
                },
                "mr_instrument_ready": blood_eqtl_count > 0,
                "has_hard_human_genetics": len(hard_genetic_hits) > 0,
            })
    finally:
        import shutil
        shutil.rmtree(tmp_dir, ignore_errors=True)

    n_with_hard_gen = sum(1 for g in gene_reports if g["has_hard_human_genetics"])
    n_with_eqtl = sum(1 for g in gene_reports if g["mr_instrument_ready"])
    n_lof_hazard = sum(1 for g in gene_reports if g["gnomad_constraint"]["LOEUF_oe_lof_upper"] is not None and g["gnomad_constraint"]["LOEUF_oe_lof_upper"] < 0.35)
    n_tractable = sum(1 for g in gene_reports if g["tractability"]["small_molecule"] or g["tractability"]["antibody"])
    total_lit_filtered = sum(g["opentargets_lit_only_in_top100"] for g in gene_reports)

    if n_with_hard_gen >= len(CORE_GENES) // 2 and n_with_eqtl >= len(CORE_GENES) // 2:
        verdict = "SUPPORTED"
    elif n_with_hard_gen > 0 or n_with_eqtl > 0:
        verdict = "PARTIALLY_SUPPORTED"
    else:
        verdict = "FALSIFIED"

    result = {
        "frontier_id": "F2_HUMAN_GENETIC_CAUSALITY",
        "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "verdict": verdict,
        "data_sources_used": [
            "Open Targets Platform GraphQL API (https://platform-docs.opentargets.org/licence)",
            "GTEx Portal API V2 (https://gtexportal.org/home/license)",
            "gnomAD v4 Gene Constraint API (https://gnomad.broadinstitute.org/policies)",
        ],
        "guard_G26_literature_decoupling_summary": {
            "guard": "G26_GENETIC_VS_TEXTMINING_DECOUPLING",
            "n_genes_tested": len(gene_reports),
            "n_with_hard_human_genetics": n_with_hard_gen,
            "n_with_whole_blood_cis_eqtl_mr_instruments": n_with_eqtl,
            "n_tractable_sm_or_ab": n_tractable,
            "n_high_lof_intolerance_hazards_LOEUF_lt_035": n_lof_hazard,
            "total_literature_only_associations_stripped_from_top100": total_lit_filtered,
        },
        "genes": gene_reports,
    }

    OUT_JSON.write_text(json.dumps(result, indent=2) + "\n")
    DOCS_JSON.write_text(json.dumps(result, indent=2) + "\n")

    ledger = load_ledger()
    c_sha = ledger["contracts"]["F2_HUMAN_GENETIC_CAUSALITY"]["contract_sha256"]
    record_adjudication(AdjudicationRecord(
        hypothesis_id="F2_HUMAN_GENETIC_CAUSALITY",
        contract_sha256=c_sha,
        verdict=verdict,
        adjudicated_utc=result["generated_utc"],
        primary_metric=result["guard_G26_literature_decoupling_summary"],
        disconfirmer_result={
            "literature_only_stripped": total_lit_filtered,
            "high_lof_intolerance_genes": [g["symbol"] for g in gene_reports if g["gnomad_constraint"]["LOEUF_oe_lof_upper"] is not None and g["gnomad_constraint"]["LOEUF_oe_lof_upper"] < 0.35],
        },
        sealed_holdout_result={
            "genes_with_hard_genetics": [g["symbol"] for g in gene_reports if g["has_hard_human_genetics"]],
            "genes_with_zero_hard_genetics_in_top100": [g["symbol"] for g in gene_reports if not g["has_hard_human_genetics"]],
        },
        artifact_path="data/blood_genomics/f2_human_genetics_causality.json",
        honest_scope_limit="Open Targets fine-mapped genetics + GTEx cis-eQTLs + gnomAD constraint establish causal/safety priors; full two-sample IVW MR on summary-level GWAS betas is next.",
        guards_triggered=["G25", "G26"],
    ))

    print("\n================ FRONTIER F2 RESULTS ================")
    print(f"VERDICT: {verdict} | Hard genetics: {n_with_hard_gen}/{len(gene_reports)} | Blood cis-eQTL MR ready: {n_with_eqtl}/{len(gene_reports)} | LoF Hazards (LOEUF<0.35): {n_lof_hazard} | Lit-only stripped: {total_lit_filtered}")
    for g in gene_reports:
        top_d = g["top5_hard_genetic_diseases"][0]["disease_name"] + f" ({g['top5_hard_genetic_diseases'][0]['max_genetic_source']}={g['top5_hard_genetic_diseases'][0]['max_genetic_score']})" if g["top5_hard_genetic_diseases"] else "NONE in top100"
        wb = g["gtex_v10_median_tpm"].get("Whole_Blood", "NA")
        br = g["gtex_v10_median_tpm"].get("Brain_Cortex", "NA")
        print(f"  {g['symbol']:9s} | GenHits={g['opentargets_hard_genetic_hits_in_top100']:2d} (LitStrip={g['opentargets_lit_only_in_top100']:2d}) | eQTLs={g['gtex_whole_blood_cis_eqtl_count']:3d} | WB={str(wb):6s} Br={str(br):5s} | LOEUF={str(g['gnomad_constraint']['LOEUF_oe_lof_upper']):5s} pLI={str(g['gnomad_constraint']['pLI']):6s} | {g['tractability']['clinical_stage']:16s} | TopGen: {top_d[:45]}")


if __name__ == "__main__":
    main()
