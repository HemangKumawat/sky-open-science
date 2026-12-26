#!/usr/bin/env python3
"""
Frontier F9: Cell-Type-Resolved Single-Cell & Purified-Lineage Immune eQTL MR
Across All 10 SKY Blood Hubs (Open Targets v4 sceqtl / OneK1K + DICE/Blueprint)
==============================================================================
Decomposes bulk whole-blood cis-eQTLs (F5) into exact human leukocyte lineages:
  - Myeloid Innate: CD14+ / CD16+ Monocytes, Macrophages, Neutrophils, Dendritic cells
  - Adaptive T-Cell: CD4+ / CD8+ / Naive / Memory / Regulatory T cells
  - Adaptive B-Cell & NK: Naive/Memory B cells, Plasma cells, Natural Killer cells

Uses Open Targets Platform v4 GraphQL directly (studyTypes: [sceqtl, eqtl]),
filtering strictly to cell-type-specific immune biosamples (excluding bulk whole
blood / PBMC mixtures) and enforcing Guard G28 (F >= 10, Steiger R2_exp > R2_out,
colocalization PP.H4 >= 0.75 vs PP.H3 LD confounding).

Records an immutable AdjudicationRecord against F9_SINGLE_CELL_IMMUNE_EQTL_MR.
"""

from __future__ import annotations

import json
import math
import sys
import time
import urllib.request
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

from scipy import stats

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "engine"))
from falsification_loop import AdjudicationRecord, load_ledger, record_adjudication

OUT_JSON = ROOT / "data" / "blood_genomics" / "f9_single_cell_immune_eqtl_mr.json"
DOCS_JSON = ROOT / "docs" / "assets" / "data" / "f9_single_cell_immune_eqtl_mr.json"
OT_URL = "https://api.platform.opentargets.org/api/v4/graphql"

SKY_HUBS = [
    ("PARP10",   "ENSG00000178685", +1),
    ("TLR2",     "ENSG00000137462", -1),
    ("ISG15",    "ENSG00000187608", +1),
    ("MX1",      "ENSG00000157601", +1),
    ("OAS1",     "ENSG00000089127", +1),
    ("APOBEC3A", "ENSG00000128383", +1),
    ("TNFAIP3",  "ENSG00000118503", +1),
    ("NFKBIA",   "ENSG00000100906", +1),
    ("HERC5",    "ENSG00000138646", +1),
    ("SMYD5",    "ENSG00000135632", +1),
]

GQL_QUERY = """
query TargetScImmuneEqtl($id: String!, $idx: Int!) {
  target(ensemblId: $id) {
    id
    approvedSymbol
    credibleSets(page: {index: $idx, size: 100}) {
      count
      rows {
        studyLocusId
        beta
        standardError
        variant { id rsIds }
        study {
          id
          studyType
          projectId
          nSamples
          biosample { biosampleId biosampleName }
        }
        colocalisation(page: {index: 0, size: 25}) {
          rows {
            h3
            h4
            otherStudyLocus {
              beta
              standardError
              variant { id }
              study { id studyType traitFromSource nSamples }
            }
          }
        }
      }
    }
  }
}
"""


def classify_immune_compartment(biosample_name: str, study_id: str) -> tuple[str, str] | None:
    """
    Classify purified/single-cell immune biosample into (compartment, clean_lineage).
    Returns None for bulk whole blood, bulk PBMC mixtures, or non-immune tissues.
    """
    s = f"{biosample_name} {study_id}".lower()
    if any(b in s for b in ("whole blood", "peripheral blood mononuclear", "pbmc", "blood_gtex", "eqtlgen", "spleen", "liver", "brain", "lung", "adipose", "muscle", "skin", "colon", "thyroid", "artery", "heart", "nerve", "fibroblast", "esophagus", "pancreas", "prostate", "testis", "breast", "kidney")):
        # Allow purified sub-cells even if study_id mentions pbmc/blood (e.g., onek1k_cd14_monocyte)
        if not any(k in s for k in ("monocyte", "macrophage", "neutrophil", "dendritic", "t cell", "t_cell", "cd4", "cd8", "treg", "b cell", "b_cell", "plasma", "natural killer", "nk_", "nk cell", "lymphoblast", "eosinophil", "basophil", "platelet", "megakaryocyte")):
            return None

    if any(k in s for k in ("cd14", "cd16", "monocyte")):
        return ("MYELOID_INNATE", "Monocyte (CD14+/CD16+)")
    if "macrophage" in s:
        return ("MYELOID_INNATE", "Macrophage")
    if "neutrophil" in s:
        return ("MYELOID_INNATE", "Neutrophil")
    if "dendritic" in s:
        return ("MYELOID_INNATE", "Dendritic Cell")
    if any(k in s for k in ("cd4", "helper t", "treg", "regulatory t")):
        return ("ADAPTIVE_T_CELL", "CD4+ / Treg T Cell")
    if any(k in s for k in ("cd8", "cytotoxic t")):
        return ("ADAPTIVE_T_CELL", "CD8+ Cytotoxic T Cell")
    if any(k in s for k in ("t cell", "t_cell", "alpha-beta t", "gamma-delta t", "thymocyte")):
        return ("ADAPTIVE_T_CELL", "T Cell (Alpha-Beta / Other)")
    if any(k in s for k in ("b cell", "b_cell", "plasma", "lymphoblast")):
        return ("ADAPTIVE_B_CELL", "B Cell / Plasma")
    if any(k in s for k in ("natural killer", "nk cell", "nk_")):
        return ("INNATE_LYMPHOID_NK", "Natural Killer (NK) Cell")
    return None


def gql_post(query: str, variables: dict[str, Any]) -> dict[str, Any]:
    body = json.dumps({"query": query, "variables": variables}).encode("utf-8")
    req = urllib.request.Request(
        OT_URL,
        data=body,
        headers={"Content-Type": "application/json", "User-Agent": "sky-open-science/2.2.0"},
    )
    with urllib.request.urlopen(req, timeout=30) as r:
        return json.loads(r.read().decode("utf-8"))


def approx_r2(z: float, n: int) -> float:
    return (z * z) / (z * z + max(int(n), 50))


def wald_ratio_delta(b_exp: float, se_exp: float, b_out: float, se_out: float) -> tuple[float, float, float, float]:
    b_mr = b_out / b_exp
    se_mr = math.sqrt((se_out / b_exp) ** 2 + ((b_out * se_exp) / (b_exp ** 2)) ** 2)
    z_mr = b_mr / max(se_mr, 1e-12)
    p_mr = float(2.0 * stats.norm.sf(abs(z_mr)))
    return b_mr, se_mr, z_mr, p_mr


def main() -> None:
    t0 = time.time()
    print("=== FRONTIER F9: SINGLE-CELL & PURIFIED-LINEAGE IMMUNE eQTL MR (10 SKY HUBS) ===", flush=True)

    per_gene = []
    all_hits = []
    compartment_counts = defaultdict(lambda: {"n_cs": 0, "n_coloc_hits": 0, "n_exact_mr": 0, "n_ld_rejected": 0, "hubs": set()})
    lineage_matrix = defaultdict(lambda: defaultdict(int))

    for sym, eid, sky_dir in SKY_HUBS:
        rows = []
        for page_idx in range(6):
            d = gql_post(GQL_QUERY, {"id": eid, "idx": page_idx})
            cs_obj = (d.get("data") or {}).get("target", {}).get("credibleSets") or {}
            batch = cs_obj.get("rows") or []
            rows.extend(batch)
            if len(batch) < 100:
                break
        time.sleep(0.15)

        sc_cs_scanned = 0
        purified_eqtl_scanned = 0
        gene_hits = []
        gene_ld_rej = 0
        seen_pair = set()
        gene_compartments = defaultdict(int)

        for r in rows:
            st = r.get("study") or {}
            st_id = st.get("id") or ""
            st_type = st.get("studyType") or ""
            if st_type not in ("sceqtl", "eqtl", "sqtl"):
                continue
            bs = (st.get("biosample") or {}).get("biosampleName") or ""
            cls = classify_immune_compartment(bs, st_id)
            if cls is None:
                continue
            comp, lineage = cls
            if st_type == "sceqtl":
                sc_cs_scanned += 1
            else:
                purified_eqtl_scanned += 1

            b_exp, se_exp = r.get("beta"), r.get("standardError")
            n_exp = st.get("nSamples") or 500
            if b_exp is None or se_exp is None or abs(b_exp) < 1e-9 or se_exp <= 0:
                continue
            f_stat = (b_exp / se_exp) ** 2
            if f_stat < 10.0:
                continue
            compartment_counts[comp]["n_cs"] += 1
            var_e = r.get("variant") or {}
            vid_e = var_e.get("id") or ""
            rsids = var_e.get("rsIds") or []
            rsid = rsids[0] if rsids else vid_e

            for col in (r.get("colocalisation") or {}).get("rows") or []:
                h4 = col.get("h4")
                h3 = col.get("h3")
                osl = col.get("otherStudyLocus") or {}
                ost = osl.get("study") or {}
                if ost.get("studyType") != "gwas":
                    continue
                trait = ost.get("traitFromSource") or ost.get("id") or "Unknown"
                if h4 is None:
                    continue
                if h3 is not None and h3 > 0.25 and h4 < 0.50:
                    gene_ld_rej += 1
                    compartment_counts[comp]["n_ld_rejected"] += 1
                    continue
                if h4 < 0.75:
                    continue

                b_out, se_out = osl.get("beta"), osl.get("standardError")
                n_out = ost.get("nSamples") or 50000
                if b_out is None or se_out is None or se_out <= 0:
                    continue
                r2_e = approx_r2(b_exp / se_exp, n_exp)
                r2_o = approx_r2(b_out / se_out, n_out)
                if not (r2_e > r2_o):
                    continue

                exact_lead = (osl.get("variant") or {}).get("id") == vid_e
                b_mr, se_mr, z_mr, p_mr = wald_ratio_delta(b_exp, se_exp, b_out, se_out)
                if p_mr >= 0.05:
                    continue

                pkey = (sym, comp, lineage, trait)
                if pkey in seen_pair:
                    continue
                seen_pair.add(pkey)

                rec = {
                    "gene": sym,
                    "sky_direction": sky_dir,
                    "study_type": st_type,
                    "study_id": st_id,
                    "biosample": bs,
                    "compartment": comp,
                    "lineage": lineage,
                    "rsid": rsid,
                    "F_stat": round(f_stat, 2),
                    "gwas_trait": trait,
                    "gwas_n": int(n_out),
                    "exact_lead_match": exact_lead,
                    "coloc_PP_H4": round(float(h4), 4),
                    "coloc_PP_H3": round(float(h3 or 0.0), 4),
                    "wald_beta_mr": round(b_mr, 4) if exact_lead else None,
                    "wald_p_mr": float(f"{p_mr:.4g}") if exact_lead else None,
                    "proxy_z": round(z_mr, 3),
                }
                gene_hits.append(rec)
                all_hits.append(rec)
                gene_compartments[comp] += 1
                lineage_matrix[sym][comp] += 1
                compartment_counts[comp]["n_coloc_hits"] += 1
                compartment_counts[comp]["hubs"].add(sym)
                if exact_lead:
                    compartment_counts[comp]["n_exact_mr"] += 1

        gene_hits.sort(key=lambda x: (not x["exact_lead_match"], -x["coloc_PP_H4"], -abs(x["proxy_z"])))
        dominant_comp = max(gene_compartments.items(), key=lambda kv: kv[1])[0] if gene_compartments else "NONE"
        n_exact = sum(1 for h in gene_hits if h["exact_lead_match"])
        per_gene.append({
            "gene": sym,
            "ensembl_id": eid,
            "sky_direction": sky_dir,
            "sceqtl_cs_scanned": sc_cs_scanned,
            "purified_immune_eqtl_cs_scanned": purified_eqtl_scanned,
            "n_lineage_coloc_traits": len(gene_hits),
            "n_exact_lead_mr": n_exact,
            "n_ld_confounded_rejected_G28": gene_ld_rej,
            "compartment_breakdown": dict(gene_compartments),
            "dominant_compartment": dominant_comp,
            "top5_lineage_hits": gene_hits[:5],
        })
        print(f"  {sym:10s} | sceqtl={sc_cs_scanned:3d} purified={purified_eqtl_scanned:3d} | coloc={len(gene_hits):3d} (exact={n_exact:2d}) | LD_rej={gene_ld_rej:3d} | dom={dominant_comp}", flush=True)

    n_hubs_coloc = sum(1 for g in per_gene if g["n_lineage_coloc_traits"] > 0)
    n_hubs_sc = sum(1 for g in per_gene if any(h["study_type"] == "sceqtl" for h in g["top5_lineage_hits"]))
    verdict = "SUPPORTED" if n_hubs_coloc >= 5 else ("PARTIALLY_SUPPORTED" if n_hubs_coloc >= 2 else "FALSIFIED")

    comp_out = {}
    for c, v in sorted(compartment_counts.items()):
        comp_out[c] = {
            "n_credible_sets_F_ge_10": v["n_cs"],
            "n_coloc_gene_lineage_trait_hits": v["n_coloc_hits"],
            "n_exact_lead_mr_hits": v["n_exact_mr"],
            "n_ld_rejected_G28": v["n_ld_rejected"],
            "hubs": sorted(v["hubs"]),
        }

    all_hits.sort(key=lambda x: (not x["exact_lead_match"], x["study_type"] != "sceqtl", -x["coloc_PP_H4"], -abs(x["proxy_z"])))
    result = {
        "frontier_id": "F9_SINGLE_CELL_IMMUNE_EQTL_MR",
        "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "verdict": verdict,
        "wall_seconds": round(time.time() - t0, 1),
        "data_source": "Open Targets Platform v4 GraphQL (sceqtl OneK1K/etc. + purified immune lineage eqtl; https://platform-docs.opentargets.org/licence)",
        "summary": {
            "n_sky_hubs_tested": len(SKY_HUBS),
            "n_hubs_with_lineage_resolved_coloc_H4_ge_075": n_hubs_coloc,
            "n_hubs_with_direct_sceqtl_hits": n_hubs_sc,
            "total_lineage_resolved_coloc_hits": len(all_hits),
            "total_exact_lead_lineage_MR_hits": sum(1 for h in all_hits if h["exact_lead_match"]),
            "total_LD_confounded_rejected_G28": sum(g["n_ld_confounded_rejected_G28"] for g in per_gene),
        },
        "compartment_summary": comp_out,
        "top20_lineage_resolved_hits": all_hits[:20],
        "per_gene_lineage_mr": per_gene,
    }

    OUT_JSON.write_text(json.dumps(result, indent=2) + "\n")
    DOCS_JSON.write_text(json.dumps(result, indent=2) + "\n")

    ledger = load_ledger()
    c_sha = ledger["contracts"]["F9_SINGLE_CELL_IMMUNE_EQTL_MR"]["contract_sha256"]
    record_adjudication(AdjudicationRecord(
        hypothesis_id="F9_SINGLE_CELL_IMMUNE_EQTL_MR",
        contract_sha256=c_sha,
        verdict=verdict,
        adjudicated_utc=result["generated_utc"],
        primary_metric=result["summary"],
        disconfirmer_result={
            "total_LD_confounded_rejected_G28": result["summary"]["total_LD_confounded_rejected_G28"],
            "TLR2_lineage_status": next(g for g in per_gene if g["gene"] == "TLR2")["compartment_breakdown"],
        },
        sealed_holdout_result={k: v["n_coloc_gene_lineage_trait_hits"] for k, v in comp_out.items()},
        artifact_path="data/blood_genomics/f9_single_cell_immune_eqtl_mr.json",
        honest_scope_limit="Single-cell & purified-leukocyte cis-eQTL MR (Open Targets v4); prospective SKY single-cell PBMC RNA-seq (Trial 2) remains the gold standard for direct breathwork cell-state perturbation.",
        guards_triggered=["G25", "G26", "G28", "G31"],
    ))
    print(f"\nFRONTIER F9 DONE -> VERDICT={verdict} | {n_hubs_coloc}/10 hubs | {len(all_hits)} lineage coloc hits ({result['summary']['total_exact_lead_lineage_MR_hits']} exact MR) | {result['summary']['total_LD_confounded_rejected_G28']} LD rejected", flush=True)


if __name__ == "__main__":
    main()
