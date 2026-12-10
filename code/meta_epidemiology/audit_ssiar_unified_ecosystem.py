#!/usr/bin/env python3
"""
Wave A2: Guard-G15 Stratified Unified Art of Living Ecosystem Meta-Epidemiology Audit
=====================================================================================
Merges the SSIAR 258-study research catalog (`ssiar_full.json` / `ssiar-258-catalog.json`)
with our verified `canonical_3tier_sky_registry.json` (104 clean PubMed + 5 quarantined
PubMed + 24 clean ClinicalTrials) under strict Guard G15 quality & design stratification:

  - Tier 1: Clean peer-reviewed / indexed studies (stratified across 9 AoL modalities and
            Active-Control vs Waitlist/TAU RCT designs)
  - Tier 2: Preprints, trial protocols, and conference abstracts
  - Tier 3: Guard G15 quarantined entries (retracted PMID 30482255 + 14 predatory/OMICS
            publishers inside SSIAR + 1 mislabeled systematic review tagged as RCT)

Also strips Google-redirect URL wrappers and re-checks Simonsohn P-curve evidential value
plus sample-size power across the expanded clean RCT set.
"""
from __future__ import annotations

import json
import math
import re
import urllib.parse
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path

from scipy import stats

ROOT = Path(__file__).resolve().parents[2]
REG_PATH = ROOT / "data" / "meta_epidemiology" / "canonical_3tier_sky_registry.json"
META_PATH = ROOT / "data" / "meta_epidemiology" / "meta_epidemiology_audit_285.json"
OUT_PATH = ROOT / "data" / "meta_epidemiology" / "ssiar_unified_ecosystem_audit.json"

# Portable lookup for SSIAR snapshot (prefer repo copy if bundled, else local CLI arg)
PREDATORY_RE = re.compile(
    r"(scitechnol|alliedacademies|worldwidejournals|saspublishers|allresearchjournal|"
    r"iomcworld|fortunejournals|austinpublishinggroup|statperson|ijsr\.net|isca\.in|"
    r"ijcrt\.org|ijirmf|ijrpr|ijset|jetir|iosrjournals|ijaresm|ijmra|ijppr|researchpublish|"
    r"jcdr\.net|ijcmr|wjpps|ejpmr|wjpmr|ijpsr|globaljournals|omicsonline|longdom|"
    r"hilarispublisher|gavinpublishers|irispublishers|crimsonpublishers|medcraveonline|"
    r"juniperpublishers|scientonline|oatext|scirp\.org|academicjournals\.org|davidpublisher|"
    r"macrothink|journalijcar\.org|tojqi\.net|ijip\.in|journalppw\.com)",
    re.I,
)
PREPRINT_PROTO_RE = re.compile(
    r"(biorxiv\.org|medrxiv\.org|arxiv\.org|ssrn\.com|researchsquare\.com|"
    r"iovs\.arvojournals\.org|trialsjournal\.biomedcentral\.com|modsimworld\.org|"
    r"pubs\.aip\.org/aip/acp|physiol\.2026\.41\.S1)",
    re.I,
)
ACTIVE_CTRL_RE = re.compile(
    r"(active\s+control|health\s+enhancement\s+program|\bHEP\b|placebo|standard\s+therapy|"
    r"standard\s+care\s*\+\s*placebo|exposure\s+therapy|cognitive\s+processing\s+therapy|"
    r"\bCPT\b|mindfulness[- ]based\s+stress|MBSR|wisdom\s+meditation|aerobic\s+exercise|"
    r"partial\s+sudarshan|pranayama\s+versus|electroconvulsive|imipramine|remdesivir|"
    r"active\s+comparison|progressive\s+muscle\s+relaxation|attention\s+control)",
    re.I,
)


def norm_title(t: str) -> str:
    return re.sub(r"[^a-z0-9]+", " ", (t or "").lower()).strip()


def clean_url(u: str) -> tuple[str, bool]:
    if not u:
        return "", False
    if "google.com/url" in u:
        parsed = urllib.parse.urlparse(u)
        qs = urllib.parse.parse_qs(parsed.query)
        target = (qs.get("url") or qs.get("q") or [u])[0]
        return target, True
    return u, False


def extract_pmid(s: str) -> str | None:
    if not s:
        return None
    m = re.search(r"(?:pubmed\.ncbi\.nlm\.nih\.gov|ncbi\.nlm\.nih\.gov/pubmed)/(\d{7,8})", str(s))
    return m.group(1) if m else None


def map_modality(iv_refs: list[str], title: str) -> str:
    joined = " ".join(iv_refs).lower() + " " + (title or "").lower()
    if "ayurveda" in joined or "naoq19" in joined or "noq19" in joined or "kabasura" in joined:
        return "Ayurveda (NAOQ19 / KSK / Herbal)"
    if "sahaj-samadhi" in joined or "sahaj samadhi" in joined:
        return "Sahaj Samadhi Meditation (SSM)"
    if "gut-health" in joined or "vaishvanara" in joined or "dyspepsia" in joined:
        return "Gut-Health Meditation (VAM)"
    if "intuition" in joined or "praj" in joined:
        return "Prajna Yoga / Intuition Process"
    if "indian-knowledge-systems" in joined or "yagna" in joined or "homa" in joined:
        return "Indian Knowledge Systems (Yagna/Homa)"
    if "advanced-meditation" in joined or "high altitude" in joined:
        return "Advanced Meditation Programme (AMP)"
    if "youth-empowerment" in joined or "sky schools" in joined or "adolescen" in joined or "teenagers" in joined:
        return "YES! / SKY Schools (Youth & Campus)"
    if "sudarshan" in joined or "sky" in joined or "yogic breathing" in joined or "yoga breath" in joined:
        return "Sudarshan Kriya Yoga (SKY)"
    if "yoga nidra" in joined or "pranayama" in joined or "yoga" in joined:
        return "Sri Sri Yoga / Yoga Nidra / Pranayama"
    return "Other AoL / Contemplative"


def extract_sample_size(text: str) -> int | None:
    if not text:
        return None
    # Guard against COVID-19 / NAOQ19 / NOQ19 / PCL-17 / BDI-21 being misparsed as N
    cleaned = re.sub(r"\b(?:COVID|SARS-CoV|NAOQ|NOQ|PCL|BDI|PHQ|GAD|PSS|WHO|DSM|ICD)[- ]?\d+\b", " ", text, flags=re.I)
    pats = [
        r"(?<![A-Za-z0-9-])\b[Nn]\s*=\s*(\d{2,4})\b",
        r"\btotal\s+(?:sample\s+size\s+(?:is|was|of)|of)\s+(\d{2,4})\s+(?:participants|adults|patients|subjects|volunteers|students|children|individuals)",
        r"\b(\d{2,4})\s+(?:participants|adults|patients|subjects|volunteers|students|children|individuals|veterans|survivors|male\s+subjects|female\s+patients)\s+(?:were\s+)?(?:randomized|randomised|enrolled|recruited|assigned|included|considered|completed|participated)\b",
        r"\benroll(?:ed|ing)\s+(\d{2,4})\s+(?:patients|participants|subjects|adults)\b",
        r"\bconducted\s+with\s+(\d{2,4})\s+(?:participants|patients|subjects)\b",
    ]
    vals = []
    for p in pats:
        for m in re.finditer(p, cleaned, re.I):
            v = int(m.group(1))
            if 6 <= v <= 5000:
                vals.append(v)
    return max(vals) if vals else None


def extract_exact_sig_p(text: str) -> float | None:
    if not text:
        return None
    ps = []
    for m in re.finditer(r"\bp\s*=\s*(0?\.\d{2,6})\b", text, re.I):
        v = float(m.group(1))
        if 1e-6 < v < 0.05:
            ps.append(v)
    return min(ps) if ps else None


def simonsohn_stouffer(p_values: list[float], alpha: float = 0.05) -> dict:
    pps = [p / alpha for p in p_values if 0 < p < alpha]
    if not pps:
        return {"k": 0, "Z_full": None, "p_full": None, "Z_half": None, "p_half": None, "verdict": "INSUFFICIENT"}
    # Right-skewness test: Z = sum(Phi^-1(1 - pp)) / sqrt(k) -> positive Z = right-skewed evidential value
    z_full = sum(stats.norm.ppf(1.0 - pp) for pp in pps) / math.sqrt(len(pps))
    p_full = float(1.0 - stats.norm.cdf(z_full))
    half_pps = [p / (alpha / 2.0) for p in p_values if 0 < p < alpha / 2.0]
    if half_pps:
        z_half = sum(stats.norm.ppf(1.0 - pp) for pp in half_pps) / math.sqrt(len(half_pps))
        p_half = float(1.0 - stats.norm.cdf(z_half))
    else:
        z_half, p_half = None, None
    verdict = "STRONG_EVIDENTIAL_VALUE" if (p_full < 0.05 and (p_half is not None and p_half < 0.05)) else (
        "MODERATE_EVIDENTIAL_VALUE" if p_full < 0.05 else "INCONCLUSIVE"
    )
    return {
        "k_sig_p_lt_005": len(pps),
        "k_half_p_lt_0025": len(half_pps),
        "Z_full_right_skew": round(float(z_full), 3),
        "p_full_one_sided": round(p_full, 6),
        "Z_half_right_skew": round(float(z_half), 3) if z_half is not None else None,
        "p_half_one_sided": round(p_half, 6) if p_half is not None else None,
        "verdict": verdict,
    }


def run_audit(ssiar_path: Path) -> dict:
    ssiar = json.loads(ssiar_path.read_text())
    reg = json.loads(REG_PATH.read_text())
    meta = json.loads(META_PATH.read_text())

    our_clean = reg["tier1_clean_biomedical_pubmed"]
    our_quar = reg["tier3_quarantined_pubmed"]
    our_trials = reg["tier1_clean_clinical_trials"]

    our_pmids = {str(x.get("pmid")) for x in (our_clean + our_quar) if x.get("pmid")}
    our_titles = {norm_title(x.get("title")): x for x in (our_clean + our_quar) if x.get("title")}

    tier1_new = []
    tier2_preprint_proto = []
    tier3_quarantined = []
    mislabeled_fixes = []
    google_url_fixes = []
    matched_count = 0

    modality_totals = defaultdict(lambda: {"tier1_clean": 0, "tier1_rcts": 0, "tier1_active_ctrl_rcts": 0, "tier2_preprint_proto": 0, "tier3_quarantined": 0})

    # Seed modality totals with our 104 clean PubMed SKY studies
    for x in our_clean:
        mod = map_modality(["sudarshan-kriya-yoga-sky"], x.get("title") or "")
        modality_totals[mod]["tier1_clean"] += 1
        if x.get("is_rct") or "random" in (x.get("title") or "").lower():
            modality_totals[mod]["tier1_rcts"] += 1

    # Process all 258 SSIAR records
    newly_recovered_clean_rcts = []
    for s in ssiar["studies"]:
        title = (s.get("title") or "").strip()
        nt = norm_title(title)
        raw_url = s.get("url") or ""
        url, was_google = clean_url(raw_url)
        if was_google:
            google_url_fixes.append({"year": s.get("year"), "title": title, "cleaned_url": url})
        pmid = extract_pmid(url)
        iv_refs = [
            (x.get("_ref", str(x)) if isinstance(x, dict) else str(x)).replace("tag-intervention-", "")
            for x in (s.get("interventions") or [])
        ]
        mod = map_modality(iv_refs, title)
        design = s.get("studyDesign") or ""
        stype = s.get("type") or ""
        abstract = s.get("abstract") or ""

        # Check mislabeled RCT
        is_mislabeled_review = ("rct" in design.lower()) and (
            "systematic review" in title.lower() or "review" in stype.lower()
        )
        if is_mislabeled_review:
            mislabeled_fixes.append({"year": s.get("year"), "title": title, "ssiar_label": design, "corrected_label": "Systematic Review"})
            design = "Systematic Review (corrected from RCT)"

        # Check overlap with our 104 clean + 5 quarantined PubMed
        already_in_ours = bool((pmid and pmid in our_pmids) or (nt in our_titles))
        if not already_in_ours and len(nt) >= 35:
            for ot in our_titles:
                if nt[:45] == ot[:45] or (len(ot) >= 35 and (nt in ot or ot in nt)):
                    already_in_ours = True
                    break
        if already_in_ours:
            matched_count += 1
            continue

        # Guard G15 classification for newly added SSIAR records
        rec_summary = {
            "year": s.get("year"),
            "title": title,
            "journal": s.get("journal"),
            "design": design or stype or "Unspecified",
            "modality": mod,
            "pmid": pmid,
            "url": url,
            "n_est": extract_sample_size(abstract),
            "min_exact_sig_p": extract_exact_sig_p(abstract),
            "has_active_control": bool(ACTIVE_CTRL_RE.search(title + " " + abstract)),
        }

        if PREDATORY_RE.search(url):
            rec_summary["quarantine_reason"] = "Guard G15: predatory / OMICS / non-indexed questionable publisher domain"
            tier3_quarantined.append(rec_summary)
            modality_totals[mod]["tier3_quarantined"] += 1
        elif stype in ("Study Protocol", "Conference Proceedings", "Thesis", "Report") or PREPRINT_PROTO_RE.search(url):
            rec_summary["tier2_reason"] = f"Preprint / protocol / conference abstract ({stype or 'unindexed preprint'})"
            tier2_preprint_proto.append(rec_summary)
            modality_totals[mod]["tier2_preprint_proto"] += 1
        else:
            tier1_new.append(rec_summary)
            modality_totals[mod]["tier1_clean"] += 1
            is_true_rct = (
                design in ("Randomised Controlled Trial (RCT)", "Double-Blind RCT")
                or (
                    not design
                    and bool(re.search(r"\b(?:randomized|randomised)\b.*\b(?:trial|pilot)\b", title, re.I))
                    and "review" not in title.lower()
                    and "protocol" not in title.lower()
                )
            )
            if is_true_rct:
                if not design:
                    rec_summary["design"] = "Randomized Trial (inferred from title; SSIAR design=None)"
                modality_totals[mod]["tier1_rcts"] += 1
                if rec_summary["has_active_control"]:
                    modality_totals[mod]["tier1_active_ctrl_rcts"] += 1
                newly_recovered_clean_rcts.append(rec_summary)

    # Exact Stouffer P-curve update combining baseline primary Simonsohn Z + newly recovered exact RCT p-values
    prior_pcurve = meta["pcurve_evidential_value"]["primary_one_per_rct_Simonsohn"]
    k0 = int(prior_pcurve["n_exact_p_under_05"])
    z0_full = float(prior_pcurve["stouffer_full_Z"])
    k0_half = int(prior_pcurve["n_under_025"])
    z0_half = float(prior_pcurve["stouffer_half_Z"])

    def update_stouffer(k_base: int, z_base: float, k_half_base: int, z_half_base: float, extra_ps: list[float]) -> dict:
        valid = [p for p in extra_ps if 0 < p < 0.05]
        z_sum = math.sqrt(k_base) * z_base + sum(float(stats.norm.ppf(1.0 - p / 0.05)) for p in valid)
        k_tot = k_base + len(valid)
        z_full = z_sum / math.sqrt(k_tot)
        p_full = float(1.0 - stats.norm.cdf(z_full))
        valid_h = [p for p in extra_ps if 0 < p < 0.025]
        zh_sum = math.sqrt(k_half_base) * z_half_base + sum(float(stats.norm.ppf(1.0 - p / 0.025)) for p in valid_h)
        kh_tot = k_half_base + len(valid_h)
        z_half = zh_sum / math.sqrt(kh_tot)
        p_half = float(1.0 - stats.norm.cdf(z_half))
        verdict = "STRONG_EVIDENTIAL_VALUE" if (p_full < 0.05 and p_half < 0.05) else "INCONCLUSIVE"
        return {
            "k_full": k_tot,
            "k_half": kh_tot,
            "stouffer_full_Z": round(z_full, 3),
            "stouffer_full_p": round(p_full, 6),
            "stouffer_half_Z": round(z_half, 3),
            "stouffer_half_p": round(p_half, 6),
            "verdict": verdict,
        }

    new_sky_exact_ps = [
        r["min_exact_sig_p"]
        for r in newly_recovered_clean_rcts
        if r["min_exact_sig_p"] is not None and "SKY" in r["modality"]
    ]
    new_all_aol_exact_ps = [
        r["min_exact_sig_p"]
        for r in newly_recovered_clean_rcts
        if r["min_exact_sig_p"] is not None
    ]

    # Sample size audit of newly recovered clean RCTs
    new_rct_ns = sorted([r["n_est"] for r in newly_recovered_clean_rcts if r["n_est"] is not None])
    median_new_n = float(new_rct_ns[len(new_rct_ns) // 2]) if new_rct_ns else None

    out = {
        "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "source_audit": {
            "ssiar_total_records": len(ssiar["studies"]),
            "sky_open_science_clean_pubmed": len(our_clean),
            "sky_open_science_quarantined_pubmed": len(our_quar),
            "sky_open_science_clean_clinicaltrials": len(our_trials),
            "matched_overlap_ssiar_vs_our_pubmed": matched_count,
            "ssiar_new_not_in_our_pubmed": len(tier1_new) + len(tier2_preprint_proto) + len(tier3_quarantined),
            "our_clean_pubmed_unique_not_in_ssiar": len(our_clean) - min(matched_count, len(our_clean)),
        },
        "guard_G15_unified_tiers": {
            "tier1_clean_total_union": len(our_clean) + len(tier1_new),
            "tier1_clean_from_our_pubmed": len(our_clean),
            "tier1_clean_newly_added_from_ssiar": len(tier1_new),
            "tier2_preprints_protocols_abstracts_from_ssiar": len(tier2_preprint_proto),
            "tier3_quarantined_total": len(our_quar) + len(tier3_quarantined),
            "tier3_quarantined_from_ssiar_predatory": len(tier3_quarantined),
            "ssiar_mislabeled_rcts_fixed": mislabeled_fixes,
            "ssiar_google_redirect_urls_cleaned": google_url_fixes,
        },
        "modality_evidence_matrix": dict(sorted(modality_totals.items(), key=lambda kv: kv[1]["tier1_clean"], reverse=True)),
        "newly_recovered_clean_rcts": sorted(newly_recovered_clean_rcts, key=lambda x: (x["year"] or 0), reverse=True),
        "tier2_frontier_preprints_highlight": [
            r for r in tier2_preprint_proto if (r["year"] or 0) >= 2025 or "biorxiv" in (r["url"] or "").lower()
        ],
        "tier3_quarantined_ssiar_records": tier3_quarantined,
        "pcurve_sensitivity_check": {
            "baseline_sky_pubmed_pcurve": {
                "k_full": k0,
                "k_half": k0_half,
                "stouffer_full_Z": z0_full,
                "stouffer_full_p": prior_pcurve["stouffer_full_p"],
                "stouffer_half_Z": z0_half,
                "stouffer_half_p": prior_pcurve["stouffer_half_p"],
                "verdict": prior_pcurve["verdict"],
            },
            "new_clean_sky_rct_exact_p_values_found": new_sky_exact_ps,
            "new_clean_all_aol_rct_exact_p_values_found": new_all_aol_exact_ps,
            "expanded_sky_pcurve_recomputed": update_stouffer(k0, z0_full, k0_half, z0_half, new_sky_exact_ps),
            "expanded_all_aol_pcurve_recomputed": update_stouffer(k0, z0_full, k0_half, z0_half, new_all_aol_exact_ps),
            "new_clean_rct_sample_sizes": new_rct_ns,
            "median_new_clean_rct_N": median_new_n,
        },
        "ssiar_ecosystem_context": {
            "n_university_hospital_partners": len(ssiar.get("partners", [])),
            "n_physical_labs": len(ssiar.get("labs", [])),
            "n_resources": len(ssiar.get("resources", [])),
        },
    }
    OUT_PATH.write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")
    return out


def main() -> None:
    import sys
    ssiar_candidates = [
        Path(sys.argv[1]) if len(sys.argv) > 1 else Path(""),
        ROOT / "data" / "meta_epidemiology" / "ssiar_258_snapshot.json",
    ]
    ssiar_path = next((p for p in ssiar_candidates if p and p.is_file()), None)
    if ssiar_path is None:
        raise FileNotFoundError("Pass path to ssiar_full.json as argv[1]")
    out = run_audit(ssiar_path)
    t = out["guard_G15_unified_tiers"]
    print("=== WAVE A2: GUARD-G15 UNIFIED ECOSYSTEM META-EPIDEMIOLOGY ===")
    print(f"  Tier 1 Clean Union: {t['tier1_clean_total_union']} ({t['tier1_clean_from_our_pubmed']} prior PubMed + {t['tier1_clean_newly_added_from_ssiar']} newly verified SSIAR)")
    print(f"  Tier 2 Preprints/Protocols/Abstracts: {t['tier2_preprints_protocols_abstracts_from_ssiar']}")
    print(f"  Tier 3 Quarantined (Guard G15): {t['tier3_quarantined_total']} ({t['tier3_quarantined_from_ssiar_predatory']} predatory/questionable SSIAR + 5 PubMed)")
    print(f"  Mislabeled RCTs fixed: {len(t['ssiar_mislabeled_rcts_fixed'])} | Google redirects cleaned: {len(t['ssiar_google_redirect_urls_cleaned'])}")
    print("\n  Modality Matrix:")
    for mod, stats_d in out["modality_evidence_matrix"].items():
        print(f"    - {mod:42s}: T1={stats_d['tier1_clean']:3d} (RCTs={stats_d['tier1_rcts']:2d}, active={stats_d['tier1_active_ctrl_rcts']:2d}) | T2={stats_d['tier2_preprint_proto']:2d} | T3_quar={stats_d['tier3_quarantined']:2d}")
    print(f"\n  Newly recovered clean RCTs ({len(out['newly_recovered_clean_rcts'])}):")
    for r in out["newly_recovered_clean_rcts"]:
        print(f"    - [{r['year']}] [{r['modality']}] N={r['n_est']} active={r['has_active_control']} p={r['min_exact_sig_p']} | {r['title'][:75]}")
    print("  P-curve check:", json.dumps(out["pcurve_sensitivity_check"], indent=2))
    print(f"Saved: {OUT_PATH}")


if __name__ == "__main__":
    main()
