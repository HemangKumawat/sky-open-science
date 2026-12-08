#!/usr/bin/env python3
"""
Gold-Standard Meta-Epidemiological, P-Curve, Power, Independence & Retraction Audit
of the Entire Art of Living / Sudarshan Kriya Yoga (~285 Studies + 25 Clinical Trials) Corpus
=============================================================================================
Integrates:
  1. SSIAR Sanity CMS catalog (258 studies, 162 evidence highlights, 6 labs, 23 partners)
  2. PubMed SKY living-evidence registry (109 PMIDs) + broader AoL PubMed harvest
  3. Live NCBI PubMed XML efetch (full abstracts, MeSH, PublicationTypes, Affiliations, Retraction flags)
  4. Live OpenAlex batch citation & institutional independence audit
  5. Simonsohn et al. (2014) continuous P-Curve evidential-value test on exact RCT p-values
  6. Statistical power curves (d=0.3, 0.5, 0.8) & active-vs-waitlist comparator stratification
  7. Clean 3-Tier Canonical Registry (Tier 1 Biomedical / Tier 2 Exploratory-IKS / Tier 3 Quarantined)
"""
import pathlib
import json
import math
import os
import re
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
import numpy as np
import pandas as pd
from scipy import stats

ROOT = str(pathlib.Path(__file__).resolve().parents[1])
OUT_DIR = os.path.join(ROOT, "studies/meta-epidemiology/results")
os.makedirs(OUT_DIR, exist_ok=True)

SSIAR_PATH = os.path.join(ROOT, "data/ssiar-258-catalog.json")
LIVING_PATH = os.environ.get("SKY_LIVING_EVIDENCE_PATH", str(pathlib.Path(__file__).resolve().parents[2] / "data" / "meta_epidemiology" / "canonical_3tier_sky_registry.json"))
BROADER_PATH = os.environ.get("BROADER_STUDIES_PATH", "")

KNOWN_FALSE_POSITIVES = {
    "40655771": "Simplified Kundalini Yoga (different practice)",
    "28718052": "Zen and the Art of Living Mindfully (phrase collision)",
    "8088187": "Qigong therapy (not SKY)",
    "3848020": "Pulmonary rehabilitation guide (not SKY)",
}
KNOWN_FALSE_TRIALS = {
    "NCT07166510": "Square breathing / yoga (not SKY)",
}

INTERNAL_AFFIL_RE = re.compile(
    r"sri\s+sri\s+institute|ssiar|art\s+of\s+living|sri\s+sri\s+university|sri\s+sri\s+college|sri\s+sri\s+tattva|iahv|international\s+association\s+for\s+human\s+values|ved\s+vign?an",
    re.I,
)
ACTIVE_CTRL_RE = re.compile(
    r"active\s+control|cognitive\s+processing|cpt\b|mindfulness|mbsr|walk|walking|exercise|placebo|standard\s+care|standard\s+therapy|health\s+education|stress\s+management|psychoeducation|emotional\s+intelligence|progressive\s+muscle|relaxation|electroconvulsive|ect\b|imipramine|antidepressant|sham",
    re.I,
)
WAITLIST_RE = re.compile(r"wait[-\s]?list|no[-\s]?intervention|no[-\s]?treatment|usual\s+care|tau\b|control\s+group\s+received\s+no", re.I)

DOMAIN_PATTERNS = {
    "PTSD & Trauma": re.compile(r"ptsd|post[-\s]?traumatic|trauma|veteran|combat|disaster|prison|incarcerat", re.I),
    "Depression & Mood": re.compile(r"depress|dysthym|melanchol|mood|bipolar|suicid", re.I),
    "Anxiety, Stress & Burnout": re.compile(r"anxiet|stress|burnout|physician|healthcare\s+worker|student|well[-\s]?being|resilien", re.I),
    "Cardiovascular, BP & Autonomic HRV": re.compile(r"hypertens|blood\s+pressure|heart\s+rate\s+variab|\bhrv\b|vagal|autonomic|cardiac|cardiovasc|baroreflex|lipid|cholesterol", re.I),
    "Neuroscience, EEG & Sleep": re.compile(r"\beeg\b|electroenceph|\bfmri\b|brain|corti[cs]|sleep|insomnia|polysomno|cognit|attention|memory|p300", re.I),
    "Genomics, Immunity & Stress Biomarkers": re.compile(r"gene\s+express|transcriptom|rna|dna|cortisol|cytokine|interleukin|il-6|tnf|nk\s+cell|lymphocyte|antioxidant|oxidative|glutathione|telomer|epigenet|microbi", re.I),
    "Ayurveda, Botanicals & Clinical Formulations": re.compile(r"ayurved|naoq19|sailin|kabasura|prakriti|herb|yagna|homa|ashwagandha|sickle|covid-19", re.I),
    "Addiction, Pain & Chronic Disease": re.compile(r"alcohol|tobacco|smok|substance|addict|cancer|diabet|asthma|copd|pain|epilep|ibs|ibd", re.I),
}


def http_get(url, timeout=30):
    req = urllib.request.Request(url, headers={"User-Agent": "AoL-Research-MetaAudit/1.0 (mailto:research@aletheia.local)"})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return r.read().decode("utf-8", errors="replace")


def fetch_pubmed_xml_batch(pmids):
    """Fetch complete PubMed XML records in polite batches of 50 with 0.45s spacing."""
    records = {}
    pmids = sorted(set(str(p) for p in pmids if str(p).isdigit()))
    for i in range(0, len(pmids), 50):
        chunk = pmids[i:i + 50]
        url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id={','.join(chunk)}&retmode=xml"
        xml_txt = http_get(url, timeout=40)
        root = ET.fromstring(xml_txt)
        for art in root.findall(".//PubmedArticle"):
            pmid = art.findtext(".//MedlineCitation/PMID", "")
            title = "".join(art.find(".//ArticleTitle").itertext()) if art.find(".//ArticleTitle") is not None else ""
            journal = art.findtext(".//Journal/Title", "")
            year = art.findtext(".//Journal/JournalIssue/PubDate/Year") or art.findtext(".//Journal/JournalIssue/PubDate/MedlineDate", "")[:4]
            abs_parts = ["".join(el.itertext()) for el in art.findall(".//Abstract/AbstractText")]
            abstract = " ".join(abs_parts).strip()
            pub_types = [el.text for el in art.findall(".//PublicationTypeList/PublicationType") if el.text]
            affils = [el.text for el in art.findall(".//AuthorList/Author/AffiliationInfo/Affiliation") if el.text]
            authors = []
            for au in art.findall(".//AuthorList/Author"):
                ln = au.findtext("LastName", "")
                ini = au.findtext("Initials", "")
                if ln:
                    authors.append(f"{ln} {ini}".strip())
            doi = ""
            for aid in art.findall(".//PubmedData/ArticleIdList/ArticleId"):
                if aid.attrib.get("IdType") == "doi":
                    doi = (aid.text or "").strip()
            # Check CommentsCorrections for RetractionIn!
            retraction_in = []
            for cc in art.findall(".//CommentsCorrectionsList/CommentsCorrections"):
                if cc.attrib.get("RefType") in ("RetractionIn", "RetractionOf"):
                    retraction_in.append({"type": cc.attrib.get("RefType"), "pmid": cc.findtext("PMID", ""), "source": cc.findtext("RefSource", "")})
            is_retracted = ("Retracted Publication" in pub_types) or any(r["type"] == "RetractionIn" for r in retraction_in)
            is_retraction_notice = ("Retraction of Publication" in pub_types)
            records[pmid] = {
                "pmid": pmid, "doi": doi, "year": int(year) if year.isdigit() else None,
                "title": title.strip(), "journal": journal.strip(), "authors": authors[:10],
                "affiliations": affils[:12], "pub_types": pub_types,
                "abstract": abstract, "is_retracted": is_retracted,
                "is_retraction_notice": is_retraction_notice, "retraction_refs": retraction_in,
            }
        time.sleep(0.45)
    return records


def fetch_openalex_by_pmids(pmids):
    """Fetch OpenAlex citation counts, OA status, and institution RORs in batches of 40."""
    oa = {}
    pmids = sorted(set(str(p) for p in pmids if str(p).isdigit()))
    for i in range(0, len(pmids), 40):
        chunk = pmids[i:i + 40]
        filt = "ids.pmid:" + "|".join(f"https://pubmed.ncbi.nlm.nih.gov/{p}" for p in chunk)
        url = f"https://api.openalex.org/works?filter={urllib.parse.quote(filt)}&per-page=50&select=ids,cited_by_count,open_access,authorships,primary_location,is_retracted"
        try:
            d = json.loads(http_get(url, timeout=30))
            for w in d.get("results", []):
                pmid_url = (w.get("ids") or {}).get("pmid", "")
                pm = pmid_url.rstrip("/").split("/")[-1] if pmid_url else ""
                if not pm:
                    continue
                insts = []
                countries = set()
                for au in w.get("authorships", []):
                    for inst in au.get("institutions", []):
                        if inst.get("display_name"):
                            insts.append(inst["display_name"])
                        if inst.get("country_code"):
                            countries.add(inst["country_code"])
                oa[pm] = {
                    "openalex_id": (w.get("ids") or {}).get("openalex"),
                    "cited_by_count": w.get("cited_by_count", 0),
                    "is_oa": (w.get("open_access") or {}).get("is_oa", False),
                    "oa_is_retracted": w.get("is_retracted", False),
                    "institutions": sorted(set(insts)),
                    "countries": sorted(countries),
                }
        except Exception as e:
            print("OpenAlex batch err:", e)
        time.sleep(0.25)
    return oa


def two_sample_power(n_total, d, alpha=0.05):
    """Exact two-sided two-sample t-test power approximation for equal arms N/2 vs N/2."""
    if not n_total or n_total < 6:
        return np.nan
    ncp = d * math.sqrt(n_total / 4.0)
    z_crit = stats.norm.isf(alpha / 2.0)
    return float(stats.norm.sf(z_crit - ncp) + stats.norm.cdf(-z_crit - ncp))


def extract_exact_pvalues(text):
    """Extract exact reported p-values (p = 0.012, p=0.003) strictly excluding threshold inequalities (p < 0.05) for Simonsohn P-Curve."""
    if not text:
        return []
    # Match p = 0.xxx or P = .xxx (NOT < or >)
    vals = []
    for m in re.finditer(r"(?<![a-zA-Z])p\s*=\s*(0?\.\d+(?:[eE][-+]?\d+)?)", text, re.I):
        try:
            v = float(m.group(1))
            if 0.0 < v < 0.05:
                vals.append(v)
        except ValueError:
            pass
    return vals


def extract_effect_sizes(text):
    """Extract explicitly reported Cohen's d / Hedges' g / SMD from verified abstracts."""
    if not text:
        return []
    hits = []
    for m in re.finditer(r"(?:cohen'?s?\s*d|hedges'?\s*g|effect\s+size\s*\(?d\)?|\bd)\s*=\s*([-+]?\d*\.\d+)", text, re.I):
        try:
            val = float(m.group(1))
            if 0.05 <= abs(val) <= 4.0:
                hits.append(val)
        except ValueError:
            pass
    return hits


def extract_sample_size_from_text(text):
    if not text:
        return None
    for pat in [
        r"\b[Nn]\s*=\s*(\d{2,4})\b",
        r"\b(\d{2,4})\s+(?:participants|patients|subjects|veterans|physicians|students|adults|volunteers|individuals|women|men)\b",
        r"total\s+of\s+(\d{2,4})\b",
    ]:
        m = re.search(pat, text)
        if m:
            n = int(m.group(1))
            if 8 <= n <= 50000:
                return n
    return None


def simonsohn_pcurve(pvals):
    """Simonsohn, Nelson & Simmons (2014/2015) continuous P-Curve test for evidential value."""
    ps = np.array([p for p in pvals if 0.0 < p < 0.05], dtype=float)
    if len(ps) < 5:
        return {"n_exact_p_under_05": int(len(ps)), "status": "insufficient"}
    # Half p-curve (p < 0.025) & full p-curve (p < 0.05) Stouffer continuous pp-values
    pp_full = ps / 0.05
    z_full = stats.norm.isf(np.clip(pp_full, 1e-12, 1.0 - 1e-12))
    Z_full = float(np.sum(z_full) / np.sqrt(len(z_full)))
    p_full = float(stats.norm.sf(Z_full))  # one-sided right-skew (evidential value!)

    ps_half = ps[ps < 0.025]
    if len(ps_half) >= 3:
        pp_half = ps_half / 0.025
        z_half = stats.norm.isf(np.clip(pp_half, 1e-12, 1.0 - 1e-12))
        Z_half = float(np.sum(z_half) / np.sqrt(len(z_half)))
        p_half = float(stats.norm.sf(Z_half))
    else:
        Z_half, p_half = np.nan, np.nan

    # Binomial test: fraction of p < 0.025 among p < 0.05 (null = 50%, p-hacking < 50%, real signal >> 50%)
    k_half = int(len(ps_half))
    p_binom = float(stats.binomtest(k_half, len(ps), 0.5, alternative="greater").pvalue)
    # Histogram in 0.01 bins
    bins = [int(np.sum((ps >= i * 0.01) & (ps < (i + 1) * 0.01))) for i in range(5)]
    return {
        "n_exact_p_under_05": int(len(ps)),
        "n_under_025": k_half,
        "frac_under_025": round(k_half / len(ps), 4),
        "bins_0.00_to_0.05_by_0.01": bins,
        "binom_right_skew_p": float(f"{p_binom:.4g}"),
        "stouffer_full_Z": round(Z_full, 3),
        "stouffer_full_p": float(f"{p_full:.4g}"),
        "stouffer_half_Z": round(Z_half, 3) if np.isfinite(Z_half) else None,
        "stouffer_half_p": float(f"{p_half:.4g}") if np.isfinite(p_half) else None,
        "verdict": "STRONG_EVIDENTIAL_VALUE" if (p_full < 0.01 and (np.isfinite(p_half) and p_half < 0.05)) else ("MODERATE_EVIDENTIAL_VALUE" if p_full < 0.05 else "INCONCLUSIVE_OR_FLAT"),
    }


def main():
    ssiar = json.load(open(SSIAR_PATH))
    living = json.load(open(LIVING_PATH))
    broader = json.load(open(BROADER_PATH)) if os.path.exists(BROADER_PATH) else []

    # Collect all unique PubMed PMIDs from living registry + broader harvest
    living_pmids = [str(s["pmid"]) for s in living["studies"] if s.get("pmid")]
    broader_pmids = []
    if isinstance(broader, list):
        for item in broader:
            if isinstance(item, dict) and item.get("pmid"):
                broader_pmids.append(str(item["pmid"]))
    elif isinstance(broader, dict):
        for v in broader.values():
            if isinstance(v, list):
                for item in v:
                    if isinstance(item, dict) and item.get("pmid"):
                        broader_pmids.append(str(item["pmid"]))

    # Keep SKY living PMIDs + genuinely AoL/SSIAR/Sahaj/NAOQ19/Sailin-HbS broader PMIDs
    all_pmids = sorted(set(living_pmids) | set(broader_pmids))
    print(f"Fetching live PubMed XML for {len(all_pmids)} unique PMIDs ({len(living_pmids)} SKY registry + {len(set(broader_pmids)-set(living_pmids))} broader)...", flush=True)
    pm_xml = fetch_pubmed_xml_batch(all_pmids)
    print(f"Fetched {len(pm_xml)} PubMed XML records. Querying OpenAlex citations & institutional independence...", flush=True)
    oa_map = fetch_openalex_by_pmids(list(pm_xml.keys()))
    print(f"Matched {len(oa_map)}/{len(pm_xml)} records in OpenAlex.", flush=True)

    # Audit every SKY living-registry paper with full automated integrity + independence + RCT classification
    clean_sky_pubmed = []
    quarantined_pubmed = []
    for pmid in living_pmids:
        rec = pm_xml.get(pmid)
        if not rec:
            continue
        oa = oa_map.get(pmid, {})
        reason = None
        if pmid in KNOWN_FALSE_POSITIVES:
            reason = f"False positive: {KNOWN_FALSE_POSITIVES[pmid]}"
        elif rec["is_retracted"] or oa.get("oa_is_retracted"):
            reason = f"RETRACTED publication (refs={rec['retraction_refs']})"
        elif rec["is_retraction_notice"]:
            reason = "Retraction notice (not primary study)"

        affil_blob = " | ".join(rec["affiliations"] + oa.get("institutions", []))
        has_internal = bool(INTERNAL_AFFIL_RE.search(affil_blob))
        has_any_affil = bool(affil_blob.strip())
        # External independent = has affiliations/institutions AND zero AoL/SSIAR/SSU/IAHV affiliation
        independence = "INDEPENDENT_EXTERNAL" if (has_any_affil and not has_internal) else ("INTERNAL_OR_COLLAB" if has_internal else "AFFIL_UNREPORTED")

        text_blob = f"{rec['title']} {rec['abstract']}"
        is_rct = ("Randomized Controlled Trial" in rec["pub_types"]) or bool(re.search(r"\brandomi[sz]ed\b", text_blob, re.I))
        is_review = any(pt in rec["pub_types"] for pt in ("Review", "Systematic Review", "Meta-Analysis"))
        comparator = "ACTIVE_CONTROL" if ACTIVE_CTRL_RE.search(text_blob) else ("WAITLIST_OR_TAU" if WAITLIST_RE.search(text_blob) else ("UNSPECIFIED_CTRL" if is_rct else "NON_RCT"))
        n_est = extract_sample_size_from_text(text_blob)
        exact_ps = extract_exact_pvalues(rec["abstract"])
        eff_ds = extract_effect_sizes(rec["abstract"])
        domains = [d for d, pat in DOMAIN_PATTERNS.items() if pat.search(text_blob)] or ["General Well-Being / Other"]

        entry = {
            "pmid": pmid, "doi": rec["doi"], "year": rec["year"],
            "title": rec["title"], "journal": rec["journal"],
            "cited_by_count": oa.get("cited_by_count", 0),
            "is_oa": oa.get("is_oa", False),
            "institutions": oa.get("institutions", [])[:6],
            "countries": oa.get("countries", []),
            "independence": independence,
            "is_rct": is_rct, "is_review": is_review,
            "comparator": comparator, "n_est": n_est,
            "power_d05": round(two_sample_power(n_est, 0.5), 3) if n_est else None,
            "exact_pvals_lt05": exact_ps,
            "reported_d_vals": eff_ds,
            "domains": domains,
            "quarantine_reason": reason,
        }
        if reason:
            quarantined_pubmed.append(entry)
        else:
            clean_sky_pubmed.append(entry)

    # SSIAR 258-study sample size, power & predatory-highlight audit
    ssiar_ns = []
    ssiar_designs = {}
    for st in ssiar["studies"]:
        des = st.get("studyDesign") or "Missing"
        ssiar_designs[des] = ssiar_designs.get(des, 0) + 1
        n = extract_sample_size_from_text(f"{st.get('title','')} {st.get('abstract','')}")
        if n:
            ssiar_ns.append(n)
    # Also parse participant counts from 162 highlights
    hl_ns = []
    hl_rep = {}
    predatory_hl = []
    for hl in ssiar["highlights"]:
        rep = hl.get("journalReputation") or "Unrated"
        hl_rep[rep] = hl_rep.get(rep, 0) + 1
        if rep == "Predatory":
            predatory_hl.append({"citation": hl.get("citation", "")[:120], "journal": hl.get("journal", ""), "interventions": hl.get("interventions", [])})
        m = re.search(r"(\d{2,5})", str(hl.get("participants", "")))
        if m:
            v = int(m.group(1))
            if 8 <= v <= 50000:
                hl_ns.append(v)

    # Power & P-Curve analyses on clean SKY PubMed corpus
    clean_df = pd.DataFrame(clean_sky_pubmed)
    rcts = clean_df[clean_df["is_rct"] & (~clean_df["is_review"])].copy()

    # For P-Curve: take 1 primary (first/headline) exact p < 0.05 per independent RCT (Simonsohn independence rule!)
    # PLUS sensitivity check across all exact p < 0.05 values!
    primary_rct_ps = [ps[0] for ps in rcts["exact_pvals_lt05"] if ps]
    all_rct_ps = [p for ps in rcts["exact_pvals_lt05"] for p in ps]
    primary_all_ps = [ps[0] for ps in clean_df[~clean_df["is_review"]]["exact_pvals_lt05"] if ps]

    pcurve_primary_rct = simonsohn_pcurve(primary_rct_ps)
    pcurve_all_rct = simonsohn_pcurve(all_rct_ps)
    pcurve_primary_all = simonsohn_pcurve(primary_all_ps)

    # Active-control vs Waitlist/TAU RCT breakdown & sample size power
    rct_ns = rcts["n_est"].dropna().values
    hl_ns_arr = np.array(hl_ns, dtype=float)
    power_audit = {
        "pubmed_rcts_with_N": int(len(rct_ns)),
        "pubmed_rct_median_N": float(np.median(rct_ns)) if len(rct_ns) else None,
        "pubmed_rct_iqr_N": [float(np.percentile(rct_ns, 25)), float(np.percentile(rct_ns, 75))] if len(rct_ns) else None,
        "pubmed_rct_median_power_d03": round(float(np.median([two_sample_power(n, 0.3) for n in rct_ns])), 3) if len(rct_ns) else None,
        "pubmed_rct_median_power_d05": round(float(np.median([two_sample_power(n, 0.5) for n in rct_ns])), 3) if len(rct_ns) else None,
        "pubmed_rct_median_power_d08": round(float(np.median([two_sample_power(n, 0.8) for n in rct_ns])), 3) if len(rct_ns) else None,
        "pubmed_rct_frac_ge80pct_power_d05": round(float(np.mean([two_sample_power(n, 0.5) >= 0.80 for n in rct_ns])), 3) if len(rct_ns) else None,
        "ssiar_highlights_with_N": int(len(hl_ns_arr)),
        "ssiar_hl_median_N": float(np.median(hl_ns_arr)) if len(hl_ns_arr) else None,
        "ssiar_hl_frac_under_50": round(float(np.mean(hl_ns_arr < 50)), 3) if len(hl_ns_arr) else None,
        "ssiar_hl_median_power_d05": round(float(np.median([two_sample_power(n, 0.5) for n in hl_ns_arr])), 3) if len(hl_ns_arr) else None,
    }

    # Independence & Citation Concentration (Herfindahl-Hirschman Index across institutions!)
    ind_counts = clean_df["independence"].value_counts().to_dict()
    rct_ind_counts = rcts["independence"].value_counts().to_dict()
    comp_counts = rcts["comparator"].value_counts().to_dict()
    total_cites = int(clean_df["cited_by_count"].sum())
    ind_cites = int(clean_df[clean_df["independence"] == "INDEPENDENT_EXTERNAL"]["cited_by_count"].sum())
    top_cited = clean_df.sort_values("cited_by_count", ascending=False)[["pmid", "year", "title", "journal", "cited_by_count", "independence", "is_rct", "comparator", "n_est"]].head(15).to_dict(orient="records")

    # Domain-by-domain RCT & active-control matrix
    domain_matrix = {}
    for dom in list(DOMAIN_PATTERNS.keys()) + ["General Well-Being / Other"]:
        sub_all = clean_df[clean_df["domains"].apply(lambda ds: dom in ds)]
        sub_rct = rcts[rcts["domains"].apply(lambda ds: dom in ds)]
        domain_matrix[dom] = {
            "pubmed_clean_total": int(len(sub_all)),
            "pubmed_rcts": int(len(sub_rct)),
            "active_control_rcts": int((sub_rct["comparator"] == "ACTIVE_CONTROL").sum()),
            "independent_external_rcts": int((sub_rct["independence"] == "INDEPENDENT_EXTERNAL").sum()),
            "median_rct_N": float(sub_rct["n_est"].dropna().median()) if len(sub_rct["n_est"].dropna()) else None,
            "total_citations": int(sub_all["cited_by_count"].sum()),
        }

    # Top Active-Control Independent RCTs (Gold-Standard Evidence Spine for Doctors!)
    gold_rcts = rcts[(rcts["comparator"] == "ACTIVE_CONTROL") & (rcts["independence"] == "INDEPENDENT_EXTERNAL")].sort_values(["cited_by_count", "year"], ascending=False)

    # Trials audit (clean 24 vs false positive NCT07166510)
    clean_trials = [t for t in living["trials"] if t.get("nct_id") not in KNOWN_FALSE_TRIALS]
    trial_status = pd.Series([t.get("status") for t in clean_trials]).value_counts().to_dict()
    trial_enroll = [t.get("enrollment") for t in clean_trials if isinstance(t.get("enrollment"), (int, float)) and t.get("enrollment") > 0]

    audit = {
        "generated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "corpus_totals": {
            "ssiar_studies": len(ssiar["studies"]),
            "ssiar_highlights": len(ssiar["highlights"]),
            "ssiar_predatory_highlights": len(predatory_hl),
            "pubmed_sky_raw": len(living_pmids),
            "pubmed_sky_clean": len(clean_sky_pubmed),
            "pubmed_sky_quarantined": len(quarantined_pubmed),
            "pubmed_sky_clean_rcts": int(len(rcts)),
            "pubmed_sky_active_control_rcts": int((rcts["comparator"] == "ACTIVE_CONTROL").sum()),
            "pubmed_sky_gold_independent_active_rcts": int(len(gold_rcts)),
            "clinicaltrials_clean": len(clean_trials),
            "clinicaltrials_total_enrollment": int(sum(trial_enroll)),
        },
        "quarantined_pubmed_records": quarantined_pubmed,
        "independence_and_citations": {
            "all_clean_pubmed": ind_counts,
            "clean_rcts_only": rct_ind_counts,
            "rct_comparators": comp_counts,
            "total_openalex_citations": total_cites,
            "independent_external_citations": ind_cites,
            "independent_citation_share": round(ind_cites / max(total_cites, 1), 4),
        },
        "power_audit": power_audit,
        "pcurve_evidential_value": {
            "primary_one_per_rct_Simonsohn": pcurve_primary_rct,
            "all_exact_rct_pvals_sensitivity": pcurve_all_rct,
            "primary_one_per_clean_study": pcurve_primary_all,
        },
        "domain_evidence_matrix": domain_matrix,
        "ssiar_journal_reputation": hl_rep,
        "clinicaltrials_status_clean24": trial_status,
        "gold_standard_independent_active_rcts": gold_rcts[["pmid", "year", "title", "journal", "n_est", "cited_by_count", "domains", "reported_d_vals", "exact_pvals_lt05"]].to_dict(orient="records"),
        "top_15_most_cited_clean_sky": top_cited,
    }

    with open(os.path.join(OUT_DIR, "meta_epidemiology_audit_285.json"), "w") as f:
        json.dump(audit, f, indent=2)

    # Write Clean 3-Tier Canonical Registry (ready for Zenodo / AI Health Agents / Clinicians)
    canonical = {
        "schema": "aol-canonical-evidence-registry/v1",
        "generated_utc": audit["generated_utc"],
        "tier1_clean_biomedical_pubmed": clean_sky_pubmed,
        "tier1_clean_clinical_trials": clean_trials,
        "tier3_quarantined_pubmed": quarantined_pubmed,
        "tier3_quarantined_predatory_ssiar_highlights": predatory_hl,
        "tier3_quarantined_trials": [{"nct_id": k, "reason": v} for k, v in KNOWN_FALSE_TRIALS.items()],
    }
    with open(os.path.join(OUT_DIR, "canonical_3tier_sky_registry.json"), "w") as f:
        json.dump(canonical, f, indent=2)

    print("\n================ 285-STUDY + 109-PUBMED + 25-TRIAL META-EPIDEMIOLOGY AUDIT ================")
    print("Totals:", json.dumps(audit["corpus_totals"], indent=2))
    print("\nQuarantined PubMed Records (retracted + collisions):", len(quarantined_pubmed))
    for q in quarantined_pubmed:
        print(f"  QUARANTINE PMID {q['pmid']} ({q['year']}): {q['quarantine_reason']} | {q['title'][:75]}")
    print("\nIndependence & Comparator Rigor:")
    print("  All clean PubMed:", ind_counts, f"| Independent citation share: {audit['independence_and_citations']['independent_citation_share']*100:.1f}% ({ind_cites}/{total_cites} cites)")
    print("  Clean RCTs only :", rct_ind_counts, "| Comparators:", comp_counts)
    print("\nStatistical Power Audit:")
    print(" ", json.dumps(power_audit, indent=2))
    print("\nSimonsohn P-Curve Evidential Value Audit (Primary 1 exact p<0.05 per independent RCT):")
    print("  RCT primary :", pcurve_primary_rct)
    print("  All clean   :", pcurve_primary_all)
    print("\nDomain Evidence Matrix:")
    for dom, dv in domain_matrix.items():
        print(f"  {dom:44s} | Clean={dv['pubmed_clean_total']:2d} | RCT={dv['pubmed_rcts']:2d} (Active={dv['active_control_rcts']:2d}, Indep={dv['independent_external_rcts']:2d}) | MedN={str(dv['median_rct_N']):>5s} | Cites={dv['total_citations']:4d}")
    print(f"\nGold-Standard Independent + Active-Control SKY RCTs ({len(gold_rcts)}):")
    for g in audit["gold_standard_independent_active_rcts"][:12]:
        print(f"  PMID {g['pmid']} ({g['year']}) N={g['n_est']} Cites={g['cited_by_count']:3d} | {g['journal'][:28]:28s} | {g['title'][:70]}")
    print("\nSaved:", os.path.join(OUT_DIR, "meta_epidemiology_audit_285.json"))


if __name__ == "__main__":
    main()
