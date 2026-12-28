#!/usr/bin/env python3
"""
Live Verified NAOQ19 (PMID 37976809 / PMC10684801) Phytochemical SMILES, Target & CYP450/hERG Safety Atlas
===========================================================================================================
Queries PubChem REST + ChEMBL REST live (zero fabricated numbers) for the 16 signature bioactives
across all 13 verified plant species of Sri Sri Tattva / SSIAR's double-blind RCT formulation NAOQ19.

Outputs:
  1. Canonical SMILES + Lipinski physicochemical descriptors (MW, XLogP, TPSA, HBD, HBA) ready for CellGemma & TxGemma.
  2. Experimentally measured ChEMBL human CYP450 (CYP3A4, CYP2D6, CYP2C9, CYP2C19, CYP1A2), P-gp (ABCB1),
     hERG (KCNH2), MAO-A (CHEMBL1951), MAO-B (CHEMBL2039), and 11b-HSD2 (CHEMBL3746) inhibition/interaction
     evidence (exact pChEMBL / IC50 / Ki / EC50 in uM + ChEMBL assay counts + live-verified target pref_name).
  3. Experimentally measured human SINGLE PROTEIN targets (pChEMBL >= 5.5, i.e. <= 3.16 uM)
     directly cross-linked to our Part 1 human blood transcriptomics modules.
"""
import pathlib
import json
import os
import sys
import time
import urllib.parse
import urllib.request
import pandas as pd

OUT_DIR = str(pathlib.Path(__file__).resolve().parents[2] / "data" / "phytochem_docking")
os.makedirs(OUT_DIR, exist_ok=True)

# 15 canonical signature bioactives covering all 13 verified plants from PMC10684801 Table 1
NAOQ19_BIOACTIVES = [
    {"compound": "Withaferin A", "herb": "Ashwagandha", "species": "Withania somnifera", "dose_mg": "30 pwd + 30 ext"},
    {"compound": "Withanoside V", "herb": "Ashwagandha", "species": "Withania somnifera", "dose_mg": "30 pwd + 30 ext"},
    {"compound": "Aegeline", "herb": "Bilwa", "species": "Aegle marmelos", "dose_mg": "30 pwd"},
    {"compound": "Glycyrrhizic acid", "herb": "Yashtimadhu", "species": "Glycyrrhiza glabra", "dose_mg": "20 pwd + ext"},
    {"compound": "Liquiritigenin", "herb": "Yashtimadhu", "species": "Glycyrrhiza glabra", "dose_mg": "20 pwd + ext"},
    {"compound": "Quercetin", "herb": "Rasna", "species": "Pluchea lanceolata", "dose_mg": "30 pwd"},
    {"compound": "Vasicine", "herb": "Vasaka", "species": "Adhatoda vasica", "dose_mg": "25 pwd + ext"},
    {"compound": "Piperine", "herb": "Pippali", "species": "Piper longum", "dose_mg": "30 pwd"},
    {"compound": "Piperlongumine", "herb": "Pippali", "species": "Piper longum", "dose_mg": "30 pwd"},
    {"compound": "Phyllanthin", "herb": "Bhumiamla", "species": "Phyllanthus fraternus", "dose_mg": "35 pwd + ext"},
    {"compound": "Andrographolide", "herb": "Bhunimba", "species": "Andrographis paniculata", "dose_mg": "30 pwd + ext"},
    {"compound": "Echitamine", "herb": "Saptaparna", "species": "Alstonia scholaris", "dose_mg": "30 pwd"},
    {"compound": "Curcumin", "herb": "Haridra", "species": "Curcuma longa", "dose_mg": "25 pwd"},
    {"compound": "Berberine", "herb": "Patha / Guduchi", "species": "Cissampelos pareira / Tinospora cordifolia", "dose_mg": "25 + 20 pwd + ext"},
    {"compound": "Ursolic acid", "herb": "Tulsi", "species": "Ocimum sanctum", "dose_mg": "20 pwd"},
    {"compound": "Eugenol", "herb": "Tulsi", "species": "Ocimum sanctum", "dose_mg": "20 pwd"},
]

SAFETY_TARGETS = {
    "CHEMBL340": "CYP3A4",
    "CHEMBL289": "CYP2D6",
    "CHEMBL3397": "CYP2C9",
    "CHEMBL3622": "CYP2C19",
    "CHEMBL3356": "CYP1A2",
    "CHEMBL240": "hERG (KCNH2)",
    "CHEMBL4302": "P-gp (ABCB1)",
    "CHEMBL1951": "MAOA",
    "CHEMBL2039": "MAOB",
    "CHEMBL3746": "11b-HSD2",
    "CHEMBL2069156": "KEAP1",
    "CHEMBL3038498": "KEAP1/NRF2",
}

# Expected live ChEMBL pref_name substrings so target-ID swaps fail loudly.
SAFETY_TARGET_ASSERTIONS = {
    "CHEMBL340": "Cytochrome P450 3A4",
    "CHEMBL289": "Cytochrome P450 2D6",
    "CHEMBL3397": "Cytochrome P450 2C9",
    "CHEMBL3622": "Cytochrome P450 2C19",
    "CHEMBL3356": "Cytochrome P450 1A2",
    "CHEMBL240": "KCNH2",
    "CHEMBL4302": "ABCB1",
    "CHEMBL1951": "Amine oxidase [flavin-containing] A",
    "CHEMBL2039": "Amine oxidase [flavin-containing] B",
    "CHEMBL3746": "11-beta-hydroxysteroid dehydrogenase type 2",
    "CHEMBL2069156": "Kelch-like ECH-associated protein 1",
    "CHEMBL3038498": "Keap1/Nrf2",
}


def _round_um(val: float) -> float:
    return round(val, 4) if val < 0.01 else round(val, 3)


def http_json(url, timeout=25):
    req = urllib.request.Request(url, headers={"User-Agent": "AoL-Research-Phytochem/1.0", "Accept": "application/json"})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return json.loads(r.read().decode("utf-8", errors="replace"))


def verify_safety_targets():
    """Verify every SAFETY_TARGETS ChEMBL ID live against ChEMBL target metadata."""
    t_ids = ",".join(SAFETY_TARGETS.keys())
    d = http_json(f"https://www.ebi.ac.uk/chembl/api/data/target.json?target_chembl_id__in={t_ids}&limit=50")
    verified = {}
    for t in d.get("targets", []):
        tid = t.get("target_chembl_id")
        if tid in SAFETY_TARGETS:
            verified[tid] = {
                "label": SAFETY_TARGETS[tid],
                "pref_name": t.get("pref_name"),
                "target_type": t.get("target_type"),
                "organism": t.get("organism"),
            }
    missing = sorted(set(SAFETY_TARGETS.keys()) - set(verified.keys()))
    if missing:
        raise RuntimeError(f"Missing live ChEMBL metadata for safety targets: {missing}")
    for tid, expected_sub in SAFETY_TARGET_ASSERTIONS.items():
        actual = verified[tid].get("pref_name") or ""
        if expected_sub.lower() not in actual.lower():
            raise RuntimeError(f"ChEMBL target mismatch for {tid}: expected {expected_sub!r}, got {actual!r}")
    return verified


def pubchem_props(name):
    q = urllib.parse.quote(name)
    url = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{q}/property/CanonicalSMILES,IsomericSMILES,InChIKey,MolecularWeight,XLogP,TPSA,HBondDonorCount,HBondAcceptorCount,RotatableBondCount/JSON"
    try:
        d = http_json(url)
        p = d["PropertyTable"]["Properties"][0]
        return {
            "cid": p.get("CID"),
            "smiles": p.get("CanonicalSMILES") or p.get("ConnectivitySMILES") or p.get("SMILES"),
            "inchikey": p.get("InChIKey"),
            "mw": p.get("MolecularWeight"),
            "xlogp": p.get("XLogP"),
            "tpsa": p.get("TPSA"),
            "hbd": p.get("HBondDonorCount"),
            "hba": p.get("HBondAcceptorCount"),
        }
    except Exception as e:
        return {"error": str(e)}


def chembl_lookup(inchikey, name, verified_targets):
    # Resolve exact ChEMBL molecule by InChIKey first, fallback to pref_name
    mol_id = None
    lookup_errors = []
    if inchikey:
        try:
            d = http_json(f"https://www.ebi.ac.uk/chembl/api/data/molecule.json?molecule_structures__standard_inchi_key={urllib.parse.quote(inchikey)}&limit=5")
            if d.get("molecules"):
                mol_id = d["molecules"][0]["molecule_chembl_id"]
        except Exception as e:
            lookup_errors.append(f"inchikey:{e}")
            print(f"[WARN] ChEMBL InChIKey lookup failed for {name}: {e}", file=sys.stderr)
    if not mol_id:
        try:
            d = http_json(f"https://www.ebi.ac.uk/chembl/api/data/molecule.json?pref_name__iexact={urllib.parse.quote(name)}&limit=5")
            if d.get("molecules"):
                mol_id = d["molecules"][0]["molecule_chembl_id"]
        except Exception as e:
            lookup_errors.append(f"name:{e}")
            print(f"[WARN] ChEMBL name lookup failed for {name}: {e}", file=sys.stderr)
    if not mol_id:
        return {"chembl_id": None, "safety_hits": {}, "safety_qhts_hits": {}, "top_human_targets": [], "lookup_errors": lookup_errors}

    # 1. Query explicit human CYP450 / hERG / P-gp / MAO-A / MAO-B / 11b-HSD2 safety endpoints
    safety_hits = {}
    safety_qhts_hits = {}
    t_ids = ",".join(SAFETY_TARGETS.keys())
    try:
        d = http_json(f"https://www.ebi.ac.uk/chembl/api/data/activity.json?molecule_chembl_id={mol_id}&target_chembl_id__in={t_ids}&standard_type__in=IC50,Ki,EC50,AC50,Potency,Inhibition&limit=200")
        by_t = {}
        by_t_qhts = {}
        for act in d.get("activities", []):
            tid = act.get("target_chembl_id")
            st = act.get("standard_type")
            rel = act.get("standard_relation")
            val = act.get("standard_value")
            units = act.get("standard_units")
            pchem = act.get("pchembl_value")
            if val is None or tid not in SAFETY_TARGETS:
                continue
            val = float(val)
            pchem_f = float(pchem) if pchem is not None else None
            if st in ("IC50", "Ki", "EC50") and units == "nM":
                um = val / 1000.0
                by_t.setdefault(tid, []).append((um, st, pchem_f, rel))
            elif st in ("Potency", "AC50") and units == "nM" and rel == "=":
                um = val / 1000.0
                by_t_qhts.setdefault(tid, []).append((um, st, pchem_f, rel))
        for tid, vals in by_t.items():
            best_um, best_st, best_p, _ = min(vals, key=lambda x: x[0])
            pchems = [v[2] for v in vals if v[2] is not None]
            safety_hits[SAFETY_TARGETS[tid]] = {
                "target_chembl_id": tid,
                "target_pref_name": verified_targets[tid]["pref_name"],
                "min_uM": _round_um(best_um),
                "median_uM": _round_um(float(pd.Series([v[0] for v in vals]).median())),
                "max_pchembl": round(max(pchems), 2) if pchems else None,
                "n_assays": len(vals),
                "type": best_st,
                "flag": "POTENT_<=1uM" if best_um <= 1.0 else ("MODERATE_<=10uM" if best_um <= 10.0 else "WEAK_>10uM"),
            }
        for tid, vals in by_t_qhts.items():
            best_um, best_st, best_p, _ = min(vals, key=lambda x: x[0])
            if best_um <= 10.0:
                pchems = [v[2] for v in vals if v[2] is not None]
                safety_qhts_hits[SAFETY_TARGETS[tid]] = {
                    "target_chembl_id": tid,
                    "target_pref_name": verified_targets[tid]["pref_name"],
                    "min_uM": _round_um(best_um),
                    "median_uM": _round_um(float(pd.Series([v[0] for v in vals]).median())),
                    "max_pchembl": round(max(pchems), 2) if pchems else None,
                    "n_assays": len(vals),
                    "type": best_st,
                    "flag": "POTENT_<=1uM" if best_um <= 1.0 else "MODERATE_<=10uM",
                }
    except Exception as e:
        lookup_errors.append(f"safety:{e}")
        print(f"[WARN] ChEMBL safety query failed for {name} ({mol_id}): {e}", file=sys.stderr)

    # 2. Query top potent human SINGLE PROTEIN targets (pChEMBL >= 5.5, i.e., <= 3.16 uM)
    top_targets = []
    try:
        d = http_json(f"https://www.ebi.ac.uk/chembl/api/data/activity.json?molecule_chembl_id={mol_id}&pchembl_value__gte=5.5&target_organism=Homo%20sapiens&limit=200")
        t_agg = {}
        for act in d.get("activities", []):
            tname = act.get("target_pref_name")
            tid = act.get("target_chembl_id")
            pchem = act.get("pchembl_value")
            if not tname or not pchem or not tid:
                continue
            pchem = float(pchem)
            if tid not in t_agg or pchem > t_agg[tid]["max_pchembl"]:
                t_agg[tid] = {"target_id": tid, "target": tname, "max_pchembl": pchem, "n": 0}
            t_agg[tid]["n"] += 1
        # Filter strictly to SINGLE PROTEIN targets via ChEMBL target metadata
        single_protein_ids = set()
        cand_ids = list(t_agg.keys())
        for i in range(0, len(cand_ids), 40):
            chunk = ",".join(cand_ids[i:i + 40])
            td = http_json(f"https://www.ebi.ac.uk/chembl/api/data/target.json?target_chembl_id__in={chunk}&limit=50")
            for tobj in td.get("targets", []):
                if tobj.get("target_type") == "SINGLE PROTEIN":
                    single_protein_ids.add(tobj["target_chembl_id"])
        top_targets = sorted(
            [v for tid, v in t_agg.items() if tid in single_protein_ids],
            key=lambda x: (-x["max_pchembl"], -x["n"]),
        )[:8]
    except Exception as e:
        lookup_errors.append(f"targets:{e}")
        print(f"[WARN] ChEMBL target query failed for {name} ({mol_id}): {e}", file=sys.stderr)

    return {
        "chembl_id": mol_id,
        "safety_hits": safety_hits,
        "safety_qhts_hits": safety_qhts_hits,
        "top_human_targets": top_targets,
        "lookup_errors": lookup_errors,
    }


def main():
    verified_targets = verify_safety_targets()
    print("Verified live ChEMBL safety targets:", flush=True)
    for tid, meta in verified_targets.items():
        print(f"  {tid:13s} -> {meta['label']:13s} | {meta['pref_name']} ({meta['target_type']}, {meta['organism']})", flush=True)

    records = []
    total_errors = 0
    for item in NAOQ19_BIOACTIVES:
        pc = pubchem_props(item["compound"])
        if pc.get("error"):
            total_errors += 1
            print(f"[WARN] PubChem lookup failed for {item['compound']}: {pc['error']}", file=sys.stderr)
        time.sleep(0.25)
        ch = chembl_lookup(pc.get("inchikey"), item["compound"], verified_targets)
        total_errors += len(ch.get("lookup_errors", []))
        time.sleep(0.25)
        rec = {**item, **pc, **ch}
        # Lipinski violations
        if pc.get("mw") is not None:
            v = int(float(pc["mw"]) > 500) + int((pc.get("xlogp") or 0) > 5) + int((pc.get("hbd") or 0) > 5) + int((pc.get("hba") or 0) > 10)
            rec["lipinski_violations"] = v
        records.append(rec)
        sh = {k: f"{v['min_uM']}uM({v['flag'].split('_')[0]})" for k, v in ch["safety_hits"].items() if v["min_uM"] <= 10.0}
        qh = {k: f"{v['min_uM']}uM[{v['type']}]" for k, v in ch["safety_qhts_hits"].items()}
        t3 = [f"{t['target'][:28]}({t['max_pchembl']:.1f})" for t in ch["top_human_targets"][:3]]
        print(f"{item['compound']:18s} | CID={str(pc.get('cid')):9s} | {str(ch['chembl_id']):13s} | Safety<=10uM={sh} | qHTS={qh} | TopSingleProt={t3}", flush=True)

    # Save complete atlas + CellGemma/TxGemma SMILES panel
    out_json = os.path.join(OUT_DIR, "naoq19_chembl_safety_atlas.json")
    with open(out_json, "w") as f:
        json.dump(
            {
                "formulation": "NAOQ19",
                "source_pmid": "37976809",
                "source_pmcid": "PMC10684801",
                "verified_safety_targets": verified_targets,
                "n_compounds": len(records),
                "total_lookup_errors": total_errors,
                "compounds": records,
            },
            f,
            indent=2,
        )

    smiles_panel = [
        {"compound": r["compound"], "herb": r["herb"], "species": r["species"], "smiles": r.get("smiles"), "concentrations_uM": [0.5, 5.0]}
        for r in records if r.get("smiles")
    ]
    smiles_path = os.path.join(OUT_DIR, "naoq19_cellgemma_smiles_panel.json")
    # Preserve any appended clinical comparator compounds (e.g., Sailin-HbS references) already in the SMILES panel
    if os.path.exists(smiles_path):
        try:
            existing_panel = json.load(open(smiles_path))
            naoq_names = {r["compound"] for r in smiles_panel}
            for extra in existing_panel:
                if isinstance(extra, dict) and extra.get("compound") and extra["compound"] not in naoq_names:
                    smiles_panel.append(extra)
        except Exception as e:
            print(f"[WARN] Could not read existing SMILES panel extras: {e}", file=sys.stderr)
    with open(smiles_path, "w") as f:
        json.dump(smiles_panel, f, indent=2)
    print(f"\nSaved {out_json} and CellGemma SMILES panel ({len(smiles_panel)} entries, total_lookup_errors={total_errors}).")


if __name__ == "__main__":
    main()
