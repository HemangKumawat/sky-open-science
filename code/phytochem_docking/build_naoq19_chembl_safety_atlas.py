#!/usr/bin/env python3
"""
Live Verified NAOQ19 (PMID 37976809 / PMC10684801) Phytochemical SMILES, Target & CYP450/hERG Safety Atlas
===========================================================================================================
Queries PubChem REST + ChEMBL REST live (zero fabricated numbers) for the 15 signature bioactives
across all 13 verified plant species of Sri Sri Tattva / SSIAR's double-blind RCT formulation NAOQ19.

Outputs:
  1. Canonical SMILES + Lipinski physicochemical descriptors (MW, XLogP, TPSA, HBD, HBA) ready for CellGemma & TxGemma.
  2. Experimentally measured ChEMBL human CYP450 (CYP3A4, CYP2D6, CYP2C9, CYP2C19, CYP1A2), P-gp (ABCB1),
     and hERG (KCNH2) inhibition/interaction evidence (exact pChEMBL / IC50 / Ki in uM + ChEMBL assay counts).
  3. Experimentally measured human immune/antiviral/redox/stress protein targets (pChEMBL >= 5.5, i.e. <= 3.16 uM)
     directly cross-linked to our Part 1 human blood transcriptomics modules.
"""
import pathlib
import json
import os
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
    "CHEMBL2039": "MAOA",
    "CHEMBL2189121": "NRF2/KEAP1",
}


def http_json(url, timeout=25):
    req = urllib.request.Request(url, headers={"User-Agent": "AoL-Research-Phytochem/1.0", "Accept": "application/json"})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return json.loads(r.read().decode("utf-8", errors="replace"))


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


def chembl_lookup(inchikey, name):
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
        return {"chembl_id": None, "safety_hits": {}, "top_human_targets": [], "lookup_errors": lookup_errors}

    # 1. Query explicit human CYP450 / hERG / P-gp safety endpoints
    safety_hits = {}
    t_ids = ",".join(SAFETY_TARGETS.keys())
    try:
        d = http_json(f"https://www.ebi.ac.uk/chembl/api/data/activity.json?molecule_chembl_id={mol_id}&target_chembl_id__in={t_ids}&standard_type__in=IC50,Ki,EC50,Inhibition&limit=200")
        by_t = {}
        for act in d.get("activities", []):
            tid = act.get("target_chembl_id")
            st = act.get("standard_type")
            val = act.get("standard_value")
            units = act.get("standard_units")
            pchem = act.get("pchembl_value")
            if val is None:
                continue
            val = float(val)
            if st in ("IC50", "Ki", "EC50") and units == "nM":
                um = val / 1000.0
                by_t.setdefault(tid, []).append((um, st, pchem))
        for tid, vals in by_t.items():
            best_um, best_st, best_p = min(vals, key=lambda x: x[0])
            # Flag potent interaction if IC50/Ki <= 10 uM
            safety_hits[SAFETY_TARGETS[tid]] = {
                "min_uM": round(best_um, 3),
                "median_uM": round(float(pd.Series([v[0] for v in vals]).median()), 3),
                "n_assays": len(vals),
                "type": best_st,
                "flag": "POTENT_<=1uM" if best_um <= 1.0 else ("MODERATE_<=10uM" if best_um <= 10.0 else "WEAK_>10uM"),
            }
    except Exception as e:
        lookup_errors.append(f"safety:{e}")
        print(f"[WARN] ChEMBL safety query failed for {name} ({mol_id}): {e}", file=sys.stderr)

    # 2. Query top potent human single-protein targets (pChEMBL >= 5.5, i.e., <= 3.16 uM)
    top_targets = []
    try:
        d = http_json(f"https://www.ebi.ac.uk/chembl/api/data/activity.json?molecule_chembl_id={mol_id}&pchembl_value__gte=5.5&target_organism=Homo%20sapiens&limit=200")
        t_agg = {}
        for act in d.get("activities", []):
            tname = act.get("target_pref_name")
            tid = act.get("target_chembl_id")
            pchem = act.get("pchembl_value")
            if not tname or not pchem:
                continue
            pchem = float(pchem)
            if tid not in t_agg or pchem > t_agg[tid]["max_pchembl"]:
                t_agg[tid] = {"target_id": tid, "target": tname, "max_pchembl": pchem, "n": 0}
            t_agg[tid]["n"] += 1
        top_targets = sorted(t_agg.values(), key=lambda x: (-x["max_pchembl"], -x["n"]))[:8]
    except Exception as e:
        lookup_errors.append(f"targets:{e}")
        print(f"[WARN] ChEMBL target query failed for {name} ({mol_id}): {e}", file=sys.stderr)

    return {"chembl_id": mol_id, "safety_hits": safety_hits, "top_human_targets": top_targets, "lookup_errors": lookup_errors}


def main():
    records = []
    for item in NAOQ19_BIOACTIVES:
        pc = pubchem_props(item["compound"])
        time.sleep(0.25)
        ch = chembl_lookup(pc.get("inchikey"), item["compound"])
        time.sleep(0.25)
        rec = {**item, **pc, **ch}
        # Lipinski violations
        if pc.get("mw") is not None:
            v = int(float(pc["mw"]) > 500) + int((pc.get("xlogp") or 0) > 5) + int((pc.get("hbd") or 0) > 5) + int((pc.get("hba") or 0) > 10)
            rec["lipinski_violations"] = v
        records.append(rec)
        sh = {k: f"{v['min_uM']}uM({v['flag'].split('_')[0]})" for k, v in ch["safety_hits"].items() if v["min_uM"] <= 10.0}
        t3 = [f"{t['target'][:28]}({t['max_pchembl']:.1f})" for t in ch["top_human_targets"][:3]]
        print(f"{item['compound']:18s} | CID={str(pc.get('cid')):8s} | {str(ch['chembl_id']):13s} | Safety<=10uM={sh} | TopTargets={t3}", flush=True)

    # Save complete atlas + CellGemma/TxGemma SMILES panel
    out_json = os.path.join(OUT_DIR, "naoq19_chembl_safety_atlas.json")
    with open(out_json, "w") as f:
        json.dump({"formulation": "NAOQ19", "source_pmid": "37976809", "source_pmcid": "PMC10684801", "n_compounds": len(records), "compounds": records}, f, indent=2)

    smiles_panel = [
        {"compound": r["compound"], "herb": r["herb"], "species": r["species"], "smiles": r.get("smiles"), "concentrations_uM": [0.5, 5.0]}
        for r in records if r.get("smiles")
    ]
    with open(os.path.join(OUT_DIR, "naoq19_cellgemma_smiles_panel.json"), "w") as f:
        json.dump(smiles_panel, f, indent=2)
    print(f"\nSaved {out_json} and CellGemma SMILES panel ({len(smiles_panel)}/{len(records)} resolved).")


if __name__ == "__main__":
    main()
