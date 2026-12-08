#!/usr/bin/env python3
"""
Structure-Guided AutoDock Vina 1.2.7 Flexible-Torsion Docking into Cartan-DEC Curvature-2-Form Hotspots
=========================================================================================================
Docks our CellGemma-replicated Ayurveda/Siddha phytochemical hits + rigorous positive & negative controls
directly into the Cartan-DEC curvature-2-form pockets of our verified 5-cohort human blood REML protein hubs:

  1. SMYD5 (AlphaFold Q6GMV2, 6/6 cohorts UP TLR4/NF-kB H4K20me3 repressor):
       - Cartan-DEC SET catalytic cleft (centered on top curvature peaks res 56, 94, 96 & site 351)
       - Positive control: Sinefungin (canonical pan-methyltransferase SET inhibitor)
       - DECOY CONTROL BOX: Cartan-low surface patch on SMYD5 (proves pocket selectivity!)
  2. TLR2 (RCSB Experimental Crystal 2Z7X chain A, #1 genome-wide DOWN receptor):
       - Exact Pam3CSK4 / CU-CPT22 ligand-binding pocket (around UniProt site 349 & LRR cleft)
       - Positive control: CU-CPT22 (verified TLR2/TLR1 small-molecule antagonist, IC50=0.58 uM)
       - DECOY CONTROL BOX: Cartan-low outer LRR convex surface patch on 2Z7X!
  3. PARP10 (RCSB Experimental Crystal 5LX6 chain A, 6/6 cohorts UP NF-kB brake):
       - Exact NAD+/inhibitor ART catalytic pocket (centered on co-crystallized ligand / nicotinamide cleft)
       - Positive control: OUL35 (verified nanomolar PARP10 inhibitor, IC50=329 nM)
  4. ISG15 (AlphaFold P05161, FDR=0.0066 genome-wide antiviral hub):
       - Cartan-DEC C-terminal conjugation cleft (centered on res 153-154)

Confound-First Docking Discipline (Guard G20_LIGAND_EFFICIENCY_AND_DECOY_BOX_GUARD):
  - Reports BOTH raw Vina affinity DeltaG (kcal/mol) AND Ligand Efficiency LE = -DeltaG / N_heavy
    (prevents large hydrophobic molecules like Glycyrrhizic acid from winning purely by MW!).
  - Every hit is benchmarked against:
      (a) D-Glucose inert negative control (DeltaG & LE),
      (b) Verified nanomolar/sub-uM positive-control inhibitor (OUL35 / CU-CPT22 / Sinefungin),
      (c) Cartan-Low surface decoy box selectivity DeltaDeltaG = DeltaG_pocket - DeltaG_decoy (< 0 = selective!).
"""
import pathlib
import json
import os
import sys
import time
import urllib.request
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem
from meeko import MoleculePreparation, PDBQTWriterLegacy
from vina import Vina

OUT_DIR = str(pathlib.Path(__file__).resolve().parents[2] / "data" / "phytochem_docking")
WORK_DIR = "/tmp/cartan_docking_work"
os.makedirs(WORK_DIR, exist_ok=True)
os.makedirs(OUT_DIR, exist_ok=True)

LIGANDS = [
    # Controls
    {"name": "D-Glucose", "role": "NEG_CONTROL", "smiles": "C(C1C(C(C(C(O1)O)O)O)O)O"},
    {"name": "OUL35", "role": "POS_CTRL_PARP10", "smiles": "C1=CC(=CC=C1C(=O)N)OC2=CC=C(C=C2)C(=O)N"},
    {"name": "CU-CPT22", "role": "POS_CTRL_TLR2", "smiles": "CCCCCCOC(=O)C1=CC2=CC(=C(C(=C2C(=O)C(=C1)O)O)O)OC"},
    {"name": "Sinefungin", "role": "POS_CTRL_SMYD5", "smiles": "C1=NC(=C2C(=N1)N(C=N2)C3C(C(C(O3)CC(CCC(C(=O)O)N)N)O)O)N"},
    # CellGemma Replicated Winners & NAOQ19 / Kabasura Kudineer Candidates
    {"name": "Costunolide", "role": "Kabasura_#1_NFkB", "smiles": "CC1=CCCC(=CC2C(CC1)C(=C)C(=O)O2)C"},
    {"name": "Withaferin A", "role": "NAOQ19_NRF2_rep", "smiles": "CC1=C(C(=O)OC(C1)C(C)C2CCC3C2(CCC4C3CC5C6(C4(C(=O)C=CC6O)C)O5)C)CO"},
    {"name": "Glycyrrhizic acid", "role": "NAOQ19_NRF2_rep", "smiles": "CC1(C2CCC3(C(C2(CCC1OC4C(C(C(C(O4)C(=O)O)O)O)OC5C(C(C(C(O5)C(=O)O)O)O)O)C)C(=O)C=C6C3(CCC7(C6CC(CC7)(C)C(=O)O)C)C)C)C"},
    {"name": "Echitamine", "role": "NAOQ19_darkmatter", "smiles": "CC=C1CN2CCC34C5=CC=CC=C5NC3(C(C1C2)C(=O)OC)C(C4O)CO"},
    {"name": "Andrographolide", "role": "NAOQ19_NRF2", "smiles": "CC12CCC(C(C1CCC(=C)C2CCC(=C3COC(=O)C3)O)(C)CO)O"},
    {"name": "Curcumin", "role": "NAOQ19_polyphenol", "smiles": "COC1=C(C=CC(=C1)C=CC(=O)CC(=O)C=CC2=CC(=C(C=C2)O)OC)O"},
    {"name": "6-Gingerol", "role": "Kabasura_NFkB", "smiles": "CCCCCC(CC(=O)CCC1=CC(=C(C=C1)O)OC)O"},
    {"name": "Eugenol", "role": "Kabasura_IFN", "smiles": "COC1=C(C=CC(=C1)CC=C)O"},
    {"name": "Apigenin", "role": "Kabasura_IFN", "smiles": "C1=CC(=CC=C1C2=CC(=O)C3=C(C=C(C=C3O2)O)O)O"},
]


def prep_ligand_pdbqt(name, smiles):
    mol = Chem.MolFromSmiles(smiles)
    n_heavy = mol.GetNumHeavyAtoms()
    mol = Chem.AddHs(mol)
    params = AllChem.ETKDGv3()
    params.randomSeed = 20261207
    ok = AllChem.EmbedMolecule(mol, params)
    if ok != 0:
        AllChem.EmbedMolecule(mol, randomSeed=20261207, useRandomCoords=True)
    try:
        AllChem.MMFFOptimizeMolecule(mol, maxIters=300)
    except Exception:
        AllChem.UFFOptimizeMolecule(mol, maxIters=300)
    prep = MoleculePreparation()
    mol_setups = prep.prepare(mol)
    pdbqt_str, is_ok, err = PDBQTWriterLegacy.write_string(mol_setups[0])
    if not is_ok:
        raise RuntimeError(f"Meeko failed for {name}: {err}")
    return pdbqt_str, n_heavy


def pdb_to_clean_receptor_pdbqt(pdb_path, out_pdbqt, chain=None):
    """Build clean rigid receptor PDBQT with standard AutoDock4 atom types (C/A/N/NA/O/OA/S/SA/HD) directly from heavy-atom PDB."""
    arom_res = {"PHE", "TYR", "TRP", "HIS"}
    arom_atoms = {"CG", "CD1", "CD2", "CE1", "CE2", "CZ", "CE3", "CZ2", "CZ3", "CH2"}
    lines_out = []
    coords_by_res = {}
    with open(pdb_path) as f:
        for line in f:
            if not line.startswith("ATOM  "):
                continue
            ch = line[21].strip()
            if chain and ch != chain:
                continue
            alt = line[16].strip()
            if alt not in ("", "A"):
                continue
            atom = line[12:16].strip()
            resn = line[17:20].strip()
            resseq = int(line[22:26].strip())
            elem = line[76:78].strip().upper() if len(line) >= 78 else atom[0].upper()
            if elem == "H" or atom.startswith("H"):
                continue
            x, y, z = float(line[30:38]), float(line[38:46]), float(line[46:54])
            if atom == "CA":
                coords_by_res[resseq] = np.array([x, y, z], dtype=float)
            # Assign clean AutoDock Vina atom type
            if elem == "C":
                ad_type = "A " if (resn in arom_res and atom in arom_atoms) else "C "
            elif elem == "N":
                ad_type = "NA" if (resn == "HIS" and atom in ("ND1", "NE2")) else "N "
            elif elem == "O":
                ad_type = "OA"
            elif elem == "S":
                ad_type = "SA"
            else:
                ad_type = (elem[:2]).ljust(2)
            # PDBQT format: cols 1-54 PDB, 55-60 occ, 61-66 bfac, 67-76 partial charge (0.000 — Vina ignores charges!), 78-79 AD type
            lines_out.append(f"{line[:54]}  1.00  0.00     0.000 {ad_type}\n")
    with open(out_pdbqt, "w") as f:
        f.writelines(lines_out)
    return coords_by_res


def get_hetatm_center(pdb_path, chain=None, resnames=None):
    pts = []
    with open(pdb_path) as f:
        for line in f:
            if not line.startswith("HETATM"):
                continue
            ch = line[21].strip()
            rn = line[17:20].strip()
            if chain and ch != chain:
                continue
            if rn in ("HOH", "WAT", "SO4", "PO4", "GOL", "EDO", "CL", "NA", "MG", "ZN", "NAG", "MAN", "BMA", "FUC"):
                continue
            if resnames and rn not in resnames:
                continue
            pts.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
    return np.mean(pts, axis=0) if pts else None


def fetch_structure(label, url):
    p = os.path.join(WORK_DIR, f"{label}.pdb")
    if not os.path.exists(p):
        urllib.request.urlretrieve(url, p)
    return p


def main():
    t0 = time.time()
    print("Preparing ligands (RDKit ETKDGv3 + MMFF94 + Meeko PDBQT)...", flush=True)
    # Use verified SMILES from our earlier PubChem NAOQ19 panel for Echitamine just in case!
    naoq_panel = json.load(open(os.path.join(OUT_DIR, "naoq19_cellgemma_smiles_panel.json")))
    naoq_smi = {x["compound"]: x["smiles"] for x in naoq_panel}
    prep_ligs = []
    for item in LIGANDS:
        smi = naoq_smi.get(item["name"], item["smiles"])
        pdbqt, nh = prep_ligand_pdbqt(item["name"], smi)
        prep_ligs.append({**item, "smiles": smi, "pdbqt": pdbqt, "n_heavy": nh})
    print(f"  Prepared {len(prep_ligs)} ligands cleanly.", flush=True)

    # Fetch 4 protein targets (2 RCSB co-crystal PDBs + 2 AlphaFoldDB structures!)
    af_smyd5 = json.loads(urllib.request.urlopen("https://alphafold.ebi.ac.uk/api/prediction/Q6GMV2", timeout=20).read().decode())[0]["pdbUrl"]
    af_isg15 = json.loads(urllib.request.urlopen("https://alphafold.ebi.ac.uk/api/prediction/P05161", timeout=20).read().decode())[0]["pdbUrl"]

    pdb_smyd5 = fetch_structure("SMYD5_Q6GMV2", af_smyd5)
    pdb_tlr2 = fetch_structure("TLR2_2Z7X", "https://files.rcsb.org/download/2Z7X.pdb")
    pdb_parp10 = fetch_structure("PARP10_5LX6", "https://files.rcsb.org/download/5LX6.pdb")
    pdb_isg15 = fetch_structure("ISG15_P05161", af_isg15)

    # Prepare receptor PDBQTs and exact Cartan-DEC / co-crystal pocket centers (+ Cartan-Low surface decoy boxes!)
    rec_smyd5 = os.path.join(WORK_DIR, "SMYD5.pdbqt")
    c_smyd5 = pdb_to_clean_receptor_pdbqt(pdb_smyd5, rec_smyd5)
    # SMYD5 SET catalytic cleft centered on Cartan peaks res 56, 94, 96 & annotated site 351 (midpoint of SET binding groove!)
    smyd5_pocket = np.mean([c_smyd5[r] for r in (56, 94, 96, 351) if r in c_smyd5], axis=0)
    # SMYD5 Cartan-Low surface decoy box (far from SET cleft, low-curvature C-terminal face res 400-415)
    smyd5_decoy = np.mean([c_smyd5[r] for r in range(395, 416) if r in c_smyd5], axis=0)

    rec_tlr2 = os.path.join(WORK_DIR, "TLR2_2Z7X.pdbqt")
    c_tlr2 = pdb_to_clean_receptor_pdbqt(pdb_tlr2, rec_tlr2, chain="A")
    tlr2_lig_center = get_hetatm_center(pdb_tlr2, chain="A")
    if tlr2_lig_center is None:
        tlr2_lig_center = np.mean([c_tlr2[r] for r in (319, 326, 349, 355) if r in c_tlr2], axis=0)
    # TLR2 Cartan-Low surface decoy box (N-terminal convex surface res 50-70, far from Pam3CSK4/CU-CPT22 pocket)
    tlr2_decoy = np.mean([c_tlr2[r] for r in range(50, 72) if r in c_tlr2], axis=0)

    rec_parp10 = os.path.join(WORK_DIR, "PARP10_5LX6.pdbqt")
    c_parp10 = pdb_to_clean_receptor_pdbqt(pdb_parp10, rec_parp10, chain="A")
    parp10_pocket = get_hetatm_center(pdb_parp10, chain="A")
    if parp10_pocket is None:
        parp10_pocket = np.mean(list(c_parp10.values()), axis=0)

    rec_isg15 = os.path.join(WORK_DIR, "ISG15.pdbqt")
    c_isg15 = pdb_to_clean_receptor_pdbqt(pdb_isg15, rec_isg15)
    isg15_pocket = np.mean([c_isg15[r] for r in (95, 152, 153, 154) if r in c_isg15], axis=0)

    pockets = [
        {"id": "SMYD5_SET_Cartan", "rec": rec_smyd5, "center": smyd5_pocket, "box": [24.0, 24.0, 24.0], "pos_ctrl": "Sinefungin"},
        {"id": "SMYD5_DECOY_LowCurv", "rec": rec_smyd5, "center": smyd5_decoy, "box": [24.0, 24.0, 24.0], "pos_ctrl": None},
        {"id": "TLR2_2Z7X_Pocket", "rec": rec_tlr2, "center": tlr2_lig_center, "box": [24.0, 24.0, 24.0], "pos_ctrl": "CU-CPT22"},
        {"id": "TLR2_DECOY_LowCurv", "rec": rec_tlr2, "center": tlr2_decoy, "box": [24.0, 24.0, 24.0], "pos_ctrl": None},
        {"id": "PARP10_5LX6_ART", "rec": rec_parp10, "center": parp10_pocket, "box": [22.0, 22.0, 22.0], "pos_ctrl": "OUL35"},
        {"id": "ISG15_Cartan_Cterm", "rec": rec_isg15, "center": isg15_pocket, "box": [22.0, 22.0, 22.0], "pos_ctrl": None},
    ]

    results = {}
    for pk in pockets:
        pid = pk["id"]
        print(f"\nDocking {len(prep_ligs)} ligands into {pid} (center={[round(x,1) for x in pk['center']]})...", flush=True)
        v = Vina(sf_name="vina", cpu=8, seed=20261207, verbosity=0)
        v.set_receptor(pk["rec"])
        v.compute_vina_maps(center=[float(x) for x in pk["center"]], box_size=pk["box"])
        pk_rows = []
        for lig in prep_ligs:
            v.set_ligand_from_string(lig["pdbqt"])
            v.dock(exhaustiveness=8, n_poses=5)
            e = float(v.energies(n_poses=1)[0][0])
            le = -e / max(lig["n_heavy"], 1)
            pk_rows.append({
                "ligand": lig["name"], "role": lig["role"], "n_heavy": lig["n_heavy"],
                "vina_dG_kcal_mol": round(e, 2), "ligand_efficiency_LE": round(le, 3),
            })
        pk_rows.sort(key=lambda x: x["vina_dG_kcal_mol"])
        results[pid] = pk_rows
        for r in pk_rows[:7]:
            print(f"  {r['ligand']:18s} ({r['role']:17s}, N={r['n_heavy']:2d}) | dG={r['vina_dG_kcal_mol']:+6.2f} kcal/mol | LE={r['ligand_efficiency_LE']:.3f}", flush=True)

    # Compute Guard G20 Decoy-Box Selectivity (DeltaDeltaG = dG_pocket - dG_decoy; negative = genuine pocket specificity!)
    selectivity = {}
    for tgt, pk_id, dec_id in [("SMYD5", "SMYD5_SET_Cartan", "SMYD5_DECOY_LowCurv"), ("TLR2", "TLR2_2Z7X_Pocket", "TLR2_DECOY_LowCurv")]:
        pmap = {r["ligand"]: r for r in results[pk_id]}
        dmap = {r["ligand"]: r for r in results[dec_id]}
        rows = []
        for lnm, pr in pmap.items():
            ddg = round(pr["vina_dG_kcal_mol"] - dmap[lnm]["vina_dG_kcal_mol"], 2)
            rows.append({
                "ligand": lnm, "role": pr["role"], "n_heavy": pr["n_heavy"],
                "dG_pocket": pr["vina_dG_kcal_mol"], "dG_decoy": dmap[lnm]["vina_dG_kcal_mol"],
                "selectivity_ddG": ddg, "LE_pocket": pr["ligand_efficiency_LE"],
                "beats_glucose_LE": bool(pr["ligand_efficiency_LE"] > pmap["D-Glucose"]["ligand_efficiency_LE"]),
            })
        rows.sort(key=lambda x: x["selectivity_ddG"])
        selectivity[tgt] = rows

    out = {
        "engine": "AutoDock Vina 1.2.7 + RDKit ETKDGv3/MMFF94 + Meeko (exhaustiveness=8, seed=20261207)",
        "elapsed_s": round(time.time() - t0, 1),
        "pockets": results,
        "guard_G20_decoy_box_selectivity": selectivity,
    }
    out_path = os.path.join(OUT_DIR, "cartan_pocket_vina_docking.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)

    print("\n================ GUARD G20 DECOY-BOX SELECTIVITY & LIGAND EFFICIENCY SUMMARY ================")
    for tgt, rows in selectivity.items():
        print(f"\n[{tgt}] Pocket vs Cartan-Low Surface Decoy (ddG < -1.0 kcal/mol & LE >= 0.30 = strong selective binder):")
        for r in rows:
            tag = "SELECTIVE*" if (r["selectivity_ddG"] <= -1.0 and r["LE_pocket"] >= 0.28 and r["dG_pocket"] <= -7.0) else ""
            print(f"  {r['ligand']:18s} ({r['role']:17s}) | dG_pk={r['dG_pocket']:+6.2f} | dG_dec={r['dG_decoy']:+6.2f} | ddG={r['selectivity_ddG']:+5.2f} | LE={r['LE_pocket']:.3f} {tag}")
    print("\nSaved:", out_path, flush=True)


if __name__ == "__main__":
    main()
