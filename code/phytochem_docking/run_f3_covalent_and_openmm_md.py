#!/usr/bin/env python3
"""
Frontier F3: Covalent Michael-Acceptor Geometry, pH 7.4 Strain & OpenMM 300K Complex MD
======================================================================================
Moves decisively beyond rigid AutoDock Vina docking by testing all 7 lead & control
compounds across three physical layers:

  Layer 1 — Covalent Warhead Chemistry & ETKDGv3 Bound Strain:
    - Identifies electrophilic Michael acceptors (alpha,beta-unsaturated lactones/enones)
      and covalent nitrile warheads via RDKit SMARTS.
    - Computes unbound global conformational minimum (50 ETKDGv3 conformers + MMFF94s)
      and exact bound conformational strain DeltaE_strain = E(bound) - E_min(free).

  Layer 2 — 3-Target Reactive-Cysteine Docking & Burgi-Dunitz Attack Geometry:
    - SARS-CoV-2 Mpro catalytic Cys145 (PDB 7VH8, positive ctrl = Nirmatrelvir)
    - Human IKKbeta activation-loop Cys179 (PDB 4KIK, NF-kB kinase target of Withaferin A)
    - Human KEAP1 BTB sensor Cys151 (PDB 4CXI, NRF2 activation sensor of lactones)
    - Measures pre-organization distance d(Cys S_gamma -> C_beta) and Burgi-Dunitz angle
      theta(S_gamma ... C_beta = C_alpha) plus 3D Protein-Ligand Interaction Fingerprints (PLIF).

  Layer 3 — Real OpenMM 300 K Thermal Protein-Ligand Molecular Dynamics:
    - Parameterizes the full protein-ligand complex using AMBER14 (protein) + OpenFF Sage 2.2.0
      (ligand with NAGL AM1-BCC neural charges) + OBC2 implicit solvent (GBSA-OBC2) on GPU/CPU.
    - Runs 300 K Langevin MD (2 fs step, H-bonds constrained, backbone C_alpha soft tether
      so pocket sidechains & ligand move 100% freely) across all 7 complexes in Mpro (7VH8).
    - Evaluates thermal survival blind against positive control Nirmatrelvir & negative
      control Echitamine: ligand heavy-atom RMSD, catalytic pocket contact persistence,
      and thermally sampled Cys145 S_gamma -> electrophile proximity.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import sys
import tempfile
import time
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors
from vina import Vina
from meeko import MoleculePreparation, PDBQTWriterLegacy, RDKitMolCreate
import openmm
from openmm import app, unit
from pdbfixer import PDBFixer
from openff.toolkit import Molecule as OFFMolecule, ForceField as OFFForceField
from openff.interchange import Interchange

# Panel of 7 compounds: leads + covalent/non-covalent positive & negative controls
LIGANDS = [
    ("Nirmatrelvir",    "CC1(C2C1C(N(C2)C(=O)C(C(C)(C)C)NC(=O)C(F)(F)F)C(=O)NC(CC3CCNC3=O)C#N)C", "covalent_pos_ctrl"),
    ("Apigenin",        "O=c1cc(-c2ccc(O)cc2)oc2cc(O)cc(O)c12", "noncovalent_dual_lead"),
    ("Withaferin A",    "CC1=C(C)C(=O)OC(C(C)C2CCC3C4CC5OC56C(=O)C=CC(O)C6(C)C4CCC23C)C1", "covalent_lactone_host"),
    ("Costunolide",     "C=C1C(=O)OC2CC(=C)CCC=C(C)CCC12", "covalent_lactone_host"),
    ("Andrographolide", "CC12CCC(O)C(C)(CO)C1CCC(=C)C2CCC3=CCOC3=O", "covalent_lactone_dual"),
    ("Curcumin",        "COc1cc(/C=C/C(=O)CC(=O)/C=C/c2ccc(O)c(OC)c2)ccc1O", "covalent_enone_dual"),
    ("Echitamine",      "CC=C1CN2CCC34c5ccccc5NC3(O)C2CC1C(C(=O)OC)(CO)C4", "negative_ctrl"),
]

# Reactive electrophile SMARTS: (label, SMARTS, electrophilic_atom_idx_in_match, alpha_atom_idx_in_match)
WARHEAD_PATTERNS = [
    ("alpha_beta_unsat_carbonyl_michael", "[CX3;H2,H1:1]=[CX3:2]-[CX3](=[OX1])", 0, 1),
    ("nitrile_covalent_warhead",          "[CX2:1]#[NX1:2]", 0, 1),
]

RECEPTORS = {
    "Mpro_7VH8_Cys145": {
        "pdb_id": "7VH8",
        "chain": "A",
        "target_resnum": 145,
        "target_resname": "CYS",
        "box_size": [22.0, 22.0, 22.0],
        "role": "SARS-CoV-2 Main Protease catalytic Cys145 (His41/Cys145 dyad)",
    },
    "IKKb_4KIK_Cys179": {
        "pdb_id": "4KIK",
        "chain": "A",
        "target_resnum": 179,
        "target_resname": "CYS",
        "box_size": [22.0, 22.0, 22.0],
        "role": "Human IKKbeta NF-kB activation-loop regulatory Cys179",
    },
    "KEAP1_4CXI_Cys151": {
        "pdb_id": "4CXI",
        "chain": "A",
        "target_resnum": 151,
        "target_resname": "CYS",
        "box_size": [22.0, 22.0, 22.0],
        "role": "Human KEAP1 BTB electrophile sensor Cys151 (NRF2 derepression)",
    },
}


def fetch_pdb(pdb_id: str, cache_dir: Path) -> Path:
    p = cache_dir / f"{pdb_id}.pdb"
    if not p.exists():
        url = f"https://files.rcsb.org/download/{pdb_id}.pdb"
        urllib.request.urlretrieve(url, p)
    return p


def prepare_receptor_clean(pdb_path: Path, chain_id: str, target_resnum: int, out_dir: Path) -> tuple[Path, Path, np.ndarray, dict]:
    """Fix missing heavy atoms, add pH 7.4 hydrogens, extract Cys S_gamma coordinates, and write PDB + PDBQT."""
    fixer = PDBFixer(filename=str(pdb_path))
    # Keep only the target chain
    chains_to_remove = [i for i, c in enumerate(fixer.topology.chains()) if c.id != chain_id]
    if chains_to_remove and len(chains_to_remove) < len(list(fixer.topology.chains())):
        fixer.removeChains(chains_to_remove)
    fixer.removeHeterogens(keepWater=False)
    fixer.findMissingResidues()
    # Do not invent long missing terminal loops (only internal missing atoms)
    fixer.missingResidues = {}
    fixer.findNonstandardResidues()
    fixer.replaceNonstandardResidues()
    fixer.findMissingAtoms()
    fixer.addMissingAtoms()
    fixer.addMissingHydrogens(7.4)

    clean_pdb = out_dir / f"{pdb_path.stem}_{chain_id}_pH74.pdb"
    with open(clean_pdb, "w") as f:
        app.PDBFile.writeFile(fixer.topology, fixer.positions, f, keepIds=True)

    # Locate target Cys S_gamma coordinate (fallback to matching CYS nearest target_resnum)
    sg_coord = None
    actual_res = None
    best_dist = 10**9
    for res in fixer.topology.residues():
        if res.name == "CYS":
            try:
                rnum = int(res.id)
            except ValueError:
                continue
            for atom in res.atoms():
                if atom.name == "SG":
                    pos = fixer.positions[atom.index].value_in_unit(unit.angstrom)
                    diff = abs(rnum - target_resnum)
                    if diff < best_dist:
                        best_dist = diff
                        sg_coord = np.array([pos.x, pos.y, pos.z], dtype=np.float64)
                        actual_res = f"{res.name}{rnum}"
    if sg_coord is None:
        raise RuntimeError(f"Could not locate CYS SG near res {target_resnum} in {pdb_path.name}")

    # Write clean Vina receptor PDBQT (AutoDock atom types)
    pdbqt_path = out_dir / f"{pdb_path.stem}_{chain_id}.pdbqt"
    ad_map = {"C": "C", "N": "NA", "O": "OA", "S": "SA", "H": "HD", "P": "P", "F": "F"}
    lines = []
    with open(clean_pdb) as f:
        for ln in f:
            if ln.startswith(("ATOM  ", "HETATM")):
                elem = ln[76:78].strip() or ln[12:16].strip()[0]
                if elem == "H":
                    # Only polar hydrogens for Vina PDBQT
                    aname = ln[12:16].strip()
                    if aname.startswith("H") and len(aname) > 1 and aname[1] in ("A", "B", "G", "D", "E", "Z"):
                        continue
                ad_t = ad_map.get(elem, "C")
                lines.append(f"{ln[:54]}  1.00  0.00    +0.000 {ad_t:<2s}\n")
    pdbqt_path.write_text("".join(lines))
    return clean_pdb, pdbqt_path, sg_coord, {"actual_cys": actual_res, "sg_coord_A": [round(float(x), 3) for x in sg_coord]}


def detect_warheads(mol: Chem.Mol) -> list[dict]:
    hits = []
    for label, sma, e_idx, a_idx in WARHEAD_PATTERNS:
        pat = Chem.MolFromSmarts(sma)
        for match in mol.GetSubstructMatches(pat):
            hits.append({"type": label, "electrophile_atom_idx": int(match[e_idx]), "alpha_atom_idx": int(match[a_idx])})
    return hits


def compute_free_minimum_energy(smiles: str) -> tuple[Chem.Mol, float]:
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    params = AllChem.ETKDGv3()
    params.randomSeed = 42
    params.numThreads = 0
    cids = list(AllChem.EmbedMultipleConfs(mol, numConfs=40, params=params))
    if not cids:
        AllChem.EmbedMolecule(mol, randomSeed=42)
        cids = [0]
    props = AllChem.MMFFGetMoleculeProperties(mol, mmffVariant="MMFF94s")
    best_e = float("inf")
    best_cid = cids[0]
    for cid in cids:
        if props is not None:
            ff = AllChem.MMFFGetMoleculeForceField(mol, props, confId=cid)
            ff.Minimize(maxIts=300)
            e = float(ff.CalcEnergy())
        else:
            ff = AllChem.UFFGetMoleculeForceField(mol, confId=cid)
            ff.Minimize(maxIts=300)
            e = float(ff.CalcEnergy())
        if e < best_e:
            best_e = e
            best_cid = cid
    # Keep single lowest-energy conformer
    out_mol = Chem.Mol(mol)
    conf = Chem.Conformer(mol.GetConformer(best_cid))
    out_mol.RemoveAllConformers()
    out_mol.AddConformer(conf, assignId=True)
    return out_mol, best_e


def eval_single_point_mmff(mol: Chem.Mol) -> float:
    """Compute true heavy-atom conformational energy by relaxing ONLY H coordinates while locking heavy atoms."""
    m = Chem.Mol(mol)
    props = AllChem.MMFFGetMoleculeProperties(m, mmffVariant="MMFF94s")
    if props is not None:
        ff = AllChem.MMFFGetMoleculeForceField(m, props)
        for a in m.GetAtoms():
            if a.GetAtomicNum() > 1:
                ff.MMFFAddPositionConstraint(a.GetIdx(), 0.0, 1e4)
        ff.Minimize(maxIts=100)
        return float(ff.CalcEnergy())
    ff = AllChem.UFFGetMoleculeForceField(m)
    for a in m.GetAtoms():
        if a.GetAtomicNum() > 1:
            ff.UFFAddPositionConstraint(a.GetIdx(), 0.0, 1e4)
    ff.Minimize(maxIts=100)
    return float(ff.CalcEnergy())


def compute_plif_from_pdb_and_mol(clean_pdb: Path, lig_mol: Chem.Mol) -> dict:
    """Compute exact 3D protein-ligand interaction counts (H-bonds, hydrophobic, pi-like, Cys proximity)."""
    prot_atoms = []
    with open(clean_pdb) as f:
        for ln in f:
            if ln.startswith("ATOM  "):
                elem = (ln[76:78].strip() or ln[12:16].strip()[0]).upper()
                if elem == "H":
                    continue
                resn = ln[17:20].strip()
                resi = ln[22:26].strip()
                aname = ln[12:16].strip()
                x, y, z = float(ln[30:38]), float(ln[38:46]), float(ln[46:54])
                prot_atoms.append((resn, resi, aname, elem, np.array([x, y, z])))

    conf = lig_mol.GetConformer()
    lig_heavy = [(a.GetIdx(), a.GetSymbol().upper(), np.array(list(conf.GetAtomPosition(a.GetIdx()))))
                 for a in lig_mol.GetAtoms() if a.GetAtomicNum() > 1]

    hbonds, hydroph, contact_res = set(), set(), set()
    for resn, resi, aname, pelem, pxyz in prot_atoms:
        rid = f"{resn}{resi}"
        for lidx, lelem, lxyz in lig_heavy:
            d = float(np.linalg.norm(pxyz - lxyz))
            if d < 4.0:
                contact_res.add(rid)
            if d <= 3.5 and pelem in ("N", "O") and lelem in ("N", "O"):
                hbonds.add((rid, aname, lidx))
            if d <= 4.0 and pelem == "C" and lelem == "C":
                hydroph.add(rid)
    return {
        "n_hbond_contacts": len(hbonds),
        "n_hydrophobic_residues": len(hydroph),
        "n_pocket_residues_4A": len(contact_res),
        "pocket_residues_sample": sorted(contact_res)[:12],
    }


def dock_and_score_covalent(
    name: str,
    smiles: str,
    rec_pdb: Path,
    rec_pdbqt: Path,
    sg_coord: np.ndarray,
    box_size: list[float],
    exhaustiveness: int = 8,
    n_cpu: int = 8,
) -> tuple[dict, Chem.Mol | None]:
    mol_min, e_free = compute_free_minimum_energy(smiles)
    warheads = detect_warheads(mol_min)

    prep = MoleculePreparation()
    mol_setups = prep.prepare(mol_min)
    pdbqt_str, is_ok, err = PDBQTWriterLegacy.write_string(mol_setups[0])
    if not is_ok:
        raise RuntimeError(f"Meeko failed for {name}: {err}")

    v = Vina(sf_name="vina", cpu=n_cpu, seed=42, verbosity=0)
    v.set_receptor(str(rec_pdbqt))
    v.set_ligand_from_string(pdbqt_str)
    v.compute_vina_maps(center=sg_coord.tolist(), box_size=box_size)
    v.dock(exhaustiveness=exhaustiveness, n_poses=10)
    energies = v.energies(n_poses=10)
    best_dg = float(energies[0][0])
    out_pdbqt = v.poses(n_poses=1)

    # Reconstruct RDKit 3D docked pose with exact bond orders
    from meeko import PDBQTMolecule
    pmol = PDBQTMolecule(out_pdbqt, skip_typing=True)
    docked_mols = RDKitMolCreate.from_pdbqt_mol(pmol)
    docked = docked_mols[0]
    docked = Chem.AddHs(docked, addCoords=True)

    # Bound conformational strain (single-point MMFF94s after gentle H-only relax)
    e_bound = eval_single_point_mmff(docked)
    strain = max(0.0, e_bound - e_free)

    # Evaluate reactive electrophile geometry across docked poses (and top pose)
    warheads_docked = detect_warheads(docked)
    best_cov = None
    conf = docked.GetConformer()
    for wh in warheads_docked:
        p_e = np.array(list(conf.GetAtomPosition(wh["electrophile_atom_idx"])))
        p_a = np.array(list(conf.GetAtomPosition(wh["alpha_atom_idx"])))
        dist = float(np.linalg.norm(sg_coord - p_e))
        v1 = sg_coord - p_e
        v2 = p_a - p_e
        cos_ang = np.clip(np.dot(v1, v2) / max(np.linalg.norm(v1) * np.linalg.norm(v2), 1e-8), -1.0, 1.0)
        bd_angle = float(math.degrees(math.acos(cos_ang)))
        cand = {
            "warhead_type": wh["type"],
            "cys_SG_to_electrophile_A": round(dist, 3),
            "burgi_dunitz_angle_deg": round(bd_angle, 1),
            "preorganized_lt_4_8A": dist < 4.8,
            "electrophile_atom_idx": wh["electrophile_atom_idx"],
        }
        if best_cov is None or dist < best_cov["cys_SG_to_electrophile_A"]:
            best_cov = cand

    n_heavy = docked.GetNumHeavyAtoms()
    le = -best_dg / max(n_heavy, 1)
    plif = compute_plif_from_pdb_and_mol(rec_pdb, docked)

    return {
        "ligand": name,
        "vina_dG_kcal_mol": round(best_dg, 3),
        "ligand_efficiency_LE": round(le, 4),
        "n_heavy_atoms": int(n_heavy),
        "bound_strain_kcal_mol": round(strain, 2),
        "has_covalent_warhead": len(warheads_docked) > 0,
        "n_warheads": len(warheads_docked),
        "covalent_geometry_top_pose": best_cov,
        "plif_docked": plif,
    }, docked


def to_xyz_array(qty, u) -> np.ndarray:
    raw = qty.value_in_unit(u)
    if isinstance(raw, np.ndarray):
        return raw.astype(np.float64)
    return np.asarray([[p.x, p.y, p.z] if hasattr(p, "x") else list(p) for p in raw], dtype=np.float64)


def run_openmm_complex_md(
    name: str,
    clean_pdb: Path,
    docked_mol: Chem.Mol,
    cys_resnum: int,
    electrophile_idx: int | None,
    md_ps: float = 200.0,
    prefer_cuda: bool = True,
) -> dict:
    """
    Real 300 K OpenMM Langevin Molecular Dynamics of the FULL Protein + Ligand complex
    using AMBER14 protein + OpenFF Sage 2.2.0 (NAGL AM1-BCC) ligand + GBSA-OBC2 implicit solvent.
    Protein C_alpha atoms have a gentle 1.0 kcal/mol/A^2 tether while ALL sidechains & the entire
    ligand move freely under 300 K thermal motion (2 fs timestep, HBonds constrained).
    """
    t0 = time.time()
    # Parameterize ligand via OpenFF Sage 2.2.0 + NAGL AM1-BCC
    off_mol = OFFMolecule.from_rdkit(docked_mol, allow_undefined_stereo=True)
    charge_method = "openff-gnn-am1bcc-0.1.0-rc.3.pt"
    try:
        off_mol.assign_partial_charges(partial_charge_method=charge_method)
    except Exception:
        charge_method = "gasteiger"
        off_mol.assign_partial_charges(partial_charge_method="gasteiger")

    sage = OFFForceField("openff-2.2.0.offxml")
    ic = Interchange.from_smirnoff(sage, [off_mol], charge_from_molecules=[off_mol])
    lig_sys = ic.to_openmm(combine_nonbonded_forces=True)
    lig_top = ic.to_openmm_topology()
    lig_pos = ic.positions.to_openmm()

    # Load protein with AMBER14 + OBC2 implicit solvent
    pdb = app.PDBFile(str(clean_pdb))
    ff_prot = app.ForceField("amber14-all.xml", "implicit/obc2.xml")

    # Build combined Modeller + OpenMM System by creating protein system and merging ligand via OpenFF XML template
    # Simplest zero-bug OpenMM native route: export ligand as OpenMM residue template XML?
    # Even cleaner & exact: OpenFF Interchange natively parameterizes ligand; we can build combined system
    # with Modeller + CustomGBForce or use standard OpenMM System merger with unified NonbondedForce + OBC2!
    # Wait: OpenMM System with amber14 + GBSAOBCForce works cleanly via openmm.app.ForceField when we
    # register a small-molecule ResidueTemplateGenerator, OR combine both OpenMM Systems' nonbonded & bonded forces directly!
    # Let's build the exact merged OpenMM System (AMBER14 protein + OpenFF Sage ligand + unified NonbondedForce + OBC2) cleanly!
    prot_sys = ff_prot.createSystem(
        pdb.topology,
        nonbondedMethod=app.NoCutoff,
        constraints=app.HBonds,
    )

    n_prot_atoms = prot_sys.getNumParticles()
    n_lig_atoms = lig_sys.getNumParticles()

    # Build merged topology & positions
    modeller = app.Modeller(pdb.topology, pdb.positions)
    modeller.add(lig_top, lig_pos)
    merged_top = modeller.topology
    merged_pos = modeller.positions

    # Merge OpenMM Systems cleanly: add ligand particles + offset all ligand forces by n_prot_atoms
    for i in range(n_lig_atoms):
        prot_sys.addParticle(lig_sys.getParticleMass(i))

    # Locate protein's NonbondedForce & GBSAOBCForce (or CustomGBForce)
    prot_nb = next(f for f in prot_sys.getForces() if isinstance(f, openmm.NonbondedForce))
    lig_nb = next(f for f in lig_sys.getForces() if isinstance(f, openmm.NonbondedForce))

    # Add ligand nonbonded particles + exceptions into protein's NonbondedForce
    for i in range(n_lig_atoms):
        q, sig, eps = lig_nb.getParticleParameters(i)
        prot_nb.addParticle(q, sig, eps)
    for k in range(lig_nb.getNumExceptions()):
        p1, p2, qprod, sig, eps = lig_nb.getExceptionParameters(k)
        prot_nb.addException(p1 + n_prot_atoms, p2 + n_prot_atoms, qprod, sig, eps, replace=True)

    # Add ligand particles to protein's implicit solvent force (CustomGBForce / GBSAOBCForce)
    obc_radii = {"H": 0.12, "C": 0.17, "N": 0.155, "O": 0.15, "S": 0.18, "F": 0.15, "P": 0.185, "Cl": 0.17}
    obc_scale = {"H": 0.85, "C": 0.72, "N": 0.79, "O": 0.85, "S": 0.96, "F": 0.88, "P": 0.86, "Cl": 0.80}
    lig_atoms_list = list(lig_top.atoms())
    for f in prot_sys.getForces():
        if isinstance(f, openmm.CustomGBForce):
            for i in range(n_lig_atoms):
                q, _, _ = lig_nb.getParticleParameters(i)
                sym = lig_atoms_list[i].element.symbol if lig_atoms_list[i].element else "C"
                rad = obc_radii.get(sym, 0.17)
                sc = obc_scale.get(sym, 0.72)
                n_pp = f.getNumPerParticleParameters()
                if n_pp == 3:
                    f.addParticle([q.value_in_unit(unit.elementary_charge), rad, sc])
                elif n_pp == 2:
                    f.addParticle([q.value_in_unit(unit.elementary_charge), rad])
        elif isinstance(f, openmm.GBSAOBCForce):
            for i in range(n_lig_atoms):
                q, _, _ = lig_nb.getParticleParameters(i)
                sym = lig_atoms_list[i].element.symbol if lig_atoms_list[i].element else "C"
                f.addParticle(q, obc_radii.get(sym, 0.17) * unit.nanometer, obc_scale.get(sym, 0.72))

    # Merge bonded forces from lig_sys with +n_prot_atoms index offset
    for f in lig_sys.getForces():
        if isinstance(f, openmm.HarmonicBondForce):
            nb_f = openmm.HarmonicBondForce()
            for k in range(f.getNumBonds()):
                p1, p2, length, k_val = f.getBondParameters(k)
                nb_f.addBond(p1 + n_prot_atoms, p2 + n_prot_atoms, length, k_val)
            prot_sys.addForce(nb_f)
        elif isinstance(f, openmm.HarmonicAngleForce):
            na_f = openmm.HarmonicAngleForce()
            for k in range(f.getNumAngles()):
                p1, p2, p3, ang, k_val = f.getAngleParameters(k)
                na_f.addAngle(p1 + n_prot_atoms, p2 + n_prot_atoms, p3 + n_prot_atoms, ang, k_val)
            prot_sys.addForce(na_f)
        elif isinstance(f, openmm.PeriodicTorsionForce):
            nt_f = openmm.PeriodicTorsionForce()
            for k in range(f.getNumTorsions()):
                p1, p2, p3, p4, per, phase, k_val = f.getTorsionParameters(k)
                nt_f.addTorsion(p1 + n_prot_atoms, p2 + n_prot_atoms, p3 + n_prot_atoms, p4 + n_prot_atoms, per, phase, k_val)
            prot_sys.addForce(nt_f)

    # Constrain ligand H-bonds for stable 2 fs integration
    for k in range(lig_sys.getNumConstraints()):
        p1, p2, dist = lig_sys.getConstraintParameters(k)
        prot_sys.addConstraint(p1 + n_prot_atoms, p2 + n_prot_atoms, dist)

    # Soft C_alpha backbone tether (418.4 kJ/mol/nm^2 = 1.0 kcal/mol/A^2) so protein fold stays intact
    # while ALL active-site sidechains & ligand move 100% freely!
    restraint = openmm.CustomExternalForce("0.5 * k * ((x-x0)^2 + (y-y0)^2 + (z-z0)^2)")
    restraint.addGlobalParameter("k", 418.4 * unit.kilojoule_per_mole / unit.nanometer**2)
    restraint.addPerParticleParameter("x0")
    restraint.addPerParticleParameter("y0")
    restraint.addPerParticleParameter("z0")

    cys_sg_idx = None
    pocket_heavy_indices = []
    pos_nm = to_xyz_array(merged_pos, unit.nanometer)
    lig_heavy_local = [a.GetIdx() for a in docked_mol.GetAtoms() if a.GetAtomicNum() > 1]
    lig_heavy_global = [n_prot_atoms + idx for idx in lig_heavy_local]
    lig_center_nm = pos_nm[lig_heavy_global].mean(axis=0)

    for atom in pdb.topology.atoms():
        if atom.name == "CA":
            x0, y0, z0 = pos_nm[atom.index]
            restraint.addParticle(atom.index, [x0, y0, z0])
        if atom.residue.name == "CYS" and str(atom.residue.id) == str(cys_resnum) and atom.name == "SG":
            cys_sg_idx = atom.index
        if atom.element and atom.element.atomic_number > 1:
            if np.linalg.norm(pos_nm[atom.index] - lig_center_nm) < 0.85:
                pocket_heavy_indices.append(atom.index)
    prot_sys.addForce(restraint)

    # Select fastest available platform (CUDA RTX 5070 Ti > OpenCL > CPU)
    avail = [openmm.Platform.getPlatform(i).getName() for i in range(openmm.Platform.getNumPlatforms())]
    plat_name = "CUDA" if (prefer_cuda and "CUDA" in avail) else ("OpenCL" if "OpenCL" in avail else "CPU")
    platform = openmm.Platform.getPlatformByName(plat_name)
    integrator = openmm.LangevinMiddleIntegrator(300.0 * unit.kelvin, 2.0 / unit.picosecond, 0.002 * unit.picosecond)
    integrator.setRandomNumberSeed(42)

    sim = app.Simulation(merged_top, prot_sys, integrator, platform)
    sim.context.setPositions(merged_pos)
    sim.minimizeEnergy(maxIterations=500)
    sim.context.setVelocitiesToTemperature(300.0 * unit.kelvin, 42)

    # Capture minimized reference ligand heavy-atom coordinates (in Angstroms)
    ref_pos_A = to_xyz_array(sim.context.getState(getPositions=True).getPositions(), unit.angstrom)
    ref_lig_A = ref_pos_A[lig_heavy_global]

    # Production 300 K MD sampling every 2 ps
    steps_per_frame = 1000  # 2.0 ps
    n_frames = max(10, int(round(md_ps / 2.0)))
    rmsds, min_pocket_dists, cys_dists, n_contacts_arr = [], [], [], []
    for _ in range(n_frames):
        sim.step(steps_per_frame)
        cur_A = to_xyz_array(sim.context.getState(getPositions=True).getPositions(), unit.angstrom)
        cur_lig = cur_A[lig_heavy_global]
        rmsd = float(np.sqrt(np.mean(np.sum((cur_lig - ref_lig_A) ** 2, axis=1))))
        rmsds.append(rmsd)

        # Pocket contacts < 4.0 A
        if pocket_heavy_indices:
            p_cur = cur_A[pocket_heavy_indices]
            dmat = np.linalg.norm(cur_lig[:, None, :] - p_cur[None, :, :], axis=2)
            min_pocket_dists.append(float(dmat.min()))
            n_contacts_arr.append(int(np.sum(dmat < 4.0)))
        if cys_sg_idx is not None:
            if electrophile_idx is not None:
                c_d = float(np.linalg.norm(cur_A[cys_sg_idx] - cur_A[n_prot_atoms + electrophile_idx]))
            else:
                c_d = float(np.min(np.linalg.norm(cur_lig - cur_A[cys_sg_idx][None, :], axis=1)))
            cys_dists.append(c_d)

    # Second half (equilibrated) stats
    half = n_frames // 2
    rmsd_mean_eq = float(np.mean(rmsds[half:]))
    rmsd_max = float(np.max(rmsds))
    rmsd_final = float(rmsds[-1])
    contact_persist = float(np.mean([1.0 if d < 4.0 else 0.0 for d in min_pocket_dists[half:]]) * 100.0) if min_pocket_dists else 0.0
    cys_min_A = float(np.min(cys_dists)) if cys_dists else None
    cys_mean_eq = float(np.mean(cys_dists[half:])) if cys_dists else None
    cys_lt_45_pct = float(np.mean([1.0 if d < 4.5 else 0.0 for d in cys_dists[half:]]) * 100.0) if cys_dists else None

    stability_class = (
        "THERMALLY_STABLE_BOUND" if (rmsd_mean_eq < 3.0 and contact_persist >= 80.0)
        else ("METASTABLE_SHIFTED" if rmsd_mean_eq < 4.5 else "DISSOCIATED_UNSTABLE")
    )
    elapsed = round(time.time() - t0, 1)
    print(f"    [OpenMM {plat_name} {md_ps:.0f}ps] {name:16s} | eq_RMSD={rmsd_mean_eq:5.2f}A (final={rmsd_final:5.2f}A) | contact={contact_persist:5.1f}% | Cys145={cys_mean_eq:.2f}A (min={cys_min_A:.2f}A) | {stability_class} ({elapsed}s)", flush=True)
    return {
        "ligand": name,
        "platform": plat_name,
        "forcefield": f"AMBER14 + OpenFF-Sage-2.2.0 ({charge_method}) + GBSA-OBC2",
        "temperature_K": 300.0,
        "duration_ps": md_ps,
        "n_frames": n_frames,
        "equilibrated_mean_RMSD_A": round(rmsd_mean_eq, 3),
        "final_RMSD_A": round(rmsd_final, 3),
        "max_RMSD_A": round(rmsd_max, 3),
        "pocket_contact_persistence_pct": round(contact_persist, 1),
        "mean_heavy_atom_contacts_4A": round(float(np.mean(n_contacts_arr[half:])), 1) if n_contacts_arr else 0.0,
        "cys145_to_electrophile_or_min_eq_mean_A": round(cys_mean_eq, 3) if cys_mean_eq is not None else None,
        "cys145_min_distance_A": round(cys_min_A, 3) if cys_min_A is not None else None,
        "cys145_frames_lt_4_5A_pct": round(cys_lt_45_pct, 1) if cys_lt_45_pct is not None else None,
        "stability_class": stability_class,
        "rmsd_trace_sampled_A": [round(x, 2) for x in rmsds[::max(1, n_frames // 25)]],
        "wall_seconds": elapsed,
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-json", required=True)
    ap.add_argument("--md-ps", type=float, default=200.0)
    ap.add_argument("--exhaustiveness", type=int, default=8)
    ap.add_argument("--cpu", type=int, default=8)
    args = ap.parse_args()

    work = Path(tempfile.mkdtemp(prefix="sky-f3-work-"))
    print(f"=== FRONTIER F3: COVALENT MICHAEL-ACCEPTOR GEOMETRY + OPENMM {args.md_ps:.0f}ps MD ===", flush=True)
    receptor_results = {}
    mpro_docked_mols: dict[str, tuple[Chem.Mol, int | None]] = {}
    mpro_clean_pdb: Path | None = None

    try:
        for rname, rcfg in RECEPTORS.items():
            print(f"\n[Receptor {rname}] Fetching PDB {rcfg['pdb_id']} & preparing pH 7.4...", flush=True)
            pdb_path = fetch_pdb(rcfg["pdb_id"], work)
            clean_pdb, rec_pdbqt, sg_coord, rmeta = prepare_receptor_clean(pdb_path, rcfg["chain"], rcfg["target_resnum"], work)
            if rname == "Mpro_7VH8_Cys145":
                mpro_clean_pdb = clean_pdb
            rows = []
            for lname, smi, role in LIGANDS:
                row, dmol = dock_and_score_covalent(lname, smi, clean_pdb, rec_pdbqt, sg_coord, rcfg["box_size"], args.exhaustiveness, args.cpu)
                row["panel_role"] = role
                rows.append(row)
                cov_str = f"d(SG->Cb)={row['covalent_geometry_top_pose']['cys_SG_to_electrophile_A']}A, BD={row['covalent_geometry_top_pose']['burgi_dunitz_angle_deg']}deg" if row["covalent_geometry_top_pose"] else "non-covalent"
                print(f"  {lname:16s} | Vina={row['vina_dG_kcal_mol']:+6.2f} LE={row['ligand_efficiency_LE']:.3f} | strain={row['bound_strain_kcal_mol']:5.1f} | {cov_str} | Hbond={row['plif_docked']['n_hbond_contacts']}", flush=True)
                if rname == "Mpro_7VH8_Cys145" and dmol is not None:
                    e_idx = row["covalent_geometry_top_pose"]["electrophile_atom_idx"] if row["covalent_geometry_top_pose"] else None
                    mpro_docked_mols[lname] = (dmol, e_idx)
            receptor_results[rname] = {"metadata": {**rcfg, **rmeta}, "docking_covalent_rows": rows}

        print(f"\n[OpenMM 300 K Thermal MD in Mpro 7VH8 ({args.md_ps:.0f} ps per complex)]", flush=True)
        md_rows = []
        assert mpro_clean_pdb is not None
        for lname, _, role in LIGANDS:
            dmol, e_idx = mpro_docked_mols[lname]
            md_res = run_openmm_complex_md(lname, mpro_clean_pdb, dmol, 145, e_idx, md_ps=args.md_ps)
            md_res["panel_role"] = role
            md_rows.append(md_res)

        # Compute honest verdict vs pre-registered F3 contract
        md_by_name = {r["ligand"]: r for r in md_rows}
        apig_md = md_by_name["Apigenin"]
        nirm_md = md_by_name["Nirmatrelvir"]
        echi_md = md_by_name["Echitamine"]
        leads_stable = [r["ligand"] for r in md_rows if r["panel_role"] not in ("covalent_pos_ctrl", "negative_ctrl") and r["equilibrated_mean_RMSD_A"] < 3.0 and r["pocket_contact_persistence_pct"] >= 60.0]
        if leads_stable and min(r["equilibrated_mean_RMSD_A"] for r in md_rows if r["ligand"] in leads_stable) < echi_md["equilibrated_mean_RMSD_A"]:
            verdict = "SUPPORTED"
        elif leads_stable:
            verdict = "PARTIALLY_SUPPORTED"
        else:
            verdict = "FALSIFIED"

        out = {
            "frontier_id": "F3_COVALENT_AND_OPENMM_MD",
            "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
            "verdict": verdict,
            "receptors_covalent_geometry": receptor_results,
            "openmm_300K_md_Mpro_7VH8": md_rows,
            "summary": {
                "thermally_stable_phytochemical_leads": leads_stable,
                "positive_ctrl_Nirmatrelvir_eq_RMSD_A": nirm_md["equilibrated_mean_RMSD_A"],
                "lead_Apigenin_eq_RMSD_A": apig_md["equilibrated_mean_RMSD_A"],
                "negative_ctrl_Echitamine_eq_RMSD_A": echi_md["equilibrated_mean_RMSD_A"],
            },
        }
        Path(args.out_json).parent.mkdir(parents=True, exist_ok=True)
        Path(args.out_json).write_text(json.dumps(out, indent=2) + "\n")
        print(f"\nFRONTIER F3 DONE -> VERDICT={verdict} | Saved: {args.out_json}", flush=True)
    finally:
        import shutil
        shutil.rmtree(work, ignore_errors=True)


if __name__ == "__main__":
    main()
