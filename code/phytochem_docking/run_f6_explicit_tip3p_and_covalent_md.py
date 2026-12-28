#!/usr/bin/env python3
"""
Frontier F6: Multi-ns Explicit-Water TIP3P PME Molecular Dynamics &
Covalent Michael-Adduct Modeling (Costunolide-KEAP1 Cys151)
===================================================================
Advances structural pharmacology from 200 ps implicit-solvent OBC2 MD (F3) to
full explicit-water TIP3P + 0.15 M NaCl + Particle-Mesh Ewald (PME) NPT dynamics
(300 K, 1.0 bar, 2.0 ns production per complex = 1,000,000 integration steps):

  Complex 1: Apigenin in SARS-CoV-2 Mpro (PDB 7VH8)       — Non-covalent viral lead
  Complex 2: Apigenin in Human IKKbeta (PDB 4KIK)         — Non-covalent host NF-kB kinase lead
  Complex 3: Echitamine in SARS-CoV-2 Mpro (PDB 7VH8)     — Non-selective negative control
  Complex 4: Covalent Michael-Adduct Costunolide-Cys151 in Human KEAP1 BTB (PDB 4CXI)
             Explicit post-Michael-addition saturated lactone covalently tethered via
             thioether S_gamma-C_beta bond (r0 = 1.819 A, k = 190,000 kJ/mol/nm^2) to
             deprotonated KEAP1 Cys151, testing groove accommodation & Cys151-loop stability!

Evaluates blind against explicit TIP3P water competition:
  - Equilibrated (1.0-2.0 ns) ligand heavy-atom RMSD (after C_alpha alignment),
  - Pocket contact persistence (% frames < 4.0 A) & mean heavy-atom contacts,
  - Direct protein-ligand H-bonds AND explicit water-bridged H-bonds (TIP3P O within 3.5 A of both),
  - For Covalent Costunolide-KEAP1: thioether S_gamma-C_beta bond stability & Cys151-loop RMSF.
"""

from __future__ import annotations

import argparse
import json
import math
import shutil
import tempfile
import time
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

try:
    from rdkit import Chem
    from rdkit.Chem import AllChem
    from vina import Vina
    from meeko import MoleculePreparation, PDBQTWriterLegacy, PDBQTMolecule, RDKitMolCreate
    import openmm
    from openmm import app, unit
    from pdbfixer import PDBFixer
    from openff.toolkit import Molecule as OFFMolecule, ForceField as OFFForceField
    from openff.interchange import Interchange
    _MD_IMPORT_ERROR: Exception | None = None
except ModuleNotFoundError as exc:  # keep pure-Python receptor/valence guards importable & testable without GPU MD stack
    Chem = AllChem = Vina = MoleculePreparation = PDBQTWriterLegacy = PDBQTMolecule = RDKitMolCreate = None
    openmm = app = unit = PDBFixer = OFFMolecule = OFFForceField = Interchange = None
    _MD_IMPORT_ERROR = exc

APIGENIN_SMI = "O=c1cc(-c2ccc(O)cc2)oc2cc(O)cc(O)c12"
ECHITAMINE_SMI = "CC=C1CN2CCC34c5ccccc5NC3(O)C2CC1C(C(=O)OC)(CO)C4"
COSTUNOLIDE_SMI = "C=C1C(=O)OC2CC(=C)CCC=C(C)CCC12"
# Methyl-thioether-capped post-Michael-addition Costunolide adduct (Me-S-CH2-CH-lactone):
# electrophilic C_beta is strictly a -CH2- methylene (2 hydrogens, never -CH3) so covalent
# grafting onto deprotonated KEAP1 Cys151 thiolate (CYM, HG removed) preserves tetravalent C_beta
# and divalent S_gamma without pentavalent-carbon artifacts!
COSTUNOLIDE_MICHAEL_THIOL_CAP_SMI = "CSCC1C(=O)OC2CC(=C)CCC=C(C)CCC12"


def _require_md_stack() -> None:
    if _MD_IMPORT_ERROR is not None:
        raise RuntimeError(f"MD/docking stack unavailable in this environment: {_MD_IMPORT_ERROR}")


def find_exact_target_cys_sg(residues, positions_angstrom, target_resnum: int, pdb_name: str, chain_id: str) -> np.ndarray:
    """Return SG coordinates for the EXACT target CYS residue number; NEVER silently fall back to another CYS."""
    nearest_rnum = None
    nearest_dist = 10**9
    for res in residues:
        if res.name not in ("CYS", "CYM"):
            continue
        rid_str = str(res.id).strip()
        if not rid_str.lstrip("-").isdigit():
            continue
        rnum = int(rid_str)
        sg_atom = next((a for a in res.atoms() if a.name == "SG"), None)
        if sg_atom is None:
            continue
        if rnum == target_resnum:
            pos = positions_angstrom[sg_atom.index]
            if hasattr(pos, "x"):
                return np.array([pos.x, pos.y, pos.z], dtype=np.float64)
            return np.asarray(pos, dtype=np.float64)
        if abs(rnum - target_resnum) < nearest_dist:
            nearest_dist = abs(rnum - target_resnum)
            nearest_rnum = rnum
    nearest_msg = f"nearest resolved CYS is CYS{nearest_rnum} ({nearest_dist} residues away)" if nearest_rnum is not None else "no resolved CYS SG found"
    raise ValueError(
        f"Exact target CYS{target_resnum} SG is missing from {pdb_name} chain {chain_id} "
        f"({nearest_msg}); refusing silent residue fallback — rebuild the missing loop or use an intact structure."
    )


def validate_covalent_thioether_adduct(c_beta_h_count: int, c_beta_heavy_neighbors: int, cys_hg_present: bool) -> None:
    """Enforce physically valid thioether valence before adding the S_gamma-C_beta covalent bond.

    Before bonding C_beta to deprotonated Cys SG (CYM):
      - C_beta MUST be a -CH2- methylene (2 hydrogens, 1 ligand carbon neighbor -> valence 4 once bonded to SG;
        rejects pentavalent -CH3 carbon bugs!).
      - Target Cys MUST be deprotonated thiolate CYM (zero HG thiol hydrogen on SG).
    """
    if cys_hg_present:
        raise ValueError(
            "Target catalytic Cys still carries a thiol HG proton (CYS instead of deprotonated CYM thiolate); "
            "deprotonate Cys SG before forming a covalent thioether bond."
        )
    if c_beta_h_count != 2 or c_beta_heavy_neighbors != 1:
        raise ValueError(
            f"Invalid Michael-adduct C_beta valence before SG bonding: expected -CH2- methylene "
            f"(2 H atoms, 1 heavy neighbor), got {c_beta_h_count} H atoms and {c_beta_heavy_neighbors} heavy neighbors "
            f"(would produce a pentavalent/unphysical carbon)."
        )


def to_xyz_array(qty, u) -> np.ndarray:
    raw = qty.value_in_unit(u)
    if isinstance(raw, np.ndarray):
        return raw.astype(np.float64)
    return np.asarray([[p.x, p.y, p.z] if hasattr(p, "x") else list(p) for p in raw], dtype=np.float64)


def fetch_pdb(pdb_id: str, cache_dir: Path) -> Path:
    p = cache_dir / f"{pdb_id}.pdb"
    if not p.exists():
        urllib.request.urlretrieve(f"https://files.rcsb.org/download/{pdb_id}.pdb", p)
    return p


def prepare_receptor_pH74(
    pdb_path: Path,
    chain_id: str,
    target_resnum: int,
    out_dir: Path,
    max_resnum: int | None = None,
    deprotonate_target_cys: bool = False,
) -> tuple[Path, Path, np.ndarray]:
    _require_md_stack()
    src_pdb = pdb_path
    if max_resnum is not None:
        trimmed = out_dir / f"{pdb_path.stem}_{chain_id}_dom.pdb"
        kept = []
        with open(pdb_path) as f:
            for ln in f:
                if ln.startswith("ATOM  "):
                    if ln[21:22] != chain_id:
                        continue
                    rstr = ln[22:26].strip()
                    if rstr.lstrip("-").isdigit() and int(rstr) <= max_resnum:
                        kept.append(ln)
                elif ln.startswith(("TER", "END")):
                    kept.append(ln)
        trimmed.write_text("".join(kept))
        src_pdb = trimmed

    fixer = PDBFixer(filename=str(src_pdb))
    chains_rm = [i for i, c in enumerate(fixer.topology.chains()) if c.id != chain_id]
    if chains_rm and len(chains_rm) < len(list(fixer.topology.chains())):
        fixer.removeChains(chains_rm)
    fixer.removeHeterogens(keepWater=False)
    fixer.findMissingResidues()
    fixer.missingResidues = {}
    fixer.findNonstandardResidues()
    fixer.replaceNonstandardResidues()
    fixer.findMissingAtoms()
    fixer.addMissingAtoms()
    fixer.addMissingHydrogens(7.4)

    # Strictly require the exact catalytic CYS residue to be resolved (never silently fall back, e.g. 4KIK CYS179 -> CYS215!)
    pos_A = [p.value_in_unit(unit.angstrom) for p in fixer.positions]
    sg_coord = find_exact_target_cys_sg(fixer.topology.residues(), pos_A, target_resnum, pdb_path.name, chain_id)

    # For covalent Michael-adduct receptors, deprotonate the target catalytic CYS to CYM thiolate (remove HG)
    if deprotonate_target_cys:
        mod_cym = app.Modeller(fixer.topology, fixer.positions)
        hg_to_delete = []
        for res in mod_cym.topology.residues():
            rid_str = str(res.id).strip()
            if res.name == "CYS" and rid_str.lstrip("-").isdigit() and int(rid_str) == target_resnum:
                res.name = "CYM"
                for atom in res.atoms():
                    if atom.name == "HG":
                        hg_to_delete.append(atom)
        if hg_to_delete:
            mod_cym.delete(hg_to_delete)
        fixer.topology = mod_cym.topology
        fixer.positions = mod_cym.positions

    clean_pdb = out_dir / f"{pdb_path.stem}_{chain_id}_pH74.pdb"
    with open(clean_pdb, "w") as f:
        app.PDBFile.writeFile(fixer.topology, fixer.positions, f, keepIds=True)

    pdbqt_path = out_dir / f"{pdb_path.stem}_{chain_id}.pdbqt"
    ad_map = {"C": "C", "N": "NA", "O": "OA", "S": "SA", "H": "HD", "P": "P", "F": "F"}
    lines = []
    with open(clean_pdb) as f:
        for ln in f:
            if ln.startswith(("ATOM  ", "HETATM")):
                elem = ln[76:78].strip() or ln[12:16].strip()[0]
                if elem == "H":
                    aname = ln[12:16].strip()
                    if aname.startswith("H") and len(aname) > 1 and aname[1] in ("A", "B", "G", "D", "E", "Z"):
                        continue
                lines.append(f"{ln[:54]}  1.00  0.00    +0.000 {ad_map.get(elem, 'C'):<2s}\n")
    pdbqt_path.write_text("".join(lines))
    return clean_pdb, pdbqt_path, sg_coord


def dock_ligand_pose(smiles: str, rec_pdbqt: Path, center: np.ndarray, box_size: list[float], n_cpu: int = 8) -> tuple[Chem.Mol, float]:
    _require_md_stack()
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    params = AllChem.ETKDGv3()
    params.randomSeed = 42
    AllChem.EmbedMolecule(mol, params)
    AllChem.MMFFOptimizeMolecule(mol, mmffVariant="MMFF94s", maxIters=300)

    prep = MoleculePreparation()
    pdbqt_str, is_ok, err = PDBQTWriterLegacy.write_string(prep.prepare(mol)[0])
    if not is_ok:
        raise RuntimeError(f"Meeko error: {err}")
    v = Vina(sf_name="vina", cpu=n_cpu, seed=42, verbosity=0)
    v.set_receptor(str(rec_pdbqt))
    v.set_ligand_from_string(pdbqt_str)
    v.compute_vina_maps(center=center.tolist(), box_size=box_size)
    v.dock(exhaustiveness=8, n_poses=5)
    dg = float(v.energies(n_poses=1)[0][0])
    pmol = PDBQTMolecule(v.poses(n_poses=1), skip_typing=True)
    docked = Chem.AddHs(RDKitMolCreate.from_pdbqt_mol(pmol)[0], addCoords=True)
    return docked, dg


def position_covalent_costunolide(rec_pdbqt: Path, sg_coord: np.ndarray, n_cpu: int = 8) -> tuple[Chem.Mol, int, list[int], float]:
    """
    Dock pre-reactive Costunolide near KEAP1 Cys151, build the methyl-thioether-capped
    post-Michael-addition adduct (COSTUNOLIDE_MICHAEL_THIOL_CAP_SMI: Me-S-CH2-CH-lactone)
    so C_beta is strictly a -CH2- methylene (2 H atoms) during OpenFF parameterization,
    and return (capped_mol, c_beta_idx, cap_atom_indices_to_strip, vina_dG).
    """
    _require_md_stack()
    pre_mol, dg = dock_ligand_pose(COSTUNOLIDE_SMI, rec_pdbqt, sg_coord, [20.0, 20.0, 20.0], n_cpu=n_cpu)
    pat_pre = Chem.MolFromSmarts("[CX3;H2:1]=[CX3:2]-[CX3](=[OX1])")
    m_pre = pre_mol.GetSubstructMatch(pat_pre)
    p_pre = np.array(list(pre_mol.GetConformer().GetAtomPosition(m_pre[0])))

    # Build closed-shell Me-S-CH2-CH-lactone capped Michael adduct so C_beta has exactly 2 hydrogens (-CH2-)
    sat = Chem.AddHs(Chem.MolFromSmiles(COSTUNOLIDE_MICHAEL_THIOL_CAP_SMI))
    params = AllChem.ETKDGv3()
    params.randomSeed = 42
    AllChem.EmbedMolecule(sat, params)
    AllChem.MMFFOptimizeMolecule(sat, mmffVariant="MMFF94s", maxIters=300)

    pat_sat = Chem.MolFromSmarts("[CH3:1]-[SX2:2]-[CH2:3]-[CH1:4]-[CX3](=[OX1])-[OX2]")
    m_sat = sat.GetSubstructMatch(pat_sat)
    if not m_sat:
        raise ValueError("Failed to match Me-S-CH2-CH-lactone Michael-adduct motif in COSTUNOLIDE_MICHAEL_THIOL_CAP_SMI")
    c_cap_idx, s_cap_idx, c_beta_idx = int(m_sat[0]), int(m_sat[1]), int(m_sat[2])
    cap_indices = sorted(
        {c_cap_idx, s_cap_idx}
        | {nb.GetIdx() for nb in sat.GetAtomWithIdx(c_cap_idx).GetNeighbors() if nb.GetAtomicNum() == 1}
    )

    # Align so C_beta sits 2.05 A from deprotonated Cys151 SG along (p_pre - sg_coord)
    conf_sat = sat.GetConformer()
    pts = np.array([list(conf_sat.GetAtomPosition(i)) for i in range(sat.GetNumAtoms())], dtype=np.float64)
    direction = p_pre - sg_coord
    d_norm = np.linalg.norm(direction)
    u_dir = direction / max(d_norm, 1e-6)
    target_cb = sg_coord + 2.05 * u_dir
    shift = target_cb - pts[c_beta_idx]
    for i in range(sat.GetNumAtoms()):
        p = pts[i] + shift
        conf_sat.SetAtomPosition(i, (float(p[0]), float(p[1]), float(p[2])))
    return sat, c_beta_idx, cap_indices, dg


def kabsch_aligned_rmsd(ref_ca: np.ndarray, cur_ca: np.ndarray, ref_lig: np.ndarray, cur_lig: np.ndarray) -> float:
    """Superpose protein C_alpha atoms via Kabsch SVD and compute exact ligand heavy-atom RMSD (A)."""
    rc = ref_ca.mean(axis=0)
    cc = cur_ca.mean(axis=0)
    H = (cur_ca - cc).T @ (ref_ca - rc)
    U, _, Vt = np.linalg.svd(H)
    d = np.linalg.det(Vt.T @ U.T)
    R = Vt.T @ np.diag([1.0, 1.0, 1.0 if d > 0 else -1.0]) @ U.T
    aligned_lig = (cur_lig - cc) @ R.T + rc
    return float(np.sqrt(np.mean(np.sum((aligned_lig - ref_lig) ** 2, axis=1))))


def run_explicit_tip3p_md(
    label: str,
    clean_pdb: Path,
    lig_mol: Chem.Mol,
    cys_resnum: int,
    md_ns: float = 2.0,
    covalent_c_beta_idx: int | None = None,
    covalent_cap_indices: list[int] | None = None,
    pad_nm: float = 0.85,
) -> dict:
    """
    Full Explicit-Water TIP3P-FB + 0.15 M NaCl + PME (1.0 nm cutoff) NPT Molecular Dynamics
    (300 K LangevinMiddleIntegrator + 1.0 bar MonteCarloBarostat, 2 fs timestep).
    """
    _require_md_stack()
    t0 = time.time()
    off_mol = OFFMolecule.from_rdkit(lig_mol, allow_undefined_stereo=True)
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

    # Solvate Protein in explicit TIP3P water + 0.15 M NaCl FIRST, then splice ligand into pocket & remove overlapping waters!
    pdb = app.PDBFile(str(clean_pdb))
    ff_prot = app.ForceField("amber14-all.xml", "amber14/tip3pfb.xml")
    modeller = app.Modeller(pdb.topology, pdb.positions)
    modeller.addSolvent(
        ff_prot,
        model="tip3p",
        padding=pad_nm * unit.nanometer,
        ionicStrength=0.15 * unit.molar,
        neutralize=True,
    )

    # Delete any TIP3P water molecules whose O atom clashes within 2.8 A of ANY ligand atom (incl. H)!
    lig_xyz_nm = to_xyz_array(lig_pos, unit.nanometer)
    lig_heavy_local = [a.GetIdx() for a in lig_mol.GetAtoms() if a.GetAtomicNum() > 1]
    mod_pos_nm = to_xyz_array(modeller.positions, unit.nanometer)

    waters_to_delete = []
    for res in modeller.topology.residues():
        if res.name == "HOH":
            for atom in res.atoms():
                if atom.element and atom.element.symbol == "O":
                    dmin = float(np.min(np.linalg.norm(lig_xyz_nm - mod_pos_nm[atom.index][None, :], axis=1)))
                    if dmin < 0.28:
                        waters_to_delete.append(res)
                    break
    if waters_to_delete:
        modeller.delete(waters_to_delete)

    # Create PME explicit-solvent OpenMM System for Protein + TIP3P Water + Na/Cl Ions
    solv_top = modeller.topology
    solv_pos = modeller.positions
    solv_sys = ff_prot.createSystem(
        solv_top,
        nonbondedMethod=app.PME,
        nonbondedCutoff=1.0 * unit.nanometer,
        constraints=app.HBonds,
    )
    n_solv_atoms = solv_sys.getNumParticles()
    n_lig_atoms = lig_sys.getNumParticles()

    # Merge ligand particles (excluding stripped Me-S capping atoms in covalent mode), PME params, and bonded forces
    cap_set = set(covalent_cap_indices or [])
    if covalent_c_beta_idx is not None and not cap_set:
        raise ValueError("Covalent Michael-adduct mode requires covalent_cap_indices from the Me-S-CH2 capped template.")
    kept_lig_indices = [i for i in range(n_lig_atoms) if i not in cap_set]
    old_to_global = {old_i: n_solv_atoms + new_i for new_i, old_i in enumerate(kept_lig_indices)}

    # Build stripped OpenMM topology/positions matching kept_lig_indices
    if cap_set:
        lig_mod = app.Modeller(lig_top, lig_pos)
        lig_atoms_list = list(lig_mod.topology.atoms())
        lig_mod.delete([lig_atoms_list[i] for i in sorted(cap_set)])
        lig_top_kept, lig_pos_kept = lig_mod.topology, lig_mod.positions
    else:
        lig_top_kept, lig_pos_kept = lig_top, lig_pos

    modeller.add(lig_top_kept, lig_pos_kept)
    merged_top = modeller.topology
    merged_pos = modeller.positions

    for old_i in kept_lig_indices:
        solv_sys.addParticle(lig_sys.getParticleMass(old_i))

    prot_nb = next(f for f in solv_sys.getForces() if isinstance(f, openmm.NonbondedForce))
    lig_nb = next(f for f in lig_sys.getForces() if isinstance(f, openmm.NonbondedForce))
    cap_charge_e = sum(lig_nb.getParticleParameters(i)[0].value_in_unit(unit.elementary_charge) for i in cap_set)
    for old_i in kept_lig_indices:
        q, sig, eps = lig_nb.getParticleParameters(old_i)
        if cap_set and old_i == covalent_c_beta_idx:
            # Absorb residual Me-S cap neutrality offset onto C_beta so the grafted adduct remains charge-balanced
            q = (q.value_in_unit(unit.elementary_charge) + cap_charge_e) * unit.elementary_charge
        prot_nb.addParticle(q, sig, eps)
    for k in range(lig_nb.getNumExceptions()):
        p1, p2, qprod, sig, eps = lig_nb.getExceptionParameters(k)
        if p1 in old_to_global and p2 in old_to_global:
            prot_nb.addException(old_to_global[p1], old_to_global[p2], qprod, sig, eps, replace=True)

    for f in lig_sys.getForces():
        if isinstance(f, openmm.HarmonicBondForce):
            nf = openmm.HarmonicBondForce()
            for k in range(f.getNumBonds()):
                p1, p2, l0, kv = f.getBondParameters(k)
                if p1 in old_to_global and p2 in old_to_global:
                    nf.addBond(old_to_global[p1], old_to_global[p2], l0, kv)
            solv_sys.addForce(nf)
        elif isinstance(f, openmm.HarmonicAngleForce):
            nf = openmm.HarmonicAngleForce()
            for k in range(f.getNumAngles()):
                p1, p2, p3, a0, kv = f.getAngleParameters(k)
                if p1 in old_to_global and p2 in old_to_global and p3 in old_to_global:
                    nf.addAngle(old_to_global[p1], old_to_global[p2], old_to_global[p3], a0, kv)
            solv_sys.addForce(nf)
        elif isinstance(f, openmm.PeriodicTorsionForce):
            nf = openmm.PeriodicTorsionForce()
            for k in range(f.getNumTorsions()):
                p1, p2, p3, p4, per, ph, kv = f.getTorsionParameters(k)
                if p1 in old_to_global and p2 in old_to_global and p3 in old_to_global and p4 in old_to_global:
                    nf.addTorsion(old_to_global[p1], old_to_global[p2], old_to_global[p3], old_to_global[p4], per, ph, kv)
            solv_sys.addForce(nf)
    for k in range(lig_sys.getNumConstraints()):
        p1, p2, dist = lig_sys.getConstraintParameters(k)
        if p1 in old_to_global and p2 in old_to_global:
            solv_sys.addConstraint(old_to_global[p1], old_to_global[p2], dist)

    # Identify protein indices: C_alpha, Cys SG, pocket heavy atoms, polar protein atoms, water oxygens, Cys loop C_alpha
    pos_nm = to_xyz_array(merged_pos, unit.nanometer)
    lig_heavy_global = [old_to_global[idx] for idx in lig_heavy_local if idx in old_to_global]
    lig_polar_global = [old_to_global[a.GetIdx()] for a in lig_mol.GetAtoms() if a.GetIdx() in old_to_global and a.GetSymbol().upper() in ("N", "O")]
    lig_center_nm = pos_nm[lig_heavy_global].mean(axis=0)

    ca_indices, cys_loop_ca, pocket_heavy, pocket_polar, water_o_indices = [], [], [], [], []
    cys_sg_idx = None
    cys_cb_idx = None
    cys_hg_present = False
    for atom in solv_top.atoms():
        res = atom.residue
        if res.name == "HOH":
            if atom.element and atom.element.symbol == "O":
                water_o_indices.append(atom.index)
            continue
        if res.name in ("NA", "CL"):
            continue
        if atom.name == "CA":
            ca_indices.append(atom.index)
            rid_str = str(res.id).strip()
            if rid_str.lstrip("-").isdigit() and abs(int(rid_str) - cys_resnum) <= 5:
                cys_loop_ca.append(atom.index)
        if res.name in ("CYS", "CYM") and str(res.id).strip() == str(cys_resnum):
            if atom.name == "SG":
                cys_sg_idx = atom.index
            elif atom.name == "CB":
                cys_cb_idx = atom.index
            elif atom.name == "HG":
                cys_hg_present = True
        if atom.element and atom.element.atomic_number > 1:
            if np.linalg.norm(pos_nm[atom.index] - lig_center_nm) < 0.85:
                pocket_heavy.append(atom.index)
                if atom.element.symbol in ("N", "O"):
                    pocket_polar.append(atom.index)

    # If covalent Michael-adduct mode: validate -CH2- valence + CYM deprotonation, then add full thioether bond/angles/torsion!
    covalent_cb_global = None
    if covalent_c_beta_idx is not None:
        if cys_sg_idx is None:
            raise ValueError(f"Covalent target CYS/CYM{cys_resnum} SG atom not found in solvated topology for {label}")
        kept_neighbors = [nb for nb in lig_mol.GetAtomWithIdx(covalent_c_beta_idx).GetNeighbors() if nb.GetIdx() in old_to_global]
        c_beta_h_count = sum(1 for nb in kept_neighbors if nb.GetAtomicNum() == 1)
        c_beta_heavy_neighbors = [nb for nb in kept_neighbors if nb.GetAtomicNum() > 1]
        validate_covalent_thioether_adduct(c_beta_h_count, len(c_beta_heavy_neighbors), cys_hg_present)

        covalent_cb_global = old_to_global[covalent_c_beta_idx]
        c_alpha_global = old_to_global[c_beta_heavy_neighbors[0].GetIdx()]
        cov_bond = openmm.HarmonicBondForce()
        cov_bond.addBond(cys_sg_idx, covalent_cb_global, 0.1819 * unit.nanometer, 190000.0 * unit.kilojoule_per_mole / unit.nanometer**2)
        solv_sys.addForce(cov_bond)
        cov_ang = openmm.HarmonicAngleForce()
        if cys_cb_idx is not None:
            cov_ang.addAngle(cys_cb_idx, cys_sg_idx, covalent_cb_global, math.radians(100.5) * unit.radian, 420.0 * unit.kilojoule_per_mole / unit.radian**2)
        # Ligand-side thioether angles: SG-C_beta-C_alpha and SG-C_beta-H (tetrahedral sp3 methylene)
        cov_ang.addAngle(cys_sg_idx, covalent_cb_global, c_alpha_global, math.radians(114.7) * unit.radian, 420.0 * unit.kilojoule_per_mole / unit.radian**2)
        for nb in kept_neighbors:
            if nb.GetAtomicNum() == 1:
                cov_ang.addAngle(cys_sg_idx, covalent_cb_global, old_to_global[nb.GetIdx()], math.radians(109.5) * unit.radian, 350.0 * unit.kilojoule_per_mole / unit.radian**2)
        solv_sys.addForce(cov_ang)
        if cys_cb_idx is not None:
            cov_tor = openmm.PeriodicTorsionForce()
            cov_tor.addTorsion(cys_cb_idx, cys_sg_idx, covalent_cb_global, c_alpha_global, 3, 0.0 * unit.radian, 1.40 * unit.kilojoule_per_mole)
            solv_sys.addForce(cov_tor)
        # Exclude 1-2 & 1-3 steric nonbonded clashes across the new thioether bond
        prot_nb.addException(cys_sg_idx, covalent_cb_global, 0.0, 0.1, 0.0, replace=True)
        for nb_a in kept_neighbors:
            prot_nb.addException(cys_sg_idx, old_to_global[nb_a.GetIdx()], 0.0, 0.1, 0.0, replace=True)
        if cys_cb_idx is not None:
            prot_nb.addException(cys_cb_idx, covalent_cb_global, 0.0, 0.1, 0.0, replace=True)

    # Gentle NPT Barostat (disabled during NVT warm-up, enabled for NPT equilibration & production!)
    barostat = openmm.MonteCarloBarostat(1.0 * unit.bar, 300.0 * unit.kelvin, 0)
    solv_sys.addForce(barostat)
    restraint = openmm.CustomExternalForce("0.5 * k * periodicdistance(x, y, z, x0, y0, z0)^2")
    restraint.addGlobalParameter("k", 209.2 * unit.kilojoule_per_mole / unit.nanometer**2)
    restraint.addPerParticleParameter("x0")
    restraint.addPerParticleParameter("y0")
    restraint.addPerParticleParameter("z0")
    for idx in ca_indices:
        if np.linalg.norm(pos_nm[idx] - lig_center_nm) > 1.0:
            x0, y0, z0 = pos_nm[idx]
            restraint.addParticle(idx, [x0, y0, z0])
    solv_sys.addForce(restraint)

    # Try CUDA first (fastest on RTX 5070 Ti), then OpenCL, then CPU
    avail = [openmm.Platform.getPlatform(i).getName() for i in range(openmm.Platform.getNumPlatforms())]
    plat_candidates = [p for p in ("CUDA", "OpenCL", "CPU") if p in avail]
    sim = None
    plat_used = None
    for pname in plat_candidates:
        try:
            plat = openmm.Platform.getPlatformByName(pname)
            integrator = openmm.LangevinMiddleIntegrator(50.0 * unit.kelvin, 5.0 / unit.picosecond, 0.001 * unit.picosecond)
            integrator.setRandomNumberSeed(42)
            sim = app.Simulation(merged_top, solv_sys, integrator, plat)
            sim.context.setPositions(merged_pos)
            sim.minimizeEnergy(maxIterations=1500)
            plat_used = pname
            break
        except Exception as e:
            print(f"    [WARN] Platform {pname} failed ({str(e)[:100]}), trying next...", flush=True)
    if sim is None:
        raise RuntimeError(f"All OpenMM platforms failed for {label}")

    # Staged NVT heating (50 K -> 150 K -> 300 K at 1 fs, high friction) -> 20 ps NPT (2 fs, 1 bar)
    sim.context.setVelocitiesToTemperature(50.0 * unit.kelvin, 42)
    for temp_k in (50.0, 150.0, 300.0):
        sim.integrator.setTemperature(temp_k * unit.kelvin)
        sim.step(2000)  # 2 ps per heating stage at 1 fs
    barostat.setFrequency(25)
    sim.integrator.setFriction(1.0 / unit.picosecond)
    sim.integrator.setStepSize(0.002 * unit.picosecond)
    sim.context.reinitialize(preserveState=True)
    sim.step(10000)  # 20 ps NPT equilibration at 300 K, 1.0 bar

    ref_A = to_xyz_array(sim.context.getState(getPositions=True, enforcePeriodicBox=True).getPositions(), unit.angstrom)
    ref_ca_A = ref_A[ca_indices]
    ref_lig_A = ref_A[lig_heavy_global]

    # Sample every 20 ps across md_ns (100 frames for 2.0 ns)
    steps_per_frame = 10000  # 20 ps
    n_frames = max(10, int(round(md_ns * 1000.0 / 20.0)))
    rmsds, contact_flags, contact_counts, direct_hb, water_bridges, cys_dists = [], [], [], [], [], []
    loop_ca_traj = []

    w_arr = np.array(water_o_indices, dtype=np.int32)
    p_pol_arr = np.array(pocket_polar, dtype=np.int32)
    p_hvy_arr = np.array(pocket_heavy, dtype=np.int32)
    l_pol_arr = np.array(lig_polar_global, dtype=np.int32)

    for fr in range(n_frames):
        sim.step(steps_per_frame)
        cur_A = to_xyz_array(sim.context.getState(getPositions=True, enforcePeriodicBox=True).getPositions(), unit.angstrom)
        rmsd = kabsch_aligned_rmsd(ref_ca_A, cur_A[ca_indices], ref_lig_A, cur_A[lig_heavy_global])
        rmsds.append(rmsd)

        cur_lig = cur_A[lig_heavy_global]
        if len(p_hvy_arr):
            dmat = np.linalg.norm(cur_lig[:, None, :] - cur_A[p_hvy_arr][None, :, :], axis=2)
            contact_flags.append(1.0 if float(dmat.min()) < 4.0 else 0.0)
            contact_counts.append(int(np.sum(dmat < 4.0)))
        # Direct H-bonds (polar N/O <= 3.5 A)
        if len(p_pol_arr) and len(l_pol_arr):
            dhb = np.linalg.norm(cur_A[l_pol_arr][:, None, :] - cur_A[p_pol_arr][None, :, :], axis=2)
            direct_hb.append(int(np.sum(dhb <= 3.5)))
            # Explicit TIP3P water-bridged H-bonds: water O within 3.5 A of BOTH a ligand polar atom AND a pocket polar atom!
            lig_box_c = cur_A[l_pol_arr].mean(axis=0)
            w_xyz = cur_A[w_arr]
            near_w = w_xyz[np.linalg.norm(w_xyz - lig_box_c[None, :], axis=1) < 9.0]
            if len(near_w):
                dw_l = np.min(np.linalg.norm(near_w[:, None, :] - cur_A[l_pol_arr][None, :, :], axis=2), axis=1)
                dw_p = np.min(np.linalg.norm(near_w[:, None, :] - cur_A[p_pol_arr][None, :, :], axis=2), axis=1)
                water_bridges.append(int(np.sum((dw_l <= 3.5) & (dw_p <= 3.5))))
            else:
                water_bridges.append(0)
        if cys_sg_idx is not None:
            if covalent_cb_global is not None:
                cys_dists.append(float(np.linalg.norm(cur_A[cys_sg_idx] - cur_A[covalent_cb_global])))
            else:
                cys_dists.append(float(np.min(np.linalg.norm(cur_lig - cur_A[cys_sg_idx][None, :], axis=1))))
        if cys_loop_ca:
            loop_ca_traj.append(cur_A[cys_loop_ca] - cur_A[ca_indices].mean(axis=0))

    half = n_frames // 2
    eq_rmsd = float(np.mean(rmsds[half:]))
    eq_sd = float(np.std(rmsds[half:], ddof=1)) if len(rmsds[half:]) > 1 else 0.0
    contact_pct = float(np.mean(contact_flags[half:]) * 100.0) if contact_flags else 0.0
    mean_direct_hb = float(np.mean(direct_hb[half:])) if direct_hb else 0.0
    mean_water_br = float(np.mean(water_bridges[half:])) if water_bridges else 0.0
    loop_rmsf = 0.0
    if loop_ca_traj:
        arr_l = np.stack(loop_ca_traj[half:], axis=0)
        mean_l = arr_l.mean(axis=0, keepdims=True)
        loop_rmsf = float(np.mean(np.sqrt(np.mean(np.sum((arr_l - mean_l) ** 2, axis=2), axis=0))))

    stability = (
        "EXPLICIT_SOLVENT_STABLE" if (eq_rmsd < 3.5 and contact_pct >= 80.0)
        else ("EXPLICIT_SOLVENT_METASTABLE" if eq_rmsd < 4.5 else "EXPLICIT_SOLVENT_DISSOCIATED")
    )
    elapsed = round(time.time() - t0, 1)
    n_waters = sum(1 for r in merged_top.residues() if r.name == "HOH")
    print(f"  [TIP3P {plat_used} {md_ns:.1f}ns | {n_solv_atoms+n_lig_atoms} atoms ({n_waters} H2O)] {label:32s} | eq_RMSD={eq_rmsd:4.2f}+/-{eq_sd:4.2f}A (final={rmsds[-1]:4.2f}A) | contact={contact_pct:5.1f}% | dirHB={mean_direct_hb:.2f} H2O_br={mean_water_br:.2f} | Cys={np.mean(cys_dists[half:]):.2f}A | {stability} ({elapsed}s)", flush=True)

    return {
        "complex": label,
        "covalent_adduct": covalent_c_beta_idx is not None,
        "platform": plat_used,
        "solvent_model": "Explicit TIP3P water + 0.15 M NaCl (PME 1.0 nm, NPT 300 K / 1.0 bar)",
        "forcefield": f"AMBER14 + OpenFF-Sage-2.2.0 ({charge_method}) + TIP3P-FB",
        "total_atoms": int(n_solv_atoms + n_lig_atoms),
        "n_explicit_water_molecules": int(n_waters),
        "duration_ns": md_ns,
        "n_frames_sampled": n_frames,
        "equilibrated_mean_RMSD_A": round(eq_rmsd, 3),
        "equilibrated_sd_RMSD_A": round(eq_sd, 3),
        "final_RMSD_A": round(float(rmsds[-1]), 3),
        "max_RMSD_A": round(float(np.max(rmsds)), 3),
        "pocket_contact_persistence_pct": round(contact_pct, 1),
        "mean_heavy_contacts_4A": round(float(np.mean(contact_counts[half:])), 1) if contact_counts else 0.0,
        "mean_direct_hbonds_eq": round(mean_direct_hb, 2),
        "mean_water_bridged_hbonds_eq": round(mean_water_br, 2),
        "cys_target_eq_mean_dist_A": round(float(np.mean(cys_dists[half:])), 3) if cys_dists else None,
        "cys_loop_ca_RMSF_A": round(loop_rmsf, 3),
        "stability_class": stability,
        "rmsd_trace_25pt_A": [round(x, 2) for x in rmsds[::max(1, n_frames // 25)]],
        "wall_seconds": elapsed,
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-json", required=True)
    ap.add_argument("--md-ns", type=float, default=2.0)
    ap.add_argument("--cpu", type=int, default=8)
    args = ap.parse_args()

    work = Path(tempfile.mkdtemp(prefix="sky-f6-tip3p-"))
    print(f"=== FRONTIER F6: {args.md_ns:.1f} ns EXPLICIT-WATER TIP3P PME MD + COVALENT COSTUNOLIDE-KEAP1 ===", flush=True)
    try:
        mpro_pdb, mpro_qt, mpro_sg = prepare_receptor_pH74(fetch_pdb("7VH8", work), "A", 145, work)
        # Trim IKKbeta 4KIK to catalytic Kinase Domain (res 1-315); raises ValueError if catalytic Cys179 loop is unresolved!
        ikkb_pdb, ikkb_qt, ikkb_sg = prepare_receptor_pH74(fetch_pdb("4KIK", work), "A", 179, work, max_resnum=315)
        keap_pdb, keap_qt, keap_sg = prepare_receptor_pH74(fetch_pdb("4CXI", work), "A", 151, work, deprotonate_target_cys=True)

        apig_mpro_mol, dg_am = dock_ligand_pose(APIGENIN_SMI, mpro_qt, mpro_sg, [22.0, 22.0, 22.0], args.cpu)
        apig_ikkb_mol, dg_ai = dock_ligand_pose(APIGENIN_SMI, ikkb_qt, ikkb_sg, [22.0, 22.0, 22.0], args.cpu)
        echi_mpro_mol, dg_em = dock_ligand_pose(ECHITAMINE_SMI, mpro_qt, mpro_sg, [22.0, 22.0, 22.0], args.cpu)
        cost_keap_mol, c_beta_idx, c_cap_idx, dg_ck = position_covalent_costunolide(keap_qt, keap_sg, args.cpu)

        ckpt_path = Path(args.out_json).with_suffix(".ckpt.json")
        done_map = json.loads(ckpt_path.read_text()) if ckpt_path.exists() else {}
        jobs = [
            ("Apigenin_Mpro_7VH8", mpro_pdb, apig_mpro_mol, 145, None, None, ("vina_seed_dG", round(dg_am, 3))),
            ("Apigenin_IKKb_4KIK", ikkb_pdb, apig_ikkb_mol, 179, None, None, ("vina_seed_dG", round(dg_ai, 3))),
            ("Echitamine_NegCtrl_Mpro_7VH8", mpro_pdb, echi_mpro_mol, 145, None, None, ("vina_seed_dG", round(dg_em, 3))),
            ("Costunolide_Covalent_KEAP1_Cys151", keap_pdb, cost_keap_mol, 151, c_beta_idx, c_cap_idx, ("vina_pre_reactive_dG", round(dg_ck, 3))),
        ]
        runs = []
        for lbl, pdb_p, lmol, cys_n, cov_idx, cap_idx, (dg_k, dg_v) in jobs:
            if lbl in done_map:
                print(f"  [RESUME CKPT] {lbl} already complete.", flush=True)
                r = done_map[lbl]
            else:
                r = run_explicit_tip3p_md(lbl, pdb_p, lmol, cys_n, md_ns=args.md_ns, covalent_c_beta_idx=cov_idx, covalent_cap_indices=cap_idx, pad_nm=0.80)
                r[dg_k] = dg_v
                done_map[lbl] = r
                ckpt_path.write_text(json.dumps(done_map, indent=2) + "\n")
            runs.append(r)

        by_name = {r["complex"]: r for r in runs}
        am = by_name["Apigenin_Mpro_7VH8"]
        ai = by_name["Apigenin_IKKb_4KIK"]
        em = by_name["Echitamine_NegCtrl_Mpro_7VH8"]
        ck = by_name["Costunolide_Covalent_KEAP1_Cys151"]

        apig_stable = (am["equilibrated_mean_RMSD_A"] < 3.5 and am["pocket_contact_persistence_pct"] >= 80.0) or (ai["equilibrated_mean_RMSD_A"] < 3.5 and ai["pocket_contact_persistence_pct"] >= 80.0)
        cov_stable = ck["equilibrated_mean_RMSD_A"] < 3.5 and ck["cys_target_eq_mean_dist_A"] < 2.0
        if apig_stable and cov_stable:
            verdict = "SUPPORTED"
        elif apig_stable or cov_stable:
            verdict = "PARTIALLY_SUPPORTED"
        else:
            verdict = "FALSIFIED"

        out = {
            "frontier_id": "F6_EXPLICIT_TIP3P_AND_COVALENT_MD",
            "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
            "verdict": verdict,
            "md_duration_ns": args.md_ns,
            "complexes": runs,
            "summary": {
                "Apigenin_Mpro_eq_RMSD_A": am["equilibrated_mean_RMSD_A"],
                "Apigenin_IKKb_eq_RMSD_A": ai["equilibrated_mean_RMSD_A"],
                "Echitamine_NegCtrl_Mpro_eq_RMSD_A": em["equilibrated_mean_RMSD_A"],
                "Costunolide_Covalent_KEAP1_eq_RMSD_A": ck["equilibrated_mean_RMSD_A"],
                "Costunolide_Covalent_SG_Cb_bond_A": ck["cys_target_eq_mean_dist_A"],
            },
        }
        Path(args.out_json).parent.mkdir(parents=True, exist_ok=True)
        Path(args.out_json).write_text(json.dumps(out, indent=2) + "\n")
        print(f"\nFRONTIER F6 DONE -> VERDICT={verdict} | Saved: {args.out_json}", flush=True)
    finally:
        shutil.rmtree(work, ignore_errors=True)


if __name__ == "__main__":
    main()
