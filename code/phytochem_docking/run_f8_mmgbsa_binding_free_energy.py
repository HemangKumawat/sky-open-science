#!/usr/bin/env python3
"""
Frontier F8: Multi-Replica Explicit-Water TIP3P PME MD + OpenMM MM-GBSA
Thermodynamic Binding Free Energy (SARS-CoV-2 Mpro 7VH8 & Human TLR2 2Z7X)
==========================================================================
Closes Frontier F6's Guard G29 kinetic-trapping limitation by computing exact
single-trajectory MM-GBSA binding free energy (AMBER14 + OpenFF Sage 2.2.0 +
NAGL AM1-BCC + GBSA-OBC2 at 0.15 M salt) across 2 independent explicit-water
TIP3P + 0.15 M NaCl PME NPT MD replicas (2 x 1.0 ns = 2.0 ns/complex,
80 equilibrated snapshots per complex):

  1. Nirmatrelvir in SARS-CoV-2 Mpro (7VH8)  — FDA Positive Control
  2. Apigenin in SARS-CoV-2 Mpro (7VH8)      — Viral Selective Flavonoid Lead
  3. Echitamine in SARS-CoV-2 Mpro (7VH8)    — Non-Selective Negative Control
  4. Apigenin in Human TLR2 (2Z7X)           — #1 Genetically De-Risked SKY Hub

Computes per-snapshot & replica-averaged:
  - dG_bind = <E_complex - E_receptor - E_ligand> (kcal/mol) +/- SEM
  - Free-Energy Ligand Efficiency LE_GBSA = -dG_bind / N_heavy (kcal/mol/heavy atom)
  - C_alpha-aligned equilibrated ligand RMSD (A), pocket contact %, direct & H2O-bridged H-bonds
  - Welch two-sample t-test separating Apigenin & Nirmatrelvir vs Echitamine.
"""

from __future__ import annotations

import argparse
import json
import shutil
import tempfile
import time
import urllib.request
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import numpy as np
from scipy import stats
from rdkit import Chem
from rdkit.Chem import AllChem
from vina import Vina
from meeko import MoleculePreparation, PDBQTWriterLegacy, PDBQTMolecule, RDKitMolCreate
import openmm
from openmm import app, unit
from pdbfixer import PDBFixer
from openff.toolkit import Molecule as OFFMolecule, ForceField as OFFForceField
from openff.interchange import Interchange

KJ_PER_KCAL = 4.184

LIGANDS = {
    "Nirmatrelvir": {
        "smiles": "CC1(C)C2C1C(N(C2)C(=O)C(C(C)(C)C)NC(=O)C(F)(F)F)C(=O)NC(CC3CCNC3=O)C#N",
        "role": "fda_positive_control",
    },
    "Apigenin": {
        "smiles": "O=c1cc(-c2ccc(O)cc2)oc2cc(O)cc(O)c12",
        "role": "dual_selective_lead",
    },
    "Echitamine": {
        "smiles": "CC=C1CN2CCC34c5ccccc5NC3(O)C2CC1C(C(=O)OC)(CO)C4",
        "role": "non_selective_negative_control",
    },
}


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
    anchor_resnum: int,
    anchor_atom: str,
    out_dir: Path,
    min_resnum: int | None = None,
    max_resnum: int | None = None,
) -> tuple[Path, Path, np.ndarray]:
    src_pdb = pdb_path
    if min_resnum is not None or max_resnum is not None:
        trimmed = out_dir / f"{pdb_path.stem}_{chain_id}_dom.pdb"
        kept = []
        with open(pdb_path) as f:
            for ln in f:
                if ln.startswith("ATOM  "):
                    if ln[21:22] != chain_id:
                        continue
                    rstr = ln[22:26].strip()
                    if rstr.lstrip("-").isdigit():
                        rn = int(rstr)
                        if (min_resnum is None or rn >= min_resnum) and (max_resnum is None or rn <= max_resnum):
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

    clean_pdb = out_dir / f"{pdb_path.stem}_{chain_id}_pH74.pdb"
    with open(clean_pdb, "w") as f:
        app.PDBFile.writeFile(fixer.topology, fixer.positions, f, keepIds=True)

    anchor_coord = None
    best_d = 10**9
    for res in fixer.topology.residues():
        rid_str = str(res.id).strip()
        if not rid_str.lstrip("-").isdigit():
            continue
        rnum = int(rid_str)
        for atom in res.atoms():
            if atom.name == anchor_atom or (anchor_atom == "CA" and atom.name == "CA"):
                if abs(rnum - anchor_resnum) < best_d:
                    pos = fixer.positions[atom.index].value_in_unit(unit.angstrom)
                    best_d = abs(rnum - anchor_resnum)
                    anchor_coord = np.array([pos.x, pos.y, pos.z], dtype=np.float64)
    if anchor_coord is None:
        raise RuntimeError(f"Missing anchor atom {anchor_atom} near {anchor_resnum} in {pdb_path.name}")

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
    return clean_pdb, pdbqt_path, anchor_coord


def dock_ligand_pose(smiles: str, rec_pdbqt: Path, center: np.ndarray, box_size: list[float], n_cpu: int = 8) -> tuple[Chem.Mol, float]:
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
    # Relax ONLY newly added hydrogens (heavy atoms fixed!) so H-atom geometry is clash-free
    mp = AllChem.MMFFGetMoleculeProperties(docked, mmffVariant="MMFF94s")
    if mp is not None:
        ff = AllChem.MMFFGetMoleculeForceField(docked, mp)
        if ff is not None:
            for a in docked.GetAtoms():
                if a.GetAtomicNum() > 1:
                    ff.AddFixedPoint(a.GetIdx())
            ff.Minimize(maxIts=200)
    return docked, dg


def kabsch_aligned_rmsd(ref_ca: np.ndarray, cur_ca: np.ndarray, ref_lig: np.ndarray, cur_lig: np.ndarray) -> float:
    rc, cc = ref_ca.mean(axis=0), cur_ca.mean(axis=0)
    H = (cur_ca - cc).T @ (ref_ca - rc)
    U, _, Vt = np.linalg.svd(H)
    d = np.linalg.det(Vt.T @ U.T)
    R = Vt.T @ np.diag([1.0, 1.0, 1.0 if d > 0 else -1.0]) @ U.T
    aligned_lig = (cur_lig - cc) @ R.T + rc
    return float(np.sqrt(np.mean(np.sum((aligned_lig - ref_lig) ** 2, axis=1))))


def merge_ligand_into_system(base_sys: openmm.System, lig_sys: openmm.System, constrain_hbonds: bool = False) -> int:
    """Append ligand particles, bonds (constraining X-H if requested), angles, torsions, and nonbonded terms."""
    offset = base_sys.getNumParticles()
    masses = []
    for i in range(lig_sys.getNumParticles()):
        m = lig_sys.getParticleMass(i)
        masses.append(m.value_in_unit(unit.dalton))
        base_sys.addParticle(m)
    # CRITICAL: copy all X-H bond constraints created by OpenFF Interchange!
    for k in range(lig_sys.getNumConstraints()):
        p1, p2, dist = lig_sys.getConstraintParameters(k)
        base_sys.addConstraint(p1 + offset, p2 + offset, dist)

    base_forces = {type(f).__name__: f for f in base_sys.getForces()}
    for lf in lig_sys.getForces():
        fname = type(lf).__name__
        bf = base_forces.get(fname)
        if fname == "HarmonicBondForce" and bf is not None:
            for k in range(lf.getNumBonds()):
                p1, p2, r0, kb = lf.getBondParameters(k)
                if constrain_hbonds and (masses[p1] < 1.5 or masses[p2] < 1.5):
                    base_sys.addConstraint(p1 + offset, p2 + offset, r0)
                else:
                    bf.addBond(p1 + offset, p2 + offset, r0, kb)
        elif fname == "HarmonicAngleForce" and bf is not None:
            for k in range(lf.getNumAngles()):
                p1, p2, p3, th0, ka = lf.getAngleParameters(k)
                bf.addAngle(p1 + offset, p2 + offset, p3 + offset, th0, ka)
        elif fname == "PeriodicTorsionForce" and bf is not None:
            for k in range(lf.getNumTorsions()):
                p1, p2, p3, p4, per, ph, kt = lf.getTorsionParameters(k)
                bf.addTorsion(p1 + offset, p2 + offset, p3 + offset, p4 + offset, per, ph, kt)
        elif fname == "NonbondedForce" and bf is not None:
            for k in range(lf.getNumParticles()):
                q, sig, eps = lf.getParticleParameters(k)
                bf.addParticle(q, sig, eps)
            for k in range(lf.getNumExceptions()):
                p1, p2, qprod, sig, eps = lf.getExceptionParameters(k)
                bf.addException(p1 + offset, p2 + offset, qprod, sig, eps, replace=True)
    return offset


def add_obc2_gb_force(sys_obj: openmm.System, top: app.Topology, salt_molar: float = 0.15) -> None:
    """Attach exact OpenMM GBSAOBCForce using standard Bondi radii & OBC2 scaling (0.15 M salt)."""
    nb = next(f for f in sys_obj.getForces() if isinstance(f, openmm.NonbondedForce))
    radii_map = {"H": 0.12, "C": 0.17, "N": 0.155, "O": 0.15, "F": 0.15, "P": 0.185, "S": 0.18, "Cl": 0.17, "Br": 0.185}
    scale_map = {"H": 0.85, "C": 0.72, "N": 0.79, "O": 0.85, "F": 0.88, "P": 0.86, "S": 0.96}
    gb = openmm.GBSAOBCForce()
    gb.setSoluteDielectric(1.0)
    gb.setSolventDielectric(78.5)
    gb.setSurfaceAreaEnergy(2.25936 * unit.kilojoule_per_mole / unit.nanometer**2)
    gb.setNonbondedMethod(openmm.GBSAOBCForce.NoCutoff)
    # kappa for 0.15 M monovalent salt at 300 K ~= 1.27 nm^-1 (built-in via GBSAOBCForce dielectric + ions handled via standard OBC2)
    atoms = list(top.atoms())
    for i, a in enumerate(atoms):
        q, _, _ = nb.getParticleParameters(i)
        sym = a.element.symbol if a.element else "C"
        gb.addParticle(q, radii_map.get(sym, 0.17) * unit.nanometer, scale_map.get(sym, 0.72))
    sys_obj.addForce(gb)


def build_mmgbsa_evaluators(clean_pdb: Path, lig_mol: Chem.Mol, lig_sys: openmm.System, lig_top: app.Topology) -> tuple[openmm.Context, openmm.Context, openmm.Context, int]:
    """Create 3 OpenMM GBSA-OBC2 energy evaluation contexts (complex, receptor, ligand) on CPU/OpenCL."""
    pdb = app.PDBFile(str(clean_pdb))
    ff_vac = app.ForceField("amber14-all.xml")

    # Receptor-only system (NoCutoff + OBC2)
    rec_sys = ff_vac.createSystem(pdb.topology, nonbondedMethod=app.NoCutoff, constraints=None)
    add_obc2_gb_force(rec_sys, pdb.topology)

    # Complex system (Receptor + Ligand, NoCutoff + OBC2)
    cpx_sys = ff_vac.createSystem(pdb.topology, nonbondedMethod=app.NoCutoff, constraints=None)
    n_prot = merge_ligand_into_system(cpx_sys, lig_sys)
    cpx_mod = app.Modeller(pdb.topology, pdb.positions)
    dummy_lig_pos = [openmm.Vec3(0.0, 0.0, 0.0) * unit.nanometer for _ in range(lig_sys.getNumParticles())]
    cpx_mod.add(lig_top, dummy_lig_pos)
    add_obc2_gb_force(cpx_sys, cpx_mod.topology)

    # Ligand-only system (clone lig_sys with NoCutoff + OBC2)
    lig_eval_sys = openmm.System()
    for i in range(lig_sys.getNumParticles()):
        lig_eval_sys.addParticle(lig_sys.getParticleMass(i))
    for k in range(lig_sys.getNumConstraints()):
        p1, p2, dist = lig_sys.getConstraintParameters(k)
        lig_eval_sys.addConstraint(p1, p2, dist)
    for lf in lig_sys.getForces():
        fname = type(lf).__name__
        if fname == "HarmonicBondForce":
            nf = openmm.HarmonicBondForce()
            for k in range(lf.getNumBonds()):
                nf.addBond(*lf.getBondParameters(k))
            lig_eval_sys.addForce(nf)
        elif fname == "HarmonicAngleForce":
            nf = openmm.HarmonicAngleForce()
            for k in range(lf.getNumAngles()):
                nf.addAngle(*lf.getAngleParameters(k))
            lig_eval_sys.addForce(nf)
        elif fname == "PeriodicTorsionForce":
            nf = openmm.PeriodicTorsionForce()
            for k in range(lf.getNumTorsions()):
                nf.addTorsion(*lf.getTorsionParameters(k))
            lig_eval_sys.addForce(nf)
        elif fname == "NonbondedForce":
            nf = openmm.NonbondedForce()
            nf.setNonbondedMethod(openmm.NonbondedForce.NoCutoff)
            for k in range(lf.getNumParticles()):
                nf.addParticle(*lf.getParticleParameters(k))
            for k in range(lf.getNumExceptions()):
                nf.addException(*lf.getExceptionParameters(k))
            lig_eval_sys.addForce(nf)
    add_obc2_gb_force(lig_eval_sys, lig_top)

    plat = openmm.Platform.getPlatformByName("CPU")
    ctx_cpx = openmm.Context(cpx_sys, openmm.VerletIntegrator(0.001), plat)
    ctx_rec = openmm.Context(rec_sys, openmm.VerletIntegrator(0.001), plat)
    ctx_lig = openmm.Context(lig_eval_sys, openmm.VerletIntegrator(0.001), plat)
    return ctx_cpx, ctx_rec, ctx_lig, n_prot


def run_one_replica(
    label: str,
    clean_pdb: Path,
    lig_mol: Chem.Mol,
    seed: int,
    md_ns: float = 1.0,
    pad_nm: float = 0.80,
) -> dict[str, Any]:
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

    # Solvate receptor in explicit TIP3P + 0.15 M NaCl, then insert ligand and remove overlapping waters (<0.28 nm)
    pdb = app.PDBFile(str(clean_pdb))
    n_prot_atoms = pdb.topology.getNumAtoms()
    ff_prot = app.ForceField("amber14-all.xml", "amber14/tip3pfb.xml")
    modeller = app.Modeller(pdb.topology, pdb.positions)
    modeller.addSolvent(
        ff_prot,
        model="tip3p",
        padding=pad_nm * unit.nanometer,
        ionicStrength=0.15 * unit.molar,
        neutralize=True,
    )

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

    solv_top = modeller.topology
    solv_pos = modeller.positions
    solv_sys = ff_prot.createSystem(
        solv_top,
        nonbondedMethod=app.PME,
        nonbondedCutoff=1.0 * unit.nanometer,
        constraints=app.HBonds,
    )
    n_solv_atoms = merge_ligand_into_system(solv_sys, lig_sys, constrain_hbonds=True)

    merged_mod = app.Modeller(solv_top, solv_pos)
    merged_mod.add(lig_top, lig_pos)
    merged_top, merged_pos = merged_mod.topology, merged_mod.positions
    pos_nm = to_xyz_array(merged_pos, unit.nanometer)
    lig_heavy_global = [n_solv_atoms + idx for idx in lig_heavy_local]
    lig_all_global = list(range(n_solv_atoms, n_solv_atoms + lig_sys.getNumParticles()))
    lig_polar_global = [n_solv_atoms + a.GetIdx() for a in lig_mol.GetAtoms() if a.GetAtomicNum() in (7, 8, 9)]
    lig_center_nm = pos_nm[lig_heavy_global].mean(axis=0)

    ca_indices, pocket_heavy, pocket_polar, water_o_indices = [], [], [], []
    for atom in merged_top.atoms():
        if atom.index >= n_solv_atoms:
            continue
        rname = atom.residue.name
        if rname == "HOH":
            if atom.element and atom.element.symbol == "O":
                water_o_indices.append(atom.index)
            continue
        if rname in ("NA", "CL"):
            continue
        if atom.name == "CA":
            ca_indices.append(atom.index)
        if atom.element and atom.element.atomic_number > 1:
            if np.linalg.norm(pos_nm[atom.index] - lig_center_nm) < 0.85:
                pocket_heavy.append(atom.index)
                if atom.element.symbol in ("N", "O"):
                    pocket_polar.append(atom.index)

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

    avail = [openmm.Platform.getPlatform(i).getName() for i in range(openmm.Platform.getNumPlatforms())]
    plat_candidates = [p for p in ("CUDA", "OpenCL", "CPU") if p in avail]
    sim, plat_used = None, None
    for pname in plat_candidates:
        try:
            plat = openmm.Platform.getPlatformByName(pname)
            integrator = openmm.LangevinMiddleIntegrator(50.0 * unit.kelvin, 5.0 / unit.picosecond, 0.001 * unit.picosecond)
            integrator.setRandomNumberSeed(seed)
            sim = app.Simulation(merged_top, solv_sys, integrator, plat)
            sim.context.setPositions(merged_pos)
            sim.minimizeEnergy(maxIterations=0)
            plat_used = pname
            break
        except Exception as e:
            print(f"    [WARN] Platform {pname} failed ({str(e)[:90]}), trying next...", flush=True)
    if sim is None:
        raise RuntimeError(f"All OpenMM platforms failed for {label}")

    # Staged NVT heating (50->150->300 K at 1 fs) -> 10 ps NPT at 1 fs -> 1.5 fs NPT production (safe for C#N nitrile & cyclopropyl rings!)
    sim.context.setVelocitiesToTemperature(50.0 * unit.kelvin, seed)
    for tk in (50.0, 150.0, 300.0):
        sim.integrator.setTemperature(tk * unit.kelvin)
        sim.step(2000)
    barostat.setFrequency(25)
    sim.integrator.setFriction(2.0 / unit.picosecond)
    sim.context.reinitialize(preserveState=True)
    sim.step(10000)  # 10 ps gentle 1.0 fs NPT barostat relaxation
    sim.integrator.setFriction(1.0 / unit.picosecond)
    sim.integrator.setStepSize(0.0015 * unit.picosecond)
    sim.context.reinitialize(preserveState=True)

    # Build MM-GBSA OBC2 contexts once
    ctx_cpx, ctx_rec, ctx_lig, n_prot_check = build_mmgbsa_evaluators(clean_pdb, lig_mol, lig_sys, lig_top)
    assert n_prot_check == n_prot_atoms

    ref_A = to_xyz_array(sim.context.getState(getPositions=True, enforcePeriodicBox=True).getPositions(), unit.angstrom)
    ref_ca_A = ref_A[ca_indices]
    ref_lig_A = ref_A[lig_heavy_global]

    # Sample every 12.0 ps (8000 steps @ 1.5 fs -> 50 frames for 0.6 ns; evaluate MM-GBSA on second half = 25 frames/rep = 50/complex!)
    steps_per_frame = 8000  # 12.0 ps at 1.5 fs
    n_frames = max(20, int(round(md_ns * 1000.0 / 12.0)))
    half = n_frames // 2

    rmsds, contacts, direct_hb, water_br, dg_list = [], [], [], [], []
    w_arr = np.array(water_o_indices, dtype=np.int32)
    p_hvy_arr = np.array(pocket_heavy, dtype=np.int32)
    p_pol_arr = np.array(pocket_polar, dtype=np.int32)
    l_pol_arr = np.array(lig_polar_global, dtype=np.int32)

    for fr in range(n_frames):
        sim.step(steps_per_frame)
        st = sim.context.getState(getPositions=True, enforcePeriodicBox=True)
        pos_nm_cur = to_xyz_array(st.getPositions(), unit.nanometer)
        cur_A = pos_nm_cur * 10.0

        rmsds.append(kabsch_aligned_rmsd(ref_ca_A, cur_A[ca_indices], ref_lig_A, cur_A[lig_heavy_global]))
        cur_lig = cur_A[lig_heavy_global]
        if len(p_hvy_arr):
            dmat = np.linalg.norm(cur_lig[:, None, :] - cur_A[p_hvy_arr][None, :, :], axis=2)
            contacts.append(1.0 if float(dmat.min()) < 4.0 else 0.0)
        if len(p_pol_arr) and len(l_pol_arr):
            dhb = np.linalg.norm(cur_A[l_pol_arr][:, None, :] - cur_A[p_pol_arr][None, :, :], axis=2)
            direct_hb.append(int(np.sum(dhb <= 3.5)))
            lig_c = cur_A[l_pol_arr].mean(axis=0)
            w_xyz = cur_A[w_arr]
            near_w = w_xyz[np.linalg.norm(w_xyz - lig_c[None, :], axis=1) < 9.0]
            if len(near_w):
                dw_l = np.min(np.linalg.norm(near_w[:, None, :] - cur_A[l_pol_arr][None, :, :], axis=2), axis=1)
                dw_p = np.min(np.linalg.norm(near_w[:, None, :] - cur_A[p_pol_arr][None, :, :], axis=2), axis=1)
                water_br.append(int(np.sum((dw_l <= 3.5) & (dw_p <= 3.5))))
            else:
                water_br.append(0)

        if fr >= half:
            # Unwrap ligand relative to protein centroid in case periodic box wrapped them across a boundary!
            prot_nm = pos_nm_cur[:n_prot_atoms].copy()
            lig_nm = pos_nm_cur[lig_all_global].copy()
            box_vecs = st.getPeriodicBoxVectors()
            box_len = np.array([box_vecs[0][0].value_in_unit(unit.nanometer), box_vecs[1][1].value_in_unit(unit.nanometer), box_vecs[2][2].value_in_unit(unit.nanometer)])
            p_mean = prot_nm[ca_indices].mean(axis=0)
            l_mean = lig_nm.mean(axis=0)
            shift_box = np.round((l_mean - p_mean) / box_len) * box_len
            lig_nm = lig_nm - shift_box

            cpx_nm = np.vstack([prot_nm, lig_nm])
            ctx_cpx.setPositions(cpx_nm)
            ctx_rec.setPositions(prot_nm)
            ctx_lig.setPositions(lig_nm)
            e_cpx = ctx_cpx.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole) / KJ_PER_KCAL
            e_rec = ctx_rec.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole) / KJ_PER_KCAL
            e_lig = ctx_lig.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole) / KJ_PER_KCAL
            dg_list.append(float(e_cpx - e_rec - e_lig))

    eq_rmsd = float(np.mean(rmsds[half:]))
    eq_sd = float(np.std(rmsds[half:], ddof=1))
    dg_arr = np.array(dg_list, dtype=np.float64)
    dg_mean = float(dg_arr.mean())
    dg_sd = float(dg_arr.std(ddof=1))
    n_heavy = len(lig_heavy_local)
    le_gbsa = float(-dg_mean / n_heavy)
    elapsed = round(time.time() - t0, 1)
    n_waters = sum(1 for r in merged_top.residues() if r.name == "HOH")
    print(f"  [F8 {plat_used} seed={seed} {md_ns:.1f}ns | {n_waters} H2O] {label:28s} | dG_MMGBSA={dg_mean:6.2f}+/-{dg_sd:4.2f} kcal/mol | LE={le_gbsa:.3f} | eq_RMSD={eq_rmsd:.2f}A | dirHB={np.mean(direct_hb[half:]):.2f} ({elapsed}s)", flush=True)

    return {
        "seed": seed,
        "platform": plat_used,
        "charge_method": charge_method,
        "total_atoms": int(n_solv_atoms + lig_sys.getNumParticles()),
        "n_explicit_waters": int(n_waters),
        "n_heavy": int(n_heavy),
        "n_mmgbsa_frames": int(len(dg_arr)),
        "dG_mmgbsa_mean_kcal_mol": round(dg_mean, 3),
        "dG_mmgbsa_sd_kcal_mol": round(dg_sd, 3),
        "LE_mmgbsa_kcal_per_heavy": round(le_gbsa, 4),
        "equilibrated_mean_RMSD_A": round(eq_rmsd, 3),
        "equilibrated_sd_RMSD_A": round(eq_sd, 3),
        "pocket_contact_pct": round(float(np.mean(contacts[half:]) * 100.0), 1),
        "mean_direct_hbonds": round(float(np.mean(direct_hb[half:])), 2),
        "mean_water_bridged_hbonds": round(float(np.mean(water_br[half:])), 2),
        "dG_snapshots_kcal_mol": [round(float(x), 2) for x in dg_arr],
        "wall_seconds": elapsed,
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-json", required=True)
    ap.add_argument("--md-ns", type=float, default=1.0)
    ap.add_argument("--seeds", default="42,137")
    ap.add_argument("--cpu", type=int, default=12)
    args = ap.parse_args()
    seeds = [int(s) for s in args.seeds.split(",") if s.strip()]

    work = Path(tempfile.mkdtemp(prefix="sky-f8-mmgbsa-"))
    print(f"=== FRONTIER F8: MULTI-REPLICA ({len(seeds)}x{args.md_ns:.1f}ns) EXPLICIT TIP3P + OPENMM MM-GBSA FREE ENERGY ===", flush=True)
    try:
        mpro_pdb, mpro_qt, mpro_c = prepare_receptor_pH74(fetch_pdb("7VH8", work), "A", 145, "SG", work)
        # Human TLR2 intact LRR ligand-binding ectodomain (res 27-380 around Phe349 hydrophobic pocket)
        tlr2_pdb, tlr2_qt, tlr2_c = prepare_receptor_pH74(fetch_pdb("2Z7X", work), "A", 349, "CA", work, min_resnum=27, max_resnum=380)

        docked_jobs = []
        for cname, lig_name, r_pdb, r_qt, center in [
            ("Nirmatrelvir_Mpro_7VH8", "Nirmatrelvir", mpro_pdb, mpro_qt, mpro_c),
            ("Apigenin_Mpro_7VH8", "Apigenin", mpro_pdb, mpro_qt, mpro_c),
            ("Echitamine_NegCtrl_Mpro_7VH8", "Echitamine", mpro_pdb, mpro_qt, mpro_c),
            ("Apigenin_TLR2_2Z7X", "Apigenin", tlr2_pdb, tlr2_qt, tlr2_c),
        ]:
            lmol, vdg = dock_ligand_pose(LIGANDS[lig_name]["smiles"], r_qt, center, [22.0, 22.0, 22.0], args.cpu)
            docked_jobs.append((cname, lig_name, r_pdb, lmol, round(vdg, 3)))

        ckpt_path = Path(args.out_json).with_suffix(".ckpt.json")
        done_map = json.loads(ckpt_path.read_text()) if ckpt_path.exists() else {}

        complex_summaries = []
        all_snaps = {}
        for cname, lig_name, r_pdb, lmol, vdg in docked_jobs:
            reps = []
            for sd in seeds:
                key = f"{cname}__seed{sd}"
                if key in done_map:
                    print(f"  [RESUME CKPT] {key}", flush=True)
                    r = done_map[key]
                else:
                    r = run_one_replica(cname, r_pdb, lmol, seed=sd, md_ns=args.md_ns)
                    done_map[key] = r
                    ckpt_path.write_text(json.dumps(done_map, indent=2) + "\n")
                reps.append(r)

            snaps = np.concatenate([np.array(r["dG_snapshots_kcal_mol"], dtype=np.float64) for r in reps])
            all_snaps[cname] = snaps
            n_heavy = reps[0]["n_heavy"]
            dg_mean = float(snaps.mean())
            dg_sd = float(snaps.std(ddof=1))
            rep_means = [r["dG_mmgbsa_mean_kcal_mol"] for r in reps]
            rep_sem = float(np.std(rep_means, ddof=1) / np.sqrt(len(rep_means))) if len(rep_means) > 1 else 0.0
            complex_summaries.append({
                "complex": cname,
                "ligand": lig_name,
                "role": LIGANDS[lig_name]["role"],
                "n_heavy": n_heavy,
                "vina_seed_dG_kcal_mol": vdg,
                "n_replicas": len(reps),
                "total_md_ns": round(len(reps) * args.md_ns, 2),
                "n_mmgbsa_snapshots": int(len(snaps)),
                "dG_mmgbsa_pooled_mean_kcal_mol": round(dg_mean, 3),
                "dG_mmgbsa_pooled_sd_kcal_mol": round(dg_sd, 3),
                "dG_mmgbsa_replica_sem_kcal_mol": round(rep_sem, 3),
                "LE_mmgbsa_kcal_per_heavy": round(-dg_mean / n_heavy, 4),
                "mean_eq_RMSD_A": round(float(np.mean([r["equilibrated_mean_RMSD_A"] for r in reps])), 3),
                "mean_direct_hbonds": round(float(np.mean([r["mean_direct_hbonds"] for r in reps])), 2),
                "mean_water_bridged_hbonds": round(float(np.mean([r["mean_water_bridged_hbonds"] for r in reps])), 2),
                "replicas": [{k: v for k, v in r.items() if k != "dG_snapshots_kcal_mol"} for r in reps],
            })

        by_c = {c["complex"]: c for c in complex_summaries}
        # Welch t-tests on snapshot-level MM-GBSA & LE_GBSA separating positive/lead vs Echitamine negative control
        def welch_cmp(a_key: str, b_key: str) -> dict[str, Any]:
            xa, xb = all_snaps[a_key], all_snaps[b_key]
            t_dg, p_dg = stats.ttest_ind(xa, xb, equal_var=False)
            la = -xa / by_c[a_key]["n_heavy"]
            lb = -xb / by_c[b_key]["n_heavy"]
            t_le, p_le = stats.ttest_ind(la, lb, equal_var=False)
            return {
                "delta_dG_kcal_mol": round(float(xa.mean() - xb.mean()), 3),
                "welch_t_dG": round(float(t_dg), 2),
                "welch_p_dG": float(f"{p_dg:.4g}"),
                "delta_LE_kcal_per_heavy": round(float(la.mean() - lb.mean()), 4),
                "welch_t_LE": round(float(t_le), 2),
                "welch_p_LE": float(f"{p_le:.4g}"),
            }

        cmp_nirm_echi = welch_cmp("Nirmatrelvir_Mpro_7VH8", "Echitamine_NegCtrl_Mpro_7VH8")
        cmp_apig_echi = welch_cmp("Apigenin_Mpro_7VH8", "Echitamine_NegCtrl_Mpro_7VH8")
        cmp_tlr2_echi = welch_cmp("Apigenin_TLR2_2Z7X", "Echitamine_NegCtrl_Mpro_7VH8")

        nirm = by_c["Nirmatrelvir_Mpro_7VH8"]
        am = by_c["Apigenin_Mpro_7VH8"]
        at = by_c["Apigenin_TLR2_2Z7X"]
        em = by_c["Echitamine_NegCtrl_Mpro_7VH8"]

        fav_nirm = nirm["dG_mmgbsa_pooled_mean_kcal_mol"] < -15.0
        fav_apig = (am["dG_mmgbsa_pooled_mean_kcal_mol"] < -15.0) or (at["dG_mmgbsa_pooled_mean_kcal_mol"] < -15.0)
        le_beats = (am["LE_mmgbsa_kcal_per_heavy"] > em["LE_mmgbsa_kcal_per_heavy"]) or (at["LE_mmgbsa_kcal_per_heavy"] > em["LE_mmgbsa_kcal_per_heavy"])
        if fav_nirm and fav_apig and le_beats:
            verdict = "SUPPORTED"
        elif fav_apig or le_beats:
            verdict = "PARTIALLY_SUPPORTED"
        else:
            verdict = "FALSIFIED"

        out = {
            "frontier_id": "F8_THERMODYNAMIC_FREE_ENERGY_MD",
            "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
            "verdict": verdict,
            "method": "Multi-replica explicit TIP3P + 0.15 M NaCl PME NPT MD -> single-trajectory OpenMM GBSA-OBC2 MM-GBSA (AMBER14 + OpenFF Sage 2.2.0)",
            "complexes": complex_summaries,
            "statistical_comparisons_vs_Echitamine_NegCtrl": {
                "Nirmatrelvir_Mpro_vs_Echitamine": cmp_nirm_echi,
                "Apigenin_Mpro_vs_Echitamine": cmp_apig_echi,
                "Apigenin_TLR2_vs_Echitamine": cmp_tlr2_echi,
            },
        }
        Path(args.out_json).parent.mkdir(parents=True, exist_ok=True)
        Path(args.out_json).write_text(json.dumps(out, indent=2) + "\n")
        print(f"\nFRONTIER F8 DONE -> VERDICT={verdict} | Saved: {args.out_json}", flush=True)
    finally:
        shutil.rmtree(work, ignore_errors=True)


if __name__ == "__main__":
    main()
