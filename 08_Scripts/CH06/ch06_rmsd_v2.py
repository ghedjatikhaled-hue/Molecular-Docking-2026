#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Molecular Docking Book | Chapter 06 | Crystal-reference redocking validation.

Windows/Miniforge Prompt example:
python ch06_rmsd.py --reference-sdf reference.sdf --poses-sdf poses.sdf \
  --native-pdb native_STI_A201.pdb --vina-pdbqt docked.pdbqt \
  --csv rmsd.csv --report rmsd_report.txt

DO NOT align docking poses to the crystal ligand before computing RMSD.
RDKit rdMolAlign.CalcRMS finds symmetry-aware, in-place heavy-atom RMSD.
"""
import argparse
import csv
import hashlib
import math
import re
import sys
from collections import Counter
from pathlib import Path

import numpy as np
from rdkit import Chem, rdBase
from rdkit.Chem import rdMolAlign
from scipy.optimize import linear_sum_assignment


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def read_molecules(path):
    supplier = Chem.SDMolSupplier(str(path), removeHs=False, sanitize=True)
    molecules = []
    for idx, mol in enumerate(supplier, 1):
        if mol is None:
            raise ValueError(f"SDF unreadable molecule at record {idx}: {path}")
        if not mol.GetNumConformers():
            raise ValueError(f"SDF molecule at record {idx} has no 3D conformer")
        if not np.isfinite(mol.GetConformer().GetPositions()).all():
            raise ValueError(f"SDF molecule at record {idx} has nonfinite coordinates")
        molecules.append(mol)
    if not molecules:
        raise ValueError(f"SDF has no molecules: {path}")
    return molecules


def heavy(mol):
    return Chem.RemoveHs(mol, sanitize=True)


def structure_key(mol):
    return Chem.MolToSmiles(mol, isomericSmiles=True)


def check_reference_crystal(pdb_path, sdf_heavy, tolerance=0.25):
    atoms = []
    for line in Path(pdb_path).read_text(encoding="utf-8", errors="replace").splitlines():
        if not line.startswith(("ATOM  ", "HETATM")):
            continue
        if line[17:20].strip() != "STI" or line[21:22].strip() != "A" or line[22:26].strip() != "201":
            continue
        altloc = line[16:17].strip()
        if altloc not in ("", "A"):
            continue
        element = line[76:78].strip().upper()
        if not element:
            raise ValueError("Missing element field in reference PDB; cannot verify atom identity")
        if element in ("H", "D"):
            continue
        coords = np.array([float(line[s:s + 8]) for s in (30, 38, 46)], dtype=float)
        if not np.isfinite(coords).all():
            raise ValueError('Nonfinite coordinates in native reference PDB')
        atoms.append((element, coords))
    if not atoms:
        raise ValueError("Native PDB lacks STI residue A:201")
    rconf = sdf_heavy.GetConformer()
    sdf_atoms = [(atom.GetSymbol().upper(), np.array(rconf.GetAtomPosition(atom.GetIdx())))
                 for atom in sdf_heavy.GetAtoms()]
    if len(atoms) != len(sdf_atoms) or Counter(a[0] for a in atoms) != Counter(a[0] for a in sdf_atoms):
        raise ValueError("SDF and native PDB heavy-atom element inventories differ")
    matrix = np.full((len(atoms), len(sdf_atoms)), 1e6, dtype=float)
    for i, (el_pdb, xyz_pdb) in enumerate(atoms):
        for j, (el_sdf, xyz_sdf) in enumerate(sdf_atoms):
            if el_pdb == el_sdf:
                matrix[i, j] = np.linalg.norm(xyz_pdb - xyz_sdf)
    rows, cols = linear_sum_assignment(matrix)
    vals = matrix[rows, cols]
    rms = float(np.sqrt(np.mean(vals ** 2)))
    greatest = float(np.max(vals))
    if greatest > tolerance:
        raise ValueError(
            f"CRITICAL: official SDF coordinates not in same frame as crystal STI PDB: "
            f"max paired displacement {greatest:.3f} A > {tolerance:.2f} A. Do not align poses."
        )
    return rms, greatest


def read_scores(pdbqt_path):
    scores=[]
    for line in Path(pdbqt_path).read_text(encoding='utf-8',errors='replace').splitlines():
        if line.startswith('REMARK VINA RESULT:'):
            m=re.search(r'^REMARK VINA RESULT:\s*([-+]?(?:\d+(?:\.\d*)?|\.\d+))(?=\s|$)',line)
            if not m: raise ValueError('Malformed Vina score remark; cannot associate affinities')
            score=float(m.group(1))
            if not math.isfinite(score): raise ValueError('Nonfinite Vina score')
            scores.append(score)
    return scores


# Meeko may reorder atoms; use element-compatible optimal spatial pairing to
# assert that exported SDF poses belong to the corresponding PDBQT MODEL.
# This is a file-integrity check, NOT a chemical atom mapping for RMSD.
def pdbqt_pose_heavy_atoms(path):
    mapping = {'A':'C','C':'C','N':'N','NA':'N','O':'O','OA':'O',
               'S':'S','SA':'S','P':'P','F':'F','Cl':'CL','Br':'BR','I':'I'}
    text = Path(path).read_text(encoding='utf-8', errors='replace')
    groups=[]; active=None; explicit=False
    for line in text.splitlines():
        if line.startswith('MODEL'):
            explicit=True
            if active is not None: raise ValueError('Nested MODEL records in Vina output')
            active=[]
        elif line.startswith('ENDMDL'):
            if active is None: raise ValueError('ENDMDL without MODEL')
            groups.append(active);active=None
        elif line.startswith(('ATOM  ','HETATM')):
            if active is None:
                if explicit: raise ValueError('Atom outside MODEL in multi-model PDBQT')
                active=[]
            typ=line[77:].strip()
            if typ in ('HD','H'): continue
            if typ not in mapping:
                raise ValueError(f'Unrecognized ligand PDBQT atom type {typ!r}; cannot verify pose export')
            coords=np.array([float(line[i:i+8]) for i in (30,38,46)],dtype=float)
            if not np.isfinite(coords).all():
                raise ValueError('Nonfinite coordinate in docked PDBQT')
            active.append((mapping[typ],coords))
    if active is not None:
        if explicit: raise ValueError('Unclosed MODEL in Vina output')
        groups.append(active)
    if not groups or any(not g for g in groups):
        raise ValueError('No complete heavy-atom PDBQT models')
    return groups


def confirm_pose_export(pdbqt_path, molecules, tolerance=0.035):
    from scipy.optimize import linear_sum_assignment
    groups=pdbqt_pose_heavy_atoms(pdbqt_path)
    if len(groups)!=len(molecules):
        raise ValueError(f'PDBQT model count {len(groups)} != SDF pose count {len(molecules)}')
    max_shift=0.0
    for rank,(group,mol) in enumerate(zip(groups,molecules),1):
        sdf=heavy(mol)
        elements=[a.GetSymbol().upper() for a in sdf.GetAtoms()]
        coords=sdf.GetConformer().GetPositions()
        if len(group)!=len(elements) or Counter(e for e,_ in group)!=Counter(elements):
            raise ValueError(f'Pose {rank}: PDBQT/SDF heavy-atom element inventories mismatch')
        costs=np.full((len(group),len(group)),1e7,dtype=float)
        for i,(el,point) in enumerate(group):
            for j,(el_sdf,loc) in enumerate(zip(elements,coords)):
                if el==el_sdf:costs[i,j]=float(np.linalg.norm(point-loc))
        ri,ci=linear_sum_assignment(costs)
        worst=float(costs[ri,ci].max())
        max_shift=max(max_shift,worst)
        if worst>tolerance:
            raise ValueError(f'Pose {rank}: exported SDF does not match PDBQT coordinates '
                             f'(maximum heavy-atom displacement {worst:.3f} A). '
                             'Check pose order and export provenance.')
    return max_shift


def calculate(reference_sdf, poses_sdf, threshold=2.0, native_pdb=None,
              vina_pdbqt=None, max_matches=50000):
    files = [Path(reference_sdf), Path(poses_sdf)]
    if native_pdb:
        files.append(Path(native_pdb))
    if vina_pdbqt:
        files.append(Path(vina_pdbqt))
    for path in files:
        if not path.is_file():
            raise FileNotFoundError(f"Missing input file: {path}")
    reference_mols = read_molecules(reference_sdf)
    if len(reference_mols) != 1:
        raise ValueError("Reference SDF must contain exactly ONE crystal ligand molecule")
    crystal = heavy(reference_mols[0])
    if crystal.GetNumAtoms() < 3:
        raise ValueError("Reference ligand has too few heavy atoms")
    key = structure_key(crystal)
    for atom in crystal.GetAtoms():
        if atom.GetAtomicNum() == 1:
            raise ValueError("Heavy-atom reference unexpectedly contains H atoms")
    native_check = None
    if native_pdb:
        native_check = check_reference_crystal(native_pdb, crystal)
    poses = read_molecules(poses_sdf)
    scores = read_scores(vina_pdbqt) if vina_pdbqt else []
    if vina_pdbqt and len(scores) != len(poses):
        raise ValueError(
            f"Pose count mismatch between Vina PDBQT ({len(scores)}) and SDF ({len(poses)}). "
            "Check Meeko export before comparing ranked poses."
        )
    export_match = confirm_pose_export(vina_pdbqt, poses) if vina_pdbqt else None
    rows = []
    for rank, pose in enumerate(poses, 1):
        mol = heavy(pose)
        if mol.GetNumAtoms() != crystal.GetNumAtoms():
            raise ValueError(f"Pose {rank}: heavy atom count mismatch {mol.GetNumAtoms()} != {crystal.GetNumAtoms()}")
        if structure_key(mol) != key:
            raise ValueError(
                f"Pose {rank}: canonical isomeric SMILES differs from crystal reference. "
                "Check bond orders, charges, stereochemistry or protomer."
            )
        # Crucial: NO spatial fitting/rotation/translation here. Both coordinate
        # sets must already be in the shared receptor/crystal frame.
        rmsd = float(rdMolAlign.CalcRMS(mol, crystal, maxMatches=max_matches))
        if not math.isfinite(rmsd):
            raise ValueError(f"Pose {rank}: non-finite RMSD")
        rows.append({
            "pose": rank,
            "vina_affinity_kcal_mol": "" if not scores else f"{scores[rank - 1]:.3f}",
            "rmsd_to_crystal_A": round(rmsd, 4),
            "within_2A_illustrative": "YES" if rmsd <= threshold else "NO",
        })
    return {
        "rows": rows,
        "reference_smiles": key,
        "heavy_atoms": crystal.GetNumAtoms(),
        "native_check": native_check,
        "export_match": export_match,
        "threshold": threshold,
        "reference_sha256": sha256(reference_sdf),
        "poses_sha256": sha256(poses_sdf),
        "pdbqt_sha256": sha256(vina_pdbqt) if vina_pdbqt else None,
        "rdkit": rdBase.rdkitVersion,
    }


def save_results(results, csv_path, report_path, reference_sdf, poses_sdf):
    csv_file = Path(csv_path)
    report_file = Path(report_path)
    csv_file.parent.mkdir(parents=True, exist_ok=True)
    report_file.parent.mkdir(parents=True, exist_ok=True)
    with csv_file.open("w", newline="", encoding="utf-8-sig") as f:
        writer = csv.DictWriter(f, fieldnames=list(results["rows"][0].keys()))
        writer.writeheader()
        writer.writerows(results["rows"])
    rows = results["rows"]
    best = min(rows, key=lambda d: d["rmsd_to_crystal_A"])
    top = rows[0]
    lines = [
        "MOLECULAR DOCKING BOOK | CHAPTER 06 | CRYSTAL RMSD REPORT",
        "Calculation: heavy-atom, symmetry-aware, in-place (NO ALIGNMENT)",
        f"RDKit version: {results['rdkit']}",
        f"Crystal reference SDF: {Path(reference_sdf).resolve()}",
        f"Native reference SHA256: {results['reference_sha256']}",
        f"Docked poses SDF: {Path(poses_sdf).resolve()}",
        f"Docked poses SHA256: {results['poses_sha256']}",
        f"Heavy atoms: {results['heavy_atoms']}",
        f"Native PDB/SDF coordinate QA: {results['native_check'] if results['native_check'] is not None else 'NOT CHECKED'}",
        f"PDBQT/SDF pose export coordinate QA: {results['export_match'] if results['export_match'] is not None else 'NOT CHECKED'}",
        f"Pose count: {len(rows)}",
        f"Illustrative RMSD threshold: {results['threshold']:.2f} A (NOT universal)",
        "",
        "pose  vina_kcal/mol   RMSD_A     within illustrative cutoff",
    ]
    for r in rows:
        lines.append(f"{r['pose']:>4d}  {str(r['vina_affinity_kcal_mol']):>13}   {r['rmsd_to_crystal_A']:>7.4f}     {r['within_2A_illustrative']}")
    lines += [
        "",
        f"TOP-RANKED POSE #1: RMSD = {top['rmsd_to_crystal_A']:.4f} A; "
        f"within cutoff = {top['within_2A_illustrative']}",
        f"LOWEST-RMSD POSE #{best['pose']}: RMSD = {best['rmsd_to_crystal_A']:.4f} A",
        "DO NOT report lowest-RMSD pose as pose #1 if ranks differ.",
        "Vina's 'rmsd l.b.'/'rmsd u.b.' columns are NOT crystal-reference RMSD.",
        "PASS of a pose-recovery threshold does not establish binding affinity, selectivity, or general docking accuracy.",
        "File/chemical structure/protonation/mapping assumptions must be documented in Methods.",
    ]
    report_file.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return top, best


def self_test():
    from rdkit.Chem import AllChem
    ligand = Chem.AddHs(Chem.MolFromSmiles("CCO"))
    status = AllChem.EmbedMolecule(ligand, randomSeed=42)
    if status != 0:
        raise ValueError("Self-test RDKit 3D embedding failed")
    ref = heavy(ligand)
    same = Chem.Mol(ref)
    got_same = rdMolAlign.CalcRMS(same, ref)
    shifted = Chem.Mol(ref)
    conf = shifted.GetConformer()
    for i in range(shifted.GetNumAtoms()):
        point = conf.GetAtomPosition(i)
        conf.SetAtomPosition(i, (point.x + 3.0, point.y, point.z))
    got_shift = rdMolAlign.CalcRMS(shifted, ref)
    if abs(got_same) > 1e-5 or abs(got_shift - 3.0) > 1e-4:
        raise AssertionError(f"Self-test failed: identical {got_same}; +3A translation {got_shift}")
    print("SELF_TEST_PASS: identical=0 A; +3 A rigid shift=3 A (NO alignment)")


def main():
    p = argparse.ArgumentParser(description="Chapter 06 crystal-pose RMSD (no fitting)")
    p.add_argument("--reference-sdf")
    p.add_argument("--poses-sdf")
    p.add_argument("--native-pdb", help="Optional untouched native STI A201 PDB for coordinate-frame QA")
    p.add_argument("--vina-pdbqt", help="Docked multi-pose PDBQT (to attach energy scores and verify pose count)")
    p.add_argument("--csv", default="redocking_rmsd.csv")
    p.add_argument("--report", default="redocking_rmsd_report.txt")
    p.add_argument("--threshold", type=float, default=2.0)
    p.add_argument("--max-matches", type=int, default=50000)
    p.add_argument("--self-test", action="store_true")
    a = p.parse_args()
    try:
        if a.self_test:
            self_test()
            return 0
        if not a.reference_sdf or not a.poses_sdf:
            p.error("--reference-sdf and --poses-sdf are required unless --self-test")
        if not math.isfinite(a.threshold) or a.threshold <= 0 or a.max_matches < 10:
            p.error("threshold must be > 0 and max-matches >= 10")
        result = calculate(a.reference_sdf, a.poses_sdf, a.threshold, a.native_pdb, a.vina_pdbqt, a.max_matches)
        top, best = save_results(result, a.csv, a.report, a.reference_sdf, a.poses_sdf)
        print("VALIDATION_COMPLETED: data were compared in the crystal coordinate frame")
        print(f"TOP POSE RMSD: {top['rmsd_to_crystal_A']:.4f} A, within cutoff: {top['within_2A_illustrative']}")
        print(f"LOWEST RMSD: pose {best['pose']}, {best['rmsd_to_crystal_A']:.4f} A")
        print("CSV:", Path(a.csv).resolve())
        print("REPORT:", Path(a.report).resolve())
        return 0
    except Exception as exc:
        print("VALIDATION_ERROR:", exc, file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
