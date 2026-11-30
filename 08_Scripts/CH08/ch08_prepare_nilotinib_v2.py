#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Scientific revision 08: prepare NEUTRAL nilotinib (CID 644241) for standard docking.

Windows / activated Miniforge Prompt:
  python ch08_prepare_nilotinib.py --self-test
  python ch08_prepare_nilotinib.py --source pubchem3d --out "%USERPROFILE%\\Docking_Book\\05_new_ligand\\08_nilotinib"
  # If PubChem is unreachable, explicitly use the documented fallback:
  python ch08_prepare_nilotinib.py --source smiles --out "%USERPROFILE%\\Docking_Book\\05_new_ligand\\08_nilotinib"
  # AFTER mk_prepare_ligand.py has produced PDBQT:
  python ch08_prepare_nilotinib.py --verify-pdbqt --out "%USERPROFILE%\\Docking_Book\\05_new_ligand\\08_nilotinib"

No docking occurs here. This is an educational neutral free-base microstate, not
an experimentally verified physiological protonation or bound conformer.
"""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
import hashlib
import json
import math
from pathlib import Path
import sys
from urllib.error import URLError, HTTPError
from urllib.request import Request, urlopen

from rdkit import Chem, rdBase
from rdkit.Chem import AllChem, rdMolDescriptors

CID = 644241
FORMULA = "C28H22F3N7O"
HEAVY_ATOMS = 39
EXPECTED_H = 22
SMILES = ("CC1=C(C=C(C=C1)C(=O)NC2=CC(=CC(=C2)C(F)(F)F)"
          "N3C=C(N=C3)C)NC4=NC=CC(=N4)C5=CN=CC=C5")
PUBCHEM_URL = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{CID}/SDF?record_type=3d"
SEED = 20261024
FILE_SDF = "nilotinib_neutral_3d_H.sdf"
FILE_PDBQT = "nilotinib_prepared.pdbqt"
FILE_JSON = "ch08_metadata.json"
FILE_REPORT = "ch08_report.txt"


def check_structure(mol, context):
    if mol is None:
        raise ValueError(f"{context}: failed to parse molecule")
    if len(Chem.GetMolFrags(mol)) != 1:
        raise ValueError(f"{context}: salts/mixtures are not permitted in this neutral example")
    mol_no_h = Chem.RemoveHs(mol)
    formula = rdMolDescriptors.CalcMolFormula(mol_no_h)
    heavy = mol_no_h.GetNumHeavyAtoms()
    formal_charge = sum(a.GetFormalCharge() for a in mol_no_h.GetAtoms())
    canonical = Chem.MolToSmiles(mol_no_h, isomericSmiles=True)
    expected = Chem.MolToSmiles(Chem.MolFromSmiles(SMILES), isomericSmiles=True)
    if (formula, heavy, formal_charge) != (FORMULA, HEAVY_ATOMS, 0):
        raise ValueError(f"{context}: got formula={formula}, heavy_atoms={heavy}, charge={formal_charge}; expected {FORMULA}, 39, 0")
    if canonical != expected:
        raise ValueError(f"{context}: connectivity or stereochemistry differs from CID 644241 neutral reference")
    return canonical


def read_one_sdf(path):
    if not path.exists():
        raise FileNotFoundError(str(path))
    supplier = Chem.SDMolSupplier(str(path), removeHs=False, sanitize=True)
    molecules = list(supplier)
    if len(molecules) != 1 or molecules[0] is None:
        raise ValueError(f"Need exactly one parseable molecule in {path} (got {len(molecules)})")
    return molecules[0]


def generate_smiles_molecule():
    mol = Chem.MolFromSmiles(SMILES)
    check_structure(mol, "SMILES")
    mol = Chem.AddHs(mol)
    params = AllChem.ETKDGv3()
    params.randomSeed = SEED
    if AllChem.EmbedMolecule(mol, params) != 0:
        raise ValueError("ETKDGv3 embedding failed")
    return mol


def download_pubchem_sdf(dest):
    req = Request(PUBCHEM_URL, headers={"User-Agent": "DockingBook-Education/1.0 (RDKit; PubChem PUG REST)"})
    try:
        with urlopen(req, timeout=35) as response:
            data = response.read()
    except (HTTPError, URLError, TimeoutError) as exc:
        raise RuntimeError(
            f"PubChem 3D download failed: {exc}. Run with --source smiles to use deterministic RDKit 3D generation, "
            "or --source local --input-sdf PATH if you already downloaded CID 644241 3D SDF."
        ) from exc
    if len(data) < 300 or b"M  END" not in data:
        raise ValueError("PubChem response does not look like an SDF; no fallback performed")
    dest.write_bytes(data)
    return hashlib.sha256(data).hexdigest()


def ensure_3d(mol, context):
    if mol.GetNumConformers() != 1 or not mol.GetConformer().Is3D():
        raise ValueError(f"{context}: no valid 3D conformer")
    xyz = mol.GetConformer().GetPositions()
    if any(not math.isfinite(float(x)) for row in xyz for x in row):
        raise ValueError(f"{context}: non-finite 3D coordinates")
    if xyz[:, 2].max() - xyz[:, 2].min() < 0.1:
        raise ValueError(f"{context}: appears flat/2D; use a 3D conformer")


def prepare(out, source, input_sdf):
    out.mkdir(parents=True, exist_ok=True)
    raw_sha = "not applicable"
    if source == "pubchem3d":
        source_file = out / "nilotinib_pubchem3d_original.sdf"
        raw_sha = download_pubchem_sdf(source_file)
        mol = read_one_sdf(source_file)
        source_desc = f"PubChem PUG REST 3D CID {CID}; {PUBCHEM_URL}"
    elif source == "local":
        if input_sdf is None:
            raise ValueError("--source local requires --input-sdf PATH")
        path = Path(input_sdf)
        mol = read_one_sdf(path)
        raw_sha = hashlib.sha256(path.read_bytes()).hexdigest()
        source_desc = f"User-supplied 3D SDF: {path}"
    elif source == "smiles":
        mol = generate_smiles_molecule()
        source_desc = f"PubChem CID {CID} isomeric SMILES; 3D embedded via RDKit ETKDGv3(seed={SEED})"
    else:
        raise ValueError("Unknown source")

    check_structure(mol, source)
    ensure_3d(mol, source)
    mol = Chem.AddHs(mol, addCoords=True)
    canonical = check_structure(mol, "with explicit H")
    ensure_3d(mol, "with explicit H")

    if not AllChem.MMFFHasAllMoleculeParams(mol):
        raise ValueError("MMFF94s parameters are incomplete; stop and inspect molecule")
    props = AllChem.MMFFGetMoleculeProperties(mol, mmffVariant="MMFF94s")
    force_field = AllChem.MMFFGetMoleculeForceField(mol, props)
    energy_before = force_field.CalcEnergy()
    status = AllChem.MMFFOptimizeMolecule(mol, maxIters=1000, mmffVariant="MMFF94s")
    if status != 0:
        raise ValueError(f"MMFF94s minimization did not converge (status {status}); do NOT use this geometry unchanged")
    energy_after = AllChem.MMFFGetMoleculeForceField(mol, props).CalcEnergy()
    ensure_3d(mol, "minimized")

    count_h = sum(a.GetAtomicNum() == 1 for a in mol.GetAtoms())
    if count_h != EXPECTED_H or mol.GetNumHeavyAtoms() != HEAVY_ATOMS:
        raise ValueError(f"Unexpected atomic counts: heavy={mol.GetNumHeavyAtoms()} H={count_h}")

    mol.SetProp("_Name", "Nilotinib_neutral_free_base_CID_644241")
    mol.SetProp("CH08_SOURCE", source_desc)
    mol.SetProp("CH08_NOTE", "Predicted isolated ligand conformation; NOT crystal pose or established pH 7.4 microstate")
    writer = Chem.SDWriter(str(out / FILE_SDF))
    writer.write(mol)
    writer.close()
    test = read_one_sdf(out / FILE_SDF)
    check_structure(test, "written SDF")
    ensure_3d(test, "written SDF")

    metadata = {
        "timestamp_UTC": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "CID": CID, "compound": "Nilotinib (neutral free base)",
        "formula": FORMULA, "formal_charge": 0,
        "heavy_atoms": HEAVY_ATOMS, "explicit_hydrogens": count_h,
        "total_atoms": mol.GetNumAtoms(), "canonical_smiles": canonical,
        "source": source_desc, "source_sha256": raw_sha,
        "method": "RDKit ETKDGv3 only for SMILES fallback; MMFF94s optimization for all sources",
        "mmff94s_energy_before_kcal_per_mol": round(energy_before, 4),
        "mmff94s_energy_after_kcal_per_mol": round(energy_after, 4),
        "rdkit_version": rdBase.rdkitVersion,
        "seed_if_embedded": SEED if source == "smiles" else None,
        "warnings": ["Neutral free-base is a teaching model; confirm pH-dependent protonation and tautomerism for research.",
                     "Do not align isolated ligand coordinates to 1IEP; docking searches for its pose.",
                     "A PubChem 3D conformer is computationally generated, not a crystallographic pose."],
    }
    (out / FILE_JSON).write_text(json.dumps(metadata, ensure_ascii=False, indent=2)+"\n", encoding="utf-8")
    lines = ["CHAPTER 08 | NILOTINIB LIGAND PREPARATION", "STATUS: SDF_READY (PDBQT NOT YET CHECKED)"]
    lines += [f"{k}: {v}" for k,v in metadata.items() if k != "warnings"]
    lines += ["WARNINGS:"] + ["- " + x for x in metadata["warnings"]]
    (out / FILE_REPORT).write_text("\n".join(lines)+"\n",encoding="utf-8")
    print(f"SDF_READY: {out / FILE_SDF}")
    print("FORMULA_OK:", FORMULA, "HEAVY=39 HYDROGEN=22 CHARGE=0")
    print("SOURCE:", source_desc)
    print("NEXT: mk_prepare_ligand.py -i <SDF_PATH> -o <PDBQT_PATH>")


def verify_pdbqt(out):
    """Technical integrity gate. No claims about correct physiological microstate."""
    from collections import Counter
    import numpy as np
    try:
        from scipy.optimize import linear_sum_assignment
    except ImportError:
        linear_sum_assignment = None
    mol = read_one_sdf(out / FILE_SDF)
    check_structure(mol, 'verification SDF')
    ensure_3d(mol,'verification SDF')
    if sum(a.GetAtomicNum()==1 for a in mol.GetAtoms()) != EXPECTED_H:
        raise ValueError('SDF must have 22 explicit hydrogens')
    path = out / FILE_PDBQT
    if not path.is_file() or path.stat().st_size==0: raise FileNotFoundError(str(path))
    lines=path.read_text(encoding='utf-8',errors='replace').splitlines()
    if not any(x.startswith('ROOT') for x in lines) or not any(x.startswith('TORSDOF') for x in lines):
        raise ValueError('Missing ROOT/TORSDOF')
    atom_lines=[x for x in lines if x.startswith(('ATOM  ','HETATM'))]
    if not atom_lines: raise ValueError('No PDBQT atom lines')
    translate={'A':'C','C':'C','N':'N','NA':'N','O':'O','OA':'O','S':'S','SA':'S','F':'F','CL':'Cl','BR':'Br','I':'I','P':'P','H':'H','HD':'H','HS':'H'}
    pdbqt=[]
    for line in atom_lines:
        try:
            xyz=np.array([float(line[i:i+8]) for i in (30,38,46)],dtype=float)
            charge=float(line.split()[-2])
            atype=line.split()[-1].upper()
        except (IndexError, ValueError) as exc:
            raise ValueError('Unparseable PDBQT coordinate/charge/type line: '+line[:80]) from exc
        if not np.isfinite(xyz).all() or not math.isfinite(charge):
            raise ValueError('Nonfinite PDBQT partial charge or xyz')
        if atype not in translate:raise ValueError('Unknown PDBQT atom type: '+atype)
        if translate[atype]!='H':pdbqt.append((translate[atype],xyz))
    sdf_atoms=[(a.GetSymbol(),np.array(mol.GetConformer().GetAtomPosition(a.GetIdx()))) for a in mol.GetAtoms() if a.GetAtomicNum()!=1]
    if len(pdbqt)!=HEAVY_ATOMS: raise ValueError(f'Expected 39 heavy PDBQT atoms; got {len(pdbqt)}')
    if Counter(e for e,_ in pdbqt)!=Counter(e for e,_ in sdf_atoms):
        raise ValueError('Heavy-element inventory mismatch PDBQT vs SDF')
    max_delta=0.0
    for element in set(e for e,_ in pdbqt):
        x=np.array([v for e,v in pdbqt if e==element]);y=np.array([v for e,v in sdf_atoms if e==element])
        distances=np.linalg.norm(x[:,None,:]-y[None,:,:],axis=2)
        if linear_sum_assignment is not None:
            ix,iy=linear_sum_assignment(distances)
            current=float(distances[ix,iy].max())
        else:
            used=set(); current=0.0
            for i in range(len(x)):
                dist,j=min((float(distances[i,j]),j) for j in range(len(y)) if j not in used)
                used.add(j);current=max(current,dist)
        max_delta=max(max_delta,current)
    if max_delta>0.035:
        raise ValueError(f'SDF/PDBQT geometry mismatch: max atom delta {max_delta:.3f} A')
    report_file=out/'ch08_pdbqt_QA.txt'
    report_file.write_text(
        'STATUS: PDBQT_TECHNICAL_CHECK_PASSED\n'
        f'PDBQT: {path}\nHeavy atoms: {len(pdbqt)}\nAtom records: {len(atom_lines)}\n'
        f'SDF_PDBQT_MATCH_MAXDEV_A: {max_delta:.4f}\n'
        f'SDF_SHA256: {hashlib.sha256((out/FILE_SDF).read_bytes()).hexdigest()}\n'
        f'PDBQT_SHA256: {hashlib.sha256(path.read_bytes()).hexdigest()}\n'
        'WARNING: protonation, tautomer and binding score validation are separate.\n',
        encoding='utf-8')
    print('PDBQT_TECHNICAL_CHECK_PASSED: 39 heavy atoms, finite charges, matching original 3D coordinates')
    print('REPORT:',report_file)


def main():
    parser = argparse.ArgumentParser(description="Chapter 08 / Nilotinib neutral ligand setup")
    parser.add_argument("--out", default=str(Path.home() / "Docking_Book" / "05_new_ligand" / "08_nilotinib"))
    parser.add_argument("--source", choices=["pubchem3d", "smiles", "local"], default="pubchem3d")
    parser.add_argument("--input-sdf")
    parser.add_argument("--verify-pdbqt", action="store_true")
    parser.add_argument("--self-test", action="store_true")
    args = parser.parse_args()
    try:
        if args.self_test:
            mol = generate_smiles_molecule()
            check_structure(mol, "self-test")
            ensure_3d(mol, "self-test")
            assert sum(a.GetAtomicNum() == 1 for a in mol.GetAtoms()) == 22
            print("SELF_TEST_PASS: CID 644241 connectivity, formula, ETKDGv3, 39 heavy atoms, 22 H")
        elif args.verify_pdbqt:
            verify_pdbqt(Path(args.out))
        else:
            prepare(Path(args.out), args.source, args.input_sdf)
    except Exception as exc:
        print("CH08_ERROR:", exc, file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
