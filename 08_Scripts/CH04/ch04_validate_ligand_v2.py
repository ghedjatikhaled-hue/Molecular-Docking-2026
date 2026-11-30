# -*- coding: utf-8 -*-
"""Ligand integrity QA v2 - chapter 04 (KHALED GHEDJATI).

RDKit SDF chemistry/geometry checks; PDBQT coordinate/charge integrity.
Coordinate matching is *element-and-position based*, NOT proof of chemical
identity or bond mapping. Scientific protonation validation is manual.
"""
import argparse
import hashlib
import math
from collections import Counter
from pathlib import Path

import numpy as np
from scipy.optimize import linear_sum_assignment
from rdkit import Chem, rdBase

_TYPES = {"A":"C", "C":"C", "N":"N", "NA":"N", "O":"O", "OA":"O", "S":"S", "SA":"S",
          "P":"P", "F":"F", "CL":"CL", "BR":"BR", "I":"I", "H":"H", "HD":"H", "B":"B"}


def pdb_crystal_sti(path, chain="A", resid="201"):
    atoms=[]
    for i, line in enumerate(Path(path).read_text(encoding="utf-8", errors="replace").splitlines(), 1):
        if not (line.startswith("HETATM") and line[17:20].strip() == "STI" and
                line[21:22].strip() == chain and line[22:26].strip() == resid):
            continue
        elem=line[76:78].strip().upper() if len(line)>=78 else ""
        if not elem:
            name=line[12:16].strip()
            elem=next((s for s in ("CL", "BR") if name.upper().startswith(s)), name[0].upper())
        if elem in ("H","D"):
            continue
        try:
            xyz=np.array([float(line[j:j+8]) for j in (30,38,46)],dtype=float)
        except ValueError as exc:
            raise ValueError(f"Invalid crystal coordinates line {i}") from exc
        if not np.isfinite(xyz).all():
            raise ValueError(f"Nonfinite crystal coordinate line {i}")
        atoms.append((elem, xyz))
    if not atoms:
        raise ValueError(f"No STI {chain}{resid} atoms found in crystal PDB")
    return atoms


def pdbqt_atoms(path):
    atoms=[]; charges=[]; text=Path(path).read_text(errors="replace").splitlines()
    for i,line in enumerate(text,1):
        if not line.startswith(("ATOM  ", "HETATM")):
            continue
        if len(line)<54:
            raise ValueError(f"short PDBQT atom row {i}")
        tokens=line.split()
        atomtype=tokens[-1].upper() if tokens else ""
        elem=_TYPES.get(atomtype)
        if not elem:
            raise ValueError(f"unknown PDBQT atom type {atomtype!r} row {i}")
        try:
            charge=float(tokens[-2]); xyz=np.array([float(line[j:j+8]) for j in (30,38,46)],dtype=float)
        except (ValueError,IndexError) as exc:
            raise ValueError(f"invalid PDBQT charge/coordinates row {i}") from exc
        if not math.isfinite(charge) or not np.isfinite(xyz).all():
            raise ValueError(f"nonfinite PDBQT charge/coordinates row {i}")
        charges.append(charge)
        if elem != "H":atoms.append((elem,xyz))
    if not charges:
        raise ValueError("PDBQT contains no atom records")
    if not any(x.startswith("TORSDOF") for x in text):
        raise ValueError("PDBQT has no TORSDOF record")
    return atoms, charges, text


def position_match(a,b):
    if len(a)!=len(b):
        raise ValueError(f"Heavy-atom count differs {len(a)} versus {len(b)}")
    if Counter(x for x,_ in a)!=Counter(x for x,_ in b):
        raise ValueError("Element counts differ")
    da=np.array([p for _,p in a]); db=np.array([p for _,p in b])
    D=np.linalg.norm(da[:,None,:]-db[None,:,:],axis=2)
    penalty=np.array([[0 if x[0]==y[0] else 1.e6 for y in b] for x in a])
    i,j=linear_sum_assignment(D+penalty)
    vals=D[i,j]
    return float(np.sqrt(np.mean(vals**2))),float(np.max(vals))


def evaluate(sdf, native=None, pdbqt=None, tol=0.25):
    tests=[]; warnings=[]; metrics={}
    def chk(name, ok, detail):tests.append((name,bool(ok),detail))
    mol=None; heavy=[]
    try:
        mols=list(Chem.SDMolSupplier(str(sdf),removeHs=False,sanitize=True))
        if len(mols)!=1 or mols[0] is None:
            raise ValueError("SDF needs exactly one valid molecule")
        mol=mols[0]
        Chem.SanitizeMol(mol)
        if not mol.GetNumConformers():
            raise ValueError("SDF lacks coordinates")
        conf=mol.GetConformer()
        heavy=[(a.GetSymbol().upper(),np.array(conf.GetAtomPosition(a.GetIdx()),dtype=float))
               for a in mol.GetAtoms() if a.GetAtomicNum()>1]
        xyz=np.array([p for _,p in heavy])
        if not np.isfinite(xyz).all():
            raise ValueError("Nonfinite SDF positions")
        charge=sum(a.GetFormalCharge() for a in mol.GetAtoms())
        h=sum(a.GetAtomicNum()==1 for a in mol.GetAtoms())
        metrics.update(sdf_sha256=hashlib.sha256(Path(sdf).read_bytes()).hexdigest(),
                       rdkit_version=rdBase.rdkitVersion,
                       sdf_total_atoms=mol.GetNumAtoms(),sdf_heavy=len(heavy),sdf_explicit_H=h,
                       sdf_formal_charge=charge,canonical_smiles=Chem.MolToSmiles(Chem.RemoveHs(mol)))
        chk("sdf_heavy_37",len(heavy)==37, f"heavy={len(heavy)} for 1IEP STI tutorial")
        chk("sdf_explicit_hydrogens",h>0,f"explicit H={h}")
        chk("sdf_3d_coordinates",xyz.size>0 and np.ptp(xyz[:,2])>0.05,
            f"3D z-span={float(np.ptp(xyz[:,2])):.3f} A")
        if charge!=1:warnings.append(f"SDF charge {charge:+d} differs from the book's expected +1; review against official file.")
        if h!=32:warnings.append(f"Explicit H={h}; original book describes 32, verify source and protonation.")
    except Exception as exc:
        chk("sdf_parse",False,str(exc))
    if native is not None and heavy:
        try:
            a=pdb_crystal_sti(native)
            rms,maximum=position_match(heavy,a)
            metrics.update(native_pre_docking_coordinate_rmsd=rms,native_max_displacement=maximum)
            chk("native_coord_consistency",maximum<=tol,
                f"max={maximum:.3f} A; allowed={tol:.3f} A; element/position matching only")
        except Exception as exc:
            chk("native_reference_check",False,str(exc))
    if pdbqt is not None and heavy:
        try:
            atoms,charges,lines=pdbqt_atoms(pdbqt)
            rms,maximum=position_match(heavy,atoms)
            metrics.update(pdbqt_heavy=len(atoms),pdbqt_sum_partial_charges=sum(charges),
                           pdbqt_max_displacement=maximum,pdbqt_coordinate_rmsd=rms)
            chk("pdbqt_coord_consistency",maximum<=tol,f"max={maximum:.3f} A")
            if not any(x.startswith("REMARK SMILES") for x in lines):
                warnings.append("No REMARK SMILES in PDBQT; inspect Meeko export compatibility")
            warnings.append("Partial charges are not formal charges; inspect charge model and merged hydrogen conventions.")
        except Exception as exc:
            chk("pdbqt_integrity",False,str(exc))
    warnings.append("Position matching is not graph isomorphism; check chemical bonds/tautomer and stereochemistry separately.")
    warnings.append("Passing technical QA does not establish biologically correct protonation or successful redocking.")
    return tests,warnings,metrics


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--sdf",type=Path,required=True)
    ap.add_argument("--native-pdb",type=Path)
    ap.add_argument("--pdbqt",type=Path)
    ap.add_argument("--report",type=Path,required=True)
    ap.add_argument("--tolerance",type=float,default=0.25)
    a=ap.parse_args()
    tests,warnings,metrics=evaluate(a.sdf,a.native_pdb,a.pdbqt,a.tolerance)
    good=bool(tests) and all(x[1] for x in tests)
    out=["CH04 LIGAND QA v2",f"TECHNICAL RESULT: {'PASS' if good else 'FAIL'}",
         "SCIENTIFIC PROTONATION VALIDATION: NOT PERFORMED",
         *[f"{'PASS' if ok else 'FAIL'} | {name} | {detail}" for name,ok,detail in tests],
         *[f"METRIC | {name} = {value}" for name,value in metrics.items()],
         *[f"WARN | {w}" for w in warnings]]
    a.report.parent.mkdir(parents=True,exist_ok=True)
    a.report.write_text("\n".join(out)+"\n",encoding="utf-8")
    print("\n".join(out))
    return 0 if good else 2

if __name__=="__main__":
    raise SystemExit(main())
