#!/usr/bin/env python3
"""Prepare one audited 3D SDF per molecule from a curated CSV (id,smiles).
No protonation/tautomer inference is performed. Use a NEW --out directory per run.
"""
import argparse
import csv
import hashlib
import json
import re
import sys
from datetime import datetime, timezone
from pathlib import Path

ID = re.compile(r"[A-Za-z][A-Za-z0-9_-]{0,59}\Z")
FIELDS = ["id", "smiles", "status", "formal_charge", "heavy_atoms", "sdf_file", "sdf_sha256", "note"]

def sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()

def read_csv(path):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        if reader.fieldnames is None or not {"id", "smiles"} <= set(reader.fieldnames):
            raise ValueError("CSV needs columns id,smiles")
        return list(reader)

def prepare(csv_path, outdir, seed=2026, limit=0):
    from rdkit import Chem, rdBase
    from rdkit.Chem import AllChem
    csv_path = Path(csv_path).resolve()
    outdir = Path(outdir).resolve()
    if not csv_path.is_file(): raise FileNotFoundError(csv_path)
    if outdir.exists() and any(outdir.iterdir()):
        raise FileExistsError(f"Output directory must be new/empty: {outdir}")
    if limit < 0: raise ValueError("--limit must be >= 0")
    records = read_csv(csv_path)
    if limit: records = records[:limit]
    outdir.mkdir(parents=True, exist_ok=True)
    sdf_dir = outdir / "sdf"
    sdf_dir.mkdir(exist_ok=True)
    seen = set(); report = []
    for row_number, item in enumerate(records, start=2):
        name = (item.get("id") or "").strip()
        smiles = (item.get("smiles") or "").strip()
        report_row = dict(id=name, smiles=smiles, status="FAILED", formal_charge="", heavy_atoms="", sdf_file="", sdf_sha256="", note="")
        try:
            if not ID.fullmatch(name): raise ValueError("ID must start with A-Z and contain only ASCII letters/digits/_/- (max 60)")
            if name.casefold() in seen: raise ValueError("Duplicate id (case insensitive)")
            seen.add(name.casefold())
            mol = Chem.MolFromSmiles(smiles)
            if mol is None: raise ValueError("Invalid SMILES")
            if len(Chem.GetMolFrags(mol)) != 1: raise ValueError("Multi-fragment salt/mixture: curate before docking")
            heavy = mol.GetNumHeavyAtoms()
            if heavy == 0 or heavy > 150: raise ValueError("Heavy atom count outside 1..150")
            report_row["formal_charge"] = Chem.GetFormalCharge(mol)
            report_row["heavy_atoms"] = heavy
            mol = Chem.AddHs(mol)
            params = AllChem.ETKDGv3()
            params.randomSeed = int((seed + row_number) % 2147483647) or 1
            params.numThreads = 1
            if AllChem.EmbedMolecule(mol, params) != 0: raise ValueError("ETKDG embedding failed")
            if AllChem.MMFFHasAllMoleculeParams(mol):
                optimization = AllChem.MMFFOptimizeMolecule(mol, maxIters=300)
                if optimization == -1: raise ValueError("MMFF forcefield setup failed")
                if optimization == 1: report_row["note"] = "MMFF max iterations reached; inspect geometry"
            elif AllChem.UFFHasAllMoleculeParams(mol):
                optimization = AllChem.UFFOptimizeMolecule(mol, maxIters=300)
                if optimization == -1: raise ValueError("UFF forcefield setup failed")
                if optimization == 1: report_row["note"] = "UFF max iterations reached; inspect geometry"
            else: raise ValueError("No MMFF/UFF parameters: curate molecule")
            mol.SetProp("_Name", name)
            mol.SetProp("compound_id", name)
            mol.SetProp("input_smiles", smiles)
            mol.SetProp("protonation_policy", "AS_SUPPLIED_SMILES")
            sdf_path = sdf_dir / f"{name}.sdf"
            writer = Chem.SDWriter(str(sdf_path))
            writer.write(mol); writer.close()
            test = Chem.SDMolSupplier(str(sdf_path), removeHs=False)
            check = test[0] if len(test) else None
            if check is None or check.GetNumHeavyAtoms() != heavy or check.GetNumConformers() != 1:
                sdf_path.unlink(missing_ok=True)
                raise ValueError("Saved SDF failed readback")
            report_row["status"] = "OK"
            report_row["sdf_file"] = str(sdf_path.relative_to(outdir)).replace("\\", "/")
            report_row["sdf_sha256"] = sha(sdf_path)
        except Exception as e:
            report_row["note"] = str(e)
        report.append(report_row)
    with (outdir / "prepare_manifest.csv").open("w", newline="", encoding="utf-8-sig") as f:
        w = csv.DictWriter(f, fieldnames=FIELDS); w.writeheader(); w.writerows(report)
    meta = dict(created_utc=datetime.now(timezone.utc).isoformat(), source_csv=str(csv_path), source_sha256=sha(csv_path), seed=seed, limit=limit, rdkit_version=rdBase.rdkitVersion, protonation_policy="AS_SUPPLIED_SMILES", successful=sum(r["status"] == "OK" for r in report), failed=sum(r["status"] != "OK" for r in report))
    (outdir / "preparation_metadata.json").write_text(json.dumps(meta, ensure_ascii=False, indent=2), encoding="utf-8")
    print(f"PREPARED {meta['successful']}/{len(report)} ; errors {meta['failed']} ; report {outdir / 'prepare_manifest.csv'}")
    if not meta["successful"]: raise RuntimeError("No valid molecules")
    return report

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--csv", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--seed", type=int, default=2026)
    parser.add_argument("--limit", type=int, default=0)
    a = parser.parse_args()
    prepare(a.csv, a.out, a.seed, a.limit)
if __name__ == "__main__": main()
