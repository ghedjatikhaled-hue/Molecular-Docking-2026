# -*- coding: utf-8 -*-
"""Receptor integrity QA v2 - chapter 03 (KHALED GHEDJATI).

Usage:
 python ch03_validate_receptor_v2.py --pdb receptorH.pdb --pdbqt receptor.pdbqt --output QA.txt

This checks file integrity and heavy-atom coordinate conservation, not scientific
protonation, missing loops, side-chain orientation or docking performance.
"""
import argparse
import math
from collections import Counter
from pathlib import Path

UNWANTED = {"STI", "HOH", "CL"}
BACKBONE = {"N", "CA", "C", "O"}
VALID_TYPES = {"A", "C", "N", "NA", "O", "OA", "S", "SA", "P", "F", "CL", "BR", "I", "HD", "H", "MG", "MN", "ZN", "CA", "FE", "CU", "SI", "B"}


def _parse_atom_line(line, path, index, is_pdbqt=False):
    if len(line) < 54:
        raise ValueError(f"{path}:{index}: short ATOM/HETATM record")
    try:
        xyz = tuple(float(line[p:p + 8]) for p in (30, 38, 46))
    except ValueError as exc:
        raise ValueError(f"{path}:{index}: invalid XYZ: {exc}") from exc
    if not all(math.isfinite(v) for v in xyz):
        raise ValueError(f"{path}:{index}: non-finite XYZ")
    atom = line[12:16].strip()
    res = line[17:20].strip().upper()
    chain = (line[21:22].strip() or "?")
    num = line[22:26].strip()
    icode = line[26:27].strip()
    altloc = line[16:17].strip()
    if not atom or not res or not num:
        raise ValueError(f"{path}:{index}: missing atom/residue identifier")
    tokens = line.split()
    if is_pdbqt:
        if len(tokens) < 3:
            raise ValueError(f"{path}:{index}: PDBQT record incomplete")
        typ = tokens[-1].upper()
        if typ not in VALID_TYPES:
            raise ValueError(f"{path}:{index}: unsupported PDBQT atom type {typ!r}")
        try:
            charge = float(tokens[-2])
        except (ValueError, IndexError) as exc:
            raise ValueError(f"{path}:{index}: non-numeric PDBQT charge") from exc
        if not math.isfinite(charge):
            raise ValueError(f"{path}:{index}: non-finite PDBQT charge")
        element = {"A": "C", "NA": "N", "OA": "O", "SA": "S", "HD": "H"}.get(typ, typ)
    else:
        element = line[76:78].strip().upper() if len(line) >= 78 else ""
        if not element:
            # A PDB without element field needs manual review, especially CA/CL.
            element = "H" if atom.startswith("H") or atom[0].isdigit() and "H" in atom else atom[0].upper()
        charge = None
    return {"atom": atom, "res": res, "chain": chain, "num": num,
            "icode": icode, "altloc": altloc, "element": element,
            "charge": charge, "xyz": xyz,
            "key": (chain, num, icode, res, atom)}


def read_atoms(path, pdbqt=False):
    atoms = []
    if not path.is_file():
        raise ValueError(f"missing file: {path}")
    for i, line in enumerate(path.read_text(encoding="utf-8", errors="replace").splitlines(), 1):
        if line.startswith(("ATOM  ", "HETATM")):
            atoms.append(_parse_atom_line(line, path, i, pdbqt))
    if not atoms:
        raise ValueError(f"no ATOM/HETATM records: {path}")
    return atoms


def evaluate(pdb=None, pdbqt=None, tolerance=0.02):
    checks, warnings, metrics = [], [], {}
    def check(name, ok, detail):
        checks.append((name, bool(ok), detail))
    source = None
    dest = None
    if pdb is not None:
        try:
            source = read_atoms(pdb)
            residues = {}
            for a in source:
                if a["element"] != "H" and a["res"] not in UNWANTED:
                    residues.setdefault((a["chain"], a["num"], a["icode"], a["res"]), set()).add(a["atom"])
            missing = [(r, sorted(BACKBONE - names)) for r, names in residues.items() if not BACKBONE <= names]
            dup = [k for k, n in Counter(a["key"] for a in source).items() if n > 1]
            metrics["pdb_atom_count"] = len(source)
            metrics["pdb_hydrogens"] = sum(a["element"] == "H" for a in source)
            metrics["pdb_residues"] = len(residues)
            check("pdb_nontrivial", len(source) > 500 and len(residues) > 50, f"atoms={len(source)}; residues={len(residues)}")
            check("pdb_explicit_H", metrics["pdb_hydrogens"] > 0, f"H={metrics['pdb_hydrogens']}")
            check("pdb_only_chain_A", {a["chain"] for a in source} == {"A"}, "chains=" + str(sorted({a['chain'] for a in source})))
            check("pdb_no_nonreceptor_species", not any(a["res"] in UNWANTED for a in source), "STI/HOH/CL absent")
            check("pdb_observed_backbone_complete", not missing, f"incomplete observed residues: {missing[:8]}")
            check("pdb_altloc_resolved", not any(a["altloc"] for a in source), "no alternate locations")
            check("pdb_unique_atom_ids", not dup, f"duplicate identifiers: {dup[:5]}")
            warnings.append("PDB integrity does NOT detect absent crystallographic loops or validate pH/protonation.")
            if metrics["pdb_hydrogens"] < len(residues):
                warnings.append("Hydrogen count is low relative to residue count; check completeness manually.")
        except ValueError as exc:
            check("pdb_parse", False, str(exc))
    if pdbqt is not None:
        try:
            dest = read_atoms(pdbqt, pdbqt=True)
            dup = [k for k, n in Counter(a["key"] for a in dest).items() if n > 1]
            metrics["pdbqt_atom_count"] = len(dest)
            check("pdbqt_nontrivial", len(dest) > 500, f"atoms={len(dest)}")
            check("pdbqt_only_chain_A", {a["chain"] for a in dest} == {"A"}, str(sorted({a['chain'] for a in dest})))
            check("pdbqt_no_nonreceptor_species", not any(a["res"] in UNWANTED for a in dest), "STI/HOH/CL absent")
            check("pdbqt_unique_atom_ids", not dup, f"duplicate identifiers: {dup[:5]}")
            check("pdbqt_atom_types_and_charges", True, "every atom has a supported type and finite numeric charge")
        except ValueError as exc:
            check("pdbqt_parse", False, str(exc))
    if source is not None and dest is not None:
        left = {a["key"]: a for a in source if a["element"] != "H"}
        right = {a["key"]: a for a in dest if a["element"] != "H"}
        common = left.keys() & right.keys()
        missing_in_qt = sorted(left.keys() - right.keys())
        extra_in_qt = sorted(right.keys() - left.keys())
        check("heavy_atom_identity_conserved", not missing_in_qt and not extra_in_qt, f"missing={len(missing_in_qt)}, extra={len(extra_in_qt)}")
        element_diff = [k for k in common if left[k]["element"] != right[k]["element"]]
        check("heavy_elements_conserved", not element_diff, f"element mismatch={len(element_diff)}")
        delta = [math.dist(left[k]["xyz"], right[k]["xyz"]) for k in common]
        maxdelta = max(delta, default=float("inf"))
        metrics["max_heavy_atom_displacement_angstrom"] = maxdelta
        check("heavy_coordinates_conserved", bool(common) and maxdelta <= tolerance,
              f"max displacement={maxdelta:.4f} A, tolerance={tolerance:.3f} A")
    return checks, warnings, metrics


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pdb", type=Path)
    ap.add_argument("--pdbqt", type=Path)
    ap.add_argument("--output", type=Path)
    ap.add_argument("--tolerance", type=float, default=0.02)
    a = ap.parse_args()
    if not (a.pdb or a.pdbqt):
        ap.error("Provide --pdb and/or --pdbqt")
    checks, warnings, metrics = evaluate(a.pdb, a.pdbqt, a.tolerance)
    result = "PASS" if checks and all(ok for _, ok, _ in checks) else "FAIL"
    lines = ["CH03 RECEPTOR QA v2", "Scientific validation: NOT PERFORMED",
             "Tests: file identity, elements, finite coordinates, finite partial charges, chain/residues",
             *[f"{'PASS' if ok else 'FAIL'} | {name} | {why}" for name, ok, why in checks],
             *[f"WARN | {w}" for w in warnings],
             *[f"METRIC | {k} = {v}" for k, v in metrics.items()],
             f"TECHNICAL RESULT: {result}"]
    report = "\n".join(lines) + "\n"
    print(report)
    if a.output:
        a.output.parent.mkdir(parents=True, exist_ok=True)
        a.output.write_text(report, encoding="utf-8")
    return 0 if result == "PASS" else 2

if __name__ == "__main__":
    raise SystemExit(main())
