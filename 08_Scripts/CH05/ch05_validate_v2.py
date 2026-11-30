#!/usr/bin/env python3
"""Chapter 05 reproducibility QA (NOT crystallographic RMSD validation).

Requires the RDKit installed in the docking_book conda environment.
Run with --help for all arguments. Never modifies input files.
"""
import argparse
import math
import re
import sys
from pathlib import Path
from rdkit import Chem

VINA_REMARK = re.compile(r'^REMARK\s+VINA\s+RESULT\s*:\s*(-?\d+(?:\.\d+)?)', re.M)


def load_box(path):
    box = {}
    for line in path.read_text(encoding='utf-8-sig').splitlines():
        line = line.split('#', 1)[0].strip()
        if not line or '=' not in line:
            continue
        key, value = [part.strip() for part in line.split('=', 1)]
        if key in ('center_x', 'center_y', 'center_z', 'size_x', 'size_y', 'size_z'):
            box[key] = float(value)
    missing = set(('center_x', 'center_y', 'center_z', 'size_x', 'size_y', 'size_z')) - set(box)
    if missing:
        raise ValueError('Grid settings absent: ' + ', '.join(sorted(missing)))
    if any(not math.isfinite(v) for v in box.values()):
        raise ValueError('Grid settings contain NaN or infinity.')
    if any(box['size_' + ax] <= 0 for ax in 'xyz'):
        raise ValueError('All grid sizes must be positive.')
    return box


def atom_count(path):
    """Check coordinates, charges and atom types in PDBQT (technical only)."""
    text = path.read_text(encoding='utf-8', errors='replace')
    lines = [line for line in text.splitlines() if line.startswith(('ATOM  ', 'HETATM'))]
    for number, line in enumerate(lines, 1):
        if len(line) < 78:
            raise ValueError(f'PDBQT atom line {number} too short for charge/type field')
        try:
            xyz = [float(line[i:i + 8]) for i in (30, 38, 46)]
            charge = float(line[70:76])
        except ValueError as exc:
            raise ValueError(f'PDBQT bad coordinate/charge at atom line {number}') from exc
        if not all(math.isfinite(v) for v in (*xyz, charge)):
            raise ValueError(f'PDBQT non-finite coordinate/charge at atom line {number}')
        if not line[77:].strip():
            raise ValueError(f'PDBQT empty AutoDock type at atom line {number}')
    return len(lines), text


def sdf_coordinates(path):
    mols = Chem.SDMolSupplier(str(path), removeHs=False)
    if not mols or mols[0] is None:
        raise ValueError('Cannot read first molecule from SDF.')
    mol = mols[0]
    if mol.GetNumConformers() < 1:
        raise ValueError('SDF contains no 3D conformer.')
    pos = mol.GetConformer().GetPositions()
    coords = [tuple(map(float, pos[a.GetIdx()])) for a in mol.GetAtoms() if a.GetAtomicNum() > 1]
    if not coords:
        raise ValueError('No heavy atoms found in SDF.')
    if any(not math.isfinite(v) for xyz in coords for v in xyz):
        raise ValueError('SDF contains non-finite heavy-atom coordinate.')
    return coords


def check_box(coords, box):
    inside = []
    for x, y, z in coords:
        inside.append(all(abs(v - box['center_' + a]) <= box['size_' + a] / 2.0
                          for v, a in zip((x, y, z), 'xyz')))
    return sum(inside), len(inside)


def write_report(path, lines):
    report = '\n'.join(lines) + '\n'
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(report, encoding='utf-8')
    print(report)


def main():
    ap = argparse.ArgumentParser(description='Check 1IEP redocking inputs and docking output; NOT native-reference RMSD.')
    ap.add_argument('--receptor', type=Path, required=True)
    ap.add_argument('--ligand', type=Path, required=True)
    ap.add_argument('--native-sdf', type=Path, required=True)
    ap.add_argument('--config', type=Path, required=True)
    ap.add_argument('--dock', type=Path, help='Docked PDBQT; omit for preflight check.')
    ap.add_argument('--poses-sdf', type=Path, help='Exported multi-pose SDF, optional.')
    ap.add_argument('--report', type=Path, required=True)
    args = ap.parse_args()
    out = ['CHAPTER 05 / VINA REDOCKING QUALITY ASSURANCE',
           'Scope: file validity, grid coverage and run-output structure ONLY.',
           'Crystallographic redocking RMSD is assessed in Chapter 06.']
    fatal = []
    inputs = [('Receptor PDBQT', args.receptor), ('Ligand PDBQT', args.ligand),
              ('Native/reference ligand SDF', args.native_sdf), ('Grid config', args.config)]
    if args.dock is not None:
        inputs.append(('Docked output PDBQT', args.dock))
    if args.poses_sdf is not None:
        inputs.append(('Exported poses SDF', args.poses_sdf))
    for label, path in inputs:
        if not path.is_file() or path.stat().st_size <= 0:
            fatal.append(f'MISSING/EMPTY: {label}: {path}')
        else:
            out.append(f'FOUND: {label} ({path.stat().st_size} bytes)')
    if fatal:
        out.extend(fatal)
        out.append('TECHNICAL RESULT: FAIL')
        write_report(args.report, out)
        return 2
    try:
        rec_atoms, rec_txt = atom_count(args.receptor)
        lig_atoms, lig_txt = atom_count(args.ligand)
        out.append(f'PDBQT atoms: receptor={rec_atoms}, ligand={lig_atoms}')
        if rec_atoms <= 0 or lig_atoms <= 0:
            fatal.append('No coordinate ATOM/HETATM records in receptor or ligand PDBQT.')
        if 'ROOT' not in lig_txt or 'TORSDOF' not in lig_txt:
            fatal.append('Ligand PDBQT seems to lack ROOT/TORSDOF data; check Meeko export.')
        box = load_box(args.config)
        for axis in 'xyz':
            low = box['center_' + axis] - box['size_' + axis] / 2
            high = box['center_' + axis] + box['size_' + axis] / 2
            out.append(f'Grid {axis.upper()} range: {low:.3f} to {high:.3f} A')
        coords = sdf_coordinates(args.native_sdf)
        n_inside, n_total = check_box(coords, box)
        out.append(f'Native ligand HEAVY atoms inside grid: {n_inside}/{n_total}')
        if n_inside != n_total:
            fatal.append('Not all heavy atoms of native SDF are within the declared search box.')
        if args.dock is not None:
            dock_atoms, dock_text = atom_count(args.dock)
            scores = [float(s) for s in VINA_REMARK.findall(dock_text)]
            model_count = len(re.findall(r'^MODEL\s+', dock_text, flags=re.M))
            out.append(f'Docked PDBQT atoms (across poses): {dock_atoms}')
            out.append(f'Docked models: {model_count}, scored models: {len(scores)}')
            if scores:
                out.append('Vina affinity for first pose (kcal/mol): %.3f' % scores[0])
            if not scores or dock_atoms <= 0:
                fatal.append('Docked output has no readable Vina score or coordinate atoms.')
            if model_count and len(scores) != model_count:
                fatal.append('Number of scores differs from number of MODEL records.')
            if any(not math.isfinite(x) for x in scores):
                fatal.append('Nonfinite Vina scores.')
            if re.search(r'^REMARK\s+VINA\s+RESULT\s*:', dock_text, flags=re.M) and not scores:
                fatal.append('Vina score remark is present but not parseable.')
        if args.poses_sdf is not None:
            suppl = Chem.SDMolSupplier(str(args.poses_sdf), removeHs=False)
            mols = list(suppl)
            valid = sum(1 for mol in mols if mol is not None)
            out.append(f'Exported SDF poses: {len(mols)}; readable={valid}')
            if valid == 0 or valid != len(mols):
                fatal.append('Empty, malformed or partially unreadable SDF export.')
            if args.dock is not None:
                exp_count = model_count if model_count else len(scores)
                if valid != exp_count:
                    fatal.append(f'Exported SDF count={valid} differs from PDBQT scored model count={exp_count}.')
            for mol in mols:
                if mol is None or not mol.GetNumConformers():
                    continue
                if any(not math.isfinite(v) for xyz in mol.GetConformer().GetPositions() for v in xyz):
                    fatal.append('Exported SDF has nonfinite coordinates.')
                    break
    except Exception as exc:
        fatal.append(f'ERROR: {type(exc).__name__}: {exc}')
    out.extend(fatal)
    out.append('TECHNICAL RESULT: ' + ('FAIL' if fatal else 'PASS'))
    out.append('IMPORTANT: PASS does not prove the docking pose matches the crystal; compute reference RMSD in Ch06.')
    write_report(args.report, out)
    return 2 if fatal else 0


if __name__ == '__main__':
    sys.exit(main())
