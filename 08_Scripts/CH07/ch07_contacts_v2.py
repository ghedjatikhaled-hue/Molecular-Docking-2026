#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Molecular Docking Book, Chapter 07.
Heavy-atom PROXIMITY analysis only (NOT a hydrogen-bond classifier).
Requires RDKit, numpy, scipy from docking_book conda environment.
Example from activated Windows Miniforge Prompt:
python ch07_contacts.py --protein 1IEP_chainA_raw_unprepared.pdb --reference-sdf 1iep_ligand_official.sdf --native-pdb 1IEP_native_STI_A201_reference.pdb --poses-sdf imatinib_redocked.sdf --output-dir output
"""
from __future__ import annotations
import argparse
import csv
from collections import Counter, defaultdict
import math
import hashlib
from pathlib import Path
import sys
import numpy as np
from rdkit import Chem
from scipy.optimize import linear_sum_assignment


def read_pdb_atoms(path: Path, *, protein: bool):
    atoms=[]
    seen=set()
    for ln, line in enumerate(path.read_text(encoding='utf-8', errors='replace').splitlines(), 1):
        if line[:6].strip() not in ('ATOM','HETATM'): continue
        if protein and line[:6].strip() != 'ATOM': continue
        if not protein and (line[17:20].strip(),line[21:22].strip(),line[22:26].strip()) != ('STI','A','201'): continue
        if line[21:22] != 'A': continue
        if line[16:17].strip() not in ('','A'): continue
        atomname=line[12:16].strip()
        element=line[76:78].strip().upper()
        if not element:
            # Standard PDB atom names are unambiguous for protein C/N/O/S/P.
            element=atomname.lstrip('0123456789')[0:1].upper()
        if element in ('H','D'): continue
        key=(line[21:22],line[22:26],line[26:27],atomname)
        if key in seen: continue
        try: xyz=np.array([float(line[i:i+8]) for i in (30,38,46)],dtype=float)
        except ValueError: raise ValueError(f'Bad PDB coordinates at {path}:{ln}')
        if not np.isfinite(xyz).all(): raise ValueError('Nonfinite PDB coordinate')
        atoms.append(dict(chain='A',resno=line[22:26].strip(),icode=line[26:27].strip(),
                          resname=line[17:20].strip(),atom=atomname,element=element,xyz=xyz))
        seen.add(key)
    if not atoms: raise ValueError(f'No usable {"protein" if protein else "native STI"} atoms in {path}')
    return atoms


def read_sdf(path: Path):
    sup=Chem.SDMolSupplier(str(path),removeHs=False,sanitize=True)
    mols=[]
    for idx,mol in enumerate(sup,1):
        if mol is None or not mol.GetNumConformers(): raise ValueError(f'Invalid SDF record {idx}: {path}')
        mol=Chem.RemoveHs(mol)
        if mol.GetNumAtoms()<2: raise ValueError(f'Too few ligand heavy atoms in {path}')
        if not np.isfinite(mol.GetConformer().GetPositions()).all():
            raise ValueError(f'Nonfinite SDF coordinates at record {idx}: {path}')
        mols.append(mol)
    if not mols: raise ValueError(f'Empty SDF: {path}')
    return mols


def ligand_atoms(mol):
    conf=mol.GetConformer()
    coords=np.asarray(conf.GetPositions(),dtype=float)
    if not np.isfinite(coords).all():
        raise ValueError('Ligand coordinates contain NaN/infinity')
    return [dict(atom=f'L{at.GetIdx()+1}',element=at.GetSymbol().upper(),xyz=coords[at.GetIdx()]) for at in mol.GetAtoms()]


def check_crystal_frame(native, lig, tolerance=0.25):
    if len(native)!=len(lig) or Counter(a['element'] for a in native)!=Counter(a['element'] for a in lig):
        raise ValueError('Reference SDF and native STI PDB have different heavy-atom inventories')
    mat=np.full((len(native),len(lig)),1e6)
    for i,a in enumerate(native):
        for j,b in enumerate(lig):
            if a['element']==b['element']: mat[i,j]=np.linalg.norm(a['xyz']-b['xyz'])
    rows,cols=linear_sum_assignment(mat)
    worst=float(mat[rows,cols].max())
    if worst>tolerance: raise ValueError(f'CRYSTAL FRAME MISMATCH: max matched displacement {worst:.3f} A > {tolerance} A; do not realign the poses')
    return worst


def analyze(protein,ligand,cutoff):
    pxyz=np.stack([a['xyz'] for a in protein]); lxyz=np.stack([a['xyz'] for a in ligand])
    distances=np.sqrt(((pxyz[:,None,:]-lxyz[None,:,:])**2).sum(axis=2))
    hits=np.argwhere(distances<=cutoff)
    pairs=[]
    per_res={}
    for p,l in hits:
        pa=protein[p];la=ligand[l]; d=float(distances[p,l]); k=(pa['chain'],pa['resno'],pa['icode'],pa['resname'])
        pairs.append(dict(chain=pa['chain'],residue_number=pa['resno'],residue_name=pa['resname'],protein_atom=pa['atom'],
                          ligand_atom=la['atom'],ligand_element=la['element'],distance_A=f'{d:.3f}'))
        if k not in per_res or d<per_res[k][0]: per_res[k]=(d,pa['atom'],la['atom'])
    rows=[]
    for k, (dist, pa, la) in sorted(per_res.items(),key=lambda v:(v[0][0],int(v[0][1]) if v[0][1].isdigit() else v[0][1])):
        chain,num,icode,name=k
        rows.append(dict(chain=chain,residue_number=num,residue_name=name,closest_distance_A=f'{dist:.3f}',protein_atom=pa,ligand_atom=la))
    return rows, pairs


def save_csv(path,items,fields):
    with path.open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows(items)


def self_test():
    p=[dict(chain='A',resno='10',icode='',resname='GLY',atom='CA',element='C',xyz=np.array([0.,0.,0.])),
       dict(chain='A',resno='11',icode='',resname='SER',atom='OG',element='O',xyz=np.array([10.,0.,0.]))]
    l=[dict(atom='L1',element='C',xyz=np.array([3.,0.,0.]))]
    near,pairs=analyze(p,l,4.0)
    assert len(near)==len(pairs)==1 and near[0]['residue_number']=='10'
    assert abs(float(near[0]['closest_distance_A'])-3)<1e-7
    assert len(analyze(p,l,2.0)[0])==0
    print('SELF_TEST_PASS: cutoff and nearest-residue reporting')


def run(args):
    for p in [args.protein,args.reference_sdf,args.native_pdb,args.poses_sdf]:
        if not p.is_file(): raise FileNotFoundError(p)
    protein=read_pdb_atoms(args.protein,protein=True)
    native=read_pdb_atoms(args.native_pdb,protein=False)
    reference_mols=read_sdf(args.reference_sdf)
    dock_mols=read_sdf(args.poses_sdf)
    if len(reference_mols)!=1: raise ValueError('Reference SDF should contain exactly one molecule')
    if args.pose_index<1 or args.pose_index>len(dock_mols): raise ValueError('Requested pose index is unavailable')
    ref=reference_mols[0]; pose=dock_mols[args.pose_index-1]
    if Chem.MolToSmiles(ref,isomericSmiles=True) != Chem.MolToSmiles(pose,isomericSmiles=True):
        raise ValueError('Native and docked ligands differ chemically; revisit Chapters 04/06')
    nat_lig=ligand_atoms(ref); dock_lig=ligand_atoms(pose)
    frame=check_crystal_frame(native,nat_lig)
    validation_status='NOT CHECKED - proximity is exploratory, NOT validated binding'
    if args.rmsd_csv:
        with args.rmsd_csv.open(encoding='utf-8-sig',newline='') as handle:
            records=list(csv.DictReader(handle))
        matches=[r for r in records if int(r['pose'])==args.pose_index]
        if len(matches)!=1 or not matches[0].get('rmsd_to_crystal_A'):
            raise ValueError('RMSD CSV missing selected pose or required RMSD field')
        rmsd=float(matches[0]['rmsd_to_crystal_A'])
        if not math.isfinite(rmsd) or rmsd<0:
            raise ValueError('RMSD CSV has invalid value')
        validation_status=f'RMSD table for selected pose: {rmsd:.4f} A; review CH06 thresholds and provenance'
    native_res,native_pairs=analyze(protein,nat_lig,args.cutoff)
    dock_res,dock_pairs=analyze(protein,dock_lig,args.cutoff)
    out=args.output_dir;out.mkdir(parents=True,exist_ok=True)
    # Export exactly the chosen pose for unambiguous viewing in ChimeraX.
    single=out/'ch07_selected_pose.sdf'
    writer=Chem.SDWriter(str(single))
    writer.write(pose)
    writer.close()
    sfields=['chain','residue_number','residue_name','closest_distance_A','protein_atom','ligand_atom']
    pfields=['chain','residue_number','residue_name','protein_atom','ligand_atom','ligand_element','distance_A']
    save_csv(out/'ch07_native_residue_proximities.csv',native_res,sfields)
    save_csv(out/'ch07_docked_residue_proximities.csv',dock_res,sfields)
    save_csv(out/'ch07_native_atom_pairs.csv',native_pairs,pfields)
    save_csv(out/'ch07_docked_atom_pairs.csv',dock_pairs,pfields)
    key=lambda row:(row['chain'],row['residue_number'],row['residue_name'])
    nmap={key(r):r for r in native_res};dmap={key(r):r for r in dock_res}
    comp=[]
    for k in sorted(set(nmap)|set(dmap),key=lambda x:(x[0],int(x[1]) if x[1].isdigit() else x[1],x[2])):
        n=nmap.get(k);d=dmap.get(k)
        comp.append(dict(chain=k[0],residue_number=k[1],residue_name=k[2],
                         native_within_cutoff='yes' if n else 'no',docked_within_cutoff='yes' if d else 'no',
                         native_min_A=n['closest_distance_A'] if n else '',docked_min_A=d['closest_distance_A'] if d else ''))
    save_csv(out/'ch07_residue_comparison.csv',comp,
             ['chain','residue_number','residue_name','native_within_cutoff','docked_within_cutoff','native_min_A','docked_min_A'])
    report=[
        'CHAPTER 07 | STRUCTURAL PROXIMITY ONLY - NOT CHEMICAL INTERACTION CLASSIFICATION',
        f'Protein: {args.protein}',f'Native crystal SDF: {args.reference_sdf}',
        f'Crystal PDB: {args.native_pdb}',f'Docked SDF: {args.poses_sdf}',
        f'Pose chosen (1-based record order): {args.pose_index} / {len(dock_mols)}',
        f'Cutoff: {args.cutoff:.2f} A; heavy atom center-center distances',
        f'Crystal coordinate compatibility check: PASS; max displacement={frame:.3f} A',
        f'Protein heavy atoms: {len(protein)}; ligand heavy atoms: {len(nat_lig)}',
        f'Native nearby residues: {len(native_res)}; docked nearby residues: {len(dock_res)}',
        f'Validation status: {validation_status}',
        f'Native nearby atom pairs: {len(native_pairs)}; docked nearby atom pairs: {len(dock_pairs)}',
        f'Shared nearby residues: {len(set(nmap)&set(dmap))}',
        'DO NOT call every contact a hydrogen bond, hydrophobic bond or stabilizing interaction.',
        'For H-bond identity/direction/angles use ChimeraX and/or PLIP with protonation review.',
        'Use Chapter 06 crystal RMSD before interpreting pose as validated.',
        'No automatic alignment, RMSD adjustment, or protein modification performed.'
    ]
    (out/'ch07_report.txt').write_text('\n'.join(report)+'\n',encoding='utf-8')
    print('CH07_OK: proximity tables produced (NOT interaction types)')
    print('\n'.join(report[6:14]))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--self-test',action='store_true')
    p.add_argument('--protein',type=Path)
    p.add_argument('--native-pdb',type=Path)
    p.add_argument('--reference-sdf',type=Path)
    p.add_argument('--poses-sdf',type=Path)
    p.add_argument('--output-dir',type=Path)
    p.add_argument('--pose-index',type=int,default=1)
    p.add_argument('--rmsd-csv',type=Path,help='Optional CH06 RMSD report CSV for selected pose; does not validate chemistry by itself')
    p.add_argument('--cutoff',type=float,default=4.0)
    args=p.parse_args()
    if args.self_test: self_test();return
    if not all((args.protein,args.native_pdb,args.reference_sdf,args.poses_sdf,args.output_dir)):
        p.error('Provide --protein --native-pdb --reference-sdf --poses-sdf --output-dir')
    if not math.isfinite(args.cutoff) or not 0<args.cutoff<=10: p.error('cutoff must be finite and in (0, 10] A')
    run(args)

if __name__=='__main__':
    try:main()
    except Exception as exc:
        print(f'CH07_ERROR: {exc}',file=sys.stderr)
        sys.exit(1)
