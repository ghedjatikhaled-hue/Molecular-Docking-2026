#!/usr/bin/env python3
"""Protein-aligned cross-docking QA for SDF poses in different receptor frames.

IMPORTANT: This does not execute docking and does not infer scientific validity.
Requires manually reviewed matching receptor chains and chemistry-consistent SDFs.
"""
import argparse
import json
import math
from pathlib import Path
from collections import OrderedDict
import numpy as np
from rdkit import Chem
from rdkit.Chem import rdMolAlign


def protein_ca(pdb_path, chain):
    """Return residue keyed CA coordinates; reject inconsistent duplicate coordinates."""
    result=OrderedDict()
    for line in Path(pdb_path).read_text(errors='replace').splitlines():
        if not line.startswith('ATOM  ') or len(line)<54 or line[12:16].strip()!='CA':
            continue
        if line[21].strip()!=chain or line[16].strip() not in ('','A'):
            continue
        key=(line[22:26].strip(),line[26:27].strip(),line[17:20].strip())
        try:xyz=np.array([float(line[i:i+8]) for i in (30,38,46)],dtype=float)
        except ValueError as e:raise ValueError('Non-numeric CA coordinates') from e
        if not np.isfinite(xyz).all():raise ValueError('Nonfinite CA coordinates')
        if key in result and not np.allclose(result[key],xyz,atol=0.002):
            raise ValueError(f'Conflicting CA entries {key}')
        result[key]=xyz
    if not result:raise ValueError(f'No CA atoms for chain {chain!r}')
    return result


def fit_transform(mobile,reference):
    """Find proper rotation R and translation t such that mobile @ R + t ~= reference."""
    x=np.asarray(mobile,float);y=np.asarray(reference,float)
    if x.shape!=y.shape or x.ndim!=2 or x.shape[1]!=3 or len(x)<3:
        raise ValueError('Need >=3 paired CA positions')
    if not (np.isfinite(x).all() and np.isfinite(y).all()):raise ValueError('Nonfinite coordinates')
    xc=x.mean(axis=0);yc=y.mean(axis=0)
    u,s,vt=np.linalg.svd((x-xc).T@(y-yc))
    if s[1]<1e-7:raise ValueError('Degenerate reference coordinates')
    d=np.sign(np.linalg.det(u@vt));r=u@np.diag([1.,1.,d])@vt
    t=yc-xc@r
    return r,t


def aligned_receptors(ref_pdb,mob_pdb,ref_chain='A',mob_chain='A',minimum_ca=20):
    ref=protein_ca(ref_pdb,ref_chain);mob=protein_ca(mob_pdb,mob_chain)
    # Matching residue number + insertion code + residue name is a conservative gate.
    common=sorted(set(ref)&set(mob))
    if len(common)<minimum_ca:
        raise ValueError(f'Only {len(common)} matching CA residues; inspect sequence alignment/numbering before cross-docking')
    a=np.array([ref[k] for k in common]);b=np.array([mob[k] for k in common])
    r,t=fit_transform(b,a)
    rms=float(np.sqrt(np.mean(np.sum((b@r+t-a)**2,axis=1))))
    return r,t,common,a,b,rms


def mols_from_sdf(ref_sdf,pose_sdf):
    ref=Chem.SDMolSupplier(str(ref_sdf),removeHs=True)
    poses=Chem.SDMolSupplier(str(pose_sdf),removeHs=True)
    if not ref or ref[0] is None:raise ValueError('Reference ligand SDF cannot be read')
    true=ref[0]
    if true.GetNumConformers()!=1:raise ValueError('Reference ligand lacks coordinates')
    pred=[]
    for i,m in enumerate(poses,1):
        if m is None:raise ValueError(f'Invalid SDF pose {i}')
        if m.GetNumConformers()!=1:raise ValueError(f'Pose {i} lacks coordinates')
        if Chem.MolToSmiles(m,isomericSmiles=True)!=Chem.MolToSmiles(true,isomericSmiles=True):
            raise ValueError(f'Pose {i} chemistry/stereochemistry differs from reference; review protonation and SDF bond orders')
        pred.append(m)
    if not pred:raise ValueError('No predicted poses')
    return true,pred


def move_molecule(mol,r,t):
    out=Chem.Mol(mol)
    conf=out.GetConformer()
    for i in range(out.GetNumAtoms()):
        point=np.array(conf.GetAtomPosition(i));point2=point@r+t
        conf.SetAtomPosition(i,tuple(float(a) for a in point2))
    return out


def crossdock_assessment(ref_pdb,mob_pdb,ref_sdf,pred_sdf,ref_chain='A',mob_chain='A',min_ca=20):
    r,t,common,a,b,protein_rms=aligned_receptors(ref_pdb,mob_pdb,ref_chain,mob_chain,min_ca)
    true,poses=mols_from_sdf(ref_sdf,pred_sdf)
    res=[]
    for rank,mol in enumerate(poses,1):
        moved=move_molecule(mol,r,t)
        val=float(rdMolAlign.CalcRMS(moved,true)) # in-place; NO ligand alignment
        if not math.isfinite(val):raise ValueError('Invalid ligand RMSD')
        res.append({'pose_rank':rank,'aligned_reference_frame_rmsd_A':round(val,4)})
    return {
        'status':'GEOMETRIC_QA_ONLY_NOT_DOCKING_VALIDATION',
        'reference_protein':str(ref_pdb),'mobile_protein':str(mob_pdb),
        'reference_ligand':str(ref_sdf),'predicted_ligand':str(pred_sdf),
        'matched_CA':len(common),'receptor_alignment_CA_RMSD_A':round(protein_rms,4),
        'pose_rank_1_RMSD_A':res[0]['aligned_reference_frame_rmsd_A'],
        'min_pose_RMSD_A':min(row['aligned_reference_frame_rmsd_A'] for row in res),
        'poses':res,
        'warnings':['Matched CA residues used exact residue number/insertion code/residue name. Inspect structural equivalence and missing loops.',
                    'Receptor structures aligned; ligand itself was NOT aligned independently.',
                    'Scores and per-pose chemical quality must be evaluated separately.',
                    'If receptor-binding pocket differs, RMSD does not alone establish transferability.']}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--ref-protein',required=True,type=Path)
    p.add_argument('--mobile-protein',required=True,type=Path)
    p.add_argument('--ref-ligand',required=True,type=Path)
    p.add_argument('--predicted-sdf',required=True,type=Path)
    p.add_argument('--ref-chain',default='A');p.add_argument('--mobile-chain',default='A')
    p.add_argument('--min-matched-ca',type=int,default=20)
    p.add_argument('--output',required=True,type=Path)
    a=p.parse_args()
    if not (3<=a.min_matched_ca<=10000):p.error('--min-matched-ca must be at least 3')
    for f in (a.ref_protein,a.mobile_protein,a.ref_ligand,a.predicted_sdf):
        if not f.is_file():p.error(f'Missing file: {f}')
    result=crossdock_assessment(a.ref_protein,a.mobile_protein,a.ref_ligand,a.predicted_sdf,a.ref_chain,a.mobile_chain,a.min_matched_ca)
    a.output.parent.mkdir(parents=True,exist_ok=True)
    a.output.write_text(json.dumps(result,ensure_ascii=False,indent=2),encoding='utf-8')
    print(json.dumps({'matched_CA':result['matched_CA'],'pose1_rmsd_A':result['pose_rank_1_RMSD_A'],'output':str(a.output)},ensure_ascii=False))

if __name__=='__main__':main()
