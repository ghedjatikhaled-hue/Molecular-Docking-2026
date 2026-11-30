#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Scientific Revision chapter 09. Validates pose correspondence before comparisons.

Technical QA is NOT validation of docking energetics or experimental binding.
Requires RDKit and NumPy (SciPy is optional for efficient element-wise mapping).
"""
from __future__ import annotations
import argparse, collections, csv, hashlib, json, math, re, sys
from pathlib import Path
import numpy as np
from rdkit import Chem
try:
    from scipy.optimize import linear_sum_assignment
except ImportError:
    linear_sum_assignment = None

CENTER=(15.190,53.903,16.917); SIZE=(20.0,20.0,20.0)
KEYS=('center_x','center_y','center_z','size_x','size_y','size_z')
ELEMENT_BY_TYPE={'A':'C','C':'C','N':'N','NA':'N','O':'O','OA':'O','S':'S','SA':'S','F':'F','CL':'Cl','BR':'Br','I':'I','P':'P','H':'H','HD':'H','HS':'H'}
ATOM_PREFIX=('ATOM  ','HETATM')

class QualityError(ValueError): pass

def required(p,what):
    p=Path(p)
    if not p.is_file() or p.stat().st_size==0: raise QualityError(f'{what} missing or empty: {p}')
    return p

def digest(p):
    h=hashlib.sha256()
    with Path(p).open('rb') as f:
        for b in iter(lambda:f.read(1<<19),b''):h.update(b)
    return h.hexdigest()

def box_values(p):
    found={}
    for raw in required(p,'grid').read_text(encoding='utf-8-sig').splitlines():
        s=raw.split('#')[0].strip()
        if not s or '=' not in s: continue
        k,v=(x.strip() for x in s.split('=',1))
        if k not in KEYS: continue
        if k in found: raise QualityError(f'duplicate grid key: {k}')
        try: found[k]=float(v)
        except ValueError: raise QualityError(f'non-numeric grid value for {k}')
    if set(found)!=set(KEYS) or not all(math.isfinite(v) for v in found.values()) or min(found[k] for k in KEYS[3:])<=0:
        raise QualityError(f'invalid grid values: {found}')
    return tuple(found[k] for k in KEYS)

def parse_atom(line):
    if len(line)<56:raise QualityError(f'truncated PDBQT atom: {line}')
    try:
        coord=np.array([float(line[i:i+8]) for i in (30,38,46)])
        charge=float(line.split()[-2]); typ=line.split()[-1].upper()
    except (IndexError,ValueError) as e: raise QualityError(f'cannot read coordinates, charge, type: {line[:85]}') from e
    if not np.isfinite(coord).all() or not math.isfinite(charge):raise QualityError('nonfinite charge or coordinates')
    if typ not in ELEMENT_BY_TYPE:raise QualityError(f'unknown atom type {typ}')
    element=ELEMENT_BY_TYPE[typ]
    return (element,coord,charge,line[21:22].strip(),line[22:26].strip(),line[17:20].strip())

def parse_receptor(p):
    atom=[parse_atom(x) for x in required(p,'receptor PDBQT').read_text(encoding='utf-8',errors='replace').splitlines() if x.startswith(ATOM_PREFIX)]
    if not atom:raise QualityError('receptor has no atoms')
    return [a for a in atom if a[0]!='H']

def parse_ligand_pdbqt(p):
    lines=required(p,'ligand PDBQT').read_text(encoding='utf-8',errors='replace').splitlines()
    if not any(x.startswith('ROOT') for x in lines) or not any(x.startswith('TORSDOF') for x in lines):
        raise QualityError('ligand lacks ROOT/TORSDOF')
    result=[parse_atom(x) for x in lines if x.startswith(ATOM_PREFIX)]
    if len([a for a in result if a[0]!='H'])!=39: raise QualityError('ligand must contain 39 heavy atoms')
    return result

def parse_vina_poses(p):
    text=required(p,'Vina docked PDBQT').read_text(encoding='utf-8',errors='replace').splitlines()
    poses=[]; active=False; current=[]; score=None; expected=1
    for line in text:
        s=line.strip()
        if line.startswith('MODEL'):
            if active:raise QualityError('nested MODEL in Vina output')
            fields=s.split()
            if len(fields)!=2 or fields[1]!=str(expected): raise QualityError(f'wrong MODEL rank at {s}, expected {expected}')
            active=True;score=None;current=[]
        elif s.startswith('REMARK VINA RESULT:'):
            if not active or score is not None: raise QualityError('score outside a model or duplicate score')
            ss=s.split()
            if len(ss)<4:raise QualityError('bad Vina score line')
            try: score=float(ss[3])
            except ValueError as ex:raise QualityError('nonnumeric score') from ex
            if not math.isfinite(score):raise QualityError('nonfinite Vina score')
        elif line.startswith(ATOM_PREFIX):
            if not active:raise QualityError('atom outside MODEL')
            a=parse_atom(line)
            if a[0]!='H':current.append(a)
        elif s.startswith('ENDMDL'):
            if not active or score is None or len(current)!=39: raise QualityError('incomplete docked MODEL or heavy count != 39')
            poses.append({'rank':expected,'score':score,'atoms':current});expected+=1;active=False;current=[];score=None
    if active:raise QualityError('Vina model has no ENDMDL')
    if not poses: raise QualityError('Vina file has no complete MODEL/ENDMDL poses')
    return poses

def compare_pose_geometry(ref_atoms, mol, tolerance=0.035):
    """Match heavy atoms BY ELEMENT and absolute coordinates; no alignment.
    Handles reorder during PDBQT <-> SDF export and rejects swapped poses.
    """
    if mol is None or mol.GetNumConformers()!=1:raise QualityError('unreadable or missing SDF 3D pose')
    heavy=[(a.GetSymbol(),np.array(mol.GetConformer().GetAtomPosition(a.GetIdx()))) for a in mol.GetAtoms() if a.GetAtomicNum()>1]
    if len(heavy)!=len(ref_atoms):raise QualityError('SDF vs PDBQT heavy atom count mismatch')
    c1=collections.Counter(a[0] for a in ref_atoms)
    c2=collections.Counter(e for e,_ in heavy)
    if c1!=c2:raise QualityError(f'element inventory changed: PDBQT={c1} SDF={c2}')
    maxdev=0.0
    for elem in c1:
        x=np.array([a[1] for a in ref_atoms if a[0]==elem]); y=np.array([v for e,v in heavy if e==elem])
        if not np.isfinite(y).all():raise QualityError('SDF pose has nonfinite coordinates')
        ds=np.linalg.norm(x[:,None,:]-y[None,:,:],axis=2)
        if linear_sum_assignment is not None:
            row,col=linear_sum_assignment(ds); d=ds[row,col]
        else:
            # deterministic backtracking for small point cloud, avoids large-dependency requirement
            used=set();dist=[]
            for i in range(len(x)):
                choice=sorted([(float(ds[i,j]),j) for j in range(len(y)) if j not in used])[0]
                used.add(choice[1]); dist.append(choice[0])
            d=np.array(dist)
        maxdev=max(maxdev,float(np.max(d)))
    if maxdev>tolerance:raise QualityError(f'PDBQT/SDF pose mismatch max coordinate delta {maxdev:.3f} A > {tolerance} A')
    return maxdev

def load_sdf(p):
    s=Chem.SDMolSupplier(str(required(p,'docked SDF')),removeHs=False,sanitize=True)
    mols=list(s)
    if not mols or any(m is None for m in mols):raise QualityError('docked SDF has zero or unreadable molecules')
    return mols

def redocking_gate(path):
    if not path.is_file():return (False,'CH06 redocking report missing')
    text=path.read_text(encoding='utf-8',errors='replace')
    m=re.search(r'TOP-RANKED POSE #1: RMSD = ([\d.]+) A; within cutoff = (YES|NO)',text)
    if not m:return (False,'CH06 redocking report cannot be parsed')
    v=float(m.group(1))
    # independently check threshold, not just trust yes/no
    if not math.isfinite(v) or (m.group(2)=='YES')!=(v<=2.0):return (False,'CH06 RMSD report inconsistent')
    return (v<=2.0, f'CH06 top-ranked pose RMSD = {v:.3f} A (illustrative 2 A threshold)')

def prepare(root,phase):
    root=Path(root)
    ch5=root/'03_redocking'/'05_vina';ch8=root/'05_new_ligand'/'08_nilotinib';work=root/'06_new_docking'/'09_nilotinib'
    work.mkdir(parents=True,exist_ok=True)
    # Remove stale output even if the subsequent preflight fails.
    if phase=='postrun':
        for name in ('ch09_pose_scores.csv','ch09_nearby_residues.csv','ch09_comparison.csv','ch09_postrun_QA.txt'):
            (work/name).unlink(missing_ok=True)
    receptor=required(work/'receptor.pdbqt','run receptor');old=required(ch5/'receptor.pdbqt','Ch05 receptor')
    if digest(receptor)!=digest(old):raise QualityError('receptor differs from Ch05 (SHA256)')
    lig=required(work/'nilotinib_prepared.pdbqt','run Nilotinib PDBQT');orig=required(ch8/'nilotinib_prepared.pdbqt','Ch08 ligand PDBQT')
    if digest(lig)!=digest(orig):raise QualityError('ligand differs from Ch08 (SHA256)')
    grid=box_values(work/'1iep_grid_ch09.txt'); oldgrid=box_values(ch5/'1iep_grid_ch05.txt')
    if grid!=oldgrid or any(abs(a-b)>0.001 for a,b in zip(grid,CENTER+SIZE)):
        raise QualityError('Grid differs from Ch05 documented teaching box')
    receptor_atoms=parse_receptor(receptor)
    ligand_atoms=parse_ligand_pdbqt(lig)
    metadata=json.loads(required(ch8/'ch08_metadata.json','Ch08 metadata').read_text(encoding='utf-8-sig'))
    if tuple(metadata.get(k) for k in ('CID','formal_charge','heavy_atoms'))!=(644241,0,39):
        raise QualityError('wrong ligand metadata (CID, formal charge, heavy atom count)')
    source_sdf=load_sdf(ch8/'nilotinib_neutral_3d_H.sdf')
    if len(source_sdf)!=1 or source_sdf[0].GetNumHeavyAtoms()!=39:raise QualityError('Ch08 SDF ligand identity incomplete')
    canonical=Chem.MolToSmiles(Chem.RemoveHs(source_sdf[0]),isomericSmiles=True)
    if canonical != metadata.get('canonical_smiles'):
        raise QualityError('Ligand SDF chemical connectivity disagrees with Ch08 metadata')
    ch8qa=required(ch8/'ch08_pdbqt_QA.txt','Ch08 v2 PDBQT QA report')
    ch8text=ch8qa.read_text(encoding='utf-8',errors='replace')
    if 'STATUS: PDBQT_TECHNICAL_CHECK_PASSED' not in ch8text or 'PDBQT_SHA256: '+digest(lig) not in ch8text:
        raise QualityError('Ch08 technical QA is missing or PDBQT has changed since verification')
    dev=compare_pose_geometry([x for x in ligand_atoms if x[0]!='H'], source_sdf[0])
    ok,note=redocking_gate(root/'04_validation'/'06_rmsd'/'ch06_redocking_report.txt')
    status=['CH09: INTEGRITY AND DOCKING QC','PHASE='+phase,'RECEPTOR_SHA256='+digest(receptor),
            'NILOTINIB_SHA256='+digest(lig),'SOURCE_PDBQT_SDF_MAXDEV_A='+f'{dev:.4f}',
            'GRID='+repr(grid),'CH06_GATE='+('PASS' if ok else 'EXPLORATORY'),'CH06_NOTE='+note,
            'WARNING: neutral ligand is one teaching microstate; test other ionization/tautomer states for research']
    if phase=='postrun':
        poses=parse_vina_poses(work/'nilotinib_docked.pdbqt')
        molecules=load_sdf(work/'nilotinib_docked.sdf')
        if len(poses)!=len(molecules):raise QualityError('pose count mismatch PDBQT/SDF')
        for entry,mol in zip(poses,molecules):
            dev=compare_pose_geometry(entry['atoms'],mol)
            status.append(f"POSE_{entry['rank']}_SDF_MATCH_MAXDEV_A={dev:.4f}")
        top=poses[0]
        # Near-grid-wall is a WARNING, not a rejection; report on actual heavy-atom coords.
        xyz=np.array([a[1] for a in top['atoms']]); ctr=np.array(grid[:3]); half=np.array(grid[3:])/2
        margin=half-np.abs(xyz-ctr)
        near=int(np.sum(np.any(margin<1.0,axis=1)))
        outside=int(np.sum(np.any(margin< -0.5,axis=1)))
        status.extend([f'POSES={len(poses)}',f'POSE1_SCORE_KCAL_MOL={top["score"]:.4f}',f'GRID_NEAR_WALL_ATOMS={near}',f'GRID_OUTSIDE_GT_0P5A_ATOMS={outside}'])
        rec_xyz=np.array([a[1] for a in receptor_atoms]); residues={}
        for atom in top['atoms']:
            ds=np.linalg.norm(rec_xyz-atom[1],axis=1)
            for j in np.where(ds<=4.0)[0]:
                rec=receptor_atoms[int(j)]; key=(rec[3],rec[4],rec[5]);residues[key]=min(float(ds[int(j)]),residues.get(key,float('inf')))
        with (work/'ch09_pose_scores.csv').open('w',encoding='utf-8-sig',newline='') as fh:
            w=csv.writer(fh);w.writerow(['pose_rank','vina_score_kcal_mol','note'])
            for p in poses:w.writerow([p['rank'],f'{p["score"]:.4f}','Vina score, not experimental affinity'])
        with (work/'ch09_nearby_residues.csv').open('w',encoding='utf-8-sig',newline='') as fh:
            w=csv.writer(fh);w.writerow(['chain','residue_id','residue','min_heavy_atom_distance_A','interpretation'])
            for (chain,idx,name),val in sorted(residues.items(),key=lambda x:x[1]):w.writerow([chain,idx,name,f'{val:.3f}','Geometric proximity only'])
        cmp=work/'ch09_comparison.csv'
        if cmp.exists():cmp.unlink() # remove stale comparison on every new postrun
        # Compare only if there is evidence of same scoring function and settings.
        log5=root/'logs'/'ch05_vina_stdout.txt'
        log9=root/'logs'/'ch09_vina_stdout.txt'
        def scoring_provenance(p):
            if not p.is_file():return None
            t=p.read_text(encoding='utf-8',errors='replace')
            f=re.search(r'Scoring function\s*:\s*(\w+)',t,re.I)
            e=re.search(r'Exhaustiveness\s*:\s*(\d+)',t,re.I)
            return (f.group(1).lower(),int(e.group(1))) if f and e else None
        score_provenance_ok = scoring_provenance(log5)==scoring_provenance(log9)==('vina',32)
        status.append('SAME_SCORE_AND_EXHAUSTIVENESS_IN_LOGS='+str(score_provenance_ok))
        if ok and score_provenance_ok:
            imatinib=ch5/'imatinib_redocked.pdbqt'
            if imatinib.is_file() and imatinib.stat().st_size:
                # Ch05 might include atom counts other than 39; read result scores without model atom assumptions.
                native_scores=[]
                for line in imatinib.read_text(encoding='utf-8',errors='replace').splitlines():
                    if line.strip().startswith('REMARK VINA RESULT:'):
                        v=float(line.split()[3]);
                        if not math.isfinite(v):raise QualityError('nonfinite Ch05 score')
                        native_scores.append(v)
                if not native_scores:raise QualityError('Ch05 score missing')
                with cmp.open('w',encoding='utf-8-sig',newline='') as fh:
                    w=csv.writer(fh);w.writerow(['ligand','pose1_vina_score_kcal_mol','receptor_sha256','grid','validated_ch06_gate','interpretation'])
                    for name,val in [('Imatinib',native_scores[0]),('Nilotinib',top['score'])]:
                        w.writerow([name,f'{val:.4f}',digest(receptor),repr(grid),'YES','Descriptive scores only; no potency ranking'])
                status.append('COMPARISON_CSV=CREATED_DESCRIPTIVE_ONLY')
            else:status.append('COMPARISON_CSV=NOT_CREATED_IMATINIB_MISSING')
        else: status.append('COMPARISON_CSV=NOT_CREATED_REDOCKING_OR_SCORING_GATE_NOT_PASSED')
        if near:status.append('WARNING: some heavy atoms close to/outside box; inspect box, rerun both ligands if box changes')
        status.append('CONTACTS_GEOMETRY_ONLY=YES')
    status.append('STATUS=TECHNICAL_CHECK_PASSED (NOT BIOLOGICAL VALIDATION)')
    fn='ch09_postrun_QA.txt' if phase=='postrun' else 'ch09_preflight_QA.txt'
    (work/fn).write_text('\n'.join(status)+'\n',encoding='utf-8')
    print('CH09_'+phase.upper()+'_PASS; CH06_GATE='+('PASS' if ok else 'EXPLORATORY'))
    return status

def main():
    p=argparse.ArgumentParser();p.add_argument('--root',default=str(Path.home()/'Docking_Book'))
    p.add_argument('--phase',choices=['preflight','postrun'],default='preflight')
    a=p.parse_args()
    try:prepare(a.root,a.phase);return 0
    except Exception as e:print('CH09_STOP:',e,file=sys.stderr);return 2

if __name__=='__main__':sys.exit(main())
