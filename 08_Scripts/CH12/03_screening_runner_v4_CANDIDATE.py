#!/usr/bin/env python3
"""Audited independent per-ligand Vina batch jobs, with strong resume and failure logs.
Candidate v4: preflight all selected entries before worker submission (Batch04B B06).
This is virtual screening: ONE ligand in each --batch invocation, NOT simultaneous binding.
"""
import argparse
import csv
import hashlib
import json
import math
import re
import shutil
import subprocess
import sys
import os
import uuid
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
from pathlib import Path

SCORE_RE=re.compile(r'^REMARK\s+VINA\s+RESULT:\s*([-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][-+]?\d+)?)',re.M|re.I)
FIELDS=['id','status','best_score_kcal_mol','n_modes','pose_path','pose_sha256','ligand_sha256','protocol_sha256','validation_level','note']

def digest(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as f:
        for chunk in iter(lambda:f.read(1024*1024),b''):h.update(chunk)
    return h.hexdigest()

def canonical_hash(data):
    return hashlib.sha256(json.dumps(data,sort_keys=True,separators=(',',':')).encode()).hexdigest()

def atomic_json(path, data):
    path=Path(path)
    tmp=path.with_name(path.name+"."+uuid.uuid4().hex+".tmp")
    with tmp.open("x",encoding="utf-8") as f:
        json.dump(data,f,indent=2); f.flush(); os.fsync(f.fileno())
    os.replace(tmp,path)

def parse_grid(path):
    grid={}
    for raw in Path(path).read_text(encoding='utf-8-sig').splitlines():
        line=raw.split('#',1)[0].strip()
        if '=' in line:
            k,v=(x.strip() for x in line.split('=',1))
            if k in ('center_x','center_y','center_z','size_x','size_y','size_z'):
                if k in grid: raise ValueError(f'duplicate config field {k}')
                val=float(v)
                if not math.isfinite(val) or (k.startswith('size_') and val<=0):
                    raise ValueError(f'invalid box field {k}')
                grid[k]=val
    if len(grid)!=6:raise ValueError('Grid missing center/size x,y,z')
    return grid

def parse_pose(path):
    text=Path(path).read_text(encoding='utf-8',errors='replace')
    scores=[float(x) for x in SCORE_RE.findall(text)]
    atoms=[x for x in text.splitlines() if x.startswith(('ATOM  ','HETATM'))]
    if not scores or not atoms or any(not math.isfinite(x) for x in scores):
        raise ValueError('Invalid docking pose: missing finite score or ATOM record')
    return scores

def verify_validation(report, receptor, config, exploratory):
    if report:
        data=json.loads(Path(report).read_text(encoding='utf-8'))
        if (data.get('status')!='PASS' or data.get('receptor_sha256')!=digest(receptor)
                or data.get('config_sha256')!=digest(config)):
            raise ValueError('Redocking PASS certificate does not match receptor/grid')
        rmsd=float(data.get('best_pose_rmsd_A',float('nan')))
        if not math.isfinite(rmsd) or rmsd<0 or rmsd>2:
            raise ValueError('Redocking RMSD not acceptable according to training threshold <=2 A')
        return 'EXTERNAL_REDOCKING_PASS_REPORT_NOT_INDEPENDENTLY_VERIFIED'
    if not exploratory:
        raise ValueError('Provide --redocking-report with matching PASS, or explicitly choose --exploratory')
    return 'EXPLORATORY_UNVALIDATED'

def safe_load_records(meeko_dir):
    p=meeko_dir/'meeko_manifest.csv'
    if not p.is_file(): raise FileNotFoundError(p)
    with p.open(encoding='utf-8-sig',newline='') as f: rows=list(csv.DictReader(f))
    seen=set(); good=[]
    for r in rows:
        if r['status']!='OK': continue
        id_=r['id']
        if not re.fullmatch(r'[A-Za-z][A-Za-z0-9_-]{0,59}',id_) or id_.casefold() in seen:
            raise ValueError('Invalid/duplicate ID in Meeko manifest')
        seen.add(id_.casefold())
        lig=(meeko_dir/r['pdbqt_path']).resolve()
        if not lig.is_relative_to(meeko_dir) or not lig.is_file() or digest(lig)!=r['pdbqt_sha256']:
            raise ValueError(f'PDBQT has been modified, missing or escaped root: {id_}')
        good.append((id_,lig))
    if not good: raise ValueError('No valid PDBQT inputs')
    return good

def resume_record(state_path, pose_path, signature):
    if not state_path.is_file():return None
    state=json.loads(state_path.read_text(encoding='utf-8'))
    if (state.get('signature')!=signature or state.get('status')!='OK' or not pose_path.is_file()
            or digest(pose_path)!=state.get('pose_sha256')):
        raise ValueError(f'Stale/unverified resume state: {state_path}; use a separate output directory')
    scores=parse_pose(pose_path)
    if not math.isfinite(float(state['best_score_kcal_mol'])) or abs(scores[0]-float(state['best_score_kcal_mol']))>1e-6 or len(scores)!=state.get('n_modes'):
        raise ValueError(f'Pose was altered since scoring: {pose_path}')
    return state

def run_screening(a):
    vina=Path(a.vina).resolve(); receptor=Path(a.receptor).resolve();config=Path(a.config).resolve()
    meeko=Path(a.meeko_dir).resolve(); out=Path(a.output).resolve()
    for p in (vina,receptor,config):
        if not p.is_file():raise FileNotFoundError(p)
    if a.cpu<1 or a.jobs<1 or a.exhaustiveness<1 or a.num_modes<1 or a.timeout<1:
        raise ValueError('CPU/jobs/exhaustiveness/modes/timeout must be positive')
    grid=parse_grid(config)
    validation=verify_validation(a.redocking_report,receptor,config,a.exploratory)
    ligands=safe_load_records(meeko)
    if a.limit<0: raise ValueError('limit >= 0')
    if a.limit:ligands=ligands[:a.limit]
    help_proc=subprocess.run([str(vina),'--help'],capture_output=True,text=True,encoding='utf-8',errors='replace',timeout=30)
    if help_proc.returncode or '--batch' not in help_proc.stdout+help_proc.stderr or '--dir' not in help_proc.stdout+help_proc.stderr:
        raise ValueError('Vina executable must support --batch and --dir')
    version=subprocess.run([str(vina),'--version'],capture_output=True,text=True,encoding='utf-8',errors='replace',timeout=30)
    vina_version=(version.stdout+' '+version.stderr).strip()
    params=dict(receptor_sha256=digest(receptor),config_sha256=digest(config),grid=grid,vina_sha256=digest(vina),vina_version=vina_version,cpu=a.cpu,exhaustiveness=a.exhaustiveness,num_modes=a.num_modes,seed=a.seed)
    protocol_sha=canonical_hash(params)
    # A saved output is only valid for identical protocol and approved provenance.
    if out.exists() and (out/'run_metadata.json').is_file():
        saved=json.loads((out/'run_metadata.json').read_text(encoding='utf-8'))
        if saved.get('protocol_sha256')!=protocol_sha or saved.get('validation_level')!=validation:
            raise ValueError('Existing output belongs to a different protocol; choose NEW output directory')
    elif out.exists() and any(out.iterdir()):
        raise FileExistsError('Output is non-empty but has no run_metadata.json')
    # Preflight ALL selected entries before writing anything or scheduling workers.
    # This is a single-invocation guard, not a lock against concurrent invocations.
    manifest_sha=digest(meeko/'meeko_manifest.csv')
    if (out/'run_metadata.json').is_file():
        if saved.get('source_meeko_manifest_sha256')!=manifest_sha:
            raise ValueError('Meeko manifest changed; use new screening output directory')
    for ident,ligand in ligands:
        signature=canonical_hash(dict(protocol_sha256=protocol_sha,ligand_sha256=digest(ligand)))
        pose=out/'poses'/f'{ident}_out.pdbqt'
        state_file=out/'state'/f'{ident}.json'
        work=out/'working'/ident
        if a.resume and state_file.exists():
            if resume_record(state_file,pose,signature) is not None:
                continue
        if state_file.exists() or pose.exists():
            raise ValueError(f'Prior state/output exists for {ident}; use --resume or NEW output directory')
        if work.exists():
            raise ValueError(f'Unresolved work directory for {ident}; preserve evidence and use NEW output directory')
    out.mkdir(parents=True,exist_ok=True)
    for dn in ('poses','state','logs','working'):(out/dn).mkdir(exist_ok=True)
    run_meta=dict(created_utc=datetime.now(timezone.utc).isoformat(),protocol_sha256=protocol_sha,parameters=params,validation_level=validation,source_meeko_manifest_sha256=digest(meeko/'meeko_manifest.csv'))
    if (out/'run_metadata.json').is_file():
        old=json.loads((out/'run_metadata.json').read_text(encoding='utf-8'))
        if old.get('source_meeko_manifest_sha256')!=run_meta['source_meeko_manifest_sha256']:
            raise ValueError('Meeko manifest changed; use new screening output directory')
    else:atomic_json(out/'run_metadata.json',run_meta)
    def worker(entry):
        ident,ligand=entry
        signature=canonical_hash(dict(protocol_sha256=protocol_sha,ligand_sha256=digest(ligand)))
        pose=out/'poses'/f'{ident}_out.pdbqt';state_file=out/'state'/f'{ident}.json'
        result=dict(id=ident,status='',best_score_kcal_mol='',n_modes=0,pose_path='',pose_sha256='',ligand_sha256=digest(ligand),protocol_sha256=protocol_sha,validation_level=validation,note='')
        if a.resume and state_file.exists():
            old=resume_record(state_file,pose,signature)
            if old:
                result.update(status='REUSED_VERIFIED',best_score_kcal_mol=old['best_score_kcal_mol'],n_modes=old['n_modes'],pose_path=str(pose),pose_sha256=old['pose_sha256'])
                return result
        if state_file.exists() or pose.exists():
            raise ValueError(f'Prior state/output exists for {ident}; use --resume or NEW output directory')
        work=out/'working'/ident
        if work.exists():
            raise ValueError(f'Unresolved work directory for {ident}; preserve evidence and use NEW output directory')
        (work/'poses').mkdir(parents=True,exist_ok=False)
        cmd=[str(vina),'--receptor',str(receptor),'--config',str(config),'--batch',str(ligand),'--dir',str(work/'poses'),
             '--cpu',str(a.cpu),'--exhaustiveness',str(a.exhaustiveness),'--num_modes',str(a.num_modes),'--seed',str(a.seed)]
        try:
            proc=subprocess.run(cmd,capture_output=True,text=True,encoding='utf-8',errors='replace',timeout=a.timeout)
            (out/'logs'/f'{ident}.log').write_text('command: '+subprocess.list2cmdline(cmd)+f'\nexit: {proc.returncode}\n\n'+proc.stdout+'\n'+proc.stderr,encoding='utf-8')
            if proc.returncode!=0:raise RuntimeError(f'Vina returned {proc.returncode}')
            generated=work/'poses'/f'{ligand.stem}_out.pdbqt'
            if not generated.is_file() or generated.stat().st_size==0:raise ValueError('Vina output missing/empty')
            scores=parse_pose(generated)
            shutil.move(str(generated),str(pose))
            state=dict(status='OK',signature=signature,pose_sha256=digest(pose),best_score_kcal_mol=scores[0],n_modes=len(scores))
            atomic_json(state_file,state)
            result.update(status='OK',best_score_kcal_mol=scores[0],n_modes=len(scores),pose_path=str(pose),pose_sha256=state['pose_sha256'])
        except Exception as ex:
            result.update(status='FAILED',note=str(ex))
            (work/'failure.txt').write_text('command: '+subprocess.list2cmdline(cmd)+'\nerror: '+repr(ex)+'\n',encoding='utf-8')
        finally:
            if result['status']=='OK' and work.exists():shutil.rmtree(work)
        return result
    # Limit concurrency explicitly. Each Vina process has its own --cpu cap.
    with ThreadPoolExecutor(max_workers=a.jobs) as executor:
        results=list(executor.map(worker,ligands))
    with (out/'screening_results.csv').open('w',newline='',encoding='utf-8-sig') as f:
        w=csv.DictWriter(f,fieldnames=FIELDS);w.writeheader();w.writerows(results)
    total=len(results);n=sum(r['status'] in ('OK','REUSED_VERIFIED') for r in results)
    print(f'SCREENING {n}/{total} valid scoring outputs; validation level = {validation}')
    if n!=total:print('Some compounds failed; inspect screening_results.csv and logs.',file=sys.stderr)
    return results

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--vina',required=True);p.add_argument('--receptor',required=True);p.add_argument('--config',required=True)
    p.add_argument('--meeko-dir',required=True);p.add_argument('--output',required=True)
    p.add_argument('--redocking-report');p.add_argument('--exploratory',action='store_true')
    p.add_argument('--cpu',type=int,default=2);p.add_argument('--jobs',type=int,default=1)
    p.add_argument('--exhaustiveness',type=int,default=32);p.add_argument('--num-modes',type=int,default=9)
    p.add_argument('--seed',type=int,default=2026);p.add_argument('--limit',type=int,default=0)
    p.add_argument('--timeout',type=int,default=1800);p.add_argument('--resume',action='store_true')
    a=p.parse_args();run_screening(a)
if __name__=='__main__':main()
