#!/usr/bin/env python3
"""Parameterize SDF entries individually with Meeko, recording strict provenance."""
import argparse
import csv
import hashlib
import json
import subprocess
import shutil
import sys
from pathlib import Path

def sha(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as f:
        for chunk in iter(lambda:f.read(1024*1024),b''):h.update(chunk)
    return h.hexdigest()

def parameterize(prepared, out, executable='mk_prepare_ligand.py', timeout=180):
    prepared=Path(prepared).resolve(); out=Path(out).resolve()
    if not (prepared/'prepare_manifest.csv').exists():raise FileNotFoundError('prepare_manifest.csv missing')
    if out.exists() and any(out.iterdir()): raise FileExistsError('Use empty/new Meeko directory')
    out.mkdir(parents=True,exist_ok=True)
    (out/'pdbqt').mkdir();(out/'logs').mkdir()
    rows=list(csv.DictReader((prepared/'prepare_manifest.csv').open(encoding='utf-8-sig',newline='')))
    result=[]
    for row in rows:
        name=row['id'];record={'id':name,'status':'PREPARATION_FAILED','sdf_sha256':row['sdf_sha256'],'pdbqt_path':'','pdbqt_sha256':'','note':row['note']}
        if row['status']=='OK':
            sdf=(prepared/row['sdf_file']).resolve()
            try:
                if not sdf.is_relative_to(prepared) or not sdf.is_file() or sha(sdf)!=row['sdf_sha256']:raise ValueError('SDF changed or escaped source root')
                target=out/'pdbqt'/f'{name}.pdbqt'
                meeko_path = shutil.which(str(executable)) or str(executable)
                cmd = [sys.executable, meeko_path] if meeko_path.lower().endswith('.py') else [meeko_path]
                proc=subprocess.run(cmd+['-i',str(sdf),'-o',str(target)],capture_output=True,text=True,encoding='utf-8',errors='replace',timeout=timeout)
                (out/'logs'/f'{name}.log').write_text(f'exit={proc.returncode}\n'+proc.stdout+'\n'+proc.stderr,encoding='utf-8')
                if proc.returncode!=0:raise RuntimeError('Meeko exit != 0')
                if not target.is_file() or not target.stat().st_size:raise ValueError('Missing/empty PDBQT')
                text=target.read_text(encoding='utf-8',errors='replace')
                heavy_lines=[x for x in text.splitlines() if x.startswith(('ATOM  ','HETATM'))]
                if not heavy_lines or not any(x.startswith('ROOT') for x in text.splitlines()):raise ValueError('PDBQT missing atoms/ROOT')
                record.update(status='OK',pdbqt_path=str(target.relative_to(out)).replace('\\','/'),pdbqt_sha256=sha(target),note='')
            except Exception as ex:record.update(status='MEEKO_FAILED',note=str(ex))
        result.append(record)
    fields=['id','status','sdf_sha256','pdbqt_path','pdbqt_sha256','note']
    with (out/'meeko_manifest.csv').open('w',newline='',encoding='utf-8-sig') as h:
        w=csv.DictWriter(h,fieldnames=fields);w.writeheader();w.writerows(result)
    meta={'source_prepared':str(prepared),'prepare_manifest_sha256':sha(prepared/'prepare_manifest.csv'),'meeko_executable':str(executable)}
    (out/'meeko_metadata.json').write_text(json.dumps(meta,indent=2),encoding='utf-8')
    print(f"MEEKO_OK {sum(r['status']=='OK' for r in result)}/{len(result)}")
    return result

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--prepared',type=Path,required=True);p.add_argument('--out',type=Path,required=True)
    p.add_argument('--meeko',default='mk_prepare_ligand.py');p.add_argument('--timeout',type=int,default=180)
    a=p.parse_args();parameterize(a.prepared,a.out,a.meeko,a.timeout)
if __name__=='__main__':main()
