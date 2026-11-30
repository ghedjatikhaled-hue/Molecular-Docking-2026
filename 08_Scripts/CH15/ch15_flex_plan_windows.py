#!/usr/bin/env python3
"""Generate Windows-only, human-reviewable Meeko/Vina flexible-docking commands.
This does NOT execute Meeko or Vina. The example models limited sidechain flexibility.
"""
import argparse,hashlib,json,math,re
from pathlib import Path


def digest(path):
    h=hashlib.sha256();
    with Path(path).open('rb') as f:
        for chunk in iter(lambda:f.read(65536),b''):h.update(chunk)
    return h.hexdigest()


def require_flex_res(pdb,chain,resno):
    residues={}
    for line in Path(pdb).read_text(errors='replace').splitlines():
        if line.startswith('ATOM  ') and len(line)>=54 and line[21].strip()==chain:
            atom=line[12:16].strip(); key=line[22:26].strip()
            residues.setdefault(key,set()).add(atom)
    atoms=residues.get(str(resno),set())
    if not atoms:raise ValueError(f'Flex residue {chain}:{resno} not found in receptor PDB')
    if 'CA' not in atoms or 'CB' not in atoms:raise ValueError('Selected residue lacks CA or CB (or is glycine)')
    if all(a in {'N','CA','C','O','CB','OXT'} or a.startswith('H') for a in atoms):
        raise ValueError('Residue has no movable sidechain heavy atom beyond CB')
    return atoms


def build(args):
    if not re.fullmatch(r'[A-Za-z0-9_\-]{1,50}',args.prefix):raise ValueError('Unsafe prefix')
    if not re.fullmatch(r'[A-Za-z0-9]:[1-9][0-9]{0,4}',args.flex_res):raise ValueError('Expected residue syntax A:315')
    chain,res=args.flex_res.split(':')
    for path in [args.receptor_h_pdb,args.ligand_pdbqt]:
        if not Path(path).is_file() or Path(path).stat().st_size==0:raise ValueError(f'Missing/empty input {path}')
    for field in list(args.center)+list(args.size):
        if not math.isfinite(field):raise ValueError('Nonfinite grid dimension')
    if any(v<=0 or v>100 for v in args.size):raise ValueError('Grid size must be (0,100]')
    require_flex_res(args.receptor_h_pdb,chain,int(res))
    output=Path(args.output_dir)
    if output.exists() and any(output.iterdir()):raise FileExistsError('Refuse to overwrite populated results directory')
    output.mkdir(parents=True,exist_ok=True)
    base=output/args.prefix
    box=output/(args.prefix+'.box.txt')
    box.write_text('\n'.join([f'center_{xyz} = {v:.3f}' for xyz,v in zip('xyz',args.center)]+[f'size_{xyz} = {v:.3f}' for xyz,v in zip('xyz',args.size)])+'\n',encoding='ascii')
    # Use full quoted Windows paths. Do not silently skip incomplete residues.
    def q(x):return '"'+str(Path(x).resolve())+'"'
    cx=' '.join(f'{v:.3f}' for v in args.center);sx=' '.join(f'{v:.3f}' for v in args.size)
    prep=f'''@echo off\nsetlocal\nREM Activate docking_book conda environment BEFORE running this script.\nwhere mk_prepare_receptor.py >nul 2>&1 || (echo Meeko command not found & exit /b 10)\nmk_prepare_receptor.py -i {q(args.receptor_h_pdb)} -o {q(base)} -p -v --box_size {sx} --box_center {cx} -f {args.flex_res}\nif errorlevel 1 exit /b 11\nif not exist {q(str(base)+'_rigid.pdbqt')} exit /b 12\nif not exist {q(str(base)+'_flex.pdbqt')} exit /b 13\necho Preparation complete. Inspect both PDBQT files and Meeko logs before docking.\n'''
    (output/'01_prepare_flex.cmd').write_text(prep,encoding='utf-8',newline='\r\n')
    vina=args.vina_exe
    vina_command=q(vina) if (Path(vina).is_absolute() or '\\' in vina or '/' in vina) else vina
    dock=f'''@echo off\nsetlocal\nif not exist {q(str(base)+'_rigid.pdbqt')} exit /b 20\nif not exist {q(str(base)+'_flex.pdbqt')} exit /b 21\n{vina_command} --receptor {q(str(base)+'_rigid.pdbqt')} --flex {q(str(base)+'_flex.pdbqt')} --ligand {q(args.ligand_pdbqt)} --config {q(box)} --scoring vina --exhaustiveness 32 --seed 2026 --num_modes 9 --out {q(str(base)+'_flex_out.pdbqt')} > {q(str(base)+'_flex_vina.log')} 2>&1\nif errorlevel 1 (echo Vina failed; inspect log & exit /b 22)\nif not exist {q(str(base)+'_flex_out.pdbqt')} exit /b 23\necho Flexible docking complete. Perform pose and science QC separately.\n'''
    (output/'02_run_flex.cmd').write_text(dock,encoding='utf-8',newline='\r\n')
    metadata={'status':'UNEXECUTED_PLAN','description':'Generated commands, NOT actual docking output',
        'receptor_h_pdb':str(Path(args.receptor_h_pdb).resolve()),'receptor_sha256':digest(args.receptor_h_pdb),
        'ligand_pdbqt':str(Path(args.ligand_pdbqt).resolve()),'ligand_sha256':digest(args.ligand_pdbqt),
        'flex_residue':args.flex_res,'grid_center':args.center,'grid_size':args.size,
        'scoring':'vina','exhaustiveness':32,'seed':2026,'num_modes':9,
        'limitations':['Only selected sidechain(s) are flexible, not backbone.','Compare to rigid control with same forcefield and seed protocol.','Protein hydrogens, residue numbering, and chemistry require manual verification.']}
    (output/'plan_manifest.json').write_text(json.dumps(metadata,ensure_ascii=False,indent=2),encoding='utf-8')
    return metadata


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--receptor-h-pdb',required=True,type=Path)
    p.add_argument('--ligand-pdbqt',required=True,type=Path)
    p.add_argument('--flex-res',default='A:315')
    p.add_argument('--center',type=float,nargs=3,default=[15.190,53.903,16.917])
    p.add_argument('--size',type=float,nargs=3,default=[20.,20.,20.])
    p.add_argument('--vina-exe',default='vina')
    p.add_argument('--prefix',default='1fpu_receptor')
    p.add_argument('--output-dir',required=True,type=Path)
    a=p.parse_args();m=build(a);print('Created unexecuted plan in',a.output_dir)

if __name__=='__main__':main()
