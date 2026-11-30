"""Strict 1IEP reference extraction. Reject ambiguous input; never alter coordinates."""
import argparse, json, math, hashlib
from pathlib import Path

def select(source):
    lines=Path(source).read_text(encoding='ascii').splitlines()
    models=[x for x in lines if x.startswith('MODEL ')]
    if len(models)>1: raise ValueError('Multiple MODEL records: manual policy required')
    if models and sum(x.startswith('ENDMDL') for x in lines)!=1: raise ValueError('Malformed MODEL')
    protein=[s for s in lines if s.startswith('ATOM  ') and s[21:22]=='A']
    ligand=[s for s in lines if s.startswith('HETATM') and s[21:22]=='A' and s[17:20]=='STI' and s[22:26].strip()=='201']
    if not protein or len(ligand)!=37: raise ValueError('Expected Chain A and 37 STI A201 atom records')
    keys=set()
    for s in protein+ligand:
        if len(s)<78 or s[16:17]!=' ' or s[26:27]!=' ': raise ValueError('Short record, altloc or insertion code: manual review required')
        key=(s[:6],s[17:27],s[12:16])
        if key in keys: raise ValueError('Duplicate atom identity')
        keys.add(key)
        xyz=[float(s[a:a+8]) for a in (30,38,46)]
        occ=float(s[54:60])
        if not all(math.isfinite(v) for v in xyz+[occ]) or not 0<occ<=1: raise ValueError('Invalid coordinate or occupancy')
    return protein,ligand

def extract(source,out):
    source=Path(source);out=Path(out); protein,ligand=select(source)
    out.mkdir(parents=True,exist_ok=False)
    files={'1IEP_chainA_raw_unprepared.pdb':protein,'1IEP_native_STI_A201_reference.pdb':ligand,'1IEP_chainA_complex_reference.pdb':protein+ligand}
    for name,rows in files.items(): (out/name).write_text('\n'.join(rows)+'\nEND\n',encoding='ascii',newline='\n')
    report={'source_sha256':hashlib.sha256(source.read_bytes()).hexdigest(),'protein_atoms':len(protein),'ligand_atoms':len(ligand),'status':'REFERENCE_EXTRACTION_ONLY','outputs':{n:hashlib.sha256((out/n).read_bytes()).hexdigest() for n in files}}
    (out/'inventory.json').write_text(json.dumps(report,indent=2),encoding='utf-8')
    return report
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',required=True);p.add_argument('--output',required=True);a=p.parse_args();print(json.dumps(extract(a.source,a.output),indent=2))
