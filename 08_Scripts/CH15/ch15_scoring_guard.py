#!/usr/bin/env python3
"""Group replicated Vina scores ONLY for matching protocol metadata.

Expected CSV: compound_id,receptor_sha256,grid_sha256,scoring,exhaustiveness,seed,score_kcal_mol
DO NOT interpret means as experimental binding affinities or compare across scoring functions.
"""
import argparse,csv,json,math,statistics
from collections import defaultdict
from pathlib import Path

FIELDS=['compound_id','receptor_sha256','grid_sha256','scoring','exhaustiveness','seed','score_kcal_mol']
def read_results(path):
    with Path(path).open(encoding='utf-8-sig',newline='') as f:
        reader=csv.DictReader(f)
        if not set(FIELDS).issubset(reader.fieldnames or []):raise ValueError('Missing required fields')
        results=[];pairs=set();sigs=set()
        for line_no,r in enumerate(reader,2):
            name=r['compound_id'].strip()
            if not name:raise ValueError('Empty compound_id')
            if not all(r[k].strip() for k in ('receptor_sha256','grid_sha256','scoring')):
                raise ValueError(f'Missing protocol metadata line {line_no}')
            if r['scoring'].lower() not in ('vina','vinardo','ad4'):
                raise ValueError(f'Unknown scoring function {r["scoring"]}')
            try:
                exhaustion=int(r['exhaustiveness']);seed=int(r['seed']);score=float(r['score_kcal_mol'])
            except ValueError as e:raise ValueError(f'Non-numeric parameter at line {line_no}') from e
            if exhaustion<1 or not math.isfinite(score):raise ValueError(f'Invalid exhaustiveness or score at line {line_no}')
            pair=(name,seed)
            if pair in pairs:raise ValueError(f'Duplicate compound/seed {pair}')
            pairs.add(pair)
            sig=(r['receptor_sha256'],r['grid_sha256'],r['scoring'].lower(),exhaustion)
            sigs.add(sig)
            results.append({'id':name,'seed':seed,'score':score,'signature':sig})
    if not results:raise ValueError('Empty score table')
    if len(sigs)!=1:raise ValueError('Incompatible protocols: receptor/grid/scoring/exhaustiveness must match')
    return results

def summarize(records):
    grouped=defaultdict(list)
    for r in records:grouped[r['id']].append(r['score'])
    outputs=[]
    for name,scores in sorted(grouped.items()):
        outputs.append({'compound_id':name,'n_seeds':len(scores),
                        'mean_score_kcal_mol':round(statistics.mean(scores),4),
                        'sample_sd_kcal_mol':round(statistics.stdev(scores),4) if len(scores)>1 else None,
                        'best_score_kcal_mol':round(min(scores),4),
                        'warning':'Fewer than 3 seeds; uncertainty poorly characterized' if len(scores)<3 else ''})
    return outputs

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--input',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    a=p.parse_args();records=read_results(a.input);scores=summarize(records)
    if a.output.exists():p.error('Refuse to overwrite existing summary')
    a.output.parent.mkdir(parents=True,exist_ok=True)
    a.output.write_text(json.dumps({'status':'DESCRIPTIVE_SCORING_QA_NOT_BINDING_AFFINITY',
           'protocol':dict(zip(['receptor_sha256','grid_sha256','scoring','exhaustiveness'],records[0]['signature'])),
           'summary':scores,'warning':'Never compare raw scores across scoring functions; rankings are exploratory.'},
           ensure_ascii=False,indent=2),encoding='utf-8')
    print('Created',a.output)
if __name__=='__main__':main()
