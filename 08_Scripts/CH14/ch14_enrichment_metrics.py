#!/usr/bin/env python3
"""Evaluate *retrospective* ranked actives/decoys; does not itself run docking.
Input CSV columns: id,label,score; label=1 known active, 0 decoy (NOT proven inactive).
Scores: lower is better, as in Vina; one score per compound.
"""
import argparse,csv,json,math
from pathlib import Path


def read_rows(path):
    with Path(path).open(newline='',encoding='utf-8-sig') as handle:
        reader=csv.DictReader(handle)
        if not {'id','label','score'}.issubset(reader.fieldnames or []):
            raise ValueError('Required columns id,label,score')
        rows=[];ids=set()
        for index,row in enumerate(reader,2):
            sid=row['id'].strip()
            if not sid or sid.casefold() in ids:raise ValueError(f'Missing/duplicate id at line {index}')
            ids.add(sid.casefold())
            label=row['label'].strip()
            if label not in {'0','1'}:raise ValueError(f'Invalid label at line {index}')
            try:score=float(row['score'])
            except (ValueError,TypeError) as e:raise ValueError(f'Invalid score at line {index}') from e
            if not math.isfinite(score):raise ValueError(f'Nonfinite score at line {index}')
            rows.append({'id':sid,'label':int(label),'score':score})
    if not rows:raise ValueError('Empty library')
    if len({x['label'] for x in rows})!=2:raise ValueError('Need at least one active and one decoy')
    return rows


def auc_ties(rows):
    """Mann-Whitney AUC: P(score(active)<score(decoy)) + 0.5*P(tie)."""
    ordered=sorted(rows,key=lambda r:r['score'])
    na=sum(x['label'] for x in rows);nn=len(rows)-na
    if na==0 or nn==0:raise ValueError('Need both active and decoy classes')
    favorable=0.; decoys_seen=0; i=0
    # ascending: earlier actives outrank later decoys
    while i<len(ordered):
        j=i+1
        while j<len(ordered) and ordered[j]['score']==ordered[i]['score']:j+=1
        a=sum(x['label'] for x in ordered[i:j]);d=j-i-a
        favorable+=a*(nn-decoys_seen-d)+0.5*a*d
        decoys_seen+=d;i=j
    return favorable/(na*nn)


def enrichment(rows,top_fraction):
    if not (0<top_fraction<=1):raise ValueError('top_fraction must be in (0,1]')
    ordered=sorted(rows,key=lambda r:(r['score'],r['id']))
    n=len(rows); n_active=sum(x['label'] for x in rows)
    if n_active==0 or n_active==n:raise ValueError('Need both active and decoy classes')
    k=max(1,math.ceil(n*top_fraction))
    boundary=ordered[k-1]['score']
    # Transparency: deterministic tied ordering is used for nominal EF and reported.
    a=sum(x['label'] for x in ordered[:k]); ef=(a/k)/(n_active/n)
    return {'top_fraction':top_fraction,'top_n':k,'actives_in_top_n':a,
            'EF':round(ef,6),'boundary_score':boundary,
            'tie_at_cutoff':any(row['score']==boundary for row in ordered[k:])}


def analyze(rows, fractions=(0.01,0.05,0.10)):
    n=len(rows);na=sum(x['label'] for x in rows)
    return {'status':'RETROSPECTIVE_METRICS_ONLY',
            'n_compounds':n,'n_actives':na,'n_decoys':n-na,
            'roc_auc':round(auc_ties(rows),6),
            'ef':[enrichment(rows,f) for f in fractions],
            'cautions':['Decoys are presumed negatives for evaluation but may not be experimentally verified inactive.',
                        'Scaffold leakage, physicochemical confounding, and score ties affect apparent enrichment.',
                        'This is not a prospective activity prediction and not experimental validation.']}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--input',required=True,type=Path)
    p.add_argument('--output-dir',required=True,type=Path)
    p.add_argument('--fractions',default='0.01,0.05,0.10')
    a=p.parse_args()
    try:fracs=tuple(float(v) for v in a.fractions.split(','))
    except ValueError:p.error('fractions should be comma-separated numeric values')
    if not fracs or any(not math.isfinite(x) or x<=0 or x>1 for x in fracs):p.error('Fractions must be in (0,1]')
    rows=read_rows(a.input);report=analyze(rows,fracs)
    if a.output_dir.exists() and any(a.output_dir.iterdir()):
        p.error('Output directory is not empty; use a new run directory')
    a.output_dir.mkdir(parents=True,exist_ok=True)
    (a.output_dir/'metrics.json').write_text(json.dumps(report,ensure_ascii=False,indent=2),encoding='utf-8')
    with (a.output_dir/'ranked_results.csv').open('w',newline='',encoding='utf-8') as fp:
        writer=csv.DictWriter(fp,fieldnames=['rank','id','label','score']);writer.writeheader()
        for i,x in enumerate(sorted(rows,key=lambda x:(x['score'],x['id'])),1):writer.writerow({'rank':i,**x})
    print(f"ROC-AUC={report['roc_auc']:.4f}; n={report['n_compounds']}; output={a.output_dir}")

if __name__=='__main__':main()
