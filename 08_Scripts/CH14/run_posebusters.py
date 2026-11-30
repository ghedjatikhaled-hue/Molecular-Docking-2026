from pathlib import Path
import json
from posebusters import PoseBusters
import posebusters
ROOT=Path(__file__).resolve().parents[1];QA=ROOT/'03_RMSD_and_pose_quality'
pb=PoseBusters(config='redock',max_workers=0)
(QA/'posebusters_config.json').write_text(json.dumps(pb.config,indent=2))
summaries=[]
for seed in [20261024,20261025,20261026]:
 f=ROOT/'02_Imatinib_redocking'/f'seed_{seed}'/'top_pose.sdf'
 df=pb.bust(mol_pred=str(f),mol_true=str(ROOT/'01_1IEP_native_reference/ligand_reference.sdf'),mol_cond=str(ROOT/'01_1IEP_native_reference/chainA_original.pdb'),full_report=True)
 df.to_csv(QA/f'posebusters_seed_{seed}_top_pose.csv');print(seed,df.to_string(),flush=True)
 summaries.append({'seed':seed,'report':str(QA/f'posebusters_seed_{seed}_top_pose.csv'),'records':json.loads(df.reset_index().to_json(orient='records'))})
(QA/'posebusters_summary.json').write_text(json.dumps({'classification':'REAL COMPUTATION','posebusters_version':posebusters.__version__,'scope':'Top-ranked pose of each independent run; redock preset; full unmodified report stored','results':summaries},indent=2))
