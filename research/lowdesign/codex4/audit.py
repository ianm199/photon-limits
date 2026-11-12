"""Validate saved binary artifacts and summarize completed Track F runs."""
import argparse,hashlib,json
from pathlib import Path
p=argparse.ArgumentParser();p.add_argument('--validation',required=True);a=p.parse_args()
root=Path(__file__).resolve().parents[3];track=root/'research/lowdesign/codex4'
def read(p):return json.loads(Path(p).read_text())
def lines(p):return [json.loads(s) for s in Path(p).read_text().splitlines()]
vr=lines(Path(a.validation)/'designs.jsonl');vs=lines(Path(a.validation)/'designs.scores.jsonl');assert len(vr)==len(vs)
scoremap={r['source_run']:s for r,s in zip(vr,vs)};runs=[];nrows=0;maxwood=0.;maxgrad=0.;maxdrift=0.
for d in sorted((root/'runs').glob('*-desktop-lowdesign-codex4-*')):
 if not (d/'config.json').exists():continue
 cfg=read(d/'config.json')
 if (d/'experiment_snapshot.py').exists():assert hashlib.sha256((d/'experiment_snapshot.py').read_bytes()).hexdigest()==cfg['script_sha256']
 if (d/'designs.jsonl').exists():
  rows=lines(d/'designs.jsonl');nrows+=len(rows)
  for r in rows:assert len(r['mask'])==r['L_cells']**2 and set(r['mask'])<={'0','1'}
 if (d/'woodbury_checks.json').exists():maxwood=max(maxwood,max(r['error'] for r in read(d/'woodbury_checks.json')))
 for fn in ('gradient_check.json','phase_gradient_check.json'):
  if (d/fn).exists():maxgrad=max(maxgrad,min(r['relative_error'] for r in read(d/fn)))
 if (d/'trace.jsonl').exists():
  for r in lines(d/'trace.jsonl'):
   if r.get('phase')=='drift':maxdrift=max(maxdrift,abs(r['error']))
 if not (d/'result.json').exists():continue
 result=read(d/'result.json');rec=dict(path=str(d),config=cfg,result=result,score=scoremap.get(str(d)))
 if (d/'optimization.jsonl').exists():
  opts=lines(d/'optimization.jsonl');rec['grey_initial']=opts[0]['eta_grey'];rec['grey_max']=max(r['eta_grey'] for r in opts);rec['iteration_caps']=sum(r['message']=='Iteration limit reached' for r in opts);rec['stages']=len(opts)
 runs.append(rec)
winner=max(zip(vr,vs),key=lambda t:t[1]['score']);assert not any(s['over_ceiling'] for s in vs)
summary=dict(runs=runs,validation=a.validation,winner=dict(design=winner[0],score=winner[1]),validated_rows=len(vr),saved_binary_rows=nrows,max_score_discrepancy=max(abs(s['optimizer_eta']-s['score']) for s in vs),max_woodbury_error=maxwood,max_gradient_relative_error=maxgrad,max_inverse_drift=maxdrift,worker_seconds=sum(r['result']['seconds'] for r in runs),max_worker_rss_mb=max(r['result']['rss_mb'] for r in runs),release_evals=sum(r['result'].get('evals',0) for r in runs))
(track/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
print({k:v for k,v in summary.items() if k not in ('runs','winner')});print('Winner',winner[1]['score'],winner[0]['source_run'])
