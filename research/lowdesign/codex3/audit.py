"""Summarize completed Track E artifacts without modifying any other track."""
import json,hashlib
from pathlib import Path
ROOT=Path(__file__).resolve().parents[3];rows=[];checks=[];results=[];source_checks=[]
for d in sorted((ROOT/'runs').glob('*-desktop-lowdesign-codex3-*')):
 if not (d/'designs.jsonl').exists():continue
 design=[json.loads(s) for s in (d/'designs.jsonl').read_text().splitlines()]
 if (d/'result.json').exists():results.append(json.loads((d/'result.json').read_text()))
 config=json.loads((d/'config.json').read_text())
 if (d/'experiment_snapshot.py').exists():
  ok=hashlib.sha256((d/'experiment_snapshot.py').read_bytes()).hexdigest()==config['script_sha256']
  assert ok;source_checks.append(dict(run=d.name,script_hash_matches=ok))
 score=[json.loads(s) for s in (d/'designs.scores.jsonl').read_text().splitlines()] if (d/'designs.scores.jsonl').exists() else []
 for r in design:
  assert r['L_cells']==80 and r['imchi']==1e-4 and len(r['mask'])==6400 and set(r['mask'])<={'0','1'}
  assert all(k in r for k in ('start','method','params','eta_polished'))
 errs=[abs(s['score']-r['eta_polished']) for s,r in zip(score,design)]
 if score:
  assert len(score)==len(design)
  assert max(errs)<1e-5 and all(not s['over_ceiling'] for s in score)
  ix=max(range(len(score)),key=lambda k:score[k]['score']);rr=design[ix]
  rows.append(dict(run=d.name,rows=len(design),best_eta=score[ix]['score'],best_row=ix,mask_sha256=hashlib.sha256(rr['mask'].encode()).hexdigest(),max_score_discrepancy=max(errs),result=json.loads((d/'result.json').read_text()) if (d/'result.json').exists() else None))
 checks.append(dict(run=d.name,rows=len(design),scored=len(score)))
summary=dict(runs=rows,audit=checks,source_checks=source_checks,
             binary_rows=sum(c['rows'] for c in checks),scored_rows=sum(c['scored'] for c in checks),
             max_score_discrepancy=max((r['max_score_discrepancy'] for r in rows),default=0),
             completed_workers=len(results),worker_seconds=sum(r['seconds'] for r in results),
             max_worker_rss_mb=max((r['rss_mb'] for r in results),default=0),
             continuous_evals=sum(r.get('evals',0) for r in results))
if rows:summary['best']=max(rows,key=lambda r:r['best_eta'])
(ROOT/'research/lowdesign/codex3/summary.json').write_text(json.dumps(summary,indent=2)+'\n')
print(json.dumps(summary,indent=2))
