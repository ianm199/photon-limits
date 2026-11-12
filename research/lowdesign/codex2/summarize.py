"""Audit Track D saved designs and independently evaluate saved grey densities."""
import json
import os
from pathlib import Path
import sys
import numpy as np
ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT/'builder'))
from ldos_score import fdfd_eta


def main():
    runs=sorted((ROOT/'runs').glob('*-desktop-lowdesign-codex2-*'))
    summaries=[]
    best=None
    for run in runs:
        if not (run/'result.json').exists():
            continue
        rows=[json.loads(s) for s in (run/'designs.jsonl').read_text().splitlines()]
        scorepath=run/'designs.scores.jsonl'
        scores=[json.loads(s) for s in scorepath.read_text().splitlines()] if scorepath.exists() else []
        if len(rows)!=len(scores):
            raise ValueError(f'Incomplete independent rescoring: {run} {len(rows)} {len(scores)}')
        deviations=[]
        for r,s in zip(rows,scores):
            assert r['start']==s['start'] and r['L_cells']==80 and r['imchi']==1e-4
            assert len(r['mask'])==6400 and set(r['mask'])<=set('01')
            assert 'method' in r and 'params' in r
            assert not s['over_ceiling']
            err=abs(r['eta_polished']-s['score'])
            deviations.append(err)
            assert err<1e-6*max(1.,abs(s['score'])), (run,err)
            if best is None or s['score']>best['score']:
                best=dict(score=s['score'],run=str(run.relative_to(ROOT)),row=r,score_record=s)
        summary=dict(run=str(run.relative_to(ROOT)),result=json.loads((run/'result.json').read_text()),
                     binary_count=len(rows),best_binary=max(s['score'] for s in scores),
                     max_score_discrepancy=max(deviations),
                     scoring_source=sorted(set(s['score_source'] for s in scores)))
        enum=[r for r in rows if r['method']=='exhaustive-fractional-completion']
        if enum:
            free=enum[0]['params']['free']
            assert sorted(r['params']['code'] for r in enum)==list(range(1<<len(free)))
            assert len({r['mask'] for r in enum})==1<<len(free)
            fixed=[i for i in range(6400) if i not in free]
            fixed_pattern=''.join(enum[0]['mask'][i] for i in fixed)
            for r in enum:
                assert ''.join(r['mask'][i] for i in fixed)==fixed_pattern
                assert [int(r['mask'][i]) for i in free]==[(r['params']['code']>>j)&1 for j in range(len(free))]
            summary['enumeration_audit']='All assignments present exactly once; fixed background identical.'
        thresholds=[(r,s) for r,s in zip(rows,scores) if r['method']=='threshold-control']
        if thresholds:
            tr,ts=max(thresholds,key=lambda rs:rs[1]['score'])
            summary['best_threshold_control']=dict(eta=ts['score'],threshold=tr['params']['threshold'])
        grey_path=run/'best_grey.npy'
        if not grey_path.exists() and (run/'repair_stages.json').exists():
            stages=json.loads((run/'repair_stages.json').read_text())
            grey_stages=[r for r in stages if r['free']>0]
            top=max(grey_stages,key=lambda r:r['eta_after_repair'])
            grey_path=run/f"repair-{top['stage']}.npy"
            summary['best_intermediate_grey_stage']=top['stage']
        if grey_path.exists():
            rho=np.load(grey_path)
            assert rho.shape==(6400,) and np.all((rho>=0)&(rho<=1))
            e=fdfd_eta(80,5+1e-4j,rho)
            expected=(summary['result']['eta_grey'] if 'eta_grey' in summary['result']
                      else top['eta_after_repair'])
            assert abs(e-expected)<1e-6*max(1.,abs(e))
            fresh=dict(eta_grey=e,grey=float(np.mean(4*rho*(1-rho))),
                       density_file=str(grey_path.relative_to(ROOT)),
                       fraction_intermediate=float(np.mean((rho>1e-8)&(rho<1-1e-8))),
                       evaluator='builder.ldos_score.fdfd_eta on continuous rho; NOT binary')
            (run/'grey_fresh_score.json').write_text(json.dumps(fresh,indent=2)+'\n')
            summary['grey_fresh']=fresh
        summaries.append(summary)
    target=ROOT/'research/lowdesign/codex2'
    bestgrey=max((s['grey_fresh'] for s in summaries if 'grey_fresh' in s),key=lambda s:s['eta_grey'])
    (target/'summary.json').write_text(json.dumps(dict(runs=summaries,best_binary=best,best_grey=bestgrey),indent=2)+'\n')
    for s in summaries:
        print(json.dumps({k:v for k,v in s.items() if k!='result'}))
    print('BEST_BINARY', best['score'], best['run'],best['row']['start'])

if __name__=='__main__':
    main()
