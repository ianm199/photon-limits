"""Complete a saved, still phase-feasible 15-variable state, then exact ascent."""
import argparse,gc,json
from datetime import datetime,timezone
from pathlib import Path
import numpy as np
from experiment import Run,completion,ascent,exact,CHI,dump
p=argparse.ArgumentParser();p.add_argument('--release',required=True);p.add_argument('--stage',type=int,default=11);p.add_argument('--seconds',type=float,default=240);a=p.parse_args()
root=Path(__file__).resolve().parents[3];src=Path(a.release);cfg=json.loads((src/'config.json').read_text())['args'];u=np.load(src/'phase_direction.npy');free=np.sort(np.argsort(-u,kind='stable')[:cfg['free']]);rho=np.load(src/'released.npy')
for stage in range(a.stage+1):
 n=max(8,int(len(free)*cfg['keep']));order=free[np.argsort(np.minimum(rho[free],1-rho[free]),kind='stable')];free=np.sort(order[len(free)-n:]);rho=np.load(src/f'refix-{stage}.npy')
assert len(free)<=16
stamp=datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ');out=root/'runs'/f'{stamp}-desktop-lowdesign-codex4-early15-completion'
ar=argparse.Namespace(input=cfg['input'],out=str(out),seconds=30,seed=20261147,mode='completion',source_release=str(src),stage=a.stage,free=free.tolist())
r=Run(ar);(out/'early_complete_snapshot.py').write_text(Path(__file__).read_text());np.save(out/'rho.npy',rho);np.save(out/'free.npy',free)
b=completion(r,rho,free);e=float(r.geom.eta(CHI,b));r.row(b,e,'early exact completion final',origin_release=str(src),stage=a.stage,free=free.tolist());(out/'mask-final.txt').write_text(exact.mask_str(b));r.finish(eta_final=e,enumerated=1<<len(free));gc.collect()
second=root/'runs'/f'{datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")}-desktop-lowdesign-codex4-early15-ascent'
ar=argparse.Namespace(input=str(out/'mask-final.txt'),out=str(second),seconds=a.seconds,seed=20261147,mode='ascent',moves=1000,triples=1,anchors=4,eager_triples=1,proposals='')
r=Run(ar);ascent(r);dump(root/'research/lowdesign/codex4/early15-state.json',dict(paths=[str(out),str(second)],phase='ascent',result=json.loads((second/'result.json').read_text())))
