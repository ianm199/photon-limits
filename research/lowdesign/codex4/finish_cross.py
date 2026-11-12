"""Resume the existing closing crossover: complete saved state, exact repair."""
import argparse,json,time
from datetime import datetime,timezone
from pathlib import Path
import numpy as np
from experiment import Run,completion,ascent,exact,CHI,dump,loadmask
root=Path(__file__).resolve().parents[3];out=root/'runs/20261111T185420Z-desktop-lowdesign-codex4-closing-cross-release';cfg=json.loads((out/'config.json').read_text());a=argparse.Namespace(**cfg['args'])
r=Run.__new__(Run);r.a=a;r.out=out;r.t0=time.monotonic()-(time.time()-(out/'config.json').stat().st_mtime);r.mask=loadmask(a.input);r.geom=exact.Geometry(80)
files=list(out.glob('refix-*.npy'));last=max(int(p.stem.split('-')[-1]) for p in files)
free=np.flatnonzero(r.mask!=loadmask(a.other));rho=np.load(out/'released.npy')
for stage in range(last+1):
 n=max(8,int(len(free)*a.keep));order=free[np.argsort(np.minimum(rho[free],1-rho[free]),kind='stable')];free=np.sort(order[len(free)-n:]);rho=np.load(out/f'refix-{stage}.npy')
while len(free)>8:
 n=max(8,int(len(free)*a.keep));order=free[np.argsort(np.minimum(rho[free],1-rho[free]),kind='stable')];fix=order[:len(free)-n];rho[fix]=rho[fix]>=.5;free=np.sort(order[len(free)-n:])
(out/'finish_cross_snapshot.py').write_text(Path(__file__).read_text());r.log(phase='resume_completion',saved_stage=last,free=free.tolist(),reason='stalled infeasible phase refinement; preserve time for exact binary repair')
b=completion(r,rho,free);e=float(r.geom.eta(CHI,b));r.row(b,e,'closing crossover refix final',saved_stage=last,interrupted_refinement=True);(out/'mask-final.txt').write_text(exact.mask_str(b));r.finish(eta_start=float(r.geom.eta(CHI,r.mask)),eta_final=e,interrupted_refinement=True,evals_unavailable=True,hamming=int(np.sum(b!=r.mask)))
second=root/'runs'/f'{datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")}-desktop-lowdesign-codex4-closing-cross-ascent'
a.mode='ascent';a.input=str(out/'mask-final.txt');a.out=str(second);a.seconds=180
r=Run(a);ascent(r);dump(root/'research/lowdesign/codex4/closing-cross-state.json',dict(paths=[str(out),str(second)],phase='ascent',result=json.loads((second/'result.json').read_text())))
