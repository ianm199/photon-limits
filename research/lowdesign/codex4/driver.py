"""One process per release+exact cycle, with immutable artifacts."""
import argparse,gc,json,sys,time
from datetime import datetime,timezone
from pathlib import Path
from experiment import Run,release,ascent,dump
p=argparse.ArgumentParser()
p.add_argument('--input',required=True);p.add_argument('--name',required=True)
p.add_argument('--seed',type=int,default=20261141)
p.add_argument('--free',type=int,default=512);p.add_argument('--iterations',type=int,default=300)
p.add_argument('--repair-iterations',type=int,default=90)
p.add_argument('--neighborhood',default='interface');p.add_argument('--other',default='')
p.add_argument('--ascent-seconds',type=float,default=420);p.add_argument('--release-seconds',type=float,default=600)
p.add_argument('--keep',type=float,default=.65);a=p.parse_args()
ROOT=Path(__file__).resolve().parents[3];paths=[]
for mode in ('release','ascent'):
 stamp=datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ')
 out=ROOT/'runs'/f'{stamp}-desktop-lowdesign-codex4-{a.name}-{mode}'
 ar=argparse.Namespace(mode=mode,input=a.input if mode=='release' else str(paths[-1]/'mask-final.txt'),out=str(out),seconds=a.release_seconds if mode=='release' else a.ascent_seconds,moves=1000,triples=1,anchors=4,eager_triples=1,proposals='',seed=a.seed,free=a.free,iterations=a.iterations,repair_iterations=a.repair_iterations,neighborhood=a.neighborhood,optimizer='phase-SLSQP',guide_loss=1e-4,other=a.other,keep=a.keep)
 r=Run(ar);(out/'driver_snapshot.py').write_text(Path(__file__).read_text());paths.append(out)
 (release if mode=='release' else ascent)(r);gc.collect()
 dump(ROOT/f'research/lowdesign/codex4/{a.name}-state.json',dict(paths=list(map(str,paths)),phase=mode,result=json.loads((out/'result.json').read_text())))
