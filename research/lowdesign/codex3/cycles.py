"""Two predeclared release/exact-polish cycles, one scientific process."""
import argparse,gc,hashlib,json,sys
from datetime import datetime,timezone
from pathlib import Path
from experiment import Run,release,ascent,dump,loadmask,exact,CHI
p=argparse.ArgumentParser();p.add_argument('--input',required=True);p.add_argument('--start-cycle',type=int,default=0);a=p.parse_args()
ROOT=Path(__file__).resolve().parents[3];parent=a.input;best=float(exact.Geometry(80).eta(CHI,loadmask(parent)))
state_path=ROOT/'research/lowdesign/codex3/cycles_state.json'
states=json.loads(state_path.read_text()) if a.start_cycle and state_path.exists() else []
for cycle,kind in enumerate(('interface','patch')):
 if cycle<a.start_cycle:continue
 paths=[]
 for mode in ('release','ascent'):
  stamp=datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ')
  out=str(ROOT/'runs'/f'{stamp}-desktop-lowdesign-codex3-cycle{cycle+1}-{mode}')
  ar=argparse.Namespace(mode=mode,input=parent if mode=='release' else paths[-1]+'/mask-final.txt',out=out,seconds=400 if mode=='release' else 180,moves=200,triples=1,anchors=8,eager_triples=1,proposals='',seed=20261120+cycle,free=512,iterations=300,repair_iterations=90,neighborhood=kind,optimizer='phase-SLSQP',guide_loss=1e-4)
  r=Run(ar);(r.out/'cycles_snapshot.py').write_text(Path(__file__).read_text());paths.append(out)
  (release if mode=='release' else ascent)(r);gc.collect()
 result=json.loads((Path(paths[-1])/'result.json').read_text());e=result['eta_final'];accepted=bool(e>best)
 if accepted:best=e;parent=paths[-1]+'/mask-final.txt'
 states.append(dict(cycle=cycle+1,neighborhood=kind,paths=paths,eta=e,accepted=accepted,best=best,parent=parent))
 dump(ROOT/'research/lowdesign/codex3/cycles_state.json',states)
 print(json.dumps(states[-1]),flush=True)
