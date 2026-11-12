"""Freshly validate the final known pair/triple from a fixed parent; no new search."""
import argparse,json
from pathlib import Path
from experiment import Run,CHI,dump,exact
p=argparse.ArgumentParser();p.add_argument('--input',required=True);p.add_argument('--neighborhood',required=True);p.add_argument('--out',required=True);p.add_argument('--seconds',type=float,default=60);p.add_argument('--seed',type=int,default=0);a=p.parse_args();r=Run(a)
(r.out/'finalize_snapshot.py').write_text(Path(__file__).read_text())
n=json.loads(Path(a.neighborhood).read_text());e=r.geom.eta(CHI,r.mask);assert abs(e-n['reference'])<1e-6
r.row(r.mask,e,'closing scan parent');best=float(e);winner=r.mask.copy();checks=[]
for name,S,pred in [('pair',n['best_pair_indices'],n['best_pair']),('triple',n['triple'],n['best_restricted_triple'])]:
 b=r.mask.copy();b[S]^=True;eta=float(r.geom.eta(CHI,b));assert abs(eta-pred)<1e-6
 checks.append(dict(kind=name,flip=S,predicted=pred,fresh=eta,error=abs(eta-pred)))
 if eta>best:
  best=eta;winner=b;r.row(b,eta,'closing exact '+name,flip=S,reference=a.input,reference_eta=float(e))
(r.out/'mask-final.txt').write_text(exact.mask_str(winner));dump(r.out/'closing_checks.json',checks);r.finish(eta_start=float(e),eta_final=best,checks=checks)
