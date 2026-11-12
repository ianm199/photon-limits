"""Bounded final single-pixel tuning, sampling the whole gradient-rank range."""
import argparse,json,os,sys,time
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent))
from experiment import Scorer,CHI,load,write,maskhash,maskstr
ap=argparse.ArgumentParser(); ap.add_argument('--input',required=True); ap.add_argument('--out',required=True); ap.add_argument('--budget',type=int,default=400); a=ap.parse_args()
out=Path(a.out); out.mkdir(exist_ok=True,parents=True)
(out/'config.json').write_text(json.dumps(dict(command=' '.join(sys.argv),parameters=vars(a),predicted_seconds=120,threads=1,method='exact fresh solves; logarithmic gradient-rank coverage of both flip signs'),indent=2))
r=max(load(a.input),key=lambda r:r['eta_polished']); L=r['L_cells']; mask=np.array(list(r['mask']))=='1'
s=Scorer(L,out,'weak-single-flips:'+r['mask_id']); best=s.eta(mask); initial=best; accepted=[]; tried=0; t0=time.time()
while tried<a.budget:
    e,g=s.g.eta_grad(CHI,mask.astype(float))
    write(out/f'optimizer-evaluations-{os.getpid()}.jsonl',dict(eta=float(e),binary=True,mask_id=maskhash(mask)))
    gain=g*(1-2*mask); lists=[]
    for sign in (1,-1):
        order=np.argsort(-sign*gain); order=order[sign*gain[order]>0]
        ranks=np.unique(np.geomspace(1,max(1,len(order)),180).astype(int)-1)
        lists.append(order[ranks] if len(order) else [])
    candidates=[]
    for rank in range(max(map(len,lists))):
        for ls in lists:
            if rank<len(ls): candidates.append(int(ls[rank]))
    improved=False; origin=maskhash(mask)
    for j in candidates:
        if tried>=a.budget: break
        trial=mask.copy(); trial[j]^=True; value=s.eta(trial); tried+=1
        accept=value>best+1e-10
        write(out/'trials.jsonl',dict(evaluation=tried,parent_mask_id=origin,pixel=j,predicted_gain=float(gain[j]),eta=value,accepted=bool(accept),trial_mask_id=maskhash(trial)))
        if accept:
            mask=trial; best=value; accepted.append(j); improved=True
            print(json.dumps(dict(evaluation=tried,eta=best,pixel=j)),flush=True)
            break
    if not improved: break
final=s.eta(mask)
rec=dict(r,mask=maskstr(mask),mask_id=maskhash(mask),eta_polished=final,eta_f1=final,method='weak-single-flips:'+r['family'],start='weak:'+r['mask_id'],parent_mask_id=r['mask_id'],eta_initial=initial,accepted_single_pixels=accepted,trial_evals=tried,seconds=time.time()-t0)
write(out/'designs.jsonl',rec)
print(json.dumps({k:v for k,v in rec.items() if k not in ('mask','stages')}),flush=True)
