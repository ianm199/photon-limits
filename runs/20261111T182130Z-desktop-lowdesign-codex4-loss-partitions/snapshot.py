"""Direct discrete loss partitions only; no exact engine at 3λ."""
import argparse,hashlib,json,os,resource,sys,time
from pathlib import Path
import numpy as np
from experiment import exact,CHI,dump,append
p=argparse.ArgumentParser();p.add_argument('--inputs',nargs='+',required=True);p.add_argument('--out',required=True);a=p.parse_args()
out=Path(a.out);out.mkdir();t0=time.monotonic()
dump(out/'config.json',dict(command=sys.argv,predicted_seconds=10,args=vars(a),threads=os.environ.get('OPENBLAS_NUM_THREADS')))
(out/'snapshot.py').write_text(Path(__file__).read_text())
results=[]
for src in a.inputs:
 rows=[json.loads(s) for s in Path(src).read_text().splitlines()];r=rows[-1];L=r['L_cells'];mask=exact.mask_from(r['mask']);g=exact.Geometry(L)
 M,im0=g.vacuum(1.);lu=g.lu(CHI,mask,1.);b=np.zeros(g.n,complex);b[g.s]=1.;x=lu.solve(b)
 total=float(x[g.s].imag);absorb=float((2*np.pi)**2*CHI.imag*np.sum(abs(x[g.idx])**2*mask));rad=float(-np.vdot(x,M@x).imag)
 rec=dict(source=src,L_cells=L,eta=total/im0,absorption=absorb,radiation=rad,total=total,absorption_fraction=absorb/total,radiation_fraction=rad/total,balance_relative_error=(total-absorb-rad)/total,mask_sha256=hashlib.sha256(r['mask'].encode()).hexdigest())
 results.append(rec);print(json.dumps(rec),flush=True)
 append(out/'designs.jsonl',dict(L_cells=L,imchi=1e-4,mask=r['mask'],eta_polished=total/im0,start='loss diagnostic',method='direct algebraic loss balance',params=dict(source=src)))
 np.savez(out/f'field-L{L}.npz',field=x.reshape(g.nx,g.ny),mask=mask.reshape(L,L))
dump(out/'diagnostics.json',results);dump(out/'result.json',dict(seconds=time.monotonic()-t0,rss_mb=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024))
