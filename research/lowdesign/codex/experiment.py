#!/usr/bin/env python3
"""Track B structured seeds. All lengths in vacuum wavelengths, h=1/40.
Run with the pinned Python, nice 10, and BLAS/OMP threads=1. See --help.
"""
from __future__ import annotations
import argparse, hashlib, itertools, json, os, sys, time, resource
from pathlib import Path
from functools import lru_cache
from concurrent.futures import ProcessPoolExecutor, as_completed
import multiprocessing as mp
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from scipy.optimize import minimize_scalar, curve_fit
ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / 'builder'))
import ldos
import ldos_topopt as top
import ldos_score
CHI = 5+1e-4j
CEIL = {80:205.11629,120:687.16316}
VAC_NORM = {}

def write(path, obj):
    with open(path, 'a', buffering=1) as f:
        f.write(json.dumps(obj, allow_nan=False)+'\n')

def maskstr(mask): return ''.join(np.where(mask, '1', '0'))
def maskhash(mask):
    a=np.asarray(mask)
    data=np.packbits(a.astype(bool)).tobytes() if np.all((a==0)|(a==1)) else np.asarray(a,dtype='<f8').tobytes()
    return hashlib.sha256(data).hexdigest()[:20]

@lru_cache(maxsize=1)
def getgrid(L): return top.Grid(L)

class Scorer:
    def __init__(self,L,out=None,tag=''):
        self.g=getgrid(L); self.L=L; self.out=Path(out) if out else None; self.tag=tag
        self.cache={}; self.evals=0
    def eta(self,mask,f=1.):
        f=float(f); g=self.g
        if f==1.:
            M,im0=g.M,g.im_x0
        else:
            # Rebuild BOTH the frequency-dependent PML vacuum operator and material.
            M=ldos.vacuum_operator(g.nx,g.ny,1/40,20,omega=2*np.pi*f)
            key=(self.L,f)
            if key not in VAC_NORM: VAC_NORM[key]=spla.spsolve(M,g.es)[g.s].imag
            im0=VAC_NORM[key]
        d=np.zeros(g.nx*g.ny,complex); d[g.idx]=(2*np.pi*f)**2*CHI*mask
        e=float(spla.spsolve((M-sp.diags(d)).tocsc(),g.es)[g.s].imag/im0)
        if f==1. and e>CEIL[self.L]: raise RuntimeError(f'OVER CEILING: {e}')
        self.evals+=1
        if self.out: write(self.out/f'evaluations-{os.getpid()}.jsonl',dict(tag=self.tag,mask_id=maskhash(mask),f=f,eta=e))
        return e
    def scan(self,mask,lo=.94,hi=1.06,n=49,characterize=False,anchor=None):
        cache={}
        def ev(f):
            f=float(f)
            if f not in cache: cache[f]=self.eta(mask,f)
            return cache[f]
        fs=np.linspace(lo,hi,n); es=np.array([ev(f) for f in fs]); e1=ev(1.)
        if anchor is not None: ev(anchor)
        peaks=[i for i in range(1,n-1) if es[i]>=es[i-1] and es[i]>=es[i+1]]
        peaks=sorted(peaks,key=lambda i:es[i],reverse=True)[:3]
        for i in peaks:
            minimize_scalar(lambda f:-ev(f),bounds=(fs[i-1],fs[i+1]),method='bounded',options={'xatol':2e-8,'maxiter':35})
        fp=max(cache,key=cache.get); ep=cache[fp]
        rec=dict(eta_f1=e1,eta_peak=ep,f_peak=fp,Q=None,Q_half=None,q_valid=False,scan_lo=lo,scan_hi=hi,scan_n=n,frequency_evals=len(cache))
        if characterize and lo<fp<hi:
            base=float(min(es)); height=ep-base; step=1e-5
            while step<.08:
                if ev(fp-step)<base+height/2 and ev(fp+step)<base+height/2: break
                step*=2
            if step<.08:
                xs=np.linspace(fp-2*step,fp+2*step,81); ys=np.array([ev(f) for f in xs])
                # Shift x to make the narrow-line fit well-conditioned.
                def lor(t,b,a,mu,w,slope): return b+a/(1+((t-mu)/w)**2)+slope*t
                try:
                    p,_=curve_fit(lor,xs-fp,ys,p0=[base,height,0,step/2,0],bounds=([-np.inf,0,-step,1e-7,-np.inf],[np.inf,np.inf,step,4*step,np.inf]),maxfev=10000)
                    b,a,mu,w,slope=p; fit=lor(xs-fp,*p); residual=float(np.sqrt(np.mean((ys-fit)**2))/a)
                    z=ys-(b+slope*(xs-fp)); peak=int(np.argmax(z)); half=a/2
                    left=[k for k in range(peak) if z[k]<=half<z[k+1]]
                    right=[k for k in range(peak,len(z)-1) if z[k]>=half>z[k+1]]
                    qh=None
                    if left and right:
                        k=left[-1]; fl=xs[k]+(half-z[k])*(xs[k+1]-xs[k])/(z[k+1]-z[k])
                        k=right[0]; fr=xs[k]+(half-z[k])*(xs[k+1]-xs[k])/(z[k+1]-z[k])
                        qh=float((fp+mu)/(fr-fl))
                    q=float((fp+mu)/(2*w)); valid=qh is not None and abs(q/qh-1)<.1 and residual<.05
                    rec.update(Q=q,Q_half=qh,q_valid=bool(valid),fit_residual=residual,fit_f=float(fp+mu),fit_width=float(2*w),fit_background=float(b))
                except (RuntimeError,ValueError,FloatingPointError): pass
            fp=max(cache,key=cache.get); rec.update(eta_peak=cache[fp],f_peak=fp,frequency_evals=len(cache))
        return rec

def raster(L,family,p):
    x=(np.arange(L)+.5)/40; y=(np.arange(L)-L//2)/40
    X,Y=np.meshgrid(x,y,indexing='ij'); c=p['c']; r=np.hypot(X-c,Y)
    if family=='onion':
        t=r-p['core']; k=np.floor(t/p['period']); u=t-k*p['period']
        width=p['period']*p['duty']*np.where((X<c)&(k==0),p['thin'],1.)
        mask=(t>=0)&(k<p['rings'])&(u<width)
        if p.get('core_fill',False): mask|=r<p['core']
    elif family in ('disc','ring'):
        mask=(r<=p['radius'])&(r>=p.get('inner',0.))
    elif family in ('square_rods','triangular_rods'):
        a=p['period']; rr=p['rod']; mask=np.zeros((L,L),bool)
        dy=a if family=='square_rods' else a*np.sqrt(3)/2
        for j in range(-int(L/40/dy)-2,int(L/40/dy)+3):
            for i in range(-int(L/40/a)-2,int(L/40/a)+3):
                xx=c+a*(i+(0.5*(j%2) if family=='triangular_rods' else 0))
                yy=j*dy
                if i==0 and j==0: radius=rr*p['defect']
                else: radius=rr
                if radius>0: mask|=(X-xx)**2+(Y-yy)**2<=radius**2
    else: raise ValueError(family)
    return mask.ravel()

def coarse(L,seed=73,multiplier=1):
    rng=np.random.default_rng(seed); jobs=[]
    # Stratified physical ranges; deliberately include quarter-wave-ish ring periods.
    for family,count in [('onion',64),('square_rods',40),('triangular_rods',40),('disc',24),('ring',24)]:
        for j in range(count*multiplier):
            if family=='onion':
                p=dict(c=float(rng.choice([.25,.4,.6,.8,1.])),core=float(rng.choice([.15,.22,.3,.4,.5])),period=float(rng.choice([.28,.32,.35,.38,.42])),duty=float(rng.choice([.25,.3,.4,.5])),rings=int(rng.choice([3,4,5,6])),thin=float(rng.choice([.5,1.])),core_fill=bool(j%2))
            elif 'rods' in family:
                a=float(rng.choice([.32,.36,.40,.44,.48])); p=dict(c=float(rng.choice([.35,.5,.7,.9])),period=a,rod=a*float(rng.choice([.16,.2,.24,.28])),defect=float(rng.choice([0.,.5,1.4])))
            else:
                radius=float(rng.uniform(.38,L/80-.01)); p=dict(c=radius+float(rng.choice([0.,.025,.075])),radius=radius)
                if family=='ring': p['inner']=radius-float(rng.choice([.10,.15,.20,.30]))
            jobs.append(dict(L=L,family=family,params=p,phase='coarse'))
    return jobs

def runjob(job,out,characterize=False):
    t=time.time(); L=job['L']; job=job.copy()
    supplied=job.pop('supplied_mask',None)
    mask=np.array(list(supplied))=='1' if supplied else raster(L,job['family'],job['params'])
    ident=maskhash(mask); s=Scorer(L,out,job['phase']+':'+job['family']+':'+ident)
    rec=s.scan(mask,lo=job.get('lo',.94),hi=job.get('hi',1.06),n=job.get('n',49),characterize=characterize,anchor=job.get('anchor'))
    rec.update(job,L_cells=L,imchi=CHI.imag,mask=maskstr(mask),mask_id=ident,seconds=time.time()-t,peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,eta_polished=rec['eta_f1'],method=job['phase']+':'+job['family'],start=ident)
    write(Path(out)/'points.jsonl',rec)
    return {k:v for k,v in rec.items() if k!='mask'}

def config(out,args,predicted):
    out=Path(out); out.mkdir(parents=True,exist_ok=True)
    (out/'config.json').write_text(json.dumps(dict(command=' '.join(sys.argv),parameters=vars(args),predicted_seconds=predicted,threads=1,process_limit=4,chi=[5,1e-4],ceilings=CEIL),indent=2))
    (out/'designs.jsonl').touch()

def load(path): return [json.loads(line) for line in open(path) if line.strip()]

def select(rows,k=1):
    out=[]
    for family in sorted(set(r['family'] for r in rows)):
        seen=set()
        for r in sorted([r for r in rows if r['family']==family],key=lambda r:r.get('eta_peak',r['eta_polished']),reverse=True):
            if r['mask_id'] not in seen: out.append(r); seen.add(r['mask_id'])
            if len(seen)>=k: break
    return out

def main():
    ap=argparse.ArgumentParser(); ap.add_argument('mode',choices=['validate','coarse','refine','characterize','diagnose','optimize','tune','extend'])
    ap.add_argument('--out',required=True); ap.add_argument('--input'); ap.add_argument('--L',type=int,default=80,choices=[80,120]); ap.add_argument('--workers',type=int,default=4,choices=range(1,5)); ap.add_argument('--seed',type=int,default=73); ap.add_argument('--multiplier',type=int,default=1); ap.add_argument('--count',type=int,default=20); ap.add_argument('--top',type=int,default=1)
    ap.add_argument('--scan-n',type=int,default=0,help='Override frequency scan points; 0 uses mode default')
    a=ap.parse_args(); config(a.out,a,600); out=Path(a.out)
    if a.mode=='validate':
        r=load(ROOT/'runs/20261110T155715Z-desktop-bound-seed-L2-imchi4/designs.jsonl')[0]; mask=np.array(list(r['mask']))=='1'
        s=Scorer(80,out,'validation'); t=time.time(); e=s.eta(mask); ref=ldos_score.fdfd_eta(80,CHI,mask); err=abs(e-ref)
        assert err<1e-9
        # Also test the explicit frequency-rebuild path at exactly the target frequency.
        g=s.g; M=ldos.vacuum_operator(g.nx,g.ny,1/40,20,omega=2*np.pi); d=np.zeros(g.nx*g.ny,complex); d[g.idx]=(2*np.pi)**2*CHI*mask
        explicit=float(spla.spsolve((M-sp.diags(d)).tocsc(),g.es)[g.s].imag/spla.spsolve(M,g.es)[g.s].imag)
        assert abs(e-explicit)<1e-9
        write(out/'validation.jsonl',dict(eta=e,reference=ref,explicit_rebuild=explicit,error=err,seconds=time.time()-t,source='runs/20261110T155715Z-desktop-bound-seed-L2-imchi4/designs.jsonl'))
        r.update(method='existing-mask-validation',params={},start='validation',eta_polished=e); write(out/'designs.jsonl',r); print(e,ref,err,flush=True); return
    if a.mode=='coarse': jobs=coarse(a.L,a.seed,a.multiplier)
    else:
        rows=load(a.input); chosen=select(rows,a.top); rng=np.random.default_rng(a.seed); jobs=[]
        if a.mode in ('optimize','tune'):
            with ProcessPoolExecutor(max_workers=a.workers, mp_context=mp.get_context('fork')) as pool:
                for f in as_completed([pool.submit(optimize,r,a,out) for r in chosen]): f.result()
            return
        for r in chosen:
            if a.mode=='diagnose': jobs.append(dict(L=r['L_cells'],family=r['family'],params=r['params'],phase='diagnose',supplied_mask=r['mask'],parent_method=r['method'],lo=.985,hi=1.015,n=121))
            elif a.mode=='characterize': jobs.append(dict(L=r['L_cells'],family=r['family'],params=r['params'],phase='characterize',lo=min(.94,r.get('scan_lo',.94)),hi=max(1.06,r.get('scan_hi',1.06)),n=1201 if r['L_cells']==120 else 121,anchor=r.get('f_peak')))
            elif a.mode=='extend':
                p=r['params'].copy()
                if r['family']=='onion': p['rings']+=3
                if r['family'] in ('disc','ring'):
                    for key in ('c','radius','inner'):
                        if key in p: p[key]*=1.5
                jobs.append(dict(L=120,family=r['family'],params=p,phase='extend'))
                for i in range(a.count):
                    q=perturb(p,r['family'],rng,.05)
                    jobs.append(dict(L=120,family=r['family'],params=q,phase='extend'))
            else:
                for i in range(a.count):
                    p=perturb(r['params'],r['family'],rng,.025)
                    jobs.append(dict(L=r['L_cells'],family=r['family'],params=p,phase='refine',lo=max(.9,r['f_peak']-.025),hi=min(1.1,r['f_peak']+.025),n=31))
    if a.scan_n:
        for j in jobs: j['n']=a.scan_n
    config(a.out,a,sum(j.get('n',49)+60 for j in jobs)*(.16 if a.L==80 else .26)/a.workers)
    with ProcessPoolExecutor(max_workers=a.workers, mp_context=mp.get_context('fork')) as pool:
        fs=[pool.submit(runjob,j,a.out,a.mode in ('characterize','diagnose')) for j in jobs]
        for i,f in enumerate(as_completed(fs)):
            r=f.result(); print(json.dumps(dict(done=i+1,total=len(jobs),**r)),flush=True)
    for r in select(load(out/'points.jsonl')): write(out/'designs.jsonl',r)

def perturb(p,family,rng,scale):
    q=p.copy()
    keys=['c','core','period','duty'] if family=='onion' else ['c','period','rod','defect'] if 'rods' in family else ['c','radius']+(['inner'] if family=='ring' else [])
    for key in rng.choice(keys,size=int(rng.integers(1,3)),replace=False):
        q[key]=float(max(.01,q[key]+rng.normal(0,scale)))
    if family=='onion': q['duty']=min(.8,q['duty'])
    return q

def optimize(r,a,out):
    t0=time.time()
    L=r['L_cells']; grid=getgrid(L); mask=np.array(list(r['mask']))=='1'; tag=r['family']+':'+r['mask_id']; s=Scorer(L,out,tag)
    original_grad=grid.eta_grad
    def logged_grad(chi,rho):
        e,g=original_grad(chi,rho)
        binary=bool(np.all((rho==0)|(rho==1)))
        if binary and e>CEIL[L]: raise RuntimeError(f'OVER CEILING: {e}')
        write(out/f'optimizer-evaluations-{os.getpid()}.jsonl',dict(tag=tag,eta=float(e),binary=binary,rho_id=hashlib.sha256(rho.tobytes()).hexdigest()[:20]))
        return e,g
    grid.eta_grad=logged_grad
    tr=top.Tracer(out/f'trace-{r["mask_id"]}.jsonl'); initial=s.eta(mask)
    if a.mode=='tune':
        # Family coordinates target f=1 directly, then strictly single-pixel greedy moves.
        p=r['params'].copy(); best=initial; rng=np.random.default_rng(a.seed)
        length_keys=['c','core','period'] if r['family']=='onion' else ['c','period','rod'] if 'rods' in r['family'] else ['c','radius']+(['inner'] if r['family']=='ring' else [])
        # A continuum resonance shifts approximately as f -> f/scale; rasterization
        # and the fixed source/PML prevent this from being an exact transformation.
        for scale in np.linspace(r['f_peak']-.015,r['f_peak']+.015,31):
            q=r['params'].copy()
            for key in length_keys: q[key]*=float(scale)
            trial=raster(L,r['family'],q); e=s.eta(trial)
            write(out/'tuning.jsonl',dict(parent=tag,scale=float(scale),params=q,eta=e,mask_id=maskhash(trial)))
            if e>best: best=e; mask=trial; p=q
        for i in range(a.count):
            q=perturb(p,r['family'],rng,.015 if i<a.count//2 else .005); trial=raster(L,r['family'],q); e=s.eta(trial)
            write(out/'tuning.jsonl',dict(parent=tag,i=i,params=q,eta=e,mask_id=maskhash(trial)))
            if e>best: best=e; mask=trial; p=q
        accepted=[]
        for round_ in range(20):
            e,g=grid.eta_grad(CHI,mask.astype(float)); gain=g*(1-2*mask); candidates=np.argsort(-gain)[:a.count]
            improved=False
            for j in candidates:
                trial=mask.copy(); trial[j]^=True; e=s.eta(trial)
                if e>best:
                    best=e; mask=trial; accepted.append(int(j)); improved=True; break
            if not improved: break
        final=s.eta(mask); extra=dict(eta_initial=initial,eta_continuous=None,eta_threshold=None,accepted_single_pixels=accepted,tuned_family_params=p)
    else:
        # High beta with a modest filter preserves topology without saturating all gradients.
        old=top.BETAS; top.BETAS=(8,16,32,64,128,256,512,1024)
        try: rp,hist=top.run_start(grid,CHI,top.conic_filter(L,1.5),mask.astype(float),a.count,tr,tag)
        finally: top.BETAS=old
        cont=s.eta(rp); mask=rp>.5; thr=s.eta(mask)
        mask,final,evals=top.flip_polish(grid,CHI,mask,300,tr,tag)
        final=s.eta(mask); extra=dict(eta_initial=initial,eta_continuous=cont,eta_threshold=thr,stages=hist,flip_evals=evals)
        np.save(out/f'continuous-{r["mask_id"]}.npy',rp)
    rec=dict(L_cells=L,imchi=CHI.imag,mask=maskstr(mask),mask_id=maskhash(mask),eta_polished=final,eta_f1=final,method=a.mode+':'+r['family'],family=r['family'],params=r['params'],start=tag,parent_mask_id=r['mask_id'],seconds=time.time()-t0,peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,**extra)
    write(out/'designs.jsonl',rec); print(json.dumps({k:v for k,v in rec.items() if k!='mask'}),flush=True)
    grid.eta_grad=original_grad

if __name__=='__main__': main()
