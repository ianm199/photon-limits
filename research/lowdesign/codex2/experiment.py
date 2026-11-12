"""Track D experiments. All output stays in a codex2 run directory."""
from __future__ import annotations
import argparse
import json
import os
from pathlib import Path
import resource
import shlex
import sys
import time
import hashlib

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / 'builder'))
import numpy as np
import scipy
from scipy.optimize import minimize
from scipy.ndimage import gaussian_filter
from scipy.special import ndtr
from ldos_topopt import Grid, conic_filter, flip_polish, Tracer

CHI = 5 + 1e-4j
SEED = ROOT / 'runs/20261110T155715Z-desktop-bound-seed-L2-imchi4/seed_rho.npy'


def dump(path, obj):
    Path(path).write_text(json.dumps(obj, indent=2) + '\n')


def append(path, obj):
    with open(path, 'a') as f:
        f.write(json.dumps(obj) + '\n')


class Oracle:
    def __init__(self, out):
        self.grid = Grid(80)
        self.out = out
        self.evals = 0
        self.t0 = time.monotonic()
        self.last_x = None
        self.last_e = None
        self.last_g = None

    def eg(self, rho):
        e, g = self.grid.eta_grad(CHI, rho)
        self.evals += 1
        self.last_x, self.last_e, self.last_g = rho.copy(), float(e), g.copy()
        if self.evals % 50 == 0:
            rec = dict(evals=self.evals, eta=float(e), seconds=time.monotonic()-self.t0,
                       rss_mb=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024)
            append(self.out/'trace.jsonl', rec)
            print(json.dumps(rec), flush=True)
        return float(e), g

    def row(self, mask, eta, method, params, start):
        mask = np.asarray(mask)
        assert mask.size == 6400 and np.all((mask == 0) | (mask == 1))
        rec = dict(L_cells=80, imchi=1e-4, mask=''.join(mask.astype(int).astype(str)),
                   eta_polished=float(eta), method=method, params=params, start=start)
        append(self.out/'designs.jsonl', rec)
        return rec

    def polish(self, mask, budget, tag):
        # Existing baseline only: Track A owns new flip-scoring algorithms.
        return flip_polish(self.grid, CHI, mask.astype(bool).copy(), budget,
                           Tracer(str(self.out/'polish_trace.jsonl')), tag)


def optimize(o, rho, maxiter, tag, free=None, objective='log'):
    if free is None:
        free = np.arange(rho.size)
    fixed = rho.copy()
    count = 0
    history = []
    start_evals = o.evals
    t0 = time.monotonic()

    def fun(z):
        r = fixed.copy()
        r[free] = z
        e, g = o.eg(r)
        if e <= 0 or not np.isfinite(e):
            raise ValueError(f'Nonpositive/nonfinite physical LDOS: {e}')
        if objective == 'log':
            return -np.log(e), -g[free]/e
        return -e, -g[free]

    def callback(z):
        nonlocal count
        count += 1
        if count in (100, 500, 1000, 2000, 3000) or count % 250 == 0:
            r = fixed.copy()
            r[free] = z
            if np.array_equal(r, o.last_x):
                e, g = o.last_e, o.last_g
            else:
                e, g = o.eg(r)
            rec = dict(tag=tag, nit=count, evals=o.evals-start_evals, eta=e,
                       grey=float(np.mean(4*r*(1-r))), seconds=time.monotonic()-t0)
            history.append(rec)
            append(o.out/'iterations.jsonl', rec)
            np.save(o.out/f'{tag}-iter{count}.npy', r)
            print(json.dumps(rec), flush=True)

    res = minimize(fun, rho[free], jac=True, method='L-BFGS-B',
                   bounds=[(0., 1.)]*len(free), callback=callback,
                   options=dict(maxiter=maxiter, maxfun=max(20000, 6*maxiter),
                                ftol=1e-13, gtol=1e-7, maxls=40, maxcor=20))
    rho = fixed.copy()
    rho[free] = res.x
    e, g = o.eg(rho)  # fresh physical solve, independent of scipy cached fun
    glog = g[free]/e
    pg = rho[free] - np.clip(rho[free] + glog, 0, 1)
    info = dict(tag=tag, eta_grey=e, nit=int(res.nit), nfev=int(res.nfev),
                evals=o.evals-start_evals, success=bool(res.success), message=str(res.message),
                projected_log_gradient_inf=float(np.max(np.abs(pg))),
                grey=float(np.mean(4*rho*(1-rho))),
                fractional_pixels=int(np.count_nonzero((rho>1e-8)&(rho<1-1e-8))),
                seconds=time.monotonic()-t0, free_pixels=len(free), objective=objective)
    append(o.out/'optimization.jsonl', info)
    np.save(o.out/f'{tag}.npy', rho)
    print(json.dumps(info), flush=True)
    return rho, info


def gradient_check(o, rho):
    # Central differences restricted to interior variables, several step sizes.
    rng = np.random.default_rng(791)
    v = rng.standard_normal(6400)
    v[(rho < .02) | (rho > .98)] = 0
    v /= np.linalg.norm(v)
    e, g = o.eg(rho)
    pred = float(g@v)
    checks=[]
    for h in (1e-3, 1e-4, 1e-5):
        ep, _ = o.eg(rho+h*v)
        em, _ = o.eg(rho-h*v)
        fd = (ep-em)/(2*h)
        checks.append(dict(h=h, adjoint=pred, finite_difference=fd,
                           relative_error=abs(fd-pred)/max(abs(fd),abs(pred),1e-12)))
    dump(o.out/'gradient_check.json', checks)
    if min(c['relative_error'] for c in checks) > 1e-4:
        raise ValueError('Gradient check failed')


def grey(a, o):
    rho = np.load(a.input) if a.input else (np.load(SEED) if a.start=='bound' else np.full(6400,.5))
    gradient_check(o, rho)
    rho, info = optimize(o, rho, a.iterations, 'grey', objective=a.objective)
    restarts = [info.copy()]
    total_nit = info['nit']
    for j in range(a.restarts):
        if total_nit >= a.iterations or info['projected_log_gradient_inf'] < 1e-6:
            break
        rho, info = optimize(o, rho, a.iterations-total_nit, f'grey-restart{j+1}',
                             objective=a.objective)
        total_nit += info['nit']
        restarts.append(info.copy())
    info.update(total_nit=total_nit, restart_segments=restarts)
    np.save(o.out/'best_grey.npy', rho)
    b = rho >= .5
    et, _ = o.eg(b.astype(float))
    o.row(b, et, 'grey-threshold', dict(start=a.start, objective=a.objective), 'threshold')
    b, ep, ne = o.polish(b, a.polish, 'grey-threshold')
    o.row(b, ep, 'grey-threshold-polish', dict(start=a.start, budget=a.polish, evals=ne), 'polished')
    info.update(eta_threshold=et, eta_binary_polished=ep, polish_evals=ne)
    return info


def rounding(a, o):
    rho = np.load(a.input) if a.input else np.load(SEED)
    rng = np.random.default_rng(a.seed)
    summaries=[]
    families = [('bernoulli',0.,0.), ('filtered-r2',2.,0.), ('filtered-r4',4.,0.),
                ('copula-s1.5',0.,1.5), ('copula-s3',0.,3.)]
    for name, radius, sigma in families:
        p = np.asarray(conic_filter(80,radius) @ rho).ravel()
        scores=[]
        best=(-np.inf,None,None)
        if sigma:
            impulse=np.zeros((80,80)); impulse[0,0]=1
            std=np.linalg.norm(gaussian_filter(impulse,sigma,mode='wrap'))
        for i in range(a.samples):
            if sigma:
                z=gaussian_filter(rng.standard_normal((80,80)),sigma,mode='wrap')/std
                u=ndtr(z).ravel()  # correct uniform marginals, periodic correlations
            else:
                u=rng.random(6400)
            mask=u<p
            e,_=o.eg(mask.astype(float))
            params=dict(family=name, sample=i, seed=a.seed, radius=radius, sigma=sigma,
                        density=str(a.input or SEED))
            o.row(mask,e,'randomized-rounding',params,f'{name}-{i}')
            scores.append(e)
            if e>best[0]:
                best=(e,mask.copy(),i)
        b,ep,ne=o.polish(best[1],a.polish,name)
        o.row(b,ep,'randomized-rounding-polish',dict(family=name,sample=best[2],
                    budget=a.polish,evals=ne,seed=a.seed),f'{name}-polished')
        summary=dict(family=name,n=a.samples,min=min(scores),median=float(np.median(scores)),
                     mean=float(np.mean(scores)),q90=float(np.quantile(scores,.9)),max=max(scores),
                     above_floor=int(np.sum(np.array(scores)>24.366)),
                     eta_polished=ep,polish_evals=ne)
        summaries.append(summary)
        dump(o.out/'distributions.json',summaries)
        print(json.dumps(summary),flush=True)
    for i,t in enumerate(np.linspace(.05,.95,19)):
        b=rho>=t
        e,_=o.eg(b.astype(float))
        o.row(b,e,'threshold-control',dict(threshold=float(t)),f'threshold-{i}')
    return dict(distributions=summaries)


def repair(a,o):
    rho=np.load(a.input)
    available=np.ones(6400,dtype=bool)
    stages=[]
    counts=[3200,1600,800,400,200,100,50,20,10,5,2,0]
    if a.schedule=='fine':
        counts=[4800,3600,2700,2000,1500,1100,800,600,450,320,220,150,100,65,40,25,15,8,4,2,0]
    for k,nfree in enumerate(counts):
        ids=np.flatnonzero(available)
        confidence=np.minimum(rho[ids],1-rho[ids])
        order=ids[np.argsort(confidence,kind='stable')]
        fix=order[:max(0,len(ids)-nfree)]
        rho[fix]=(rho[fix]>=.5).astype(float)
        available[fix]=False
        before,_=o.eg(rho)
        if nfree:
            rho,info=optimize(o,rho,a.iterations,f'repair-{k}',np.flatnonzero(available))
            after=info['eta_grey']
        else:
            after=before;info={}
        rec=dict(stage=k,free=int(available.sum()),newly_fixed=len(fix),
                 eta_before_repair=before,eta_after_repair=after,optimizer=info)
        stages.append(rec)
        dump(o.out/'repair_stages.json',stages)
        print(json.dumps(rec),flush=True)
    b=rho>=.5
    e,_=o.eg(b.astype(float))
    o.row(b,e,'incremental-fixing',dict(schedule=a.schedule,iterations=a.iterations), 'fixed')
    b,ep,ne=o.polish(b,a.polish,'fixed')
    o.row(b,ep,'incremental-fixing-polish',dict(schedule=a.schedule,budget=a.polish,evals=ne),'polished')
    return dict(stages=stages,eta_binary=e,eta_binary_polished=ep,polish_evals=ne)


def enumerate_completion(a,o):
    rho=np.load(a.input)
    free=np.flatnonzero((rho>1e-8)&(rho<1-1e-8))
    if not 0<len(free)<=12:
        raise ValueError(f'Enumeration requires 1..12 fractional pixels, got {len(free)}')
    base=rho>=.5
    best=(-np.inf,None,None)
    scores=[]
    for code in range(1<<len(free)):
        b=base.copy()
        b[free]=[(code>>j)&1 for j in range(len(free))]
        e,_=o.eg(b.astype(float))
        o.row(b,e,'exhaustive-fractional-completion',dict(code=code,free=free.tolist(),
              density=str(a.input)),f'completion-{code}')
        scores.append(e)
        if e>best[0]:
            best=(e,b.copy(),code)
    b,ep,ne=o.polish(best[1],a.polish,'completion')
    o.row(b,ep,'exhaustive-completion-polish',dict(code=best[2],free=free.tolist(),
          budget=a.polish,evals=ne),'completion-polished')
    return dict(free=free.tolist(),n=1<<len(free),min=min(scores),
                median=float(np.median(scores)),max=max(scores),
                above_floor=int(np.sum(np.array(scores)>24.366)),
                best_code=best[2],eta_binary_polished=ep,polish_evals=ne,
                qualification='Exhaustive conditional search at floating-point accuracy; '
                              'not a global or interval-certified optimum.')


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('mode',choices=['grey','round','repair','enumerate'])
    ap.add_argument('--out',type=Path,required=True)
    ap.add_argument('--input',type=Path)
    ap.add_argument('--start',choices=['bound','uniform'],default='bound')
    ap.add_argument('--iterations',type=int,default=3000)
    ap.add_argument('--objective',choices=['log','linear'],default='log')
    ap.add_argument('--samples',type=int,default=32)
    ap.add_argument('--polish',type=int,default=200)
    ap.add_argument('--seed',type=int,default=20261111)
    ap.add_argument('--schedule',choices=['coarse','fine'],default='coarse')
    ap.add_argument('--restarts',type=int,default=0)
    a=ap.parse_args()
    assert a.out.name.split('-desktop-lowdesign-codex2-')[0] != a.out.name
    a.out.mkdir(parents=True,exist_ok=True)
    if (a.out/'config.json').exists():
        raise ValueError('Use a fresh output directory')
    config=dict(command='env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 '
                'PYTHONDONTWRITEBYTECODE=1 nice -n 10 '+shlex.join([sys.executable]+sys.argv),
                parameters={k:str(v) if isinstance(v,Path) else v for k,v in vars(a).items()},
                predicted_seconds=(a.iterations*.18+45 if a.mode=='grey' else
                                   350 if a.mode=='round' else 550 if a.mode=='enumerate'
                                   else a.iterations*12*.18+60),
                numpy=np.__version__,scipy=scipy.__version__,ceiling_binary=205.11629420071128,
                input_sha256=hashlib.sha256(np.full(6400,.5).tobytes() if
                    a.mode=='grey' and a.start=='uniform' and a.input is None
                    else (a.input or SEED).read_bytes()).hexdigest(),
                input_kind='float64-array-bytes' if a.mode=='grey' and a.start=='uniform'
                    and a.input is None else 'npy-file-bytes',
                script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
    dump(a.out/'config.json',config)
    (a.out/'experiment_snapshot.py').write_bytes(Path(__file__).read_bytes())
    (a.out/'designs.jsonl').touch()
    o=Oracle(a.out)
    result={'grey':grey,'round':rounding,'repair':repair,
            'enumerate':enumerate_completion}[a.mode](a,o)
    result.update(oracle_evals=o.evals,seconds=time.monotonic()-o.t0,
                  rss_mb=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024)
    dump(a.out/'result.json',result)
    print(json.dumps(result),flush=True)

if __name__=='__main__':
    main()
