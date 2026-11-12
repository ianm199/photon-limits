"""Track F adaptation of Track E. Physical f=1; independent binary rescoring."""
from __future__ import annotations
import argparse, glob, hashlib, json, os, resource, shlex, sys, time
from pathlib import Path
import numpy as np
from scipy.optimize import minimize
ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT/'research/lowdesign/claude'))
sys.path.insert(0,str(ROOT/'builder'))
import exact
from ldos_topopt import Grid
CHI=5+1e-4j

def dump(p,x): Path(p).write_text(json.dumps(x,indent=2)+'\n')
def append(p,x):
    with open(p,'a') as f: f.write(json.dumps(x)+'\n')
def loadmask(p):
    p=Path(p)
    if p.suffix=='.jsonl':
        rows=[json.loads(s) for s in p.read_text().splitlines()]
        return exact.mask_from(max(rows,key=lambda r:r['eta_polished'])['mask'])
    return exact.mask_from(p.read_text().strip())

class Run:
    def __init__(self,a):
        self.a=a;self.out=Path(a.out);self.out.mkdir(parents=True,exist_ok=False)
        self.t0=time.monotonic();self.mask=loadmask(a.input);self.geom=exact.Geometry(80)
        assert len(self.mask)==6400
        (self.out/'input-mask.txt').write_text(exact.mask_str(self.mask))
        (self.out/'experiment_snapshot.py').write_text(Path(__file__).read_text())
        dump(self.out/'config.json',dict(args=vars(a),command=shlex.join(sys.argv),
            input_sha256=hashlib.sha256(Path(a.input).read_bytes()).hexdigest(),
            script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
            predicted_seconds=a.seconds,threads=os.environ.get('OPENBLAS_NUM_THREADS'),seed=a.seed))
    def log(self,**kw):
        if 'seconds' in kw: kw['operation_seconds']=kw.pop('seconds')
        rec=dict(seconds=time.monotonic()-self.t0,**kw)
        append(self.out/'trace.jsonl',rec);print(json.dumps(rec),flush=True)
    def row(self,mask,e,method,**params):
        append(self.out/'designs.jsonl',dict(L_cells=80,imchi=1e-4,mask=exact.mask_str(mask),
            eta_polished=float(e),start=method,method=method,params=dict(source=self.a.input,**params)))
    def finish(self,**kw):
        dump(self.out/'result.json',dict(seconds=time.monotonic()-self.t0,
             rss_mb=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024,**kw))

# Schur completion: score adding each possible third flip to a selected pair.
def thirds(ex,pairs):
    d=ex.d();diag=np.diagonal(ex.G);best=(-np.inf,[])
    for _,j,k in pairs:
        S=np.array([j,k]);D=np.diag(d[S]);C=D@np.linalg.inv(np.eye(2)-ex.G[np.ix_(S,S)]@D)
        gs=ex.G[:,S];sg=ex.G[S,:]
        xp=ex.x+gs@(C@ex.x[S]);lp=ex.lam+(ex.lam[S]@C)@sg
        xsp=ex.xs+ex.lam[S]@C@ex.x[S]
        gp=diag+np.einsum('ij,ji->i',gs@C,sg)
        es=(xsp+d*lp*xp/(1-d*gp)).imag/ex.im_x0;es[S]=-np.inf
        q=int(np.argmax(es))
        if es[q]>best[0]: best=(float(es[q]),[int(j),int(k),q])
    return best

# All pairs after a hypothetical harmful anchor; no full G copy or accepted harmful step.
def anchored_pairs(ex,j,block=192):
    d=ex.d();c=d[j]/(1-d[j]*ex.G[j,j]);col=ex.G[:,j];row=ex.G[j,:]
    x=ex.x+col*(c*ex.x[j]);lam=ex.lam+(ex.lam[j]*c)*row
    xs=ex.xs+ex.lam[j]*c*ex.x[j]
    diag=np.diagonal(ex.G)+c*col*row;a=1-d*diag;u=lam*d;v=x
    best=(-np.inf,[]);N=len(d);K=np.arange(N)
    for s in range(0,N,block):
        J=np.arange(s,min(N,s+block));gjk=ex.G[J,:]+c*col[J,None]*row[None,:]
        gkj=ex.G[:,J].T+c*col[None,:]*row[J,None]
        det=a[J,None]*a[None,:]-gjk*gkj*d[J,None]*d[None,:]
        num=u[J,None]*(a[None,:]*v[J,None]+gjk*(d*v)[None,:])+u[None,:]*(a[J,None]*v[None,:]+gkj*(d*v)[J,None])
        es=(xs+num/det).imag/ex.im_x0
        es[J[:,None]>=K[None,:]]=-np.inf;es[:,j]=-np.inf;es[J==j,:]=-np.inf
        q=int(np.argmax(es));r,k=divmod(q,N)
        if es[r,k]>best[0]: best=(float(es[r,k]),[int(j),int(J[r]),int(k)])
    return best

def ascent(run):
    a=run.a;ex=exact.Exact(run.geom,CHI,run.mask,log=run.log)
    start=ex.eta();run.row(ex.mask,start,'inherited binary')
    rng=np.random.default_rng(a.seed);counts={1:0,2:0,3:0};stop='move limit';scan=[]
    # Check arbitrary rank-1/2/3 scores and both accelerated triple formulae.
    checks=[]
    for size in (1,2,3):
        S=rng.choice(6400,size,replace=False);b=ex.mask.copy();b[S]^=True
        pred=ex.set_eta(S);fresh=run.geom.eta(CHI,b);checks.append(dict(S=S.tolist(),pred=pred,fresh=fresh,error=abs(pred-fresh)))
    tp=thirds(ex,[(0,100,300)])
    checks.append(dict(S=tp[1],pred=tp[0],direct=ex.set_eta(tp[1]),error=abs(tp[0]-ex.set_eta(tp[1]))))
    dump(run.out/'woodbury_checks.json',checks);assert max(r['error'] for r in checks)<1e-6
    for move in range(a.moves):
        if time.monotonic()-run.t0>a.seconds:stop='time limit';break
        if (run.out/'STOP').exists():stop='requested checkpoint stop';break
        if a.proposals and move%20==0:
            for path in sorted(glob.glob(a.proposals)):
                candidate=loadmask(path);diff=np.flatnonzero(candidate!=ex.mask)
                if not len(diff):continue
                ep=run.geom.eta(CHI,candidate)
                if ep>ex.eta()*(1+1e-8):
                    old=ex.eta()
                    if len(diff)<300:ex.apply(diff)
                    else:ex.mask=candidate.copy();ex.refresh()
                    run.row(ex.mask,ep,'accepted external release proposal',proposal=path,hamming=len(diff))
                    run.log(phase='proposal',source=path,before=old,eta=ep,hamming=len(diff))
        e0=ex.eta();s=ex.single();j=int(np.argmax(s));e=float(s[j]);S=[j]
        if e<=e0*(1+1e-9):
            pairs=ex.best_pairs(top=64);e,j,k=pairs[0];S=[j,k]
            if a.eager_triples and e>e0*(1+1e-9):
                et,St=thirds(ex,pairs)
                if et-e0>2*(e-e0):
                    run.log(phase='eager_triple',best_pair=e,best_triple=et,eta=e0)
                    e,S=et,St
            if e<=e0*(1+1e-9):
                run.log(phase='pair_optimum',move=move,eta=e0,best_single=float(s.max()),best_pair=e)
                if not a.triples:stop='complete 1/2-opt';break
                e,S=thirds(ex,pairs)
                if e<=e0*(1+1e-9):
                    # Diverse anchors: near-neutral, strongest field and random.
                    anchors=list(np.argsort(-s)[:4])+list(np.argsort(-np.abs(ex.x*ex.lam))[:8])+rng.choice(6400,a.anchors,replace=False).tolist()
                    for anchor in dict.fromkeys(map(int,anchors)):
                        et,St=anchored_pairs(ex,anchor)
                        scan.append(dict(move=move,anchor=anchor,eta=et,triplet=St))
                        run.log(phase='anchor',**scan[-1])
                        if et>e:e,S=et,St
                        if e>e0*(1+1e-5): break
                        if time.monotonic()-run.t0>a.seconds:break
                if e<=e0*(1+1e-9):stop='restricted triples exhausted or time limit';break
                # Verify new triple before accepting it.
                assert abs(e-ex.set_eta(S))<1e-6
        ex.apply(S);counts[len(S)]+=1
        run.row(ex.mask,ex.eta(),'exact ascent',move=move+1,flip=S,order=len(S))
        (run.out/'mask-latest.txt').write_text(exact.mask_str(ex.mask))
        if (move+1)%20==0 or len(S)==3:run.log(phase='move',move=move+1,eta=ex.eta(),counts=counts)
        if ex.moves_since_refresh>=150:
            before=ex.eta();ex.refresh();run.log(phase='drift',error=ex.eta()-before)
    fresh=run.geom.eta(CHI,ex.mask);run.row(ex.mask,fresh,'exact ascent final',counts=counts,stop=stop)
    (run.out/'mask-final.txt').write_text(exact.mask_str(ex.mask))
    dump(run.out/'triple_scans.json',scan)
    neighborhood={}
    if getattr(a,'final_scan',False):
        sp=ex.single();pairs=ex.best_pairs(top=64);et,St=thirds(ex,pairs)
        neighborhood=dict(reference=fresh,best_single=float(sp.max()),best_pair=pairs[0][0],best_pair_indices=list(pairs[0][1:]),best_restricted_triple=et,triple=St)
        dump(run.out/'final_neighborhood.json',neighborhood)
    run.finish(eta_start=start,eta_final=fresh,counts=counts,stop=stop,neighborhood=neighborhood)

class Optimizer:
    def __init__(self,run):self.run=run;self.grid=Grid(80);self.evals=0;self.last=None
    def eg(self,rho,chi=CHI):
        self.evals+=1;e,g=self.grid.eta_grad(chi,rho);self.last=(rho.copy(),float(e),g.copy())
        return float(e),g
    def opt(self,rho,free,iters,tag,method='L-BFGS-B',chi=CHI):
        fixed=rho.copy();n=0
        phase_cache={}
        def phase(z):
            if 'x' not in phase_cache or not np.array_equal(z,phase_cache['x']):
                import scipy.sparse.linalg as sla
                rr=fixed.copy();rr[free]=z;lu=sla.splu(self.grid.operator(chi,rr))
                xx=lu.solve(self.grid.es);ll=lu.solve(self.grid.es,trans='T')
                inv=1/xx[self.grid.s];di=-(2*np.pi)**2*chi*ll[self.grid.idx[free]]*xx[self.grid.idx[free]]/xx[self.grid.s]**2
                gamma=-inv.imag;dg=-di.imag
                if not hasattr(self,'phase_target'):
                    self.phase_target=inv.real/gamma;self.phase_scale=gamma
                con=(inv.real-self.phase_target*gamma)/self.phase_scale
                dc=(di.real-self.phase_target*dg)/self.phase_scale
                phase_cache.update(x=z.copy(),fun=(np.log(gamma),dg/gamma),con=con,dc=dc)
                self.evals+=1;self.last=(rr,float(xx[self.grid.s].imag/self.grid.im_x0),None)
            return phase_cache
        def fun(z):
            if method=='phase-SLSQP':return phase(z)['fun']
            rr=fixed.copy();rr[free]=z;e,g=self.eg(rr,chi)
            if e<=0:raise ValueError('nonpositive LDOS')
            return -np.log(e),-g[free]/e
        def cb(z):
            nonlocal n;n+=1
            if n%50==0:self.run.log(phase='continuous',tag=tag,nit=n,evals=self.evals,eta=self.last[1])
        opts=dict(maxiter=iters,ftol=1e-13)
        if method=='L-BFGS-B':opts.update(gtol=1e-8,maxls=60,maxcor=30,maxfun=max(10000,8*iters))
        constraints=[]
        if method=='phase-SLSQP':
            phase(rho[free])
            if tag=='released':
                z=rho[free].copy();v=np.random.default_rng(31).normal(size=len(free));v/=np.linalg.norm(v)
                pc=phase(z);predf=float(pc['fun'][1]@v);predc=float(pc['dc']@v);checks=[]
                for h in (1e-5,1e-6):
                    pc=phase(z+h*v);fp=float(pc['fun'][0]);cp=float(pc['con'])
                    pc=phase(z-h*v);fm=float(pc['fun'][0]);cm=float(pc['con'])
                    fd=(fp-fm)/(2*h);cd=(cp-cm)/(2*h)
                    checks.append(dict(h=h,objective_pred=predf,objective_fd=fd,constraint_pred=predc,constraint_fd=cd,relative_error=max(abs(fd-predf)/max(abs(fd),abs(predf),1e-10),abs(cd-predc)/max(abs(cd),abs(predc),1e-10))))
                dump(self.run.out/'phase_gradient_check.json',checks)
                assert min(r['relative_error'] for r in checks)<1e-4
            constraints=[dict(type='eq',fun=lambda z:phase(z)['con'],jac=lambda z:phase(z)['dc'])]
        res=minimize(fun,rho[free],jac=True,method='SLSQP' if method=='phase-SLSQP' else method,bounds=[(0.,1.)]*len(free),callback=cb,options=opts,constraints=constraints)
        rho=fixed.copy();rho[free]=res.x;e,g=self.eg(rho,chi)
        pg=np.max(np.abs(rho[free]-np.clip(rho[free]+g[free]/e,0,1)))
        rec=dict(tag=tag,nit=int(res.nit),nfev=int(res.nfev),eta_grey=e,free=len(free),pg=float(pg),message=str(res.message),imchi=chi.imag,method=method)
        if method=='phase-SLSQP':rec.update(phase_constraint=float(phase(res.x)['con']),phase_target=float(self.phase_target))
        append(self.run.out/'optimization.jsonl',rec);np.save(self.run.out/(tag+'.npy'),rho);self.run.log(phase='optimized',**rec)
        return rho,rec

def completion(run,rho,free):
    # Enumerate the last <=10 variables exactly around a binary reference.
    base=rho>=.5;S=np.array(free,dtype=int);m=len(S);geom=run.geom;lu=geom.lu(CHI,base,1.)
    es=np.zeros(geom.n,complex);es[geom.s]=1;x=lu.solve(es);lam=lu.solve(es,trans='T')
    B=np.zeros((geom.n,m),complex);B[geom.idx[S],np.arange(m)]=1;G=lu.solve(B)[geom.idx[S]]
    xd=x[geom.idx[S]];ld=lam[geom.idx[S]];d=(2*np.pi)**2*CHI*(1-2*base[S].astype(float))
    best=(-np.inf,None);scores=[]
    for code in range(1<<m):
        flip=np.flatnonzero([(code>>k)&1 for k in range(m)])
        if len(flip):
            D=np.diag(d[flip]);delta=ld[flip]@D@np.linalg.solve(np.eye(len(flip))-G[np.ix_(flip,flip)]@D,xd[flip])
        else:delta=0
        e=float((x[geom.s]+delta).imag/geom.vacuum(1.)[1]);scores.append(e)
        if e>best[0]:
            b=base.copy();b[S[flip]]^=True;best=(e,b)
            run.row(b,e,'restricted exact completion',code=code,free=S.tolist())
    dump(run.out/'completion.json',dict(free=S.tolist(),scores=scores,best=best[0]))
    return best[1]

def release(run):
    a=run.a;o=Optimizer(run);rho=run.mask.astype(float);start,g=o.eg(rho);run.row(run.mask,start,'release parent')
    rng=np.random.default_rng(a.seed);N=a.free
    if a.neighborhood=='crossover':
        # Target the good binary parent's source phase. A badly detuned midpoint
        # must not define a permanently off-resonant equality constraint.
        lu=run.geom.lu(CHI,run.mask,1.);rhs=np.zeros(run.geom.n,complex);rhs[run.geom.s]=1
        zs=1/lu.solve(rhs)[run.geom.s]
        o.phase_target=float(zs.real/(-zs.imag));o.phase_scale=float(-zs.imag)
        other=loadmask(a.other);free=np.flatnonzero(other!=run.mask)
        rho[free]=.5
        run.log(phase='crossover_midpoint',free=len(free),eta=o.eg(rho)[0],other=a.other)
    elif a.neighborhood=='sensitivity':
        lu=o.grid.operator(CHI,rho);import scipy.sparse.linalg as sla
        fac=sla.splu(lu);x=fac.solve(o.grid.es);lam=fac.solve(o.grid.es,trans='T');sens=abs(x[o.grid.idx]*lam[o.grid.idx]);free=np.argsort(-sens)[:N]
    elif a.neighborhood=='interface':
        b=run.mask.reshape(80,80);edge=np.zeros_like(b)
        edge[1:]|=b[1:]!=b[:-1];edge[:-1]|=b[1:]!=b[:-1];edge[:,1:]|=b[:,1:]!=b[:,:-1];edge[:,:-1]|=b[:,1:]!=b[:,:-1]
        ids=np.flatnonzero(edge.ravel());free=rng.choice(ids,min(N,len(ids)),replace=False)
    elif a.neighborhood=='patch':
        q=int(np.argmax(np.maximum(g*(1-2*rho),0)));i,j=divmod(q,80);ii,jj=np.indices((80,80));free=np.argsort(((ii-i)**2+(jj-j)**2).ravel())[:N]
    elif a.neighborhood=='phase-direction':
        # Project -grad(log gamma) onto the binary box tangent cone and the
        # linearized constant-source-phase hyperplane. u is inward motion.
        lu=run.geom.lu(CHI,run.mask,1.);rhs=np.zeros(run.geom.n,complex);rhs[run.geom.s]=1
        x=lu.solve(rhs);lam=lu.solve(rhs,trans='T');z=1/x[run.geom.s];gamma=-z.imag;t=z.real/gamma
        dz=-(2*np.pi)**2*CHI*lam[run.geom.idx]*x[run.geom.idx]/x[run.geom.s]**2
        dg=-dz.imag;sgn=1-2*rho;cost=dg/gamma*sgn;con=(dz.real-t*dg)/gamma*sgn
        def direction(mult):return np.maximum(0.,-cost-mult*con)
        lo,hi=-1.,1.
        for _ in range(100):
            if con@direction(lo)>=0:break
            lo*=2
        for _ in range(100):
            if con@direction(hi)<=0:break
            hi*=2
        for _ in range(100):
            mid=(lo+hi)/2
            if con@direction(mid)>0:lo=mid
            else:hi=mid
        u=direction((lo+hi)/2);free=np.argsort(-u,kind='stable')[:N]
        np.save(run.out/'phase_direction.npy',u)
        run.log(phase='phase_direction_selection',positive=int(np.sum(u>0)),tangent_residual=float(con@u),predicted_descent=float(cost@u),multiplier=float((lo+hi)/2))
    else:free=rng.choice(6400,N,replace=False)
    free=np.sort(free);np.save(run.out/'released.npy',free)
    # Check gradient at a nearby interior point with a feasible centered direction.
    checkrho=rho.copy();checkrho[free]=.999*rho[free]+.0005
    e,g=o.eg(checkrho);v=np.zeros(6400);v[free]=rng.normal(size=len(free));v/=np.linalg.norm(v)
    checks=[]
    for h in (1e-5,1e-6):
        ep,_=o.eg(checkrho+h*v);em,_=o.eg(checkrho-h*v);fd=(ep-em)/(2*h);pred=float(g@v)
        checks.append(dict(h=h,pred=pred,fd=fd,relative_error=abs(fd-pred)/max(abs(fd),abs(pred),1e-12)))
    dump(run.out/'gradient_check.json',checks);assert min(x['relative_error'] for x in checks)<1e-4
    chi=complex(5,a.guide_loss)
    rho,info=o.opt(rho,free,a.iterations,'released',a.optimizer,chi)
    if a.guide_loss!=1e-4:rho,info=o.opt(rho,free,100,'physical-retune',a.optimizer)
    for stage in range(30):
        if len(free)<=8:break
        n=max(8,int(len(free)*getattr(a,'keep',.65)));order=free[np.argsort(np.minimum(rho[free],1-rho[free]),kind='stable')]
        fix=order[:len(free)-n];rho[fix]=(rho[fix]>=.5);free=np.sort(order[len(free)-n:])
        before,_=o.eg(rho);rho,info=o.opt(rho,free,a.repair_iterations,f'refix-{stage}',a.optimizer)
        append(run.out/'repair.jsonl',dict(stage=stage,before=before,after=info['eta_grey'],free=len(free)))
    b=completion(run,rho,free);fresh,_=o.eg(b.astype(float));run.row(b,fresh,'release refix final',neighborhood=a.neighborhood,optimizer=a.optimizer)
    (run.out/'mask-final.txt').write_text(exact.mask_str(b));run.finish(eta_start=start,eta_final=fresh,evals=o.evals,hamming=int(np.sum(b!=run.mask)))

def diagnose(run):
    b=run.mask.reshape(80,80);mirror=b[:,::-1];low=b.copy();low[:,40:]=b[:,:40][:,::-1];high=b.copy();high[:,:40]=b[:,40:][:,::-1]
    out=[]
    for name,mask in [('parent',b),('reflection',mirror),('copy-low',low),('copy-high',high),('and',b&mirror),('or',b|mirror)]:
        mask=mask.ravel();e=run.geom.eta(CHI,mask);run.row(mask,e,'symmetry diagnostic',variant=name)
        pk=exact.peak(run.geom,CHI,mask,span=.002,coarse=41)
        rec=dict(name=name,eta=e,hamming=int(np.sum(mask!=run.mask)),peak=pk);out.append(rec);run.log(phase='symmetry',**rec)
        run.geom._cache={}
    loss=[]
    for im in (1e-4,0,2e-4):
        pk=exact.peak(run.geom,complex(5,im),run.mask,span=.0003,coarse=25,tol=1e-9)
        loss.append(dict(imchi=im,**pk));run.log(phase='loss',**loss[-1]);run.geom._cache={}
    dump(run.out/'diagnostics.json',dict(symmetry=out,loss=loss));run.finish()

def probe(run):
    a=run.a;ex=exact.Exact(run.geom,CHI,run.mask,log=run.log);start=ex.eta();run.row(ex.mask,start,'triple probe parent')
    rng=np.random.default_rng(a.seed);records=[]
    for cycle in range(2):
        single=ex.single();pairs=ex.best_pairs(top=64);pairbest=pairs[0][0]
        best=thirds(ex,pairs);rank=np.argsort(-abs(ex.x*ex.lam))
        anchors=list(rank[:8])+[int(rank[j]) for j in (32,64,128,256,512,1024,2048,4096)]+rng.choice(6400,a.anchors,replace=False).tolist()
        run.log(phase='probe_baseline',cycle=cycle,eta=ex.eta(),best_single=float(single.max()),best_pair=pairbest,pair_completion_triple=best[0])
        for j in dict.fromkeys(map(int,anchors)):
            et,St=anchored_pairs(ex,j)
            err=abs(et-ex.set_eta(St));assert err<1e-6
            rec=dict(cycle=cycle,anchor=j,eta=et,triplet=St,direct_error=err);records.append(rec);run.log(phase='probe_anchor',**rec)
            if et>best[0]:best=(et,St)
            if time.monotonic()-run.t0>a.seconds:break
        if best[0]>max(ex.eta(),pairbest)*(1+1e-9):
            b=ex.mask.copy();b[best[1]]^=True;fresh=run.geom.eta(CHI,b);assert abs(fresh-best[0])<1e-6
            ex.apply(best[1]);run.row(ex.mask,fresh,'anchored exact triple',cycle=cycle,flip=best[1],best_pair=pairbest)
            run.log(phase='probe_accept',eta=fresh,flip=best[1],best_pair=pairbest)
        else:break
        if time.monotonic()-run.t0>a.seconds:break
    fresh=run.geom.eta(CHI,ex.mask);run.row(ex.mask,fresh,'triple probe final')
    (run.out/'mask-final.txt').write_text(exact.mask_str(ex.mask));dump(run.out/'triple_scans.json',records);run.finish(eta_start=start,eta_final=fresh,scans=len(records))

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('mode',choices=['ascent','release','diagnose','probe']);p.add_argument('--input',required=True);p.add_argument('--out',required=True)
    p.add_argument('--seconds',type=float,default=1200);p.add_argument('--moves',type=int,default=1000);p.add_argument('--triples',type=int,default=1);p.add_argument('--anchors',type=int,default=8)
    p.add_argument('--eager-triples',type=int,default=0);p.add_argument('--proposals',default='')
    p.add_argument('--final-scan',action='store_true')
    p.add_argument('--seed',type=int,default=20261111);p.add_argument('--free',type=int,default=512);p.add_argument('--iterations',type=int,default=250);p.add_argument('--repair-iterations',type=int,default=70)
    p.add_argument('--neighborhood',choices=['sensitivity','interface','patch','random'],default='sensitivity');p.add_argument('--optimizer',choices=['L-BFGS-B','SLSQP','phase-SLSQP'],default='L-BFGS-B');p.add_argument('--guide-loss',type=float,default=1e-4)
    a=p.parse_args();r=Run(a);globals()[a.mode](r)
