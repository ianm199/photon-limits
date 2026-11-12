"""Fresh physical response, loss partition, and resolved resonance fits."""
import argparse,json,os,shlex,sys,time,resource
from pathlib import Path
import numpy as np
from scipy.optimize import least_squares
from experiment import Run,CHI,exact,dump,append,loadmask
p=argparse.ArgumentParser();p.add_argument('--input',required=True);p.add_argument('--out',required=True);p.add_argument('--seconds',type=float,default=120);p.add_argument('--seed',type=int,default=0);a=p.parse_args()
r=Run(a);g=r.geom
# Store this entrypoint too, since Run snapshots the shared implementation.
(r.out/'characterize_snapshot.py').write_text(Path(__file__).read_text())
r.row(r.mask,g.eta(CHI,r.mask),'final characterization binary')
results=[]
for loss in (1e-4,0.,2e-4):
 chi=complex(5,loss);fs=1+np.linspace(-.0003,.0003,81);es=np.array([g.eta(chi,r.mask,f) for f in fs]);g._cache={}
 # Scale frequency coordinates to avoid numerical conditioning in the fit.
 u=(fs-1)/1e-4
 def model(v):
  bg,amp,disp,center,width=v;t=(u-center)/width
  return bg+(amp+disp*t)/(1+t*t)
 def fun(v):return model(v)-es
 fit=least_squares(fun,[1,float(es.max()-1),0,0,.6],bounds=([-100,0,-1000,-2.5,.01],[100,1000,1000,2.5,5]),xtol=1e-13,ftol=1e-13,gtol=1e-13)
 bg,amp,disp,cen,w=fit.x
 pk=exact.peak(g,chi,r.mask,span=.0003,coarse=25,tol=1e-9);g._cache={}
 # Exact algebraic balance at f=1, source equals one. Radiation means the
 # remaining vacuum/PML loss term in this fixed discretization.
 lu=g.lu(chi,r.mask,1);b=np.zeros(g.n,complex);b[g.s]=1;x=lu.solve(b);M,_=g.vacuum(1)
 total=float(x[g.s].imag);absorb=float((2*np.pi)**2*loss*np.sum(abs(x[g.idx])**2*r.mask))
 rad=float(-np.vdot(x,M@x).imag)
 rec=dict(imchi=loss,peak=pk,fit=dict(background=float(bg),amplitude=float(amp),dispersive=float(disp),f_resonance=float(1+cen*1e-4),halfwidth=float(w*1e-4),Q=float((1+cen*1e-4)/(2*w*1e-4)),max_error=float(np.max(abs(fun(fit.x)))),relative_rms=float(np.linalg.norm(fun(fit.x))/np.linalg.norm(es))),energy=dict(total=total,absorption=absorb,radiation=rad,absorption_fraction=absorb/total,radiation_fraction=rad/total,balance_relative_error=(total-absorb-rad)/total))
 results.append(rec);r.log(phase='characterize',**rec)
 np.savez(r.out/f'spectrum-imchi{loss}.npz',frequency=fs,eta=es,fit=model(fit.x))
 if loss==1e-4:np.save(r.out/'source_field.npy',x.reshape(g.nx,g.ny))
 g._cache={}
dump(r.out/'diagnostics.json',results);r.finish()
