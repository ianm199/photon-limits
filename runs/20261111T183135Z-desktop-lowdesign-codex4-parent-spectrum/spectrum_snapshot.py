"""Resolved physical/zero-loss spectra for a 2λ binary mask; diagnostics only."""
import argparse,json,resource,sys,time
from pathlib import Path
import numpy as np
from scipy.optimize import least_squares
from experiment import Run,exact,dump
p=argparse.ArgumentParser();p.add_argument('--input',required=True);p.add_argument('--out',required=True);p.add_argument('--seconds',type=float,default=45);p.add_argument('--seed',type=int,default=0);a=p.parse_args();r=Run(a);g=r.geom
(r.out/'spectrum_snapshot.py').write_text(Path(__file__).read_text());r.row(r.mask,g.eta(5+1e-4j,r.mask),'spectrum parent')
records=[]
for loss in (1e-4,0.):
 chi=complex(5,loss);fs=1+np.linspace(-.00018,.00018,81);es=[]
 for f in fs:
  es.append(g.eta(chi,r.mask,float(f)));g._cache={}
 es=np.array(es);u=(fs-1)/1e-4
 def model(v):
  bg,amp,disp,center,width=v;t=(u-center)/width
  return bg+(amp+disp*t)/(1+t*t)
 fit=least_squares(lambda v:model(v)-es,[1,float(es.max()-1),0,0,.4],bounds=([-100,0,-1000,-1.7,.005],[100,2000,1000,1.7,5]),xtol=1e-13,ftol=1e-13,gtol=1e-13)
 bg,amp,disp,cen,w=fit.x
 pk=exact.peak(g,chi,r.mask,span=.00018,coarse=25,tol=1e-10);g._cache={}
 lu=g.lu(chi,r.mask,1);rhs=np.zeros(g.n,complex);rhs[g.s]=1;x=lu.solve(rhs);M,_=g.vacuum(1)
 total=float(x[g.s].imag);ab=float((2*np.pi)**2*loss*np.sum(abs(x[g.idx])**2*r.mask));rad=float(-np.vdot(x,M@x).imag)
 rec=dict(imchi=loss,peak=pk,fit=dict(background=float(bg),amplitude=float(amp),dispersive=float(disp),f_resonance=float(1+cen*1e-4),halfwidth=float(w*1e-4),Q=float((1+cen*1e-4)/(2*w*1e-4)),relative_rms=float(np.linalg.norm(model(fit.x)-es)/np.linalg.norm(es))),energy=dict(absorption_fraction=ab/total,radiation_fraction=rad/total,balance_relative_error=(total-ab-rad)/total))
 records.append(rec);r.log(phase='spectrum',**rec);np.savez(r.out/f'spectrum-imchi{loss}.npz',frequency=fs,eta=es,fit=model(fit.x));g._cache={}
dump(r.out/'diagnostics.json',records);r.finish()
