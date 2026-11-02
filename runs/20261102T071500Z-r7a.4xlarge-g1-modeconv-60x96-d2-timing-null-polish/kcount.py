import sys, time, numpy as np
sys.path.insert(0, ".")
import null_polish_fast as P
t=time.time(); m,sizes,c,vals=P.read_sdpa("g1-modeconv-60x96-d2-timing.dat-s"); S=P.stacked(m,sizes,vals); del vals
y=np.loadtxt("y.txt"); y[m-1]=0.0
F=P.apply(S,sizes,y); w=np.linalg.eigvalsh(F[0])
print("read+eig s", round(time.time()-t,1), "m", m, "lmin", w[0], "neg", int((w<0).sum()), "below1e-8", int((w<1e-8).sum()), "below1e-6", int((w<1e-6).sum()), "low", w[:6].tolist(), "w[k..]", w[(w<1e-8).sum():(w<1e-8).sum()+3].tolist(), "lp_min", float(F[1][:-1].min()))
