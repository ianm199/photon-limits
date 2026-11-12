"""Controlled fixed-frequency loss response; diagnostic, not new target-loss designs."""
import argparse, json, os, sys, time
from pathlib import Path
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
sys.path.insert(0,str(Path(__file__).resolve().parent))
from experiment import ROOT, getgrid, load, write, ldos, CEIL
ap=argparse.ArgumentParser(); ap.add_argument('--input',required=True); ap.add_argument('--out',required=True); a=ap.parse_args()
out=Path(a.out); out.mkdir(exist_ok=True,parents=True)
(out/'config.json').write_text(json.dumps(dict(command=' '.join(sys.argv),parameters=vars(a),predicted_seconds=10,interpretation='same frequency and mask; no modal Q inferred from this test alone'),indent=2))
(out/'designs.jsonl').touch()
for r in load(a.input):
    if r['family'] not in ('disc','ring','onion'): continue
    L=r['L_cells']; g=getgrid(L); mask=np.array(list(r['mask']))=='1'; f=r['f_peak']; omega=2*np.pi*f
    M=ldos.vacuum_operator(g.nx,g.ny,1/40,20,omega=omega); im0=spla.spsolve(M,g.es)[g.s].imag
    for imchi in (0.,5e-5,1e-4,1e-3):
        d=np.zeros(g.nx*g.ny,complex); d[g.idx]=omega**2*(5+imchi*1j)*mask
        eta=float(spla.spsolve((M-sp.diags(d)).tocsc(),g.es)[g.s].imag/im0)
        rec=dict(L_cells=L,family=r['family'],mask_id=r['mask_id'],imchi=imchi,f=f,eta=eta)
        write(out/'loss-probe.jsonl',rec); print(json.dumps(rec),flush=True)
    write(out/'designs.jsonl',r)
