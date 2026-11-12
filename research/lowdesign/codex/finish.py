"""Export selected binary masks, then assemble a report after independent CLI scoring."""
import json, sys, hashlib
import numpy as np
from pathlib import Path
ROOT=Path(__file__).resolve().parents[3]
TRACK=ROOT/'research/lowdesign/codex'
PREFIX=ROOT/'runs/20261111T154337Z-desktop-lowdesign-codex'
CEIL={80:205.11629,120:687.16316}
PHASES=['coarse2','refine2','characterize2','tune2','optimize2','diagnose2','extend3','characterize3','tune3','optimize3','diagnose3','weak2','weak3','diagnose-weak2','diagnose-weak3']
def read(p): return [json.loads(x) for x in Path(p).read_text().splitlines() if x.strip()] if Path(p).exists() else []
def directory(p): return Path(str(PREFIX)+'-'+p)
def rows(phase):
    d=directory(phase); p=d/('points.jsonl' if (d/'points.jsonl').exists() else 'designs.jsonl')
    return [dict(r,artifact=str(p.relative_to(ROOT))) for r in read(p)]
def dump(p,rs): Path(p).write_text(''.join(json.dumps(r)+'\n' for r in rs))
def table(rs,cols):
    s='| '+' | '.join(x[0] for x in cols)+' |\n| '+' | '.join('---' for x in cols)+' |\n'
    for r in rs: s+='| '+' | '.join(str(f(r)) for _,f in cols)+' |\n'
    return s+'\n'
def num(v): return 'unresolved' if v is None else f'{v:.6g}'
def mask_svg(r,p):
    L=r['L_cells']; z=r['mask']; scale=3; pad=48; size=L*scale
    s=[f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {size+2*pad} {size+2*pad}">',f'<rect width="100%" height="100%" fill="white"/><text x="{pad}" y="24" font-family="sans-serif" font-size="14">{L/40:g}λ; η(1)={r["eta_polished"]:.6f}</text>',f'<rect x="{pad}" y="{pad}" width="{size}" height="{size}" fill="#eef1f4"/>']
    for i in range(L):
        for j in range(L):
            if z[i*L+j]=='1': s.append(f'<rect x="{pad+i*scale}" y="{pad+(L-1-j)*scale}" width="{scale}" height="{scale}" fill="#164e7c"/>')
    s.append(f'<circle cx="{pad-7.5*scale}" cy="{pad+(L-L//2-.5)*scale}" r="3" fill="#e54b37"/><text x="5" y="{pad+size+25}" font-family="sans-serif" font-size="11">Blue: χ=5+10⁻⁴i; red: source; pixel centres at λ/40.</text></svg>')
    Path(p).write_text(''.join(s))

def prepare():
    allrows=[r for p in PHASES for r in rows(p)]
    best=[]
    for L in CEIL:
        rs=[r for r in allrows if r['L_cells']==L]; selected=[]
        for fam in sorted({r['family'] for r in rs}):
            fr=[r for r in rs if r['family']==fam]
            selected.append(max(fr,key=lambda r:r['eta_polished']))
            for phase in ('characterize','tune','optimize','diagnose'):
                selected.extend(r for r in fr if r['method'].startswith(phase+':'))
            pure=[r for r in fr if r['method'].split(':')[0] in ('coarse','refine','extend')]
            if pure: selected.append(max(pure,key=lambda r:r['eta_polished']))
        # Thresholded designs in the continuous/threshold/polish comparison also
        # receive independent CLI verification, reconstructed from saved rho.
        for r in rows('optimize'+str(L//40)):
            rho=np.load(directory('optimize'+str(L//40))/f'continuous-{r["parent_mask_id"]}.npy')
            mask=rho>.5
            selected.append(dict(r,mask=''.join(np.where(mask,'1','0')),mask_id=hashlib.sha256(np.packbits(mask).tobytes()).hexdigest()[:20],method='threshold:'+r['family'],start='threshold:'+r['start'],eta_polished=r['eta_threshold'],eta_f1=r['eta_threshold']))
        unique={r['mask']:r for r in selected}; selected=list(unique.values())
        d=directory('final'+str(L//40)); d.mkdir(exist_ok=True)
        (d/'config.json').write_text(json.dumps(dict(command=' '.join(sys.argv),parameters={'L_cells':L,'selection':'family peaks, family fixed-frequency champions, tuned/optimized/diagnosed masks'},predicted_seconds=10),indent=2))
        dump(d/'designs.jsonl',selected)
        champ=max(rs,key=lambda r:r['eta_polished']); best.append(champ)
        mask_svg(champ,TRACK/f'best-L{L//40}.svg')
    dump(TRACK/'designs.jsonl',best)
    print(json.dumps([{k:r[k] for k in ('L_cells','eta_polished','method','mask_id','artifact')} for r in best],indent=2))

if __name__=='__main__': prepare()
