"""Collect final binary rows of completed 2λ runs for required independent scoring."""
import argparse,hashlib,json,sys
from pathlib import Path
p=argparse.ArgumentParser();p.add_argument('--out',required=True);a=p.parse_args()
root=Path(__file__).resolve().parents[3];out=Path(a.out);out.mkdir();rows=[]
for d in sorted((root/'runs').glob('*-desktop-lowdesign-codex4-*')):
 if not ((d/'result.json').exists() or 'checkpoint' in d.name) or not (d/'designs.jsonl').exists():continue
 r=json.loads((d/'designs.jsonl').read_text().splitlines()[-1])
 if r['L_cells']!=80:continue
 assert len(r['mask'])==6400 and set(r['mask'])<={'0','1'}
 r.update(start=d.name,source_run=str(d),mask_sha256=hashlib.sha256(r['mask'].encode()).hexdigest());rows.append(r)
(out/'designs.jsonl').write_text(''.join(json.dumps(r)+'\n' for r in rows))
(out/'config.json').write_text(json.dumps(dict(command=sys.argv,predicted_seconds=len(rows)*.15,rows=len(rows)),indent=2))
print('Collected',len(rows),'rows into',out)
