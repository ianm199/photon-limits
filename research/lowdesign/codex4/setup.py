import hashlib,json
from datetime import datetime,timezone
from pathlib import Path
root=Path(__file__).resolve().parents[3]
base=root/'runs/20261111T154147Z-c8a.16xlarge-lowdesign-claude-fix-L2'
out=root/'runs/20261111T181744Z-desktop-lowdesign-codex4-inputs';out.mkdir()
rows=[];meta=[]
for label,name in [('best','seed-g8000-s97'),('second','seed-g5000-s95'),('third','seed-g8000-s90'),('fourth','seed-g5000-s90'),('fifth','seed-g5000-s75')]:
 src=base/name/'flip/designs.jsonl';r=json.loads(src.read_text().splitlines()[-1]);assert len(r['mask'])==6400 and set(r['mask'])<={'0','1'}
 r.update(start=label,method='inherited binary',params=dict(source=str(src),source_sha256=hashlib.sha256(src.read_bytes()).hexdigest()))
 rows.append(r);(out/f'{label}.txt').write_text(r['mask']);meta.append(dict(label=label,eta=r['eta_polished'],source=str(src),mask_sha256=hashlib.sha256(r['mask'].encode()).hexdigest()))
(out/'designs.jsonl').write_text(''.join(json.dumps(r)+'\n' for r in rows))
(out/'config.json').write_text(json.dumps(dict(command='setup.py',predicted_seconds=2,sources=meta),indent=2))
dist={str((rows[i]['start'],rows[j]['start'])):sum(a!=b for a,b in zip(rows[i]['mask'],rows[j]['mask'])) for i in range(5) for j in range(i)}
(out/'hamming.json').write_text(json.dumps(dist,indent=2));print(json.dumps(meta,indent=2));print(dist)
