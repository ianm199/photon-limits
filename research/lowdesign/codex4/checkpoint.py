import argparse,hashlib,json,sys
from pathlib import Path
p=argparse.ArgumentParser();p.add_argument('--input',required=True);p.add_argument('--out',required=True);a=p.parse_args();out=Path(a.out);out.mkdir()
rows=[]
for line in Path(a.input).read_text().splitlines():
 try:rows.append(json.loads(line))
 except json.JSONDecodeError:pass
r=rows[-1];assert len(r['mask'])==6400 and set(r['mask'])<={'0','1'}
r['checkpoint_source']=a.input;r['start']='immutable accepted ascent checkpoint'
(out/'designs.jsonl').write_text(json.dumps(r)+'\n');(out/'mask-final.txt').write_text(r['mask'])
(out/'config.json').write_text(json.dumps(dict(command=sys.argv,predicted_seconds=1,source=a.input,source_row=len(rows),mask_sha256=hashlib.sha256(r['mask'].encode()).hexdigest()),indent=2))
print({k:r[k] for k in ('eta_polished','params')})
