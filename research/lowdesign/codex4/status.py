import json
from pathlib import Path
root=Path(__file__).resolve().parents[3]
for p in sorted((root/'runs').glob('*-desktop-lowdesign-codex4-*')):
 if (p/'result.json').exists():
  r=json.loads((p/'result.json').read_text());print(p.name, json.dumps(r))
 elif (p/'trace.jsonl').exists():
  lines=(p/'trace.jsonl').read_text().splitlines();r=json.loads(lines[-1]);print(p.name,'RUNNING',json.dumps(r))
