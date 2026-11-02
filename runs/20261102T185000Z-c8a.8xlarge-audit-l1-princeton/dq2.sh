cd /workspace/in
for a in "0.5 4+1e-4j 0.1" "0.5 5+1e-4j 0.2" "1.0 5+1e-4j 0.2"; do
  set -- $a
  timeout 900 /workspace/dv/bin/python dolph_run.py $1 $2 $3 >> /workspace/runs/audit-l1/dolph.jsonl 2>> /workspace/runs/audit-l1/dolph.err
done
