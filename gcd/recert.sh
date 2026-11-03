#!/usr/bin/env bash
# recert.sh : runs on the pod. Certifies every gcdcal run whose solve finished but whose final or best
# certificate is missing (calib_cert.sh), one at a time.
for D in /workspace/runs/*-gcdcal-*; do
  [ -f $D/result.json ] || continue
  L=$(python3 -c "import json; print(int(round(json.load(open('$D/result.json'))['L'] * 40)))")
  IM=$(python3 -c "import json; print(json.load(open('$D/config.json'))['imchi'])")
  for w in final best; do
    [ -f $D/certs/$w/cert.json ] && continue
    sed -i "/\"which\": \"$w\"/d" $D/certs.jsonl 2>/dev/null
    bash /workspace/in/calib_cert.sh $D $L $IM $w
  done
done
