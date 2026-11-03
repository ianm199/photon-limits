#!/usr/bin/env bash
# Runs on the pod: ldos_ipm.py reruns of the Princeton 1λ knob instances with large starting scales
# (x0 1e5, s0 1e3), which converge where the defaults stall at low loss.
set -uo pipefail
W=/workspace; IN=$W/in; STAMP=${STAMP:?}; TYPE=${TYPE:?}; PY=$W/venv/bin/python; TH=${TH:-10}
run() {  # name knob-args...
  local name=$1; shift
  local d=$W/runs/$STAMP-$TYPE-princeton-1l-$name-x1e5; mkdir -p $d
  echo "{\"predicted_s\": 450, \"knobs\": \"$*\"}" > $d/config.json
  export OMP_NUM_THREADS=$TH OPENBLAS_NUM_THREADS=$TH
  [[ -f $W/inst/$name.G.c128 ]] || $PY -I $IN/audit/ldos_spec_knobs.py "$@" --out $W/inst --name $name > $d/build.json 2> $d/build.err
  $PY -I $IN/ipm/ldos_ipm.py --spec $W/inst/$name.spec.json --g $W/inst/$name.G.c128 --out $d \
      --tol 1e-7 --ptol 1e-7 --max-iter 250 --time-limit 720 --x0 1e5 --s0 1e3 --dstall 1e-10 > $d/ipm.log 2>&1
  touch $d/DONE
}
run d7 --d-cells 7 &
run d10 --d-cells 10 &
run rechi4 --chi 4+1e-4j &
run L39 --L-cells 39 &
run imchi1e-3 --chi 5+1e-3j &
wait
