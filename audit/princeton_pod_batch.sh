#!/usr/bin/env bash
# Runs on the pod: the Princeton Fig. 2a 1λ batch (knob sweep with ldos_ipm.py, one checked dolphindes GCD run).
# Expects /workspace/in/{audit,ipm,dolphindes,shim}. Each run gets /workspace/runs/<STAMP>-<TYPE>-princeton-1l-<name>/.
set -uo pipefail
W=/workspace; IN=$W/in; STAMP=${STAMP:?}; TYPE=${TYPE:?}; PY=$W/venv/bin/python
mkdir -p $W/runs $W/inst
run_ipm() {  # name threads predicted_s time_limit_s knob-args...
  local name=$1 th=$2 pred=$3 tl=$4; shift 4
  local d=$W/runs/$STAMP-$TYPE-princeton-1l-$name; mkdir -p $d
  echo "{\"predicted_s\": $pred, \"knobs\": \"$*\"}" > $d/config.json
  export OMP_NUM_THREADS=$th OPENBLAS_NUM_THREADS=$th
  $PY -I $IN/audit/ldos_spec_knobs.py "$@" --out $W/inst --name $name > $d/build.json 2> $d/build.err &&
  $PY -I $IN/ipm/ldos_ipm.py --spec $W/inst/$name.spec.json --g $W/inst/$name.G.c128 --out $d \
      --tol 1e-7 --ptol 1e-7 --max-iter 250 --time-limit $tl > $d/ipm.log 2>&1
  rm -f $W/inst/$name.G.c128; touch $d/DONE
}
run_gcd() {  # name threads predicted_s time_limit_s
  local name=$1 th=$2 pred=$3 tl=$4
  local d=$W/runs/$STAMP-$TYPE-princeton-1l-$name; mkdir -p $d
  echo "{\"predicted_s\": $pred}" > $d/config.json
  OMP_NUM_THREADS=$th OPENBLAS_NUM_THREADS=$th timeout $tl $PY -I -u $IN/audit/princeton_gcd_psd.py $IN/dolphindes $IN/shim \
      $d/trace.jsonl 1.0 > $d/gcd.log 2>&1; echo "exit $?" >> $d/gcd.log; touch $d/DONE
}
run_gcd gcd-L1-hs 8 1500 1560 &
run_ipm d7  8 420 900 --d-cells 7 &
run_ipm d9  8 420 900 --d-cells 9 &
run_ipm d10 8 420 900 --d-cells 10 &
run_ipm imchi1e-3 8 300 900 --chi 5+1e-3j &
run_ipm rechi4 8 420 900 --chi 4+1e-4j &
run_ipm L39 8 420 900 --L-cells 39 &
wait %2 %3 %4 %5 %6 %7
run_ipm res60 40 1200 1320 --res 60 &
wait
