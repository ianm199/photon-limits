#!/usr/bin/env bash
# The 2026-11-10 grid-study session on one Runpod GPU pod (docs/pod-queue-2026-11-10.md).
#
#   STAMP=... research/grid/pod_session.sh setup        # code, instances, venv (background on the pod)
#   STAMP=... research/grid/pod_session.sh queue        # worker plus the GPU queue, in order
#   STAMP=... research/grid/pod_session.sh cpu          # CPU probe solve and the design searches
#   STAMP=... research/grid/pod_session.sh status       # queue state, last trace line per run, load
#   STAMP=... research/grid/pod_session.sh wait TAG     # block until job TAG is done or failed
#   STAMP=... research/grid/pod_session.sh certify      # pull runs and certify every new dual here
#
# Slot: BOUNDS_POD_SLOT (default grid). HW names the hardware in run directory names.
set -uo pipefail
cd "$(dirname "$0")/../.."
export BOUNDS_POD_SLOT=${BOUNDS_POD_SLOT:-grid}
export STAMP=${STAMP:?set STAMP}
export HW=${HW:-H100}
POD=pod/runpod_pod.sh
PY=/workspace/venv/bin/python
COMMON="--relax leaf --mirror --batch-solves --inplace-schur --tol 1e-7"
MOD="--x0 1000 --s0 1000"
LOW="--eps 3e-11 --x0 1e5 --s0 1e3 --dstall 1e-9"

# tag instance predicted_s limit_s flags...
jobs() {
  cat <<EOF
a01 field-sym-L21x3-imchi2 120 600 --eps 1e-10 $MOD --block 4096
a02 field-sym-L9x1-imchi2 60 300 --eps 1e-10 $MOD --block 4096
a03 field-sym-L9x3-imchi2 60 300 --eps 1e-10 $MOD --block 4096
a04 field-sym-L9x5-imchi2 60 300 --eps 1e-10 $MOD --block 4096
a05 field-sym-L9x7-imchi2 120 600 --eps 1e-10 $MOD --block 4096
a06 field-sym-L41x3-imchi2 300 900 --eps 1e-10 $MOD --block 4096
a07 field-sym-L81-imchi2 100 400 --eps 1e-8 $MOD --block 4096
a08 field-sym-L81-imchi2 100 400 --eps 1e-7 $MOD --block 4096
a09 field-sym-L81-imchi2 100 400 --eps 1e-6 $MOD --block 4096
a10 field-sym-L21x3-imchi4 120 600 $LOW --block 4096
a11 field-sym-L41x3-imchi4 370 1100 $LOW --block 4096
a12 field-sym-L121-imchi2 280 800 --eps 1e-10 $MOD --block 4096
a13 field-sym-L21x5-imchi2 200 600 --eps 1e-10 $MOD --block 4096
a14 field-sym-L21x9-imchi2 1170 2600 --eps 1e-9 $MOD --block 2048
a15 field-sym-L81x3-imchi2 2600 5400 --eps 1e-9 $MOD --block 2048
a16 field-sym-L201-imchi2 1420 3000 --eps 1e-9 $MOD --block 2048
a17 field-sym-L241-imchi2 2540 5200 --eps 1e-9 $MOD --block 2048
a18 field-sym-L21x7-imchi2 520 1200 --eps 1e-10 $MOD --block 4096
EOF
}

case "${1:-}" in
  setup)
    names=$(jobs | awk '{print $2}' | sort -u | tr '\n' ' ')
    completion/gpu_pod.sh setup "$names"
    $POD push builder/ldos.py builder/ldos_topopt.py
    ;;
  queue)
    completion/gpu_pod.sh worker
    jobs | while read -r tag inst pred lim flags; do
      # shellcheck disable=SC2086
      completion/gpu_pod.sh job "$tag" "$pred" "$lim" "$inst" $flags $COMMON < /dev/null
    done
    ;;
  cpu)
    $POD ssh "cd /workspace && nproc && free -g | sed -n 2p && mkdir -p runs/${STAMP}-cpu-probe-L21x3 && \
      (OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 nohup $PY in/cipm.py --inst in/field-sym-L21x3-imchi2.json \
         --eps 1e-10 --x0 1000 --s0 1000 --tol 1e-7 --out runs/${STAMP}-cpu-probe-L21x3 > runs/${STAMP}-cpu-probe-L21x3/stdout.txt 2>&1 < /dev/null &); \
      core=14; for L in 121 161 201 241 281 401; do for s in 0 1; do d=runs/${STAMP}-cpu-topopt-L\$L-s\$s; mkdir -p \$d; \
        (OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 nohup nice -n 10 $PY in/ldos_topopt.py --L-cells \$L --imchi 1e-2 --starts 1 --first-start \$s \
           --stage-iter 60 --flip-evals 300 --out \$d > \$d/stdout.txt 2>&1 < /dev/null &); core=\$((core+1)); done; done; echo started"
    ;;
  status)
    $POD ssh "cd /workspace; tail -1 setup.log 2>/dev/null; echo \"queue: \$(ls q 2>/dev/null | sed 's/^${STAMP}-//' | tr '\n' ' ')\"; \
      for d in runs/${STAMP}-*; do [ -f \$d/trace.jsonl ] || continue; \
        echo \"\$(basename \$d | sed 's/^${STAMP}-//'): \$(grep -v heartbeat \$d/trace.jsonl | tail -1 | cut -c1-230)\"; done; \
      uptime | sed 's/.*load/load/'; nvidia-smi --query-gpu=utilization.gpu,memory.used --format=csv,noheader"
    ;;
  wait)
    tag=${2:?tag}
    until $POD ssh "ls /workspace/q/${STAMP}-${tag}.done /workspace/q/${STAMP}-${tag}.failed 2>/dev/null | grep -q ."; do sleep 30; done
    $POD ssh "ls /workspace/q | sed 's/^${STAMP}-//' | tr '\n' ' '"
    ;;
  certify)
    $POD pull > /dev/null
    for d in runs/${STAMP}-${HW}SXM-completion-a* runs/${STAMP}-${HW}-completion-a*; do
      [ -f "$d/y.npy" ] && [ -f "$d/result.json" ] || continue
      [ -f "$d/cert.json" ] && continue
      inst=$(jq -r '.instance' "$d/config.json")
      nice -n 5 certifier/bin/certify sparse-ldos --spec "instances/field/$inst.sparse-spec.json" --y "$d/y.npy" \
          --out "$d/cert.json" --threads "${THREADS:-8}" > "$d/cert.log" 2>&1
      echo "$(basename "$d" | sed "s/^${STAMP}-//") $inst | $(jq -c '{iters, wall_s, stop:.final.stop, eta:.eta_dual_raw}' "$d/result.json") | $(jq -c '{status:(.status|.[0:30]), bound:.certified_physical_bound, corr:.correction.applied}' "$d/cert.json" 2>/dev/null)"
    done
    ;;
  *)
    sed -n '2,11p' "$0"; exit 1 ;;
esac
