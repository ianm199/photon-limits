#!/usr/bin/env bash
# Run cuLoRADS on a list of G4 instances in the gpu slot, one after another, and certify each run locally.
#   archive/culorads/g4/run_series.sh <phase2Tol> <time-limit-s> <instance-name>...
# Needs a pod up in slot gpu with the instances pushed. Each run is pulled and certified as soon as it ends.
set -uo pipefail
HERE=$(cd "$(dirname "$0")" && pwd); BOUNDS=$(cd "$HERE/../../.." && pwd)
export BOUNDS_POD_SLOT=${BOUNDS_POD_SLOT:-gpu}
TOL=$1; TL=$2; shift 2
for n in "$@"; do
  echo "=== $n tol=$TOL start $(date -u +%T)"
  TIME_LIMIT=$TL "$BOUNDS/pod/bounds_pod.sh" solve culorads "$BOUNDS/instances/$n.dat-s" "g4-$n-tol$TOL" --phase2Tol "$TOL" > "$HERE/last-$n-$TOL.out" 2>&1
  echo "=== $n solve rc=$? end $(date -u +%T)"
  "$BOUNDS/pod/bounds_pod.sh" pull > /dev/null 2>&1
  run=$(ls -d "$BOUNDS"/runs/*-L4-"$n"-culorads | tail -1)
  rm -f "$run/$n.dat-s"
  "$BOUNDS/pod/py.sh" "$BOUNDS/pod/g2a/certify_run.py" "$run" "$BOUNDS/instances/$n.dat-s" "$BOUNDS/instances/$n.json" > "$HERE/last-$n-$TOL.cert" 2>&1
  jq -c '{run,wall_seconds,solver_reported_seconds,outer_iteration_rows,inner_iterations_sum,solver_primal_obj,solver_dual_obj,solver_gap_dimacs,dual_scale_s,raw_c_dot_y,raw_c_dot_y_naive,certificate,peak_gpu_mem_mib}' "$run/summary.json"
done
