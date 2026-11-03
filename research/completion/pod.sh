#!/usr/bin/env bash
# Runs cipm.py on a CPU pod (slot BOUNDS_POD_SLOT, default completion). Certification happens
# on the desktop (certify sparse-ldos needs only the sparse spec and y).
#
#   research/completion/pod.sh setup "field-L1-imchi2 field-L2-imchi2"   # code, instances, venv with CHOLMOD
#   JOBS="tag:instance:threads:limit_s:predicted_s[:extra]" research/completion/pod.sh start
#   research/completion/pod.sh check
#
# Jobs in one JOBS string run in parallel; separate jobs with spaces. A tag starting with "seq"
# joins the previous job's chain and runs after it. extra: solver flags with commas for spaces.
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
BOUNDS=$(cd "$HERE/../.." && pwd)
export BOUNDS_POD_SLOT=${BOUNDS_POD_SLOT:-completion}
POD="$BOUNDS/pod/bounds_pod.sh"
STAMP=${STAMP:-$(date -u +%Y%m%dT%H%M%SZ)}
TYPE=${TYPE:-c8a.16xlarge}

case "${1:-}" in
  setup)
    files=("$HERE/cipm.py" "$HERE/chordal.py" "$HERE/devops.py" "$HERE/amap.py" "$BOUNDS/sparse-ipm/sparse_ipm.py")
    for name in ${2:?}; do files+=("$BOUNDS/sparse-ipm/instances/$name".json "$BOUNDS/sparse-ipm/instances/$name".*.bin); done
    "$POD" ssh "sudo mkdir -p /workspace && sudo chown ubuntu /workspace && mkdir -p /workspace/in /workspace/runs"
    "$POD" push "${files[@]}"
    "$POD" ssh 'set -e
      sudo apt-get update -q >/dev/null
      sudo DEBIAN_FRONTEND=noninteractive apt-get install -y -q python3-venv python3-dev build-essential libsuitesparse-dev pkg-config jq >/dev/null
      python3 -m venv /workspace/venv
      /workspace/venv/bin/pip install -q numpy scipy packaging cython meson-python meson ninja setuptools wheel
      CFLAGS="-I/usr/include/suitesparse" /workspace/venv/bin/pip install -q --no-build-isolation scikit-sparse==0.5.0
      /workspace/venv/bin/python -c "import numpy, scipy, sksparse.cholmod; print(numpy.__version__, scipy.__version__); numpy.show_config()" | grep -iE "^[0-9]|name: (openblas|mkl|blis)" | head -4
      ls /workspace/in | wc -l'
    ;;
  start)
    script="set -u; cd /workspace"
    chain=""
    flush() { [[ -n "$chain" ]] && script+="
( $chain ) &"; chain=""; }
    for j in ${JOBS:?}; do
      IFS=: read -r tag inst thr lim pred extra <<<"$j"
      extra=${extra:-}; extra=${extra//,/ }
      P="runs/${STAMP}-${TYPE}-completion-${tag}"
      cmd="mkdir -p $P; echo '{\"predicted_s\": $pred, \"limit_s\": $lim, \"threads\": $thr, \"instance\": \"$inst\", \"host\": \"$TYPE\"}' > $P/config.json
  echo \"cipm.py --inst in/$inst.json --out $P --time-limit $lim $extra (threads $thr, $TYPE)\" > $P/command.txt
  OPENBLAS_NUM_THREADS=$thr OMP_NUM_THREADS=$thr PYTHONUNBUFFERED=1 timeout $((lim + 300)) /workspace/venv/bin/python in/cipm.py --inst in/$inst.json --out $P --time-limit $lim $extra > $P/stdout.txt 2> $P/stderr.txt; echo \$? > $P/exit-code"
      if [[ "$tag" == seq* && -n "$chain" ]]; then chain+="; $cmd"; else flush; chain="$cmd"; fi
    done
    flush
    script+="
wait
echo done > runs/${STAMP}-completion-DONE"
    printf '%s\n' "$script" > "/tmp/completion-${STAMP}.sh"
    "$POD" push "/tmp/completion-${STAMP}.sh"
    "$POD" ssh "cd /workspace && nohup bash in/completion-${STAMP}.sh > completion-${STAMP}.log 2>&1 < /dev/null & sleep 3; ls /workspace/runs"
    ;;
  check)
    "$POD" ssh "cd /workspace/runs; for d in *-completion-*; do [ -d \$d ] || continue; echo \"== \$d\"; grep -v heartbeat \$d/trace.jsonl 2>/dev/null | tail -1 | jq -c '[.it,.dobj,.pinf,.dinf,.gap,.defect,.ap,.ad,.iter_s,.peak_rss_gb,.wall,.stop]'; tail -1 \$d/trace.jsonl 2>/dev/null | grep heartbeat; cat \$d/exit-code 2>/dev/null; grep -v Warning \$d/stderr.txt | grep -v astype | tail -2; done; ls *-DONE 2>/dev/null; uptime; free -g | head -2"
    ;;
  *)
    sed -n '2,10p' "$0"; exit 1 ;;
esac
