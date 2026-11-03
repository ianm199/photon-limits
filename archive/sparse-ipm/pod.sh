#!/usr/bin/env bash
# Runs sparse_ipm.py on a CPU pod (slot BOUNDS_POD_SLOT, default sparse-ipm). Certification
# happens on the desktop, where the dense G files are.
#
#   archive/sparse-ipm/pod.sh setup "field-L1-imchi2 field-L2-imchi2"   # push code and instances; venv with CHOLMOD
#   JOBS="tag:instance:threads:limit_s[:extra]" archive/sparse-ipm/pod.sh start
#   archive/sparse-ipm/pod.sh check
#
# extra: solver flags with commas for spaces, e.g. --eps,1e-10,--x0,1000,--s0,1000
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
BOUNDS=$(cd "$HERE/../.." && pwd)
export BOUNDS_POD_SLOT=${BOUNDS_POD_SLOT:-sparse-ipm}
POD="$BOUNDS/pod/bounds_pod.sh"
STAMP=${STAMP:-$(date -u +%Y%m%dT%H%M%SZ)}
TYPE=${TYPE:-c8a.16xlarge}

case "${1:-}" in
  setup)
    files=("$HERE/sparse_ipm.py" "$BOUNDS/sparse-ipm/run.sh")
    for name in ${2:?}; do files+=("$BOUNDS/sparse-ipm/instances/$name".*); done
    "$POD" ssh "sudo mkdir -p /workspace && sudo chown ubuntu /workspace && mkdir -p /workspace/in /workspace/runs"
    "$POD" push "${files[@]}"
    "$POD" ssh 'set -e
      sudo apt-get update -q >/dev/null
      sudo DEBIAN_FRONTEND=noninteractive apt-get install -y -q python3-venv python3-dev build-essential libsuitesparse-dev pkg-config jq >/dev/null
      python3 -m venv /workspace/venv
      /workspace/venv/bin/pip install -q numpy scipy packaging cython meson-python meson ninja setuptools wheel
      CFLAGS="-I/usr/include/suitesparse" /workspace/venv/bin/pip install -q --no-build-isolation scikit-sparse==0.5.0
      /workspace/venv/bin/python -c "import numpy, scipy, sksparse.cholmod; print(numpy.__version__, scipy.__version__)"
      ls -la /workspace/in | head'
    ;;
  start)
    script="set -u; cd /workspace"
    for j in ${JOBS:?}; do
      IFS=: read -r tag inst thr lim extra <<<"$j"
      extra=${extra:-}; extra=${extra//,/ }
      P="runs/${STAMP}-${TYPE}-sparse-ipm-${tag}"
      script+="
mkdir -p $P
( export OPENBLAS_NUM_THREADS=$thr OMP_NUM_THREADS=$thr
  echo \"sparse_ipm.py --inst in/$inst.json --out $P --time-limit $lim $extra (threads $thr, $TYPE)\" > $P/command.txt
  timeout $((lim + 600)) /workspace/venv/bin/python -I in/sparse_ipm.py --inst in/$inst.json --out $P --time-limit $lim $extra > $P/stdout.txt 2> $P/stderr.txt; echo \$? > $P/exit-code ) &"
    done
    script+="
wait
echo done > runs/${STAMP}-sparse-ipm-DONE"
    printf '%s\n' "$script" > "/tmp/sparse-ipm-${STAMP}.sh"
    "$POD" push "/tmp/sparse-ipm-${STAMP}.sh"
    "$POD" ssh "cd /workspace && nohup bash in/sparse-ipm-${STAMP}.sh > sparse-ipm-${STAMP}.log 2>&1 < /dev/null & sleep 3; ls /workspace/runs"
    ;;
  check)
    "$POD" ssh "cd /workspace/runs; for d in *-sparse-ipm-*; do [ -d \$d ] || continue; echo \"== \$d\"; tail -1 \$d/trace.jsonl 2>/dev/null | jq -c '[.it,.dobj,.pobj,.pinf,.gap,.ap,.ad,.iter_s,.peak_rss_gb,.wall]'; cat \$d/exit-code 2>/dev/null; grep -v Warning \$d/stderr.txt | tail -2; done; ls *-DONE 2>/dev/null; uptime; free -g | head -2"
    ;;
  *)
    sed -n '2,9p' "$0"; exit 1 ;;
esac
