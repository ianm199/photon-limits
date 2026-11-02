#!/usr/bin/env bash
# Runs ldos_topopt.py on a CPU pod (BOUNDS_POD_SLOT picks the slot), scores every design there.
#
#   builder/topopt_pod.sh setup
#   JOBS="L_cells:imchi:radius:seed:starts:stage_iter[:loss_path[:grey_pen]] ..." LIMIT_S=720 builder/topopt_pod.sh start
#   loss_path uses = and ; in place of : and , (1e-2=4;1e-3=16 means --loss-path 1e-2:4,1e-3:16)
#   builder/topopt_pod.sh check
#
# Each job is one single-threaded process; its designs and trace go to
# /workspace/runs/<stamp>-<type>-floors-L<L>-imchi<k>/r<radius>-s<seed>/.
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
BOUNDS=$(cd "$HERE/.." && pwd)
POD="$BOUNDS/pod/bounds_pod.sh"
STAMP=${STAMP:-$(date -u +%Y%m%dT%H%M%SZ)}
TYPE=${TYPE:-c8a.16xlarge}
LIMIT_S=${LIMIT_S:-720}

case "${1:-}" in
  setup)
    tar -C "$BOUNDS" -czf /tmp/topopt-src.tgz builder/ldos.py builder/ldos_topopt.py builder/ldos_score.py
    "$POD" ssh "sudo mkdir -p /workspace && sudo chown ubuntu /workspace && mkdir -p /workspace/in /workspace/runs /workspace/src"
    "$POD" push /tmp/topopt-src.tgz
    "$POD" ssh 'set -e; cd /workspace/src && tar xzf ../in/topopt-src.tgz
      (python3 -m venv /workspace/venv || { sudo apt-get update -q && sudo apt-get install -y -q python3-venv && python3 -m venv /workspace/venv; }) >/dev/null
      /workspace/venv/bin/pip install -q numpy scipy
      /workspace/venv/bin/python -c "import numpy, scipy; print(numpy.__version__, scipy.__version__)"'
    ;;
  start)
    script="set -u; cd /workspace; export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONUNBUFFERED=1"
    for j in ${JOBS:?}; do
      IFS=: read -r L ic r seed starts it lp gp <<<"$j"; lp=${lp:-}; gp=${gp:-}; lp=${lp//;/,}; lp=${lp//=/:}
      P="runs/${STAMP}-${TYPE}-floors-L$((L / 40))-imchi${ic#1e-}/r${r}-s${seed}${lp:+-lp}${gp:+-gp$gp}"
      script+="
mkdir -p $P; echo '{\"predicted_s\": $((LIMIT_S / 2)), \"job\": \"$j\"}' > $P/config.json
( timeout $LIMIT_S /workspace/venv/bin/python -I src/builder/ldos_topopt.py --L-cells $L --imchi $ic --radius $r --seed $seed --first-start $((seed * 10)) --starts $starts --stage-iter $it ${lp:+--loss-path $lp} ${gp:+--grey-pen $gp} --out $P > $P/stdout.txt 2> $P/stderr.txt; echo \$? > $P/exit-code
  /workspace/venv/bin/python -I src/builder/ldos_score.py $P/designs.jsonl --no-dense > $P/score.txt 2>&1 ) &"
    done
    script+="
wait
echo done > runs/${STAMP}-floors-DONE"
    printf '%s\n' "$script" > "/tmp/topopt-${STAMP}.sh"
    "$POD" push "/tmp/topopt-${STAMP}.sh"
    "$POD" ssh "cd /workspace && nohup bash in/topopt-${STAMP}.sh > topopt-${STAMP}.log 2>&1 < /dev/null & sleep 3; ls /workspace/runs"
    ;;
  check)
    "$POD" ssh "cd /workspace/runs; for d in *-floors-*/r*; do printf '%s ' \$d; tail -1 \$d/trace.jsonl 2>/dev/null | tr -d '\n'; echo; done; ls *-DONE 2>/dev/null; uptime"
    ;;
  *)
    sed -n '2,8p' "$0"; exit 1 ;;
esac
