#!/usr/bin/env bash
# Desktop side of the warm worker.
#   q.sh start              start the worker on the pod (run dir $RUN)
#   q.sh send FILE...       queue query scripts (copied into $RUN/q on the pod)
#   q.sh pull               bring the run dir back into runs/
#   q.sh tail [N]           last N lines of the newest .out and the heartbeat
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd); ROOT=$(cd "$HERE/../.." && pwd)
export BOUNDS_POD_SLOT=${BOUNDS_POD_SLOT:-negeig}
POD="$ROOT/pod/bounds_pod.sh"
RUN=${RUN:?set RUN to the run dir name}
case "$1" in
  start)
    "$POD" push "$HERE/core.py" "$HERE/worker.py"
    "$POD" ssh "mkdir -p /workspace/runs/$RUN/${Q:-q}; (cd /workspace/runs/$RUN && OMP_NUM_THREADS=16 OPENBLAS_NUM_THREADS=16 NEGEIG_COMPLETION=/workspace/in PYTHONUNBUFFERED=1 exec /workspace/venv/bin/python -u /workspace/in/worker.py /workspace/runs/$RUN/${Q:-q}) > /workspace/runs/$RUN/worker-${Q:-q}.log 2>&1 < /dev/null & sleep 1; echo started" ;;
  send)
    shift; "$POD" push "$@"
    for f in "$@"; do "$POD" ssh "mv /workspace/in/$(basename "$f") /workspace/runs/$RUN/${Q:-q}/"; done ;;
  pull)
    "$POD" pull >/dev/null ;;
  tail)
    "$POD" ssh "cd /workspace/runs/$RUN/${Q:-q}; cat heartbeat; for f in \$(ls -t *.out | head -2); do echo == \$f; tail -${2:-15} \$f; done; ls *.done 2>/dev/null | tail -3; uptime" ;;
esac
