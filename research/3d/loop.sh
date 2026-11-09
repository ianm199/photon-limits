#!/usr/bin/env bash
# Edit-to-number loop for the 3D experiments on the x3d AWS CPU pod.
#
#   research/3d/loop.sh setup [sdp]                  # venv + backends on the pod (once)
#   research/3d/loop.sh run LABEL CMD...             # push code, run CMD in /workspace/b, pull the run dir
#   research/3d/loop.sh bg LABEL CMD...              # same, detached; `status` and `pull` later
#   research/3d/loop.sh status                       # one line per run: last record, elapsed, prediction,
#                                                    # quiet = seconds since any file in the run dir changed
#   research/3d/loop.sh kill LABEL                   # stop a background run and mark it killed
#   research/3d/loop.sh pull                         # all run dirs, without .dat-s, .G.c128, csdp.sol
#
# Environment: BOUNDS_POD_SLOT (default x3d) picks the pod and names run dirs runs/<stamp>-<slot>-LABEL;
# THREADS (default 32) sets OMP/MKL/OpenBLAS threads; CORES (e.g. 0-7) pins the job
# with taskset so concurrent jobs do not share cores; PREDICT is the predicted wall seconds.
# A run gets runs/<UTC stamp>-x3d-LABEL/ with config.json (command, threads, cores, prediction,
# git HEAD, code_sha256), code.tar.gz (the exact pushed sources), stdout.log, exit_code, and
# whatever CMD writes to $RUN_DIR. Each job runs from its own extraction of code.tar.gz under
# /workspace/jobs, so later pushes cannot change code under a running job. loop-log.jsonl times
# every push, run and pull.
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(cd "$HERE/../.." && pwd)"
SLOT="${BOUNDS_POD_SLOT:-x3d}"
source "$ROOT/pod/.secrets/pod-$SLOT.env"
KEY="$ROOT/pod/.secrets/pod_key-$SLOT"
KH="$ROOT/pod/.secrets/known_hosts-$SLOT"
IP="${POD_IP:-$(AWS_PROFILE=sandbox aws ec2 describe-instances --region us-east-1 --instance-ids "$INSTANCE_ID" \
  --query 'Reservations[0].Instances[0].PublicIpAddress' --output text)}"
SSH=(ssh -i "$KEY" -o StrictHostKeyChecking=accept-new -o UserKnownHostsFile="$KH" -o ConnectTimeout=10 "ubuntu@$IP")
RS="ssh -i $KEY -o StrictHostKeyChecking=accept-new -o UserKnownHostsFile=$KH"
LOG="$HERE/loop-log.jsonl"
THREADS="${THREADS:-32}"
CORES="${CORES:-}"
PREDICT="${PREDICT:-null}"
TAR="$(mktemp -d)/code.tar.gz"
now() { date +%s.%N; }
since() { awk "BEGIN{printf \"%.2f\", $(now) - $1}"; }
jstr() { printf '%s' "$1" | sed 's/\\/\\\\/g; s/"/\\"/g'; }
log() { printf '{"t":"%s","event":"%s","label":"%s","seconds":%s,"code":"%s","threads":%s,"cores":"%s","status":"%s","cmd":"%s"}\n' \
  "$(date -u +%FT%TZ)" "$1" "$2" "$3" "${CODE_SHA:-}" "$THREADS" "$CORES" "${4:-}" "$(jstr "${5:-}")" >> "$LOG"; }

push() {
  local t; t=$(now)
  (cd "$ROOT" && tar --sort=name --mtime=@0 --owner=0 --group=0 --numeric-owner -czf "$TAR" \
    builder/*.py ipm/*.py research/3d/*.py research/3d/*.sh certifier/src certifier/Cargo.toml certifier/Cargo.lock)
  CODE_SHA=$(sha256sum "$TAR" | cut -c1-16)
  rsync -az -e "$RS" --relative --exclude target --exclude __pycache__ "$ROOT"/./builder/*.py "$ROOT"/./ipm/*.py "$ROOT/./research/3d/" "$ROOT/./certifier" "ubuntu@$IP:/workspace/b/"
  log push - "$(since "$t")"
}
pull() {
  local t; t=$(now)
  rsync -az -e "$RS" --exclude '*.dat-s' --exclude '*.G.c128' --exclude 'csdp.sol' "ubuntu@$IP:/workspace/b/runs/" "$ROOT/runs/"
  log pull - "$(since "$t")"
}

case "${1:-}" in
  setup)
    "${SSH[@]}" "sudo mkdir -p /workspace && sudo chown ubuntu /workspace && mkdir -p /workspace/b/runs"
    push
    "${SSH[@]}" "bash /workspace/b/research/3d/pod_setup.sh ${2:-}" ;;
  run|bg)
    mode=$1; label=$2; shift 2
    push
    stamp=$(date -u +%Y%m%dT%H%M%SZ)
    rd="runs/$stamp-$SLOT-$label"
    cmdstr="$(printf '%q ' "$@")"
    pin=""; [[ -n "$CORES" ]] && pin="taskset -c $CORES "
    "${SSH[@]}" "mkdir -p /workspace/b/$rd"
    printf '{"label":"%s","cmd":"%s","threads":%s,"cores":"%s","predicted_s":%s,"git_head":"%s","code_sha256_16":"%s","started":"%s"}\n' \
      "$label" "$(jstr "$cmdstr")" "$THREADS" "$CORES" "$PREDICT" "$(git -C "$ROOT" rev-parse --short HEAD)" "$CODE_SHA" \
      "$(date -u +%FT%TZ)" > "${TAR%.tar.gz}.json"
    scp -q -i "$KEY" -o UserKnownHostsFile="$KH" "$TAR" "ubuntu@$IP:/workspace/b/$rd/code.tar.gz"
    scp -q -i "$KEY" -o UserKnownHostsFile="$KH" "${TAR%.tar.gz}.json" "ubuntu@$IP:/workspace/b/$rd/config.json"
    job="/workspace/jobs/$stamp-$label"
    body="mkdir -p $job && tar xzf /workspace/b/$rd/code.tar.gz -C $job && ln -s /workspace/b/runs $job/runs && ln -s /workspace/b/certifier/target $job/certifier/target && cd $job && export RUN_DIR=$rd PYTHONUNBUFFERED=1 OMP_NUM_THREADS=$THREADS OPENBLAS_NUM_THREADS=$THREADS MKL_NUM_THREADS=$THREADS PATH=/workspace/venv/bin:\$PATH && $pin$cmdstr"
    t=$(now)
    if [[ $mode == run ]]; then
      set +e
      "${SSH[@]}" "bash -c $(printf '%q' "$body 2>&1 | tee /workspace/b/$rd/stdout.log; echo \${PIPESTATUS[0]} > /workspace/b/$rd/exit_code")"
      set -e
      st=$("${SSH[@]}" "cat /workspace/b/$rd/exit_code" 2>/dev/null || echo "?")
      log run "$label" "$(since "$t")" "exit $st" "$cmdstr"
      pull
      echo "run dir: $rd (exit $st)"
    else
      # setsid gives the job its own process group: on exit, and on `kill`, every process the
      # job started (pool workers included) is stopped with it.
      "${SSH[@]}" "setsid nohup bash -c $(printf '%q' "echo \$\$ > /workspace/b/$rd/pgid; ($body) > /workspace/b/$rd/stdout.log 2>&1; echo \$? > /workspace/b/$rd/exit_code; for q in \$(pgrep -g \$\$); do [ \$q != \$\$ ] && kill \$q 2>/dev/null; done; true") >/dev/null 2>&1 &"
      log bg-start "$label" 0 started "$cmdstr"
      echo "started: $rd"
    fi ;;
  status)
    "${SSH[@]}" 'cd /workspace/b/runs && now=$(date +%s); for d in *-'"$SLOT"'-*/; do d=${d%/}; [[ -f $d/config.json ]] || continue;
      st=$(cat $d/exit_code 2>/dev/null || echo live); [[ $st == live || $(( now - $(stat -c %Y $d/stdout.log) )) -lt 600 ]] || continue;
      el=$(( now - $(stat -c %Y $d/config.json) )); pr=$(grep -o "\"predicted_s\":[^,]*" $d/config.json | cut -d: -f2);
      idle=$(( now - $(find $d -type f -printf "%T@\n" | sort -n | tail -1 | cut -d. -f1) ));
      echo "$d [$st] elapsed ${el}s predicted ${pr}s quiet ${idle}s | $(tail -c 300 $d/stdout.log | tail -1 | cut -c1-220)"; done' ;;
  kill)
    # kill LABEL: stop the process group of every unfinished run labelled LABEL and mark it killed.
    "${SSH[@]}" "for d in /workspace/b/runs/*-$SLOT-$2; do [[ -f \$d/exit_code ]] && continue;
      [[ -f \$d/pgid ]] && kill -- -\$(cat \$d/pgid) 2>/dev/null; echo killed > \$d/exit_code; echo \"killed \$(basename \$d)\"; done" ;;
  pull) pull ;;
  *) sed -n 2,16p "$0"; exit 64 ;;
esac
