#!/usr/bin/env bash
# Certifies a running solver-rs pod run from its primal-factor checkpoints, on this machine, as they land.
# Every INTERVAL seconds (default 120): pull the pod's runs, then for each new factors/v_*.npy (and v_final.npy):
# solver-recover with the trace multiplier pinned (--zero NU), null_polish_fast.py --zero NU, certifier. One line
# per checkpoint goes to <run>/certlog.jsonl. Stops after the run's EXIT file appears and every factor is done.
#
#   BOUNDS_POD_SLOT=... AWS_REGION=... archive/solver-rs/scripts/recover_live.sh <pod run dir name> <instance> <nu>
#
# Kill rule: once a checkpoint has pinf < ARM_PINF (default 1e-6), stop the solve (SIGINT to solver-solve) when
# none of the last 3 armed checkpoints improves on the best armed checkpoint before them. A checkpoint scores its
# certified bound when the certificate is valid (correction not applied), else 1e3 - lambda_min of the recovered y.
set -uo pipefail
HERE=$(cd "$(dirname "$0")/../../.." && pwd)
cd "$HERE"
RUN=$1; INST=$2; NU=$3; INTERVAL=${INTERVAL:-120}; ARM_PINF=${ARM_PINF:-1e-6}
L=runs/$RUN; LOG=$L/certlog.jsonl
B=archive/solver-rs/target/release
mkdir -p "$L/recover"
killed=0
score_check() {
  jq -s --argjson a "$ARM_PINF" '[.[] | select(.pinf < $a) | .score] as $s
    | if ($s|length) >= 4 then (($s[-3:]|min) >= ($s[:-3]|min)) else false end' "$LOG" 2>/dev/null
}
while :; do
  timeout 120 pod/bounds_pod.sh pull > /dev/null 2>&1
  for v in $(ls "$L"/factors/v_*.npy 2>/dev/null | sort) $( [[ -f $L/EXIT ]] && ls "$L"/v_final.npy 2>/dev/null ); do
    t=$(basename "$v" .npy); R=$L/recover/$t
    [[ -f $R/done ]] && continue
    mkdir -p "$R"
    nice -n 10 $B/solver-recover --sdpa "instances/$INST.dat-s" --meta "instances/$INST.json" --row-scaling \
      --v "$v" --zero "$NU" --out "$R" > /dev/null 2> "$R/recover.err"
    nice -n 10 builder/env.sh python3 archive/g5a/null_polish_fast.py --sdpa "instances/$INST.dat-s" \
      --y "$R/y_recovered.npy" --out "$R/y_sf.npy" --zero "$NU" --max-k 400 > "$R/polish.raw" 2>&1
    sed -n '/^{/,$p' "$R/polish.raw" > "$R/polish.json"
    cert=null; applied=null
    if [[ -f $R/y_sf.npy ]]; then
      nice -n 10 certifier/bin/certify --sdpa "instances/$INST.dat-s" --meta "instances/$INST.json" --y "$R/y_sf.npy" \
        --out "$R/cert.json" > /dev/null 2>&1
      cert=$(jq .certified_physical_bound "$R/cert.json" 2>/dev/null || echo null)
      applied=$(jq .correction.applied "$R/cert.json" 2>/dev/null || echo null)
    fi
    jq -c --arg f "$t" --arg now "$(date -u +%FT%TZ)" --argjson cert "${cert:-null}" --argjson applied "${applied:-null}" \
      --slurpfile p <(jq -c '{status, k: [.blocks[]?|.k], t}' "$R/polish.json" 2>/dev/null || echo '{}') \
      '{time: $now, factor: $f, pinf, dual_obj, lambda_min: [.blocks[].lambda_min],
        polish: ($p[0] // null), certified: $cert, correction_applied: $applied,
        score: (if ($cert != null and $applied == false) then $cert else 1e3 - .blocks[0].lambda_min end)}' \
      "$R/recover.json" | jq -c --argjson it "$(jq .iter "${v%.npy}.json")" '.iter = $it' >> "$LOG"
    touch "$R/done"
    tail -1 "$LOG"
  done
  if [[ $killed == 0 && ! -f $L/EXIT && $(score_check) == true ]]; then
    pod/bounds_pod.sh ssh "pkill -INT -x solver-solve" > /dev/null 2>&1
    echo "{\"time\":\"$(date -u +%FT%TZ)\",\"kill\":\"no improvement over 3 armed checkpoints\"}" | tee -a "$LOG"
    killed=1
  fi
  [[ -f $L/EXIT && -f $L/recover/v_final/done ]] && break
  [[ -f $L/EXIT && ! -f $L/v_final.npy ]] && break
  sleep "$INTERVAL"
done
echo finished
