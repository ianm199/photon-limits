#!/usr/bin/env bash
# Pulls a running solver-rs run's checkpoint duals every INTERVAL seconds (default 1800) and certifies each new one
# R-free: null_polish_fast.py with the trace multiplier pinned at 0 (--zero NU), then certifier/bin/certify.
# Appends one line per checkpoint to <local run>/checkpoints_sf.tsv. Stops when the pod run has an EXIT file.
#   BOUNDS_POD_SLOT=... AWS_REGION=... archive/g5a/checkpoint_certify.sh <pod run dir name> <instance> <nu>
set -uo pipefail
HERE=$(cd "$(dirname "$0")/../.." && pwd)
cd "$HERE"
RUN=$1; INST=$2; NU=$3; INTERVAL=${INTERVAL:-1800}
L=runs/$RUN; mkdir -p "$L/duals"
TSV=$L/checkpoints_sf.tsv
[[ -f $TSV ]] || printf "time\tcheckpoint\tstatus\tcertified_bound_sf\tcorrection_applied\tpolish\n" > "$TSV"
while :; do
  "$HERE/pod/bounds_pod.sh" ssh "test -f /workspace/runs/$RUN/EXIT" 2>/dev/null && done=1 || done=0
  IP=$(aws ec2 describe-instances --instance-ids "$(grep INSTANCE_ID pod/.secrets/pod-$BOUNDS_POD_SLOT.env | cut -d= -f2)" --query 'Reservations[0].Instances[0].PublicIpAddress' --output text)
  rsync -az -e "ssh -i pod/.secrets/pod_key-$BOUNDS_POD_SLOT -o UserKnownHostsFile=pod/.secrets/known_hosts-$BOUNDS_POD_SLOT" \
    "ubuntu@$IP:/workspace/runs/$RUN/" "$L/" 2>/dev/null
  for y in "$L"/duals/y_*.txt; do
    [[ -f $y ]] || continue
    tag=$(basename "$y" .txt)
    grep -q "	$tag	" "$TSV" && continue
    p=$L/duals/${tag}_sf.json
    builder/env.sh python3 archive/g5a/null_polish_fast.py --sdpa "instances/$INST.dat-s" --y "$y" --out "$L/duals/${tag}_sf.npy" \
      --zero "$NU" --max-k 150 > "$p" 2>&1
    if [[ -f $L/duals/${tag}_sf.npy ]]; then
      certifier/bin/certify --sdpa "instances/$INST.dat-s" --meta "instances/$INST.json" --y "$L/duals/${tag}_sf.npy" \
        --out "$L/duals/${tag}_sf_cert.json" > /dev/null 2>&1
      printf "%s\t%s\t%s\t%s\t%s\t%s\n" "$(date -u +%FT%TZ)" "$tag" "$(jq -r .status "$L/duals/${tag}_sf_cert.json")" \
        "$(jq -r .certified_physical_bound "$L/duals/${tag}_sf_cert.json")" "$(jq -r .correction.applied "$L/duals/${tag}_sf_cert.json")" \
        "$(jq -c '{k: [.blocks[]|.k], t, seconds}' "$p" 2>/dev/null)" >> "$TSV"
    else
      printf "%s\t%s\t%s\t\t\t%s\n" "$(date -u +%FT%TZ)" "$tag" "polish_failed" "$(tail -c 200 "$p" | tr '\n\t' '  ')" >> "$TSV"
    fi
  done
  [[ $done == 1 ]] && break
  sleep "$INTERVAL"
done
