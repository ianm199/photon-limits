#!/usr/bin/env bash
# One short-lived GPU instance in a sandbox AWS account for the photonic-bounds project.
#
#   bounds_pod.sh up [instance-type] [ttl-minutes]   # default g6.xlarge, 90 min
#   bounds_pod.sh check [type] [ttl]                 # run `up`'s guards only; launches nothing
#   bounds_pod.sh status                             # every slot
#   bounds_pod.sh ssh [command...]
#   bounds_pod.sh install                            # cuLoRADS v1.1.0 and cuHALLaR on the pod, with their self-tests (archived route, archive/culorads)
#   bounds_pod.sh push <files...>                    # to /workspace/in/ on the pod
#   bounds_pod.sh solve <culorads|cuhallar> <instance.dat-s> <run-label> [extra solver args]
#   bounds_pod.sh pull                               # pod runs into runs/
#   bounds_pod.sh down                               # terminate, delete key pair + security group (retrying), write ledger line
#
# The instance has no IAM role. SSH is open only to this machine's public IP. It shuts itself
# down after the TTL and terminates on shutdown; its disk is deleted on termination.
# Everything carries Project=photonics-bounds and Slot=<slot>. State lives in pod/.secrets (gitignored).
# BOUNDS_POD_SLOT=<name> (default "default") picks an independent pod: its own state file (pod.env for default,
# pod-<slot>.env otherwise), SSH key, Name tag photonics-bounds-<slot>, key pair and security group. `down` only
# touches its own slot; `status` lists every slot. At most MAX_PODS (default 8) pods may be live at once.
# `up` refuses when ledger.jsonl total, plus the full TTL cost of every other live slot, plus this pod's TTL cost
# would pass CAP_USD (default 200).
# TIME_LIMIT (seconds, default 600) bounds each `solve`. DISK_GB defaults to 100. BOUNDS_POD_OWNER sets the
# Owner tag (default: git user.email); the AWS profile is sandbox unless BOUNDS_AWS_PROFILE names another (an inherited AWS_PROFILE is ignored); AWS_REGION defaults to us-east-1.
# pod/watch.sh prints one status line per live run on every pod, every 60 s (`watch.sh --once` for a snapshot).
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(cd "$HERE/.." && pwd)"
STATE_DIR="$HERE/.secrets"
SLOT="${BOUNDS_POD_SLOT:-default}"
[[ "$SLOT" =~ ^[a-z0-9][a-z0-9-]*$ ]] || { echo "BOUNDS_POD_SLOT must match [a-z0-9][a-z0-9-]*: '$SLOT'" >&2; exit 64; }
if [[ "$SLOT" == default ]]; then
  STATE="$STATE_DIR/pod.env"; KEY="$STATE_DIR/pod_key"; KNOWN_HOSTS="$STATE_DIR/known_hosts"
else
  STATE="$STATE_DIR/pod-$SLOT.env"; KEY="$STATE_DIR/pod_key-$SLOT"; KNOWN_HOSTS="$STATE_DIR/known_hosts-$SLOT"
fi
RUN_ERR="$STATE_DIR/run-$SLOT.err"
MAX_PODS="${MAX_PODS:-8}"
LEDGER="${LEDGER:-$ROOT/ledger.jsonl}"
RUNS="$ROOT/runs"
PRICES="$HERE/prices.json"
export AWS_PROFILE="${BOUNDS_AWS_PROFILE:-sandbox}" AWS_REGION="${AWS_REGION:-us-east-1}"   # an inherited AWS_PROFILE is ignored
NAME="photonics-bounds-$SLOT"
OWNER="${BOUNDS_POD_OWNER:-$(git -C "$ROOT" config user.email 2>/dev/null || echo unknown)}"
TAGS="Key=Project,Value=photonics-bounds},{Key=Owner,Value=$OWNER},{Key=Slot,Value=$SLOT},{Key=Name,Value=$NAME"
AMI_PARAM="${AMI_PARAM:-/aws/service/deeplearning/ami/x86_64/base-oss-nvidia-driver-gpu-ubuntu-24.04/latest/ami-id}"
DISK_GB="${DISK_GB:-100}"
CAP_USD="${CAP_USD:-200}"
TIME_LIMIT="${TIME_LIMIT:-600}"
# gp3 $/GB-month and public IPv4 $/hr, us-east-1 list prices; added to the instance price in the ledger.
EBS_GB_MONTH=0.08
IPV4_HR=0.005

mkdir -p "$STATE_DIR"
[[ -f "$STATE" ]] && source "$STATE"
export AWS_REGION
save() { printf '%s=%q\n' "$1" "$2" >> "$STATE"; }
ip() { aws ec2 describe-instances --instance-ids "$INSTANCE_ID" --query 'Reservations[0].Instances[0].PublicIpAddress' --output text; }
need_pod() { [[ -n "${INSTANCE_ID:-}" ]] || { echo "no pod up (run: bounds_pod.sh up)" >&2; exit 1; }; }
SSH_OPTS=(-i "$KEY" -o StrictHostKeyChecking=accept-new -o UserKnownHostsFile="$KNOWN_HOSTS" -o ConnectTimeout=10 -o ServerAliveInterval=30)
rsh() { ssh "${SSH_OPTS[@]}" "ubuntu@$(ip)" "$@"; }

# On-demand Linux $/hr for a type, from the AWS Pricing API (list price, shared tenancy). Cached in prices.json.
price_for() {
  local type="$1" region="$2" key="$1@$2" cached
  cached=$(jq -r --arg k "$key" '.[$k].usd_per_hr // empty' "$PRICES" 2>/dev/null || true)
  if [[ -n "$cached" ]]; then echo "$cached"; return; fi
  local p
  p=$(aws pricing get-products --region us-east-1 --service-code AmazonEC2 \
    --filters Type=TERM_MATCH,Field=instanceType,Value="$type" Type=TERM_MATCH,Field=regionCode,Value="$region" \
      Type=TERM_MATCH,Field=operatingSystem,Value=Linux Type=TERM_MATCH,Field=tenancy,Value=Shared \
      Type=TERM_MATCH,Field=preInstalledSw,Value=NA Type=TERM_MATCH,Field=capacitystatus,Value=Used \
      Type=TERM_MATCH,Field=marketoption,Value=OnDemand \
    --query 'PriceList[0]' --output text | jq -r '.terms.OnDemand | to_entries[0].value.priceDimensions | to_entries[0].value.pricePerUnit.USD')
  [[ -n "$p" && "$p" != null ]] || { echo "price lookup failed for $key" >&2; return 1; }
  p=$(printf '%.4f' "$p")
  [[ -f "$PRICES" ]] || echo '{}' > "$PRICES"
  jq --arg k "$key" --arg p "$p" --arg d "$(date -u +%F)" \
    '.[$k] = {usd_per_hr: ($p|tonumber), source: "aws pricing get-products AmazonEC2 OnDemand Linux Shared", fetched: $d}' \
    "$PRICES" > "$PRICES.tmp" && mv "$PRICES.tmp" "$PRICES"
  echo "$p"
}

ledger_total() { [[ -s "$LEDGER" ]] && jq -s '[.[]|select(.type=="pod")|.usd]|add // 0' "$LEDGER" || echo 0; }

# All slots, all SCAN_REGIONS: id, type, state, launch time, ip, slot, region (pods made before slots existed have no Slot tag and show as default).
SCAN_REGIONS="${SCAN_REGIONS:-us-east-1 us-east-2}"
tagged_instances() {
  local r
  for r in $SCAN_REGIONS; do
    aws ec2 describe-instances --region "$r" --filters Name=tag:Project,Values=photonics-bounds \
      Name=instance-state-name,Values=pending,running,stopping,stopped,shutting-down \
      --query 'Reservations[].Instances[].[InstanceId,InstanceType,State.Name,LaunchTime,PublicIpAddress,Tags[?Key==`Slot`]|[0].Value]' --output text \
      | awk -v r="$r" 'BEGIN{OFS="\t"} {if (NF < 6 || $6 == "None") $6 = "default"; print $0, r}'
  done
}
live_pod_count() { tagged_instances | awk '$3 != "shutting-down"' | grep -c . || true; }
# Full TTL cost of every other slot's pod (its elapsed time is not in the ledger until its `down`).
other_slots_committed_usd() {
  local f total=0 v
  for f in "$STATE_DIR"/pod.env "$STATE_DIR"/pod-*.env "$STATE_DIR"/runpod.env "$STATE_DIR"/runpod-*.env; do
    [[ -f "$f" && "$f" != "$STATE" ]] || continue
    v=$( (source "$f"; [[ -n "${INSTANCE_ID:-}" ]] && awk -v t="${TTL_MIN:-0}" -v p="${PRICE_HR:-0}" 'BEGIN{printf "%.4f", t/60*p}') || true)
    [[ -n "$v" ]] && total=$(awk -v a="$total" -v b="$v" 'BEGIN{printf "%.4f", a+b}')
  done
  echo "$total"
}

# Guards shared by `up` and `check`: auth, slot free, pod count, cap. Sets PRICE. Creates nothing.
preflight() {
  local TYPE="$1" TTL="$2" ALL MINE LIVE TOTAL OTHERS PROJECTED
  aws sts get-caller-identity > /dev/null 2>&1 || { echo "AWS auth failed for profile $AWS_PROFILE (SSO expired? Ian must log in)" >&2; exit 2; }
  ALL=$(tagged_instances)
  MINE=$(awk -v s="$SLOT" '$6 == s && $3 != "shutting-down"' <<<"$ALL")
  [[ -n "$MINE" ]] && { echo "slot '$SLOT' already has an instance:" >&2; echo "$MINE" >&2; exit 1; }
  LIVE=$(live_pod_count)
  if [[ "$LIVE" -ge "$MAX_PODS" ]]; then
    echo "refusing: $LIVE live pods already (max $MAX_PODS):" >&2; echo "$ALL" >&2; exit 4
  fi
  PRICE=$(price_for "$TYPE" "$AWS_REGION")
  TOTAL=$(ledger_total)
  OTHERS=$(other_slots_committed_usd)
  PROJECTED=$(awk -v t="$TOTAL" -v o="$OTHERS" -v ttl="$TTL" -v p="$PRICE" 'BEGIN{printf "%.2f", t + o + ttl/60*p}')
  if awk -v x="$PROJECTED" -v c="$CAP_USD" 'BEGIN{exit !(x > c)}'; then
    echo "refusing: ledger \$$TOTAL + other live slots \$$OTHERS + $TTL min x \$$PRICE/hr = \$$PROJECTED exceeds cap \$$CAP_USD" >&2; exit 3
  fi
  echo "slot $SLOT; price \$$PRICE/hr; ledger \$$TOTAL; other live slots \$$OTHERS; worst case after this pod \$$PROJECTED of \$$CAP_USD"
}

case "${1:-}" in
  check)
    TYPE="${2:-g6.xlarge}"; TTL="${3:-90}"
    [[ -n "${INSTANCE_ID:-}" ]] && echo "slot $SLOT has a pod in its state file: $INSTANCE_ID"
    preflight "$TYPE" "$TTL" && echo "check ok: slot $SLOT could launch $TYPE for $TTL min"
    ;;
  up)
    TYPE="${2:-g6.xlarge}"; TTL="${3:-90}"
    [[ -n "${INSTANCE_ID:-}" ]] && { echo "already up: $INSTANCE_ID (run down first)" >&2; exit 1; }
    preflight "$TYPE" "$TTL"
    : > "$STATE"
    save AWS_PROFILE "$AWS_PROFILE"; save AWS_REGION "$AWS_REGION"; save SLOT "$SLOT"
    AMI=$(aws ssm get-parameter --name "$AMI_PARAM" --query Parameter.Value --output text)
    MYIP=$(curl -s https://checkip.amazonaws.com)
    VPC=$(aws ec2 describe-vpcs --filters Name=is-default,Values=true --query 'Vpcs[0].VpcId' --output text)
    [[ -f "$KEY" ]] || ssh-keygen -q -t ed25519 -N "" -f "$KEY" -C "$NAME"
    KEY_NAME="$NAME-$(date +%s)"
    aws ec2 import-key-pair --key-name "$KEY_NAME" --public-key-material "fileb://$KEY.pub" \
      --tag-specifications "ResourceType=key-pair,Tags=[{$TAGS}]" > /dev/null
    save KEY_NAME "$KEY_NAME"
    SG=$(aws ec2 create-security-group --group-name "$KEY_NAME" --description "SSH from one IP for $NAME" --vpc-id "$VPC" \
      --tag-specifications "ResourceType=security-group,Tags=[{$TAGS}]" --query GroupId --output text)
    save SG_ID "$SG"
    aws ec2 authorize-security-group-ingress --group-id "$SG" --protocol tcp --port 22 --cidr "$MYIP/32" > /dev/null
    USERDATA=$(printf '#!/bin/bash\nshutdown -h +%s "photonics-bounds TTL"\n' "$TTL" | base64 -w0)
    ID=
    for SUBNET in $(aws ec2 describe-subnets --filters Name=vpc-id,Values="$VPC" Name=default-for-az,Values=true \
        --query 'Subnets[].SubnetId' --output text); do
      if ID=$(aws ec2 run-instances ${DRY_RUN:+--dry-run} --image-id "$AMI" --instance-type "$TYPE" --key-name "$KEY_NAME" \
          --security-group-ids "$SG" --subnet-id "$SUBNET" --associate-public-ip-address \
          --instance-initiated-shutdown-behavior terminate --user-data "$USERDATA" \
          --block-device-mappings "[{\"DeviceName\":\"/dev/sda1\",\"Ebs\":{\"VolumeSize\":$DISK_GB,\"VolumeType\":\"gp3\",\"DeleteOnTermination\":true}}]" \
          --tag-specifications "ResourceType=instance,Tags=[{$TAGS}]" "ResourceType=volume,Tags=[{$TAGS}]" \
          --query 'Instances[0].InstanceId' --output text 2>"$RUN_ERR"); then
        break
      fi
      grep -q DryRunOperation "$RUN_ERR" && { echo "dry run ok in $SUBNET"; ID=; break; }
      echo "$SUBNET: $(grep -oE '(InsufficientInstanceCapacity|Unsupported|[A-Za-z]+Exception|An error.*)' "$RUN_ERR" | head -1)" >&2
      ID=
    done
    if [[ -z "${ID:-}" ]]; then
      [[ -n "${DRY_RUN:-}" ]] || echo "no subnet had capacity for $TYPE" >&2
      "$0" down; exit "$([[ -n "${DRY_RUN:-}" ]] && echo 0 || echo 1)"
    fi
    INSTANCE_ID="$ID"
    save INSTANCE_ID "$ID"; save INSTANCE_TYPE "$TYPE"; save TTL_MIN "$TTL"; save PRICE_HR "$PRICE"; save DISK_GB "$DISK_GB"; save AMI "$AMI"
    save TTL_UNTIL "$(date -u -d "+$TTL min" +%FT%TZ)"
    aws ec2 wait instance-running --instance-ids "$ID"
    save LAUNCH_TIME "$(aws ec2 describe-instances --instance-ids "$ID" --query 'Reservations[0].Instances[0].LaunchTime' --output text)"
    echo "up: $ID ($TYPE, $AMI) at $(ip); terminates itself by $(date -u -d "+$TTL min" +%FT%TZ)"
    for _ in $(seq 60); do rsh true 2>/dev/null && break; sleep 5; done
    rsh "nvidia-smi; df -h / | tail -1"
    ;;
  ssh)
    need_pod; shift; rsh "$@" ;;
  push)
    need_pod; shift
    rsh "mkdir -p /workspace/in" 2>/dev/null || { rsh "sudo mkdir -p /workspace && sudo chown ubuntu /workspace && mkdir -p /workspace/in"; }
    rsync -az -e "ssh ${SSH_OPTS[*]}" "$@" "ubuntu@$(ip):/workspace/in/"
    ;;
  install)
    need_pod
    rsh "sudo mkdir -p /workspace && sudo chown ubuntu /workspace && mkdir -p /workspace/in /workspace/runs /workspace/logs"
    rsync -az -e "ssh ${SSH_OPTS[*]}" "$ROOT/archive/culorads/remote/" "ubuntu@$(ip):/workspace/bin/"
    rsh "SOLVERS=${SOLVERS:-both} bash /workspace/bin/install.sh" 2>&1 | tee "$STATE_DIR/install.$(date -u +%Y%m%dT%H%M%SZ).log"
    ;;
  solve)
    need_pod
    SOLVER="${2:?solver: culorads|cuhallar}"; INSTANCE="${3:?instance .dat-s}"; LABEL="${4:?run-label}"; shift 4
    case "$SOLVER" in culorads|cuhallar) ;; *) echo "solver must be culorads or cuhallar" >&2; exit 1 ;; esac
    BASE="$(basename "$INSTANCE")"
    if [[ -f "$INSTANCE" ]]; then
      rsh "mkdir -p /workspace/in"
      rsync -az -e "ssh ${SSH_OPTS[*]}" "$INSTANCE" "ubuntu@$(ip):/workspace/in/$BASE"
    fi
    rsync -az -e "ssh ${SSH_OPTS[*]}" "$ROOT/archive/culorads/remote/" "ubuntu@$(ip):/workspace/bin/"
    ARGS=; [[ $# -gt 0 ]] && ARGS=$(printf '%q ' "$@")
    rsh "TIME_LIMIT=$TIME_LIMIT bash /workspace/bin/solve.sh $SOLVER /workspace/in/$(printf %q "$BASE") $(printf %q "$LABEL") $ARGS" 2>&1 | tee -a "$STATE_DIR/solve.log"
    ;;
  pull)
    need_pod
    mkdir -p "$RUNS"
    rsync -az -e "ssh ${SSH_OPTS[*]}" "ubuntu@$(ip):/workspace/runs/" "$RUNS/"
    ls -1 "$RUNS"
    ;;
  down)
    END_NOW=$(date -u +%FT%TZ)
    DOWN_WAIT="${DOWN_WAIT:-600}"; DOWN_SLEEP="${DOWN_SLEEP:-5}"   # seconds; each wait loop gives up after DOWN_WAIT
    DOWN_OK=1
    # A terminated instance can vanish from describe-instances within minutes, and the CLI waiter keeps retrying on
    # InvalidInstanceID.NotFound, so poll by hand. "gone" counts as terminated; so does "None", which
    # describe-instances prints once the instance has left every reservation.
    inst_state() { aws ec2 describe-instances --instance-ids "$INSTANCE_ID" --query 'Reservations[0].Instances[0].State.Name' --output text 2>/dev/null || echo gone; }
    ended() { [[ "$1" == terminated || "$1" == shutting-down || "$1" == gone || "$1" == None ]]; }
    FINAL=
    if [[ -n "${INSTANCE_ID:-}" ]]; then
      STATE_NAME=$(inst_state)
      END_SRC=terminate
      if ended "$STATE_NAME"; then
        END_SRC=already-ended      # self-terminated at the TTL, or a previous `down` already issued the terminate
      elif aws ec2 terminate-instances --instance-ids "$INSTANCE_ID" > /dev/null; then
        TERMINATE_TIME=$(date -u +%FT%TZ)    # billing ends when the terminate call returns
        save TERMINATE_TIME "$TERMINATE_TIME"
        echo "terminate issued for $INSTANCE_ID at $TERMINATE_TIME"
      else
        echo "terminate-instances FAILED for $INSTANCE_ID; it may still be running" >&2; DOWN_OK=0
      fi
      if [[ -n "${END_TIME_OVERRIDE:-}" ]]; then END_TIME="$END_TIME_OVERRIDE"
      elif [[ -n "${TERMINATE_TIME:-}" ]]; then END_TIME="$TERMINATE_TIME"
      elif [[ "$END_SRC" == already-ended ]]; then END_TIME="${TTL_UNTIL:-$END_NOW}"   # bill to the TTL at most
      else END_TIME="$END_NOW"; fi
    fi
    # The key pair does not depend on the instance.
    if [[ -n "${KEY_NAME:-}" ]]; then
      if aws ec2 delete-key-pair --key-name "$KEY_NAME" > /dev/null; then echo "deleted key pair $KEY_NAME"
      else echo "could not delete key pair $KEY_NAME" >&2; DOWN_OK=0; fi
    fi
    # "shutting-down" or "terminated" ends billing; wait up to DOWN_WAIT for either.
    if [[ -n "${INSTANCE_ID:-}" ]]; then
      t0=$SECONDS
      while :; do
        FINAL=$(inst_state)
        ended "$FINAL" && break
        if (( SECONDS - t0 >= DOWN_WAIT )); then break; fi
        sleep "$DOWN_SLEEP"
      done
      if ended "$FINAL"; then echo "instance $INSTANCE_ID is '$FINAL' (billing ended at $END_TIME)"
      else echo "instance $INSTANCE_ID is still '$FINAL' after ${DOWN_WAIT}s" >&2; DOWN_OK=0; fi
    fi
    # The security group cannot go until the instance's network interface detaches.
    if [[ -n "${SG_ID:-}" ]]; then
      t0=$SECONDS
      while :; do
        if SG_OUT=$(aws ec2 delete-security-group --group-id "$SG_ID" 2>&1); then echo "deleted $SG_ID"; break; fi
        if [[ "$SG_OUT" == *InvalidGroup.NotFound* ]]; then echo "$SG_ID already deleted"; break; fi
        if (( SECONDS - t0 >= DOWN_WAIT )); then echo "could not delete $SG_ID after ${DOWN_WAIT}s: $SG_OUT" >&2; DOWN_OK=0; break; fi
        sleep "$DOWN_SLEEP"
      done
    fi
    # Always write the ledger line, once (LEDGERED marks a line from an earlier `down` of this pod).
    if [[ -n "${INSTANCE_ID:-}" && -z "${LEDGERED:-}" ]]; then
      jq -nc --arg slot "${SLOT}" --arg id "$INSTANCE_ID" --arg type "${INSTANCE_TYPE:-?}" --arg region "$AWS_REGION" --arg l "${LAUNCH_TIME:-$END_NOW}" --arg t "$END_TIME" \
        --argjson price "${PRICE_HR:-0}" --argjson disk "${DISK_GB:-100}" --argjson ebs "$EBS_GB_MONTH" --argjson ipv4 "$IPV4_HR" \
        --arg src "AWS Pricing API (aws pricing get-products AmazonEC2 OnDemand Linux Shared); EBS gp3 and IPv4 at list price" '
        def secs(s): (s | sub("\\.[0-9]+"; "") | sub("\\+00:00$"; "Z") | fromdateiso8601);
        ((secs($t) - secs($l)) / 3600) as $h
        | ($h * $price) as $inst
        | (($h * $ipv4) + ($disk * $ebs * $h / 730)) as $other
        | {type: "pod", slot: $slot, instance_id: $id, instance_type: $type, region: $region, launched: $l, terminated: $t,
           hours: ($h * 10000 | round / 10000), usd_per_hr: $price,
           usd_instance: ($inst * 10000 | round / 10000), usd_other_est: ($other * 10000 | round / 10000),
           usd: (($inst + $other) * 10000 | round / 10000), price_source: $src}' >> "$LEDGER"
      save LEDGERED 1
      echo "ledger: $(tail -1 "$LEDGER")"
      echo "running pod total: \$$(ledger_total)"
    fi
    if [[ "$DOWN_OK" == 1 ]]; then rm -f "$STATE"
    else echo "down incomplete; state kept in $STATE. Re-run down for slot '$SLOT' (the ledger line is not written twice)." >&2; exit 1; fi
    ;;
  status)
    echo "# instances, all slots and regions (non-terminated): id type state launched ip slot region"; tagged_instances
    echo "# security groups: id slot region"
    for r in $SCAN_REGIONS; do
      aws ec2 describe-security-groups --region "$r" --filters Name=tag:Project,Values=photonics-bounds --query 'SecurityGroups[].[GroupId,Tags[?Key==`Slot`]|[0].Value]' --output text | sed "s/\tNone$/\tdefault/" | sed "s/\$/\t$r/"
    done
    echo "# key pairs: name slot region"
    for r in $SCAN_REGIONS; do
      aws ec2 describe-key-pairs --region "$r" --filters Name=tag:Project,Values=photonics-bounds --query 'KeyPairs[].[KeyName,Tags[?Key==`Slot`]|[0].Value]' --output text | sed "s/\tNone$/\tdefault/" | sed "s/\$/\t$r/"
    done
    echo "# local state files (this shell's slot: $SLOT)"; ls "$STATE_DIR"/pod.env "$STATE_DIR"/pod-*.env 2>/dev/null || true
    echo "# ledger pod total: \$$(ledger_total) of \$$CAP_USD"
    ;;
  *)
    sed -n '2,15p' "$0"; exit 1 ;;
esac
