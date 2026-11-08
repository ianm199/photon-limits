#!/usr/bin/env bash
# One short-lived GPU pod on Runpod (secure cloud, on-demand) for the photonic-bounds project.
#
#   runpod_pod.sh up [gpu-type-id] [ttl-minutes]   # default "NVIDIA H100 80GB HBM3", 90 min
#   runpod_pod.sh check [gpu] [ttl]                # run `up`'s guards only; launches nothing
#   runpod_pod.sh gpus                             # secure-cloud GPU ids, memory, $/hr, stock
#   runpod_pod.sh status                           # every photonics-bounds pod, balance, local slots
#   runpod_pod.sh ssh [command...]
#   runpod_pod.sh push <files...>                  # to /workspace/in/ on the pod
#   runpod_pod.sh install                          # cuLoRADS and cuHALLaR (archived route, archive/culorads/remote)
#   runpod_pod.sh pull                             # pod runs into runs/
#   runpod_pod.sh down                             # delete the pod, write the ledger line
#
# Same slot, cap and ledger rules as bounds_pod.sh. BOUNDS_POD_SLOT picks the slot; state is
# pod/.secrets/runpod.env (default) or runpod-<slot>.env; the pod is named photonics-bounds-<slot>.
# The API key is read from ~/.config/runpod/api_key on every call and goes to curl through a config
# pipe, never argv. `up` refuses when the ledger total, plus the full TTL cost of every other live
# slot (AWS and Runpod), plus this pod's TTL cost would pass CAP_USD (default 200), or when the
# Runpod balance is below this pod's TTL cost.
# Runpod has no pod lifetime setting. The pod deletes itself at an absolute deadline: a timer started
# by the container's start command calls the GraphQL podTerminate mutation with the pod-scoped RUNPOD_API_KEY
# that Runpod injects. `up` probes that key and deletes the pod itself when the timer is not armed.
# TTL_KEY_MODE=account passes the account key to the pod as TTL_API_KEY instead.
# IMAGE defaults to runpod/base with CUDA 13.2 devel (nvcc, NVRTC, cuBLAS, cuFFT) and sshd.
# pod/watch.sh prints one status line per live run on every pod, every 60 s (`watch.sh --once` for a snapshot).
# DISK_GB defaults to 100. MIN_RAM_GB (default 8) is the least container RAM per GPU a host must offer.
# GPU_COUNT (default 1) GPUs per pod; prices and the cap check scale with it. CUDA_VERSIONS (comma list, off by default; the API accepts 13.0 and below) filters hosts by driver.
# DATA_CENTERS (comma list of Runpod data center ids, off by default) limits where the pod may land.
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(cd "$HERE/.." && pwd)"
STATE_DIR="$HERE/.secrets"
SLOT="${BOUNDS_POD_SLOT:-default}"
[[ "$SLOT" =~ ^[a-z0-9][a-z0-9-]*$ ]] || { echo "BOUNDS_POD_SLOT must match [a-z0-9][a-z0-9-]*: '$SLOT'" >&2; exit 64; }
if [[ "$SLOT" == default ]]; then
  STATE="$STATE_DIR/runpod.env"; KEY="$STATE_DIR/runpod_key"; KNOWN_HOSTS="$STATE_DIR/known_hosts-runpod"
else
  STATE="$STATE_DIR/runpod-$SLOT.env"; KEY="$STATE_DIR/runpod_key-$SLOT"; KNOWN_HOSTS="$STATE_DIR/known_hosts-runpod-$SLOT"
fi
MAX_PODS="${MAX_PODS:-8}"
LEDGER="${LEDGER:-$ROOT/ledger.jsonl}"
RUNS="$ROOT/runs"
NAME_PREFIX="photonics-bounds"
NAME="$NAME_PREFIX-$SLOT"
API_KEY_FILE="${RUNPOD_API_KEY_FILE:-$HOME/.config/runpod/api_key}"
REST="${RUNPOD_REST:-https://rest.runpod.io/v1}"
GRAPHQL="${RUNPOD_GRAPHQL:-https://api.runpod.io/graphql}"
DEFAULT_GPU="NVIDIA H100 80GB HBM3"
IMAGE="${IMAGE:-runpod/base:1.6.0-cuda1320-ubuntu2404}"
DISK_GB="${DISK_GB:-100}"
MIN_RAM_GB="${MIN_RAM_GB:-8}"
GPU_COUNT="${GPU_COUNT:-1}"
CAP_USD="${CAP_USD:-200}"
CUDA_VERSIONS="${CUDA_VERSIONS:-}"
TTL_KEY_MODE="${TTL_KEY_MODE:-pod}"
UP_WAIT="${UP_WAIT:-900}"
# Container disk $/GB-month while running, from the Runpod pricing page; added to the GPU price in the ledger.
DISK_GB_MONTH=0.10

mkdir -p "$STATE_DIR"
[[ -f "$STATE" ]] && source "$STATE"
save() { printf '%s=%q\n' "$1" "$2" >> "$STATE"; }

# Authenticated curl. The key is read per call and handed over as a curl config on a pipe.
curlk() {
  [[ -s "$API_KEY_FILE" ]] || { echo "no Runpod API key at $API_KEY_FILE" >&2; return 2; }
  curl -sS --fail-with-body -K <(printf 'header = "Authorization: Bearer %s"\n' "$(tr -d '\n' < "$API_KEY_FILE")") "$@"
}
rest() { local method="$1" path="$2"; shift 2; curlk -X "$method" "$REST$path" "$@"; }
gql() { local vars="${2:-}"; [[ -n "$vars" ]] || vars='{}'
  curlk -H 'Content-Type: application/json' -d "$(jq -nc --arg q "$1" --argjson v "$vars" '{query:$q,variables:$v}')" "$GRAPHQL" \
          | jq -e 'if .errors then error(.errors|tostring) else . end'; }

need_pod() { [[ -n "${INSTANCE_ID:-}" ]] || { echo "no pod up (run: runpod_pod.sh up)" >&2; exit 1; }; }
SSH_OPTS=(-i "$KEY" -o StrictHostKeyChecking=accept-new -o UserKnownHostsFile="$KNOWN_HOSTS" -o ConnectTimeout=10 -o ServerAliveInterval=30 -p "${SSH_PORT:-22}")
rsh() { ssh "${SSH_OPTS[@]}" "root@${PUBLIC_IP:-}" "$@"; }

ledger_total() { [[ -s "$LEDGER" ]] && jq -s '[.[]|select(.type=="pod")|.usd]|add // 0 | .*10000 | round/10000' "$LEDGER" || echo 0; }

# Pods named photonics-bounds*: id, name, desiredStatus, costPerHr, publicIp, ssh port, gpu id, data center.
runpod_pods() {
  rest GET '/pods?includeMachine=true' | jq -r --arg p "$NAME_PREFIX" '.[] | select(.name|startswith($p))
    | [.id, .name, .desiredStatus, .costPerHr, (.publicIp // "-"), ((.portMappings // {})["22"] // "-"),
       (.machine.gpuTypeId // .gpu.id // "-"), (.machine.dataCenterId // "-")] | @tsv'
}
# Full TTL cost of every other live slot, AWS and Runpod (its elapsed time is not in the ledger until its `down`).
other_slots_committed_usd() {
  local f total=0 v
  for f in "$STATE_DIR"/pod.env "$STATE_DIR"/pod-*.env "$STATE_DIR"/runpod.env "$STATE_DIR"/runpod-*.env; do
    [[ -f "$f" && "$f" != "$STATE" ]] || continue
    v=$( (source "$f"; [[ -n "${INSTANCE_ID:-}" ]] && awk -v t="${TTL_MIN:-0}" -v p="${PRICE_HR:-0}" 'BEGIN{printf "%.4f", t/60*p}') || true)
    [[ -n "$v" ]] && total=$(awk -v a="$total" -v b="$v" 'BEGIN{printf "%.4f", a+b}')
  done
  echo "$total"
}

# Guards shared by `up` and `check`: auth, slot free, pod count, price, cap, balance. Sets PRICE. Creates nothing.
preflight() {
  local TYPE="$1" TTL="$2" ALL LIVE TOTAL OTHERS PROJECTED BAL TTL_COST G STOCK
  ALL=$(runpod_pods) || { echo "Runpod auth or API failure (key at $API_KEY_FILE)" >&2; exit 2; }
  [[ -z "$(awk -v n="$NAME" -F'\t' '$2 == n' <<<"$ALL")" ]] \
    || { echo "slot '$SLOT' already has a pod:" >&2; awk -v n="$NAME" -F'\t' '$2 == n' <<<"$ALL" >&2; exit 1; }
  LIVE=$(grep -c . <<<"$ALL" || true)
  if [[ "$LIVE" -ge "$MAX_PODS" ]]; then echo "refusing: $LIVE live pods already (max $MAX_PODS):" >&2; echo "$ALL" >&2; exit 4; fi
  G=$(gql 'query($id:String){ gpuTypes(input:{id:$id}) { id securePrice lowestPrice(input:{gpuCount:1,secureCloud:true}) { stockStatus } } }' \
        "$(jq -nc --arg id "$TYPE" '{id:$id}')") || { echo "GPU price query failed" >&2; exit 2; }
  PRICE=$(jq -r '.data.gpuTypes[0].securePrice // empty' <<<"$G")
  [[ -n "$PRICE" ]] && PRICE=$(awk -v p="$PRICE" -v n="$GPU_COUNT" 'BEGIN{print p * n}')
  STOCK=$(jq -r '.data.gpuTypes[0].lowestPrice.stockStatus // "none"' <<<"$G")
  [[ -n "$PRICE" ]] || { echo "refusing: '$TYPE' has no secure-cloud on-demand price (see: runpod_pod.sh gpus)" >&2; exit 1; }
  BAL=$(gql 'query { myself { clientBalance } }' | jq -r '.data.myself.clientBalance')
  TOTAL=$(ledger_total); OTHERS=$(other_slots_committed_usd)
  TTL_COST=$(awk -v ttl="$TTL" -v p="$PRICE" 'BEGIN{printf "%.2f", ttl/60*p}')
  PROJECTED=$(awk -v t="$TOTAL" -v o="$OTHERS" -v c="$TTL_COST" 'BEGIN{printf "%.2f", t + o + c}')
  echo "slot $SLOT; $TYPE \$$PRICE/hr (stock $STOCK); balance \$$BAL; ledger \$$TOTAL; other live slots \$$OTHERS; worst case after this pod \$$PROJECTED of \$$CAP_USD"
  if awk -v x="$PROJECTED" -v c="$CAP_USD" 'BEGIN{exit !(x > c)}'; then
    echo "refusing: ledger \$$TOTAL + other live slots \$$OTHERS + $TTL min x \$$PRICE/hr = \$$PROJECTED exceeds cap \$$CAP_USD" >&2; exit 3
  fi
  if awk -v b="$BAL" -v c="$TTL_COST" 'BEGIN{exit !(b < c)}'; then
    echo "refusing: Runpod balance \$$BAL is below this pod's TTL cost \$$TTL_COST ($TTL min x \$$PRICE/hr); add credit" >&2; exit 5
  fi
}

# Container start command: write the timer, start it detached, then hand over to the image's own /start.sh (sshd).
# The timer sleeps to the absolute TTL_DEADLINE_EPOCH, so a container restart cannot extend the lifetime.
# The pod-scoped key Runpod injects is refused by the REST API (403) and accepted by GraphQL for its own pod,
# so the timer terminates the pod with the GraphQL podTerminate mutation.
read -r -d '' START_CMD <<'EOF' || true
cat > /usr/local/bin/bounds-ttl <<"EOS"
#!/bin/bash
K="${TTL_API_KEY:-$RUNPOD_API_KEY}"
G="${RUNPOD_GRAPHQL:-https://api.runpod.io/graphql}"
while [ "$(date +%s)" -lt "$TTL_DEADLINE_EPOCH" ]; do sleep 5; done
body="{\"query\":\"mutation{podTerminate(input:{podId:\\\"$RUNPOD_POD_ID\\\"})}\"}"
for i in $(seq 240); do
  code=$(curl -s -o /tmp/bounds-ttl.out -w "%{http_code}" -H "Authorization: Bearer $K" -H "Content-Type: application/json" -d "$body" "$G")
  echo "$(date -u +%FT%TZ) podTerminate -> $code $(head -c 200 /tmp/bounds-ttl.out)" >> /var/log/bounds-ttl.log
  if [ "$code" = 200 ] && { ! grep -q '"errors"' /tmp/bounds-ttl.out || grep -q POD_NOT_FOUND /tmp/bounds-ttl.out; }; then exit 0; fi
  sleep 15
done
EOS
chmod +x /usr/local/bin/bounds-ttl
setsid nohup /usr/local/bin/bounds-ttl > /dev/null 2>&1 < /dev/null &
exec /start.sh
EOF

create_payload() {
  local ttl_key=null cuda='[]'
  [[ "$TTL_KEY_MODE" == account ]] && ttl_key=$(jq -Rn --rawfile k "$API_KEY_FILE" '$k|rtrimstr("\n")')
  [[ -n "$CUDA_VERSIONS" ]] && cuda=$(jq -Rc 'split(",")' <<<"$CUDA_VERSIONS")
  local dcs='[]'
  [[ -n "${DATA_CENTERS:-}" ]] && dcs=$(jq -Rc 'split(",")' <<<"$DATA_CENTERS")
  jq -nc --arg name "$NAME" --arg image "$IMAGE" --arg gpu "$1" --argjson disk "$DISK_GB" --argjson ram "$MIN_RAM_GB" --argjson ngpu "$GPU_COUNT" --arg pub "$(cat "$KEY.pub")" \
    --arg deadline "$2" --arg cmd "$START_CMD" --argjson ttlkey "$ttl_key" --argjson cuda "$cuda" --argjson dcs "$dcs" '
    {name: $name, imageName: $image, computeType: "GPU", gpuTypeIds: [$gpu], gpuCount: $ngpu,
     cloudType: "SECURE", interruptible: false, supportPublicIp: true, ports: ["22/tcp"],
     containerDiskInGb: $disk, volumeInGb: 0, minRAMPerGPU: $ram, minVCPUPerGPU: 2,
     env: ({PUBLIC_KEY: $pub, TTL_DEADLINE_EPOCH: $deadline} + (if $ttlkey then {TTL_API_KEY: $ttlkey} else {} end)),
     dockerStartCmd: ["bash", "-c", $cmd]}
    + (if ($cuda|length) > 0 then {allowedCudaVersions: $cuda} else {} end)
    + (if ($dcs|length) > 0 then {dataCenterIds: $dcs} else {} end)'
}

# Runs on the pod over ssh: the timer process exists, the key it will use can read this pod, and a terminate of a
# nonexistent pod is answered POD_NOT_FOUND (an unauthorized key gets no such answer).
read -r -d '' ARM_CHECK <<'EOF' || true
set -a; . /etc/rp_environment 2>/dev/null; set +a
G="${RUNPOD_GRAPHQL:-https://api.runpod.io/graphql}"; K="${TTL_API_KEY:-$RUNPOD_API_KEY}"
gq() { curl -s -H "Authorization: Bearer $K" -H "Content-Type: application/json" -d "$1" "$G"; }
[ -n "$K" ] || { echo "ARM FAIL: no API key in the pod environment"; exit 1; }
pgrep -f "[b]ounds-ttl" > /dev/null || { echo "ARM FAIL: timer process is not running"; exit 1; }
own=$(gq "{\"query\":\"query{pod(input:{podId:\\\"$RUNPOD_POD_ID\\\"}){id}}\"}" | grep -c "\"id\":\"$RUNPOD_POD_ID\"")
del=$(gq '{"query":"mutation{podTerminate(input:{podId:\"arm-probe-nonexistent\"})}"}' | grep -c POD_NOT_FOUND)
[ "$own" = 1 ] && [ "$del" = 1 ] || { echo "ARM FAIL: key cannot read own pod ($own) or terminate pods (probe $del)"; exit 1; }
echo "armed: timer running; deadline $(date -u -d @"$TTL_DEADLINE_EPOCH" +%FT%TZ); key reads own pod and may terminate pods"
echo "dc=$RUNPOD_DC_ID"
EOF

case "${1:-}" in
  check)
    TYPE="${2:-$DEFAULT_GPU}"; TTL="${3:-90}"
    [[ -n "${INSTANCE_ID:-}" ]] && echo "slot $SLOT has a pod in its state file: $INSTANCE_ID"
    preflight "$TYPE" "$TTL" && echo "check ok: slot $SLOT could launch $TYPE for $TTL min"
    ;;
  gpus)
    gql 'query { gpuTypes { id memoryInGb securePrice lowestPrice(input:{gpuCount:1,secureCloud:true}) { stockStatus } } }' \
      | jq -r '.data.gpuTypes[] | select(.securePrice > 0) | [.id, .memoryInGb, .securePrice, (.lowestPrice.stockStatus // "none")] | @tsv' | sort -t$'\t' -k3 -n \
      | awk -F'\t' 'BEGIN{print "# secure cloud on-demand: id, GB, $/hr, stock"} {print}'
    ;;
  payload)
    [[ -f "$KEY.pub" ]] || ssh-keygen -q -t ed25519 -N "" -f "$KEY" -C "$NAME"
    create_payload "${2:-$DEFAULT_GPU}" "$(date -d "+${3:-90} min" +%s)" | jq 'if .env.TTL_API_KEY then .env.TTL_API_KEY = "<redacted>" else . end'
    ;;
  up)
    TYPE="${2:-$DEFAULT_GPU}"; TTL="${3:-90}"
    [[ -n "${INSTANCE_ID:-}" ]] && { echo "already up: $INSTANCE_ID (run down first)" >&2; exit 1; }
    preflight "$TYPE" "$TTL"
    : > "$STATE"
    save SLOT "$SLOT"
    [[ -f "$KEY" ]] || ssh-keygen -q -t ed25519 -N "" -f "$KEY" -C "$NAME"
    : > "$KNOWN_HOSTS"
    DEADLINE=$(date -d "+$TTL min" +%s)
    LAUNCH_TIME=$(date -u +%FT%TZ)
    if ! POD_JSON=$(create_payload "$TYPE" "$DEADLINE" | rest POST /pods -H 'Content-Type: application/json' -d @-); then
      echo "pod create failed: $POD_JSON" >&2; rm -f "$STATE" "$KNOWN_HOSTS"; exit 1
    fi
    INSTANCE_ID=$(jq -r '.id' <<<"$POD_JSON")
    save INSTANCE_ID "$INSTANCE_ID"; save INSTANCE_TYPE "$TYPE"; save TTL_MIN "$TTL"; save LAUNCH_TIME "$LAUNCH_TIME"
    save TTL_UNTIL "$(date -u -d "@$DEADLINE" +%FT%TZ)"; save DISK_GB "$DISK_GB"; save IMAGE "$IMAGE"; save TTL_KEY_MODE "$TTL_KEY_MODE"
    COST=$(jq -r '.costPerHr // empty' <<<"$POD_JSON")
    save PRICE_HR "${COST:-$PRICE}"; save LIST_PRICE_HR "$PRICE"
    awk -v a="${COST:-$PRICE}" -v l="$PRICE" 'BEGIN{exit !(a > l*1.05)}' && echo "warning: pod costPerHr \$${COST} is above the list price \$$PRICE" >&2
    echo "created $INSTANCE_ID ($TYPE, \$${COST:-$PRICE}/hr); deletes itself by $(date -u -d "@$DEADLINE" +%FT%TZ)"
    t0=$SECONDS; PORT=; IPADDR=
    while (( SECONDS - t0 < UP_WAIT )); do
      P=$(rest GET "/pods/$INSTANCE_ID?includeMachine=true" 2>/dev/null || true)
      IPADDR=$(jq -r '.publicIp // empty' <<<"${P:-null}" 2>/dev/null || true); PORT=$(jq -r '(.portMappings // {})["22"] // empty' <<<"${P:-null}" 2>/dev/null || true)
      [[ -n "$IPADDR" && -n "$PORT" ]] && break
      sleep 5
    done
    if [[ -z "$IPADDR" || -z "$PORT" ]]; then
      echo "pod $INSTANCE_ID had no public ssh port after ${UP_WAIT}s; deleting it" >&2; "$0" down || true; exit 1
    fi
    save PUBLIC_IP "$IPADDR"; save SSH_PORT "$PORT"
    save REGION "$(jq -r '.machine.dataCenterId // "unknown"' <<<"$P")"
    PUBLIC_IP="$IPADDR"; SSH_PORT="$PORT"; SSH_OPTS=(-i "$KEY" -o StrictHostKeyChecking=accept-new -o UserKnownHostsFile="$KNOWN_HOSTS" -o ConnectTimeout=10 -o ServerAliveInterval=30 -p "$PORT")
    echo "up: $INSTANCE_ID at $IPADDR:$PORT"
    for _ in $(seq 60); do rsh true 2>/dev/null && break; sleep 5; done
    if ! ARM_OUT=$(rsh "$ARM_CHECK"); then
      echo "$ARM_OUT" >&2; echo "self-termination is not armed on $INSTANCE_ID; deleting the pod" >&2; "$0" down || true; exit 1
    fi
    grep -v "^dc=" <<<"$ARM_OUT"
    DC=$(sed -n "s/^dc=//p" <<<"$ARM_OUT"); [[ -n "$DC" ]] && save REGION "$DC"
    rsh "nvidia-smi --query-gpu=name,driver_version,memory.total --format=csv,noheader; nvidia-smi | grep -o 'CUDA Version: [0-9.]*'; /usr/local/cuda/bin/nvcc --version | tail -1; df -h / | tail -1"
    ;;
  ssh)
    need_pod; shift; rsh "$@" ;;
  push)
    need_pod; shift
    rsh "mkdir -p /workspace/in"
    rsync -az -e "ssh ${SSH_OPTS[*]}" "$@" "root@$PUBLIC_IP:/workspace/in/"
    ;;
  install)
    need_pod
    rsh "mkdir -p /workspace/in /workspace/runs /workspace/logs"
    rsync -az -e "ssh ${SSH_OPTS[*]}" "$ROOT/archive/culorads/remote/" "root@$PUBLIC_IP:/workspace/bin/"
    rsh "SOLVERS=${SOLVERS:-both} bash /workspace/bin/install.sh" 2>&1 | tee "$STATE_DIR/install.$(date -u +%Y%m%dT%H%M%SZ).log"
    ;;
  pull)
    need_pod
    mkdir -p "$RUNS"
    rsync -az -e "ssh ${SSH_OPTS[*]}" "root@$PUBLIC_IP:/workspace/runs/" "$RUNS/"
    ls -1 "$RUNS"
    ;;
  down)
    END_NOW=$(date -u +%FT%TZ)
    DOWN_WAIT="${DOWN_WAIT:-300}"; DOWN_SLEEP="${DOWN_SLEEP:-3}"
    DOWN_OK=1; NOTE=; END_TIME=
    # GET /pods/<id>: 404 means gone. Anything else that is not a 200 leaves the state unknown.
    pod_state() {
      local out code
      out=$(curlk -o /dev/null -w '%{http_code}' "$REST/pods/$INSTANCE_ID" 2>/dev/null) && code=$out || code=${out:-000}
      case "$code" in 200) echo alive ;; 404) echo gone ;; *) echo "unknown:$code" ;; esac
    }
    if [[ -n "${INSTANCE_ID:-}" ]]; then
      S=$(pod_state)
      case "$S" in
        gone)
          if [[ -n "${TERMINATE_TIME:-}" ]]; then
            END_TIME="$TERMINATE_TIME"; NOTE="pod already gone; billed to the terminate time recorded by an earlier down"
          else
            END_TIME="$END_NOW"
            [[ -n "${TTL_UNTIL:-}" && "$TTL_UNTIL" < "$END_NOW" ]] && END_TIME="$TTL_UNTIL"
            NOTE="pod already gone when down ran (self-deleted at the TTL or removed elsewhere); no terminate time recorded, billed to $END_TIME as an upper bound"
          fi ;;
        alive)
          if rest DELETE "/pods/$INSTANCE_ID" > /dev/null; then
            TERMINATE_TIME=$(date -u +%FT%TZ); save TERMINATE_TIME "$TERMINATE_TIME"; END_TIME="$TERMINATE_TIME"
            echo "delete issued for $INSTANCE_ID at $TERMINATE_TIME"
            [[ -n "${TTL_UNTIL:-}" && "$TTL_UNTIL" < "$TERMINATE_TIME" ]] && NOTE="pod outlived its TTL deadline $TTL_UNTIL; the self-delete timer did not fire"
          else
            echo "DELETE failed for $INSTANCE_ID; it may still be running and billing" >&2; DOWN_OK=0
          fi ;;
        *) echo "cannot tell whether $INSTANCE_ID exists ($S); not touching the ledger" >&2; DOWN_OK=0 ;;
      esac
      if [[ "$DOWN_OK" == 1 && "$S" == alive ]]; then
        t0=$SECONDS
        while [[ "$(pod_state)" != gone ]]; do
          if (( SECONDS - t0 >= DOWN_WAIT )); then echo "pod $INSTANCE_ID still listed after ${DOWN_WAIT}s" >&2; DOWN_OK=0; break; fi
          sleep "$DOWN_SLEEP"
        done
        [[ "$DOWN_OK" == 1 ]] && echo "pod $INSTANCE_ID is gone (billing ended at $END_TIME)"
      fi
      [[ -n "${END_TIME_OVERRIDE:-}" ]] && END_TIME="$END_TIME_OVERRIDE"
    fi
    # Always write the ledger line, once, when the pod is confirmed gone (LEDGERED marks a line from an earlier `down`).
    if [[ "$DOWN_OK" == 1 && -n "${INSTANCE_ID:-}" && -z "${LEDGERED:-}" ]]; then
      jq -nc --arg slot "$SLOT" --arg id "$INSTANCE_ID" --arg type "${INSTANCE_TYPE:-?}" --arg region "${REGION:-unknown}" \
        --arg l "${LAUNCH_TIME:-$END_NOW}" --arg t "$END_TIME" --arg note "$NOTE" \
        --argjson price "${PRICE_HR:-0}" --argjson disk "${DISK_GB:-100}" --argjson dgm "$DISK_GB_MONTH" \
        --arg src "Runpod secure cloud on-demand costPerHr from the pod at launch; container disk at list price" '
        def secs(s): (s | sub("\\.[0-9]+"; "") | sub("\\+00:00$"; "Z") | fromdateiso8601);
        ((secs($t) - secs($l)) / 3600) as $h
        | ($h * $price) as $inst
        | ($disk * $dgm * $h / 730) as $other
        | {type: "pod", provider: "runpod", slot: $slot, instance_id: $id, instance_type: $type, region: $region, launched: $l, terminated: $t,
           hours: ($h * 10000 | round / 10000), usd_per_hr: $price,
           usd_instance: ($inst * 10000 | round / 10000), usd_other_est: ($other * 10000 | round / 10000),
           usd: (($inst + $other) * 10000 | round / 10000), price_source: $src}
          + (if $note != "" then {note: $note} else {} end)' >> "$LEDGER"
      save LEDGERED 1
      echo "ledger: $(tail -1 "$LEDGER")"
      echo "running pod total: \$$(ledger_total)"
    fi
    if [[ "$DOWN_OK" == 1 ]]; then rm -f "$STATE" "$KNOWN_HOSTS"
    else echo "down incomplete; state kept in $STATE. Re-run down for slot '$SLOT' (the ledger line is not written twice)." >&2; exit 1; fi
    ;;
  status)
    echo "# pods named $NAME_PREFIX*: id name state \$/hr ip ssh-port gpu data-center"; runpod_pods
    echo "# balance and spend"; gql 'query { myself { clientBalance currentSpendPerHr spendLimit } }' | jq -c '.data.myself'
    echo "# local state files (this shell's slot: $SLOT)"; ls "$STATE_DIR"/runpod.env "$STATE_DIR"/runpod-*.env 2>/dev/null || true
    echo "# ledger pod total: \$$(ledger_total) of \$$CAP_USD"
    ;;
  *)
    sed -n '2,12p' "$0"; exit 1 ;;
esac
