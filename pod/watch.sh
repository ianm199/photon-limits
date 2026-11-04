#!/usr/bin/env bash
# Live feedback for cloud runs: one status line per active run, every 60 s, for every live pod.
#
#   watch.sh [--once] [--max-minutes N] [--ticks N] [slot...]
#
# Slots come from the local state files of bounds_pod.sh (AWS) and runpod_pod.sh (Runpod); name slots to
# watch only those. Each tick costs one ssh per slot (the remote side lists active runs and returns the
# trace bytes appended since the last tick) plus one rsync when a run directory is new or its file list
# changed (at most every 5 min per run; files over 20 MB are skipped, use `pull` for those). Trace bytes
# append to runs/<run>/trace.jsonl. The Runpod API key is never read here.
#
# A run is active while a process on the pod mentions its directory name, or while its trace grew in the
# last 10 minutes and the directory has no meta.json, cert.json or DONE. Per run it prints
#   slot  provider  run  it N  elapsed/predicted_s  eta  s/it  metric+trend  idle
# metric: the first of gap, pinf, rel_gap, delta in the last record; arrow compares it to 5 records back.
# elapsed: last `wall` plus the trace's idle time, or the time since the directory's timestamp.
# config.json keys (all optional): predicted_s; max_iter (eta = iterations left x recent s/it); target
# (eta = time for the metric to reach target, extrapolated from its log-slope). Without them eta is "?".
# STALLED: trace idle for 3 min. OVER: elapsed past 2x predicted_s.
# Exits when no slot is live, after --once, after --ticks N, after --max-minutes (default 240), or when a
# slot fails 3 ticks in a row. --once exits 1 if any slot could not be reached.
set -uo pipefail
export LC_ALL=C

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(cd "$HERE/.." && pwd)"
STATE_DIR="$HERE/.secrets"
RUNS="$ROOT/runs"
INTERVAL=60        # seconds between ticks; never lower
STALL_S=180
RECENT_S=600
WINDOW=6           # trace records used for the rate and the trend
ONCE=0; MAX_MIN=240; TICKS=0; WANT=()

usage() { sed -n '2,4p' "$0"; exit 64; }
while (( $# )); do
  case "$1" in
    --once) ONCE=1 ;;
    --max-minutes) shift; MAX_MIN="${1:-}"; [[ "$MAX_MIN" =~ ^[0-9]+$ ]] || usage ;;
    --ticks) shift; TICKS="${1:-}"; [[ "$TICKS" =~ ^[0-9]+$ ]] || usage ;;
    -h|--help) usage ;;
    -*) usage ;;
    *) [[ "$1" =~ ^[a-z0-9][a-z0-9-]*$ ]] || usage; WANT+=("$1") ;;
  esac
  shift
done
command -v jq > /dev/null || { echo "watch.sh needs jq" >&2; exit 69; }

TMP="$(mktemp -d)"
trap 'kill $(jobs -p) 2>/dev/null; rm -rf "$TMP"' EXIT
trap 'exit 130' INT TERM

# Live slots from the local state files: "provider<TAB>slot".
live_slots() {
  local f b prov slot
  for f in "$STATE_DIR"/pod.env "$STATE_DIR"/pod-*.env "$STATE_DIR"/runpod.env "$STATE_DIR"/runpod-*.env; do
    [[ -f "$f" ]] || continue
    b="$(basename "$f" .env)"
    case "$b" in
      runpod) prov=rp; slot=default ;;
      runpod-*) prov=rp; slot="${b#runpod-}" ;;
      pod) prov=aws; slot=default ;;
      *) prov=aws; slot="${b#pod-}" ;;
    esac
    ( set +u; source "$f"
      [[ -n "${INSTANCE_ID:-}" && -z "${TERMINATE_TIME:-}" && -z "${LEDGERED:-}" ]] || exit 1
      if [[ -n "${TTL_UNTIL:-}" ]]; then
        u="$(date -u -d "$TTL_UNTIL" +%s 2>/dev/null)" && (( $(date +%s) < u + 300 )) || exit 1
      fi ) || continue
    [[ -f "$TMP/dead.$prov.$slot" ]] && continue
    if (( ${#WANT[@]} )); then
      local w ok=0; for w in "${WANT[@]}"; do [[ "$w" == "$slot" ]] && ok=1; done
      (( ok )) || continue
    fi
    printf '%s\t%s\n' "$prov" "$slot"
  done
}

# Runs on the pod. Reads OFF (assoc of run name -> bytes already held locally) from the lines before it.
read -r -d '' REMOTE_BODY <<'REMOTE' || true
export LC_ALL=C
R=/workspace/runs
[ -d "$R" ] || exit 0
now=$(date +%s)
pa=$(ps -eo args= 2>/dev/null)
for d in "$R"/*/; do
  d=${d%/}; n=${d##*/}
  tr=$d/trace.jsonl
  proc=0; case "$pa" in *"$n"*) proc=1 ;; esac
  tm=0; sz=0
  if [ -f "$tr" ]; then tm=$(stat -c %Y "$tr"); sz=$(stat -c %s "$tr"); fi
  dm=$(stat -c %Y "$d")
  if [ "$proc" = 0 ]; then
    [ -e "$d/meta.json" ] || [ -e "$d/cert.json" ] || [ -e "$d/DONE" ] && continue
    [ "$tm" -gt 0 ] && [ $((now - tm)) -lt 600 ] || continue
  fi
  off=${OFF[$n]:-0}
  [ "$off" -le "$sz" ] || off=0
  chunk=
  if [ "$sz" -gt "$off" ]; then
    chunk=$(tail -c +$((off + 1)) "$tr" | head -c $((sz - off)) | head -c 8388608; echo x)
    chunk=${chunk%x}
    chunk=${chunk%"${chunk##*$'\n'}"}
  fi
  echo "@@RUN $n $proc $now $tm $dm $sz $off ${#chunk}"
  printf %s "$chunk"
done
REMOTE

fmt_s() {
  local s="${1%.*}"
  [[ "$s" =~ ^-?[0-9]+$ ]] || { echo "$1"; return; }
  if (( s < 120 )); then echo "${s}s"
  elif (( s < 7200 )); then printf '%dm%02ds' $((s / 60)) $((s % 60))
  else printf '%dh%02dm' $((s / 3600)) $(((s % 3600) / 60)); fi
}

# watch_slot <idx> <provider> <slot>: prints this slot's lines, returns 1 when it could not be reached.
watch_slot() {
  local idx="$1" prov="$2" slot="$3" label="$3($2)"
  local suffix="" ssh_opts dest ip port key kh rsh err raw cdir
  [[ "$slot" == default ]] || suffix="-$slot"
  if [[ "$prov" == rp ]]; then
    ( set +u; source "$STATE_DIR/runpod${suffix}.env"; echo "${PUBLIC_IP:-}|${SSH_PORT:-22}" ) > "$TMP/addr.$idx"
    IFS='|' read -r ip port < "$TMP/addr.$idx"
    key="$STATE_DIR/runpod_key$suffix"; kh="$STATE_DIR/known_hosts-runpod$suffix"; dest="root@$ip"
    [[ -n "$ip" ]] || { echo "$label  no public IP in the state file"; return 1; }
  else
    port=22; key="$STATE_DIR/pod_key$suffix"; kh="$STATE_DIR/known_hosts$suffix"
    ip="$(cat "$TMP/ip.$prov.$slot" 2>/dev/null || true)"
    if [[ -z "$ip" ]]; then
      ip="$( ( set +u; unset AWS_PROFILE; source "$STATE_DIR/pod${suffix}.env"
               AWS_PROFILE="${AWS_PROFILE:-${BOUNDS_AWS_PROFILE:-sandbox}}" AWS_REGION="${AWS_REGION:-us-east-1}" \
               aws ec2 describe-instances --instance-ids "$INSTANCE_ID" \
                 --query 'Reservations[0].Instances[0].PublicIpAddress' --output text 2>/dev/null ) )"
      [[ -n "$ip" && "$ip" != None ]] || { echo "$label  no public IP (aws lookup failed or instance stopped)"; return 1; }
      echo "$ip" > "$TMP/ip.$prov.$slot"
    fi
    dest="ubuntu@$ip"
  fi
  ssh_opts=(-i "$key" -p "$port" -o BatchMode=yes -o StrictHostKeyChecking=accept-new -o UserKnownHostsFile="$kh"
            -o ConnectTimeout=10 -o ServerAliveInterval=10 -o ServerAliveCountMax=2 -o LogLevel=ERROR)
  rsh="ssh ${ssh_opts[*]}"

  # Bytes already held locally, per run.
  local offs="declare -A OFF=("
  local f
  for f in "$RUNS"/*/trace.jsonl; do
    [[ -f "$f" ]] || continue
    offs+="[$(basename "$(dirname "$f")")]=$(stat -c %s "$f") "
  done
  offs+=")"

  raw="$TMP/raw.$idx"; err="$TMP/err.$idx"; cdir="$TMP/chunks.$idx"
  mkdir -p "$cdir"
  if ! { printf '%s\n' "$offs"; printf '%s\n' "$REMOTE_BODY"; } | timeout 45 ssh "${ssh_opts[@]}" "$dest" 'bash -s' > "$raw" 2> "$err"; then
    rm -f "$TMP/ip.$prov.$slot"
    echo "$label  ssh failed: $(head -c 160 "$err" | head -n 1)"
    return 1
  fi
  awk -v dir="$cdir" '/^@@RUN /{ if (f != "") close(f); f = dir "/c." $2; printf "" > f; print > (dir "/meta"); next }
                      /^@@/ { next } { if (f != "") print > f }' "$raw"
  if [[ ! -s "$cdir/meta" ]]; then echo "$label  no active runs"; return 0; fi

  local seen="$STATE_DIR/watch-$prov-$slot.seen"
  touch "$seen"
  local _ name proc now tm dm sz off len
  while read -r _ name proc now tm dm sz off len; do
    local rd="$RUNS/$name" tr="$RUNS/$name/trace.jsonl" have=0
    [[ -d "$rd" ]] || mkdir -p "$rd"
    [[ -f "$tr" ]] && have="$(stat -c %s "$tr")"
    (( off < have )) && : > "$tr"
    [[ -s "$cdir/c.$name" ]] && cat "$cdir/c.$name" >> "$tr"

    # New directory or changed file list: pull the small files (config.json and the rest) once in a while.
    local prev_dm="" prev_t=0
    read -r _ prev_dm prev_t < <(grep -m1 "^$name " "$seen" || true) || true
    if [[ "$prev_dm" != "$dm" ]] && (( now - ${prev_t:-0} >= 300 )); then
      if rsync -az --max-size=20M --exclude=trace.jsonl -e "$rsh" "$dest:/workspace/runs/$name/" "$rd/" > /dev/null 2>&1; then
        { grep -v "^$name " "$seen" || true; echo "$name $dm $now"; } > "$seen.new" && mv "$seen.new" "$seen"
      fi
    fi
    render_run "$label" "$name" "$proc" "$now" "$tm" "$dm"
  done < "$cdir/meta"
  return 0
}

render_run() {
  local label="$1" name="$2" proc="$3" now="$4" tm="$5" dm="$6"
  local tr="$RUNS/$name/trace.jsonl" cfg="$RUNS/$name/config.json"
  local pred="-" maxit="-" tgt="-" idle elapsed flags="" eta="?" spi="-" metric="-" arrow="" last_it="-" wall="-" slope="-" val="-"
  if [[ -s "$cfg" ]]; then
    IFS='|' read -r pred maxit tgt < <(jq -r '[.predicted_s, .max_iter, .target] | map(if . == null then "-" else tostring end) | join("|")' "$cfg" 2>/dev/null || echo '-|-|-') || true
  fi
  if (( tm > 0 )); then idle=$((now - tm)); else idle=$((now - dm)); fi
  local parsed=""
  if [[ -s "$tr" ]]; then
    parsed="$(tail -n "$WINDOW" "$tr" | jq -cR 'fromjson? | select(type == "object")' 2>/dev/null | jq -sr '
      def itn: (.it // .iter // .outer);
      def wl: (.wall // .wall_s);
      if length == 0 then empty else
        .[-1] as $l | .[0] as $f
        | (["gap", "pinf", "rel_gap", "delta"] | map(select($l[.] | type == "number")) | .[0]) as $k
        | ($l | itn) as $it | ($f | itn) as $it0
        | (if ($l | wl | type) == "number" and ($f | wl | type) == "number" and ($it | type) == "number" and ($it0 | type) == "number" and $it > $it0
             then (($l | wl) - ($f | wl)) / ($it - $it0) else null end) as $spi
        | (if $k != null then {v: $l[$k], v0: $f[$k]} else null end) as $m
        | (if $m == null or ($m.v0 | type) != "number" then null
           elif ($m.v0 | fabs) == 0 then "→"
           elif ($m.v / $m.v0 | fabs) < 0.98 then "↓" elif ($m.v / $m.v0 | fabs) > 1.02 then "↑" else "→" end) as $arrow
        | (if $m != null and ($m.v | fabs) > 0 and ($m.v0 | type) == "number" and ($m.v0 | fabs) > 0
              and ($it | type) == "number" and ($it0 | type) == "number" and $it > $it0
             then ((($m.v | fabs) / ($m.v0 | fabs)) | log) / ($it - $it0) else null end) as $slope
        | [$it, ($l | wl), $k, ($m.v // null), $arrow, $spi, $slope]
        | map(if . == null then "-" else tostring end) | join("|")
      end' 2>/dev/null)"
  fi
  if [[ -n "$parsed" ]]; then
    IFS='|' read -r last_it wall metric val arrow spi slope <<<"$parsed"
  fi

  if [[ "$wall" != "-" ]]; then elapsed="$(awk -v w="$wall" -v i="$idle" 'BEGIN{printf "%d", w + i}')"
  else
    local s="${name:0:16}" e=""
    if [[ "$s" =~ ^[0-9]{8}T[0-9]{6}Z$ ]]; then
      e="$(date -u -d "${s:0:4}-${s:4:2}-${s:6:2} ${s:9:2}:${s:11:2}:${s:13:2}" +%s 2>/dev/null)" || e=""
    fi
    if [[ -n "$e" ]]; then elapsed=$((now - e)); else elapsed="-"; fi
  fi

  if [[ "$spi" != "-" ]]; then
    eta="$(awk -v maxit="$maxit" -v it="$last_it" -v spi="$spi" -v tgt="$tgt" -v v="$val" -v slope="$slope" 'BEGIN{
      if (maxit != "-" && it != "-") { r = maxit - it; printf "%d", (r > 0 ? r * spi : 0); exit }
      if (tgt != "-" && slope != "-" && v != "-") {
        if (v + 0 <= tgt + 0) { print 0; exit }
        if (slope + 0 >= 0) { print "stuck"; exit }
        printf "%d", log(tgt / (v < 0 ? -v : v)) / slope * spi; exit }
      print "?" }')"
  fi

  local el_txt pred_txt eta_txt spi_txt met_txt
  if [[ "$elapsed" == "-" ]]; then el_txt="-"; else el_txt="$(fmt_s "$elapsed")"; fi
  if [[ "$pred" == "-" ]]; then pred_txt="?"; else pred_txt="$(fmt_s "$pred")"; fi
  case "$eta" in '?'|stuck) eta_txt="$eta" ;; *) eta_txt="$(fmt_s "$eta")" ;; esac
  if [[ "$spi" == "-" ]]; then spi_txt="-"; else spi_txt="$(awk -v s="$spi" 'BEGIN{printf "%.3gs/it", s}')"; fi
  if [[ "$metric" == "-" ]]; then met_txt="-"; else met_txt="$metric $(awk -v v="$val" 'BEGIN{printf "%.2e", v}')$arrow"; fi
  if (( tm == 0 )); then last_it="no-trace"; fi

  if (( idle >= STALL_S )); then
    flags+="  STALLED"; (( proc == 0 )) && flags+=" (no process)"
  fi
  if [[ "$pred" != "-" && "$elapsed" != "-" ]] && awk -v e="$elapsed" -v p="$pred" 'BEGIN{exit !(e > 2 * p)}'; then
    flags+="  OVER"
  fi
  printf '%s  %s  it %s  %s/%s  eta %s  %s  %s  idle %s%s\n' \
    "$label" "$name" "$last_it" "$el_txt" "$pred_txt" "$eta_txt" "$spi_txt" "$met_txt" "$(fmt_s "$idle")" "$flags"
}

START=$SECONDS
tick=0
rc=0
mkdir -p "$RUNS"
while :; do
  tick_start=$SECONDS
  tick=$((tick + 1))
  mapfile -t slots < <(live_slots)
  if (( ${#slots[@]} == 0 )); then
    if (( ${#WANT[@]} )); then echo "no live slot named: ${WANT[*]}"; else echo "no live slots; exiting"; fi
    exit $rc
  fi
  echo "== $(date -u +%FT%TZ) tick $tick, ${#slots[@]} slot(s)"
  pids=(); i=0
  for row in "${slots[@]}"; do
    IFS=$'\t' read -r prov slot <<<"$row"
    ( watch_slot "$i" "$prov" "$slot" > "$TMP/out.$i" 2>&1; r=$?
      if (( r )); then n=$(( $(cat "$TMP/fail.$prov.$slot" 2>/dev/null || echo 0) + 1 )); echo "$n" > "$TMP/fail.$prov.$slot"
        (( n >= 3 && ! ONCE )) && { touch "$TMP/dead.$prov.$slot"; echo "$slot($prov)  unreachable for 3 ticks; no longer watching" >> "$TMP/out.$i"; }
      else rm -f "$TMP/fail.$prov.$slot"; fi
      exit "$r" ) &
    pids+=("$!"); i=$((i + 1))
  done
  for p in "${pids[@]}"; do wait "$p" || rc=1; done
  for ((j = 0; j < i; j++)); do cat "$TMP/out.$j"; done

  (( ONCE )) && exit $rc
  (( TICKS > 0 && tick >= TICKS )) && exit $rc
  if (( SECONDS - START + INTERVAL >= MAX_MIN * 60 )); then echo "max-minutes ($MAX_MIN) reached; exiting"; exit $rc; fi
  rc=0
  wait_s=$((INTERVAL - (SECONDS - tick_start)))
  (( wait_s > 0 )) && sleep "$wait_s"
done
