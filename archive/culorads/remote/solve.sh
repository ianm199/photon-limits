#!/usr/bin/env bash
# Runs on the pod: solve.sh <culorads|cuhallar> <instance.dat-s> <run-label> [extra solver args]
# Writes /workspace/runs/<UTC ts>-<gpu>-<instance>-<solver>/ with stdout.txt, nvidia-smi before/after,
# meta.json (wall time, exit code, command) and the solver's output files.
# TIME_LIMIT (seconds, default 600) is passed to the solver and enforced with timeout.
set -uo pipefail
unset LD_LIBRARY_PATH CUDA_HOME CUDA_PATH CUDA_ROOT
PATH=$(tr : "\n" <<<"$PATH" | grep -v cuda | paste -sd:); export PATH
W=/workspace
SOLVER="$1"; INST="$2"; LABEL="$3"; shift 3
EXTRA=("$@")
TL="${TIME_LIMIT:-600}"
GPU=$(nvidia-smi --query-gpu=name --format=csv,noheader | head -1 | sed 's/^NVIDIA //; s/[^A-Za-z0-9]//g')
BASE=$(basename "$INST"); NAME="${BASE%.dat-s}"; NAME="${NAME%.hslr}"
TS=$(date -u +%Y%m%dT%H%M%SZ)
RUN="$W/runs/$TS-$GPU-$NAME-$SOLVER"
mkdir -p "$RUN"
[[ $(stat -c %s "$INST") -lt 1000000 ]] && cp "$INST" "$RUN/"  # large instances are identified by the sha256 in meta.json
has() { local a; for a in "${EXTRA[@]:-}"; do [[ "$a" == "$1" ]] && return 0; done; return 1; }

case "$SOLVER" in
  culorads)
    CMD=("$W/cuLoRADS-1.1.0-linux-x86_64/bin/cuLoRADS" --filePath "$INST" --outputPath "$RUN")
    has --timeSecLimit || CMD+=(--timeSecLimit "$TL")
    has --juliaWarmStart || CMD+=(--juliaWarmStart false)
    CMD+=("${EXTRA[@]}")
    WORKDIR="$W/cuLoRADS-1.1.0-linux-x86_64"
    export CUDA_VISIBLE_DEVICES=0
    ;;
  cuhallar)
    BIN=$(find "$W/cuHALLaR/bin" -maxdepth 1 -type f -iname cuhallar | head -1)
    CMD=("./bin/$(basename "$BIN")" -i "$INST" -p "$RUN/primal.csv" -d "$RUN/dual.csv")
    has --time_limit || CMD+=(--time_limit "$TL")
    CMD+=("${EXTRA[@]}")
    WORKDIR="$W/cuHALLaR"
    ;;
  *) echo "unknown solver $SOLVER" >&2; exit 2 ;;
esac

{ nvidia-smi; nvidia-smi --query-gpu=name,driver_version,memory.used,memory.total,temperature.gpu,clocks.sm,power.draw --format=csv; } > "$RUN/nvidia-smi-before.txt" 2>&1
START_ISO=$(date -u +%FT%TZ); T0=$(date +%s.%N)
( cd "$WORKDIR" && timeout "$((TL + 120))" "${CMD[@]}" ) > "$RUN/stdout.txt" 2>&1 &
PID=$!
# sample the GPU while the solver runs
( while kill -0 "$PID" 2>/dev/null; do nvidia-smi --query-gpu=timestamp,utilization.gpu,memory.used,power.draw,clocks.sm --format=csv,noheader >> "$RUN/gpu-samples.csv" 2>/dev/null; sleep 2; done ) &
SAMPLER=$!
wait "$PID"; RC=$?
T1=$(date +%s.%N); END_ISO=$(date -u +%FT%TZ)
kill "$SAMPLER" 2>/dev/null
{ nvidia-smi; nvidia-smi --query-gpu=name,driver_version,memory.used,memory.total,temperature.gpu,clocks.sm,power.draw --format=csv; } > "$RUN/nvidia-smi-after.txt" 2>&1

export RUN LABEL SOLVER INST START_ISO END_ISO RC T0 T1 TL GPU
export CMD_STR="${CMD[*]}"
export INST_SHA=$(sha256sum "$INST" | cut -d' ' -f1)
export DRIVER=$(nvidia-smi --query-gpu=driver_version --format=csv,noheader | head -1)
export CUDA_SMI=$(nvidia-smi | sed -n 's/.*CUDA Version: *\([0-9.]*\).*/\1/p' | head -1)
python3 - <<'PY'
import json, os
e = os.environ
meta = dict(label=e["LABEL"], solver=e["SOLVER"], instance=os.path.basename(e["INST"]), instance_sha256=e["INST_SHA"],
            gpu=e["GPU"], driver=e["DRIVER"], cuda_driver_api=e["CUDA_SMI"], command=e["CMD_STR"], time_limit_s=float(e["TL"]),
            start=e["START_ISO"], end=e["END_ISO"], wall_seconds=round(float(e["T1"]) - float(e["T0"]), 3), exit_code=int(e["RC"]))
json.dump(meta, open(os.path.join(e["RUN"], "meta.json"), "w"), indent=2)
print(json.dumps(meta, indent=2))
PY
echo "--- stdout tail"; tail -25 "$RUN/stdout.txt"
echo "RUN_DIR=$RUN"
