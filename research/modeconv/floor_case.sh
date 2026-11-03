#!/usr/bin/env bash
# One transmission-floor mode-converter certificate, end to end: build NAME (builder/modeconv_floor.py),
# solve it with the trace row pinned at 0 and an eps shift, solve the aux trace problem in memory,
# then certify NAME with the aux dual as --trace-dual.
#
#   research/modeconv/floor_case.sh OUTDIR NAME N DSIZE TAU [EPS]
#
# Env: BUILD_PY (default "builder/env.sh python3"), PY (default pod/py.sh), CERT (default
# certifier/bin/certify), THREADS (default 8), TIME_LIMIT (s per solve, default 3000), MAIN_X0
# (default 100), MAX_ITER (main solve, default 200), AUX_X0 (default 10), AUX_Z (an aux dual already padded with z_nu = 0, e.g. from a
# smaller tau of the same case; skips the aux solve), NO_AUX=1 (no aux solve and no --trace-dual: the
# certificate is a bound only if it is R-free), NO_PHASE=1 (drop the phase rows), CAP=M (design-class cap
# ||y||^2 <= M ||z_t||^2).
# Writes OUTDIR/NAME/{build.json,inst/,main/,aux/,z_main.npy,cert.json,summary.json}.
set -euo pipefail
OUT=${1:?outdir}; NAME=${2:?name}; N=${3:?n}; D=${4:?d-size}; TAU=${5:?tau}; EPS=${6:-1e-9}
BUILD_PY=${BUILD_PY:-builder/env.sh python3}
PY=${PY:-pod/py.sh}
CERT=${CERT:-certifier/bin/certify}
THREADS=${THREADS:-8}
TIME_LIMIT=${TIME_LIMIT:-3000}
MAIN_X0=${MAIN_X0:-100}
MAX_ITER=${MAX_ITER:-200}
AUX_X0=${AUX_X0:-10}
PHASE=--phase; [[ -n "${NO_PHASE:-}" ]] && PHASE=
[[ -n "${CAP:-}" ]] && PHASE="$PHASE --cap $CAP"
export OMP_NUM_THREADS=$THREADS OPENBLAS_NUM_THREADS=$THREADS PYTHONUNBUFFERED=1
R="$OUT/$NAME"
mkdir -p "$R"
t0=$(date +%s)
$BUILD_PY builder/modeconv_floor.py build --n "$N" --d-size "$D" --tau "$TAU" $PHASE --name "$NAME" --out "$R/inst" \
  > "$R/build.json"
M=$(jq '.dims.m' "$R/inst/$NAME.json")
t1=$(date +%s)
$PY ipm/sdpa_ipm.py --sdpa "$R/inst/$NAME.dat-s" --out "$R/main" --fix-zero "$M" --eps "$EPS" \
  --x0 "$MAIN_X0" --s0 "$MAIN_X0" --max-iter "$MAX_ITER" --time-limit "$TIME_LIMIT" > "$R/main.log" 2>&1 || true
t2=$(date +%s)
TD=(--trace-dual "$R/z_main.npy")
if [[ -n "${NO_AUX:-}" ]]; then
  TD=()
elif [[ -n "${AUX_Z:-}" ]]; then
  cp "$AUX_Z" "$R/z_main.npy"
else
  $BUILD_PY builder/modeconv_floor.py solve-aux --n "$N" --d-size "$D" --tau "$TAU" $PHASE --out "$R/aux" \
    --x0 "$AUX_X0" --time-limit "$TIME_LIMIT" > "$R/aux.log" 2>&1 || true
  $PY -c "import numpy as np, sys; z = np.load(sys.argv[1]); np.save(sys.argv[2], np.concatenate([z, [0.0]]))" \
    "$R/aux/y.npy" "$R/z_main.npy"
fi
t3=$(date +%s)
$CERT --sdpa "$R/inst/$NAME.dat-s" --meta "$R/inst/$NAME.json" --y "$R/main/y.npy" "${TD[@]}" \
  --out "$R/cert.json" > /dev/null 2> "$R/cert.err" || true
t4=$(date +%s)
[[ -s "$R/cert.json" ]] || echo '{"status": "no certificate (see cert.err)"}' > "$R/cert.json"
[[ -s "$R/aux/result.json" ]] || { mkdir -p "$R/aux"; echo "{\"from\": \"${AUX_Z:-none}\"}" > "$R/aux/result.json"; }
[[ -s "$R/main/result.json" ]] || echo '{"final": {"stop": "no result"}}' > "$R/main/result.json"
jq -n --slurpfile b "$R/build.json" --slurpfile m "$R/main/result.json" --slurpfile a "$R/aux/result.json" \
  --slurpfile c "$R/cert.json" --arg eps "$EPS" \
  --argjson s "{\"build\":$((t1 - t0)),\"main\":$((t2 - t1)),\"aux\":$((t3 - t2)),\"cert\":$((t4 - t3))}" '{
  name: $b[0].files.main.name, sha256: $b[0].files.main.sha256, pixels: $b[0].design_pixels, n: $b[0].N,
  tau: $b[0].tau, K: $b[0].K, phase_equalities: $b[0].phase_equalities, cap: $b[0].cap, eps: ($eps | tonumber),
  seconds: $s,
  main: {iters: $m[0].iters, stop: $m[0].final.stop, dual_raw: $m[0].dual_raw, primal: $m[0].primal_unshifted,
         trace_X: $m[0].trace_X, pinf: $m[0].final.pinf, y_sha256: $m[0].y_sha256},
  aux: ($a[0] | {iters, stop: .final.stop, dual_raw, from, y_sha256}),
  cert: {status: $c[0].status, bound: $c[0].certified_physical_bound, correction: $c[0].correction.applied,
         lambda_min: $c[0].lambda_min_lower_bound, r_free: $c[0].r_dependence.r_free,
         trace_bound: $c[0].r_dependence.trace_bound.status, r_proven: $c[0].r_dependence.trace_bound.r_proven,
         source_sha256: $c[0].certifier.source_sha256}}' > "$R/summary.json"
jq -c . "$R/summary.json"
