#!/usr/bin/env bash
# Conformance matrix for solver-rs against LoRADS (C) and CSDP.
#
# For every instance: solver-rs f64 twice in deterministic mode (the two
# runs' trace.jsonl, certify.jsonl and summary.json must be byte-identical),
# solver-rs f32, solver-rs complex-native where a block is an embedded
# Hermitian, LoRADS from ../scratch/lorads, and CSDP from builder/env.sh.
# CSDP's y goes through the same certifier, so every certified number in
# the table comes from one binary.
#
# Usage: scripts/conformance.sh OUT_DIR   (run from archive/solver-rs/)
set -uo pipefail
OUT=${1:?usage: scripts/conformance.sh OUT_DIR}
ROOT=$(cd "$(dirname "$0")/.." && pwd)
BOUNDS=$(cd "$ROOT/../.." && pwd)
CERT=$BOUNDS/certifier/target/release/certify
LORADS=$BOUNDS/../scratch/lorads/build/LoRADS_v_2_0_1-alpha
SOLVE=$ROOT/target/release/solver-solve
mkdir -p "$OUT"
OUT=$(cd "$OUT" && pwd)

G0="g0-maxeig-real g0-maxeig-herm g0-qcqp-shor g0-lp-minimax"
FIX="maxcut-50 maxcut-100 maxcut-200 phase-50 phase-100 phase-200 lowloss-1 lowloss-2 lowloss-3 lowloss-4 rankdef-30 badscale-30"

src() {
  case $1 in g0-*) echo "$BOUNDS/instances/$1";; *) echo "$ROOT/fixtures/$1";; esac
}

ours() { # name tag flags...
  local name=$1 tag=$2; shift 2
  local s; s=$(src "$name")
  "$SOLVE" --sdpa "$s.dat-s" --meta "$s.json" --out "$OUT/$name/$tag" \
    --certifier "$CERT" --certify-every 5 "$@" >/dev/null 2>"$OUT/$name/$tag.err"
  echo "$name $tag exit $?"
}

lorads() {
  local name=$1 s; s=$(src "$name")
  mkdir -p "$OUT/$name/lorads"
  local t0 t1
  t0=$(date +%s.%N)
  timeout 60 "$LORADS" "$s.dat-s" >"$OUT/$name/lorads/log.txt" 2>&1
  local code=$?
  t1=$(date +%s.%N)
  local log=$OUT/$name/lorads/log.txt
  local p d alm admm
  p=$(grep -m1 "1.Primal Objective" "$log" | awk '{print $NF}')
  d=$(grep -m1 "2.Dual Objective" "$log" | awk '{print $NF}')
  alm=$(grep -c "^ALM OuterIter" "$log")
  admm=$(grep -c "^ADMM Iter" "$log")
  jq -n --arg code "$code" --arg p "${p:-}" --arg d "${d:-}" --arg alm "$alm" --arg admm "$admm" \
    --arg wall "$(awk "BEGIN{print $t1 - $t0}")" \
    '{exit: ($code|tonumber), primal_min_form: $p, dual_min_form: $d, alm_log_lines: ($alm|tonumber), admm_log_lines: ($admm|tonumber), wall_s: ($wall|tonumber)}' \
    >"$OUT/$name/lorads/result.json"
  echo "$name lorads exit $code"
}

csdp_ref() {
  local name=$1 s; s=$(src "$name")
  echo "$name csdp $(bash "$ROOT/scripts/csdp_ref.sh" "$s" "$OUT/$name/csdp")"
}

for name in $G0 $FIX; do
  mkdir -p "$OUT/$name"
  ours "$name" f64-a
  ours "$name" f64-b
  for f in trace.jsonl certify.jsonl summary.json; do
    if cmp -s "$OUT/$name/f64-a/$f" "$OUT/$name/f64-b/$f"; then echo "$name $f identical"; else echo "$name $f DIFFERS"; fi
  done | tee "$OUT/$name/determinism.txt"
  ours "$name" f32 --precision f32
  case $name in g0-maxeig-herm|phase-*)
    ours "$name" cplx --complex-native
    ours "$name" cplx-f32 --complex-native --precision f32;;
  esac
  case $name in badscale-*) ours "$name" f64-scaled --row-scaling;; esac
  case $name in lowloss-*) ours "$name" f32-scaled --precision f32 --row-scaling;; esac
  lorads "$name"
  csdp_ref "$name"
done
