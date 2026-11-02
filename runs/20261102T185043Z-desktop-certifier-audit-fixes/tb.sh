#!/usr/bin/env bash
# tb.sh NAME INSTANCE Y [Z]: certify with an optional trace dual into the trace-duals run dir.
set -uo pipefail
cd .
D=runs/20261102T185043Z-desktop-certifier-audit-fixes
args=(--sdpa instances/$2.dat-s --meta instances/$2.json --y "$3")
[ $# -ge 4 ] && args+=(--trace-dual "$4")
t0=$(date +%s%N)
certifier/target/release/certify "${args[@]}" > $D/$1.json
t1=$(date +%s%N)
jq -c --arg n "$1" --arg s "$(( (t1 - t0) / 1000000 ))" '{n:$n, ms:$s, status, cert:.certified_objective, applied:.correction.applied, nu_term:.r_dependence.c_nu_y_nu, r_free:.r_dependence.r_free, tb:.r_dependence.trace_bound.status, r_proven:.r_dependence.trace_bound.r_proven, rho:.r_dependence.trace_bound.rho}' $D/$1.json
