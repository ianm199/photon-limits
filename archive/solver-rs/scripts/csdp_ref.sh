#!/usr/bin/env bash
# CSDP reference solve through builder/env.sh, with the builder's parameter
# set, followed by the certifier on CSDP's y.
# Usage: scripts/csdp_ref.sh INSTANCE_BASE OUT_DIR   (INSTANCE_BASE without .dat-s)
set -uo pipefail
S=${1:?usage: csdp_ref.sh INSTANCE_BASE OUT_DIR}
D=${2:?usage: csdp_ref.sh INSTANCE_BASE OUT_DIR}
ROOT=$(cd "$(dirname "$0")/.." && pwd)
BOUNDS=$(cd "$ROOT/../.." && pwd)
CERT=$BOUNDS/certifier/target/release/certify
S=$(cd "$(dirname "$S")" && pwd)/$(basename "$S")
mkdir -p "$D"
D=$(cd "$D" && pwd)
printf 'axtol=1e-09\natytol=1e-09\nobjtol=1e-09\npinftol=1.0e8\ndinftol=1.0e8\nmaxiter=500\nminstepfrac=0.90\nmaxstepfrac=0.97\nminstepp=1.0e-8\nminstepd=1.0e-8\nusexzgap=1\ntweakgap=0\naffine=0\nprintlevel=1\nperturbobj=1\nfastmode=0\n' >"$D/param.csdp"
(cd "$D" && "$BOUNDS/builder/env.sh" csdp "$S.dat-s" csdp.sol >csdp.log 2>&1)
code=$?
head -1 "$D/csdp.sol" | tr ' ' '\n' | grep -v '^$' >"$D/y.txt"
jq '{identity_direction_index, sense, sdpa_sha256: (.sdpa_sha256 // .sha256)}' "$S.json" >"$D/meta.json"
"$CERT" --sdpa "$S.dat-s" --meta "$D/meta.json" --y "$D/y.txt" --out "$D/certificate.json" >/dev/null
num() { grep -m1 "$1" "$D/csdp.log" | awk '{print $NF}'; }
jq -n --arg code "$code" --arg iters "$(grep -c '^Iter' "$D/csdp.log")" --arg dual "$(num 'Dual objective value')" \
  --arg primal "$(num 'Primal objective value')" --arg t "$(num 'Total time')" --slurpfile c "$D/certificate.json" \
  '{exit: ($code|tonumber), iterations: $iters, primal: $primal, dual: $dual, csdp_total_time_s: $t,
    certified: $c[0].certified_physical_bound, status: $c[0].status}' >"$D/result.json"
jq -c . "$D/result.json"
