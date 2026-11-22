#!/usr/bin/env bash
# Re-scores every design in designs.jsonl with a fresh solve and compares it with the recorded
# value. A design must also score below its certified ceiling. Exit code 0 means every row matched.
#
#   bundles/designs-lowloss/verify.sh          (from anywhere; about a minute on one core)
set -euo pipefail
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
root="$(cd "$here/../.." && pwd)"
cd "$root"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
bad=0
n=0
while IFS= read -r row; do
  n=$((n + 1))
  L=$(jq -r '.side_wavelengths' <<<"$row")
  ceil=$(jq -r '.ceiling' <<<"$row")
  want=$(jq -r '.eta_polished' <<<"$row")
  printf '%s\n' "$row" > "$tmp/d$L.jsonl"
  if ! ${PY:-pod/py.sh} builder/ldos_score.py "$tmp/d$L.jsonl" --no-dense --ceiling "$ceil" > "$tmp/d$L.out" 2> "$tmp/d$L.err"; then
    echo "FAIL ${L}λ: scorer exited non-zero (above the ceiling, or an error)"; bad=1; continue
  fi
  got=$(jq -r '.score' "$tmp/d$L.out")
  if jq -en --argjson g "$got" --argjson w "$want" '(($g - $w) | fabs) <= 1e-8 * $w' > /dev/null; then
    echo "PASS ${L}λ: $got (ceiling $ceil)"
  else
    echo "FAIL ${L}λ: scored $got, recorded $want"; bad=1
  fi
done < "$here/designs.jsonl"
[ "$bad" -eq 0 ] && echo "PASS designs-lowloss ($n designs)" || { echo "FAIL designs-lowloss"; exit 1; }
