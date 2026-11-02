#!/usr/bin/env bash
# recert.sh LIST START COUNT OUT: re-certify old certificates with the current certifier.
set -uo pipefail
cd .
BIN=certifier/target/release/certify
OUTD=/tmp/scratch/recert
list=$1; start=$2; count=$3; out=$4
sed -n "$((start+1)),$((start+count))p" "$list" | while IFS=$'\t' read -r cert sdpa y; do
  msha=$(jq -r .inputs.meta_sha256 "$cert")
  meta=""
  for cand in "${sdpa%.dat-s}.json" instances/*.json "$(dirname "$cert")"/*.json "$(dirname "$sdpa")"/*.json "$(dirname "$(dirname "$cert")")"/*.json; do
    [ -f "$cand" ] || continue
    [ "$(sha256sum "$cand" | cut -d' ' -f1)" = "$msha" ] && { meta=$cand; break; }
  done
  if [ -z "$meta" ]; then echo "{\"cert\":\"$cert\",\"error\":\"meta not found\"}" >> "$out"; continue; fi
  new=$OUTD/$(echo "$cert" | tr '/' '_')
  $BIN --sdpa "$sdpa" --meta "$meta" --y "$y" > "$new" 2>/dev/null
  jq -c --arg cert "$cert" --arg new "$new" --slurpfile old "$cert" '{cert:$cert, new:$new, status, old_obj:$old[0].certified_objective, new_obj:.certified_objective, same_obj:($old[0].certified_objective == .certified_objective), same_phys:($old[0].certified_physical_bound == .certified_physical_bound), old_status:$old[0].status, applied:.correction.applied, y_nu:.correction.y_nu_corrected, nu_term:.r_dependence.c_nu_y_nu, r_free:.r_dependence.r_free, role:.r_dependence.row_nu_role}' "$new" >> "$out"
done
