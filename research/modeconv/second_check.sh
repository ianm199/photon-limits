#!/usr/bin/env bash
# Second checker for mode-converter floor certificates: rebuild each instance, then prove the stored
# y with both certifier/ and verify2/ on that file. A rebuild in another environment can differ in
# the last digit of some entries; the eps shift (1e-9) dominates that, so both must still certify.
#
#   research/modeconv/second_check.sh OUT CASE_DIR N DSIZE TAU [CAP] [--no-phase] ...
#   (one case per line on stdin: CASE_DIR N DSIZE TAU CAP, CAP "-" for none)
set -uo pipefail
OUT=${1:?outdir}
mkdir -p "$OUT"
export OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8
while read -r dir n d tau cap; do
  [ -z "$dir" ] && continue
  name=$(basename "$dir")
  R=$OUT/$name
  mkdir -p "$R"
  capflag=""; [ "$cap" != "-" ] && capflag="--cap $cap"
  builder/env.sh python3 builder/modeconv_floor.py build --n "$n" --d-size "$d" --tau "$tau" --phase $capflag \
    --name "$name" --out "$R" > "$R/build.json" 2> "$R/build.err"
  y=$dir/main/y.npy
  certifier/bin/certify --sdpa "$R/$name.dat-s" --meta "$R/$name.json" --y "$y" --out "$R/certifier.json" \
    > /dev/null 2> "$R/certifier.err"
  verify2/env.sh python3 verify2/verify2.py --sdpa "$R/$name.dat-s" --meta "$R/$name.json" --y "$y" \
    --out "$R/verify2.json" > "$R/verify2.log" 2>&1
  jq -cn --arg name "$name" --slurpfile a "$R/certifier.json" --slurpfile b "$R/verify2.json" \
    --arg orig "$(jq -r '.cert.bound // .certified_physical_bound // empty' "$dir/summary.json" 2>/dev/null)" \
    '{name: $name, original: $orig, certifier: $a[0].certified_physical_bound, certifier_status: $a[0].status,
      certifier_correction: $a[0].correction.applied, verify2: $b[0].certified_physical_bound,
      verify2_status: $b[0].status, verify2_correction: ($b[0].correction.applied // $b[0].correction)}' \
    | tee -a "$OUT/summary.jsonl"
  rm -f "$R/$name.dat-s"
done
