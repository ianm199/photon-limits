#!/usr/bin/env bash
# Re-certifies every case in cases.tsv (name, spec, y, expected certified physical bound),
# one at a time, niced, 16 threads; prints one comparison line per case.
set -uo pipefail
cd "$(dirname "$0")/../../.."
D=runs/20261104T0550Z-desktop-shift-selection/recert
: > $D/summary.tsv
while IFS=$'\t' read -r n s y want; do
  /run/current-system/sw/bin/time -f "%e %M" -o $D/$n.time nice -n 15 timeout 300 certifier/target/release/certify sparse-ldos --spec "$s" --y "$y" --threads 16 --verbose 1 --out $D/$n.json > /dev/null 2> $D/$n.log
  got=$(jq -r '.certified_physical_bound' $D/$n.json)
  st=$(jq -r '.status' $D/$n.json)
  corr=$(jq -r '.correction.applied' $D/$n.json)
  sh=$(jq -r '.shift' $D/$n.json)
  pe=$(jq -r '.proof_error_bound' $D/$n.json)
  same=$([ "$got" == "$want" ] && echo SAME || echo DIFF)
  printf "%s\t%s\t%s\t%s\t%s\tcorr=%s\tsigma=%s\terr=%s\t%s s\n" "$n" "$same" "$st" "$got" "$want" "$corr" "$sh" "$pe" "$(cut -d' ' -f1 $D/$n.time)" | tee -a $D/summary.tsv
done < $D/cases.tsv
