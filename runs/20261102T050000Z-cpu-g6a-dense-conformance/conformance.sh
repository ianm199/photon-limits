#!/usr/bin/env bash
# Certifies every G4 dual in file mode and in dense-ldos mode and tabulates both.
# G.bin files come from certifier/tests/dense_g4_extract.rs (G4_OUT=$GDIR); specs/ holds the specs it wrote.
#   bash conformance.sh GDIR
set -euo pipefail
cd "$(dirname "$0")/../.."
RUN=runs/20261102T050000Z-cpu-g6a-dense-conformance
GDIR=$1
C=certifier/target/release/certify
mkdir -p $RUN/certs
printf "instance\tdual\tfile_eta\tdense_eta\tdense_minus_file\tfile_delta\tdense_delta\tfile_d\tdense_d\tfile_slack\tdense_slack\tfile_status\tdense_status\n" > $RUN/table.tsv
while read -r I S Y; do
  F=$RUN/certs/$I-$S.file.json; D=$RUN/certs/$I-$S.dense.json
  $C --sdpa instances/$I.dat-s --meta instances/$I.json --y "$Y" > "$F" || true
  $C dense-ldos --spec $RUN/specs/$I.dense.json --g "$GDIR/$I.G.bin" --y "$Y" --threads 8 > "$D" 2> "${D%.json}.log" || true
  jq -r --slurpfile d "$D" --arg i "$I" --arg s "$S" '[$i, $s, .certified_physical_bound, $d[0].certified_physical_bound, ($d[0].certified_physical_bound - .certified_physical_bound), .delta, $d[0].delta, .d, $d[0].d, .blocks[0].proof_slack, $d[0].blocks[0].proof_slack, .status, $d[0].status] | @tsv' "$F" >> $RUN/table.tsv
done <<LIST
g4-ldos-L0p5-imchi1 csdp runs/20261102T020808Z-cpu-g4-ldos-L0p5-imchi1-csdp/y.txt
g4-ldos-L0p5-imchi2 csdp runs/20261102T020808Z-cpu-g4-ldos-L0p5-imchi2-csdp/y.txt
g4-ldos-L0p5-imchi3 csdp runs/20261102T020808Z-cpu-g4-ldos-L0p5-imchi3-csdp/y.txt
g4-ldos-L0p5-imchi4 csdp runs/20261102T020808Z-cpu-g4-ldos-L0p5-imchi4-csdp/y.txt
g4-ldos-L0p5-dc9-imchi4 csdp runs/20261102T020808Z-cpu-g4-ldos-L0p5-dc9-imchi4-csdp/y.txt
g4-ldos-L0p5-imchi1 culorads runs/20261102T024601Z-L4-g4-ldos-L0p5-imchi1-culorads/y.npy
g4-ldos-L0p5-imchi2 culorads runs/20261102T030600Z-L4-g4-ldos-L0p5-imchi2-culorads/y.npy
g4-ldos-L0p5-imchi3 culorads runs/20261102T033125Z-L4-g4-ldos-L0p5-imchi3-culorads/y.npy
g4-ldos-L0p5-imchi4 culorads runs/20261102T035141Z-L4-g4-ldos-L0p5-imchi4-culorads/y.npy
LIST
column -t $RUN/table.tsv
