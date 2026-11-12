#!/usr/bin/env bash
# transfer_case.sh RUN_DIR BASE_CELLS IMCHI COARSE_SPEC COARSE_Y [FACTOR] [THREADS]
# Builds the FACTOR-times-finer instance of an axis-family base, carries the coarse dual to it
# with dual_transfer.py, and certifies the result on the fine spec. Appends one line to
# RUN_DIR/summary.txt. Everything lands in RUN_DIR; instance files go to RUN_DIR/inst.
set -uo pipefail
cd "$(dirname "$0")/../.."
RUN=$1; base=$2; im=$3; cspec=$4; cy=$5; K=${6:-3}; TH=${7:-8}
tag=imchi${im#1e-}
f=field-sym-L${base}x${K}-$tag
mkdir -p "$RUN/inst"
T0=$SECONDS
[ -f "$RUN/inst/$f.json" ] || env/sparse.sh builder/ldos_field.py --L-cells "$base" --imchi "$im" --refine "$K" \
    --out "$RUN/inst" --name "$f" > "$RUN/$f.build.log" 2>&1
[ -f "$RUN/inst/$f.spec.json" ] || pod/py.sh builder/ldos_field_spec.py --inst "$RUN/inst/$f.json" --out "$RUN/inst/$f.spec.json"
tb=$((SECONDS - T0))
env/sparse.sh research/grid/dual_transfer.py --coarse-spec "$cspec" --coarse-y "$cy" \
    --fine-spec "$RUN/inst/$f.spec.json" --factor "$K" --out "$RUN/$f.y.npy" \
    > "$RUN/$f.transfer.json" 2> "$RUN/$f.transfer.err"
tx=$((SECONDS - T0 - tb))
nice -n 5 certifier/bin/certify sparse-ldos --spec "$RUN/inst/$f.spec.json" --y "$RUN/$f.y.npy" \
    --out "$RUN/$f.cert.json" --threads "$TH" > "$RUN/$f.cert.log" 2>&1
tc=$((SECONDS - T0 - tb - tx))
echo "$f build ${tb}s transfer ${tx}s certify ${tc}s | $(jq -c '{coarse:.coarse_bound, theta, fine_value}' "$RUN/$f.transfer.json" 2>/dev/null) | $(jq -c '{status, bound:.certified_physical_bound, corr:.correction.applied, shift, err:.proof_error_bound}' "$RUN/$f.cert.json" 2>/dev/null)" | tee -a "$RUN/summary.txt"
