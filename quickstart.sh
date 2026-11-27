#!/usr/bin/env bash
# Check one published bound, then build, solve and prove a bound of your own.
# Runs from a fresh clone on a CPU. Needs nix (the wrappers pin every dependency) and jq.
#
#   ./quickstart.sh                 # 0.5 wavelength square, Im chi 1e-2
#   ./quickstart.sh 1 1e-2          # side in wavelengths, material loss Im chi
#   DEVICE=gpu ./quickstart.sh 3    # the same solve on a GPU (needs CuPy)
#
# Output: .cache/quickstart/ (QUICKSTART_OUT), with the problem file, the solver's
# multipliers y.npy and the certificate cert.json.
set -euo pipefail
cd "$(dirname "$0")"
L=${1:-0.5}
IMCHI=${2:-1e-2}
OUT=${QUICKSTART_OUT:-.cache/quickstart}/L$L-imchi$IMCHI
mkdir -p "$OUT"
# A few BLAS threads are fastest at these sizes.
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-8} OPENBLAS_NUM_THREADS=${OPENBLAS_NUM_THREADS:-8}

echo "== 1/4 Re-check a published bound (bundle ldos-L0p5-imchi2-tight)"
bundles/ldos-L0p5-imchi2-tight/verify.sh

echo "== 2/4 Build the problem: a $L wavelength square, Im chi $IMCHI, mirror-symmetric"
env/sparse.sh builder/ldos_field.py --L "$L" --source-row axis --imchi "$IMCHI" --out "$OUT" --name inst
env/sparse.sh builder/ldos_field_spec.py --inst "$OUT/inst.json" --out "$OUT/inst.sparse-spec.json"

echo "== 3/4 Solve with the sparse interior-point solver (${DEVICE:-cpu})"
completion/run.sh completion/cipm.py --inst "$OUT/inst.json" --out "$OUT/run" \
  --eps 1e-10 --x0 1000 --s0 1000 ${DEVICE:+--device "$DEVICE"}

echo "== 4/4 Prove the bound with the certifier, which shares no code with the solver"
certifier/bin/certify sparse-ldos --spec "$OUT/inst.sparse-spec.json" --y "$OUT/run/y.npy" --out "$OUT/cert.json" > /dev/null
echo
echo "status:          $(jq -r .status "$OUT/cert.json")"
echo "certified bound: $(jq -r .certified_physical_bound "$OUT/cert.json")"
echo "certificate:     $OUT/cert.json"
