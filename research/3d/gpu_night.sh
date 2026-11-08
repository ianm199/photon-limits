#!/usr/bin/env bash
# Overnight GPU gate on a Runpod H100: environment, structured-certifier probes, then the 64-cell
# l_max 128 certificate. Run from /workspace/b on the pod: bash research/3d/gpu_night.sh STAGE
set -uo pipefail
cd /workspace/b
P=/workspace/venv/bin/python
export OMP_NUM_THREADS=16 OPENBLAS_NUM_THREADS=16 MKL_NUM_THREADS=16
L49=runs/20261106T221835Z-x3d-xfer-n64-to-n128-edge/lam-certified.npy
stamp() { date -u +%Y%m%dT%H%M%SZ; }
case "${1:-}" in
  setup)
    python3 -m venv /workspace/venv
    /workspace/venv/bin/pip install -q numpy scipy mpmath cupy-cuda13x==14.2.0
    $P -c 'import cupy, numpy; print("cupy", cupy.__version__, "numpy", numpy.__version__, cupy.cuda.runtime.getDeviceProperties(0)["name"])'
    ;;
  probe)
    # Arithmetic gate at the two target block sizes, plus the self-tests and a CPU/GPU comparison.
    D=runs/$(stamp)-H100-struct-probe; mkdir -p $D
    s=$(date +%s)
    for cfg in "128 64" "24 512"; do
      set -- $cfg
      RUN_DIR=$D $P -I research/3d/zone_certify.py --dry-plan --lmax $1 --nrad $2 --rzones 16 >> $D/stdout.log 2>&1
      RUN_DIR=$D $P -I research/3d/zone_certify.py --device gpu --probe-gpu --lmax $1 --nrad $2 --rzones 16 >> $D/stdout.log 2>&1
      echo "probe lmax $1 nrad $2 exit $?" >> $D/status
    done
    RUN_DIR=$D $P -I research/3d/zone_certify.py --selftest-gpu --lmax 24 --nrad 32 >> $D/stdout.log 2>&1
    echo "selftest exit $? total $(( $(date +%s)-s ))s" >> $D/status
    ;;
  cert64)
    # 64 cells x l_max 128 at backoff 2e-6, the target model for the weighted complement.
    D=runs/$(stamp)-H100-cert-n64-l128; mkdir -p $D
    s=$(date +%s)
    RUN_DIR=$D $P -I research/3d/zone_certify.py --device gpu --stream --lam runs/20261107-lam1649-b2e-6/lam.npy --lmax 128 --nrad 64 \
      --rzones 16 --bands 4 --weights diag --backoff 0 > $D/stdout.log 2>&1
    echo "cert64 exit $? $(( $(date +%s)-s ))s" > $D/status
    ;;
  *) echo "usage: gpu_night.sh setup|probe|cert64"; exit 2 ;;
esac
