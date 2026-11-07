cd /workspace/b
export OMP_NUM_THREADS=16 OPENBLAS_NUM_THREADS=16
P=/workspace/venv/bin/python
L49=runs/20261106T221835Z-x3d-xfer-n64-to-n128-edge/lam-certified.npy
s=$(date +%s); RUN_DIR=runs/20261107T-gpu-selftest $P -I research/3d/zone_certify.py --selftest-gpu > runs/20261107T-gpu-selftest/stdout.log 2>&1; echo "selftest exit $? $(( $(date +%s)-s ))s" > /workspace/run2.status
s=$(date +%s); RUN_DIR=runs/20261107T-gpu-cert-n32-l64 $P -I research/3d/zone_certify.py --R 0.3 --lmax 64 --nrad 32 --rzones 16 --bands 4 --lam $L49 --backoff 0 --stream --device gpu > runs/20261107T-gpu-cert-n32-l64/stdout.log 2>&1; echo "l64 exit $? $(( $(date +%s)-s ))s" >> /workspace/run2.status
