cd /workspace/b
until grep -q selftest /workspace/run3.status 2>/dev/null; do sleep 10; done
export OMP_NUM_THREADS=32 OPENBLAS_NUM_THREADS=32
L49=runs/20261106T221835Z-x3d-xfer-n64-to-n128-edge/lam-certified.npy
s=$(date +%s); RUN_DIR=runs/20261107T-gpu-lean-n512 /workspace/venv/bin/python -I research/3d/schur_probe.py --lam $L49 --nfine 512 --m 1 --backoff 2e-6 --lean --gpu > runs/20261107T-gpu-lean-n512/stdout.log 2>&1; echo "lean512 exit $? $(( $(date +%s)-s ))s" > /workspace/run4.status
