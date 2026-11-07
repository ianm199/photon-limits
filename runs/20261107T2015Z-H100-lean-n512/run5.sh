cd /workspace/b
export OMP_NUM_THREADS=32 OPENBLAS_NUM_THREADS=32
P=/workspace/venv/bin/python
L49=runs/20261106T221835Z-x3d-xfer-n64-to-n128-edge/lam-certified.npy
D=/workspace/runs/20261107T2015Z-H100-lean-n512
mkdir -p $D
s=$(date +%s)
RUN_DIR=$D $P -I research/3d/schur_probe.py --lam $L49 --nfine 128 --m 1 --backoff 3e-6 --lean > $D/stdout-128cpu.log 2>&1
RUN_DIR=$D $P -I research/3d/schur_probe.py --lam $L49 --nfine 128 --m 1 --backoff 3e-6 --lean --gpu > $D/stdout-128gpu.log 2>&1
RUN_DIR=$D $P -I research/3d/schur_probe.py --lam $L49 --nfine 512 --m 1 --backoff 2e-6 3e-6 --lean --gpu > $D/stdout-512gpu.log 2>&1
echo "run5 exit $? $(( $(date +%s)-s ))s" > /workspace/run5.status
