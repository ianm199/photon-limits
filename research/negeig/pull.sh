#!/usr/bin/env bash
# The exact commands behind docs/10lambda-negative-eigs-2026-11-09.md, from the bounds directory.
# Everything heavy ran on one AWS c8a.16xlarge (slot negeig); the desktop only pushed files and
# pulled results.
set -euo pipefail
cd "$(dirname "$0")/../.."
export BOUNDS_POD_SLOT=negeig RUN=20261109T0300Z-c8a.16xlarge-negeig
T=/tmp/scratch/negeig

# 1. Pod and environment (numpy, scipy, scikit-sparse<0.5, dolphindes 759ef85, certifier release build).
CAP_USD=460 DISK_GB=120 pod/bounds_pod.sh up c8a.16xlarge 240
tar -C .cache/dolphindes-759ef85 --exclude=.git --exclude=examples -czf $T/dolphindes.tgz .
tar --exclude=target --exclude=target-dev -czf $T/certifier.tgz certifier
mkdir -p $T/duals
cp runs/20261108T0013Z-H200-completion-L401m-eps1e-10/y.npy $T/duals/tight-e10-it64.npy
cp runs/20261108T1650Z-H200-completion-L401m-eps1e-8/ckpt-certs/it46/y.npy $T/duals/tight-e8-it46.npy
cp runs/20261108T1650Z-H200-completion-L401m-eps1e-8/ckpt-certs/it44/y.npy $T/duals/tight-e8-it44.npy
cp runs/20261108T1650Z-H200-completion-L401m-eps1e-8/y_last.npy $T/duals/tight-e8-it47.npy
for c in final-m1e-6 best-m1e-6 it0046-m1e-6; do
  cp runs/20261108T1857Z-h100-gcdlow-L10-k600/certs/$c/y.npy $T/duals/gcdlow-$c.npy
done
pod/bounds_pod.sh push $T/dolphindes.tgz $T/certifier.tgz research/negeig/pod_setup.sh \
  instances/field/field-sym-L401-imchi2.* gcd/make_spec_and_y.py gcd/fast_setup.py gcd/fast.py \
  completion/field.py completion/mirror.py $T/duals
pod/bounds_pod.sh ssh 'bash /workspace/in/pod_setup.sh > /workspace/setup.log 2>&1'

# 2. Two warm workers (q: tight instance, q2: low-loss GCD instance) and their queries.
research/negeig/q.sh start
Q=q2 research/negeig/q.sh start
pod/bounds_pod.sh push research/negeig/repair.py
research/negeig/q.sh send research/negeig/queries/00*.py
Q=q2 research/negeig/q.sh send research/negeig/queries/10*.py

# 3. Results come back into runs/$RUN (q/*.out, q/*.json, q/*.npz, certificates).
research/negeig/q.sh pull
pod/bounds_pod.sh down
pod/bounds_pod.sh status

# 4. Low-loss GCD on the ln R -30 spec operator (Runpod H100, slot gcdspec), then its certificate on the AWS pod.
BOUNDS_POD_SLOT=gcdspec CAP_USD=460 pod/runpod_pod.sh up "NVIDIA H100 80GB HBM3" 110
BOUNDS_POD_SLOT=gcdspec gcd/gpu_setup.sh .cache/dolphindes-759ef85
cp runs/20261108T1857Z-h100-gcdlow-L10-k600/d_best.npy $T/gcdlow-d_best.npy
printf 'L10-lnR30-warm 10 1e-4 2600 2400 --ls fast --inner newton --batch 15 --batch-mode modes --max-c 600 --ckpt-s 600 --operator spec --init-d /workspace/in/gcdlow-d_best.npy\n' > $T/jobs-lnr30.txt
BOUNDS_POD_SLOT=gcdspec pod/runpod_pod.sh push $T/jobs-lnr30.txt $T/gcdlow-d_best.npy
BOUNDS_POD_SLOT=gcdspec pod/runpod_pod.sh ssh 'apt-get -qq install -y time; cd /workspace && PML_LNR=-30 nohup bash in/lowloss_seq.sh 20261109T0435Z in/jobs-lnr30.txt > seq2.log 2>&1 < /dev/null &'
BOUNDS_POD_SLOT=gcdspec pod/runpod_pod.sh pull
BOUNDS_POD_SLOT=gcdspec pod/runpod_pod.sh down
Q=q2 research/negeig/q.sh send research/negeig/queries/109-lnr30-margin.py research/negeig/queries/110-lnr30-cert.py
bundles/make_bundle.sh --tar ldos-L10-axis-imchi2-completion-blend ldos-L10-imchi4-gcd-lnR30   # ran on the AWS pod
