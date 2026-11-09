#!/usr/bin/env bash
# regen.sh RUN LCELLS IM : on the pod. Picks the lowest certified dual of RUN, regenerates its spec and y
# into certs/<tag>/regen, and checks both hashes against the certificate's recorded inputs.
# PML_LNR is set to -30 here, so the regenerated spec is the ln R -30 one.
set -uo pipefail
RUN=$1 LC=$2 IM=$3; W=/workspace; D=$W/runs/$RUN
read -r TAG MARGIN < <(jq -rs '[.[]|select(.status=="certified")]|sort_by(.certified)|.[0]|"\(.tag) \(.margin_ym)"' $D/certs.jsonl)
case $MARGIN in 1e-06|0.000001) M=1e-6;; 0.0001|1e-04) M=1e-4;; *) echo "margin $MARGIN?"; exit 1;; esac
C=$D/certs/$TAG-m$M
case $TAG in
  best) RES=$D/res_best.json DF=$D/d_best.npy;;
  final) RES=$D/result.json DF=$D/d.npy;;
  *) RES=$D/ckpt_$TAG.json DF=$D/d_$TAG.npy;;
esac
mkdir -p $C/regen
PML_LNR=-30 OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 RES_FILE=$RES D_FILE=$DF $W/dv/bin/python $W/in/make_spec_and_y.py $LC $IM $D $C/regen 1e11 $M > $C/regen.log 2>&1
S1=$(sha256sum $C/regen/spec.json | cut -d' ' -f1); Y1=$(sha256sum $C/regen/y.npy | cut -d' ' -f1)
S0=$(jq -r .inputs.spec_sha256 $C/cert.json); Y0=$(jq -r .inputs.y_sha256 $C/cert.json)
echo "tag=$TAG margin=$M cert=$(jq -r .certified_physical_bound $C/cert.json) spec_match=$([ $S0 = $S1 ] && echo yes || echo NO) y_match=$([ $Y0 = $Y1 ] && echo yes || echo NO)"
echo "dir=runs/$RUN/certs/$TAG-m$M"
