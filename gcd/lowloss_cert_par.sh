#!/usr/bin/env bash
# lowloss_cert_par.sh RUN_DIR L_CELLS IMCHI : runs on the GPU pod beside a gcd/fast.py run, in place of
# gcd/lowloss_cert.sh. Each new checkpoint d_itNNNN.npy is certified at both y_m margins at once. Once
# RUN_DIR/SOLVED exists, the final and best fields are certified at both margins at once and DONE is
# touched. Proofs that need the correction can run for tens of minutes, and running them side by side
# keeps one slow proof from holding up the rest. Uses the functions of lowloss_cert.sh from the same
# directory. CERT_THREADS (default 16) is the thread count of each proof; CERT_TIMEOUT its limit in seconds.
# Set PML_LNR=-30 for a run made with --operator spec on the ln R -30 PML.
D=$1 LC=$2 IM=$3
export CERT_THREADS=${CERT_THREADS:-16}
W=/workspace
n=$(grep -n '^while true' $W/in/lowloss_cert.sh | cut -d: -f1)
head -n $((n-1)) $W/in/lowloss_cert.sh > /tmp/cert_funcs_ckpt.sh
source /tmp/cert_funcs_ckpt.sh
declare -A seen
while true; do
  if [ -f $D/SOLVED ]; then
    $PY -c "import json; r=json.load(open('$D/result.json')); r['eta']=r['best_eta']; json.dump(r, open('$D/res_best.json','w'))"
    certify_one final $D/result.json $D/d.npy 1e-6 &
    certify_one final $D/result.json $D/d.npy 1e-4 &
    [ -f $D/d_best.npy ] && { certify_one best $D/res_best.json $D/d_best.npy 1e-6 & certify_one best $D/res_best.json $D/d_best.npy 1e-4 & }
    wait; touch $D/DONE; exit 0
  fi
  for f in $(ls $D/d_it*.npy 2>/dev/null | sort); do
    tag=$(basename $f .npy); tag=${tag#d_}
    [ -n "${seen[$tag]:-}" ] && continue
    seen[$tag]=1
    sleep 5
    ckpt_res $tag
    ( certify_one $tag $D/ckpt_$tag.json $f 1e-4 ) &
    ( certify_one $tag $D/ckpt_$tag.json $f 1e-6 ) &
  done
  sleep 20
done
