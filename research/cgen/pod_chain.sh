#!/usr/bin/env bash
# pod_chain.sh L IMCHI EPS GCD_S RIP_S TH_RIP VARIANTS... : runs on a CPU pod set up by gcd/pod_setup.sh, with
# gcd_basis.py and rip.py pushed to /workspace/in. Builds a fast-GCD basis, then runs one rip.py job per
# variant in parallel on it, and certifies every run's final dual with calib_cert.sh (MARGIN 1e-4).
# Variants: r0 (subspace optimum only); path-grad, path-newton (build-up rounds along the path from
# mu N/|D| = 3e-2); path-grad-hi, path-newton-hi (the same from mu N/|D| = 1); r0-lift, path-*-lift (the
# start lifted to lambda_min(A) >= 1e-8 lambda_max(A) first). GCD_S 0 reuses an existing -gcd basis.
set -uo pipefail
L=$1 IM=$2 EPS=$3 GS=$4 RS=$5 TH=$6; shift 6
W=/workspace; PY=$W/dv/bin/python; PFX=$W/runs/${STAMP:?}-${TYPE:?}-cgen-L$L
LC=$($PY -c "print(int(round($L * 40)))")
export MARGIN=1e-4 CERT_THREADS=8 PYTHONUNBUFFERED=1
pin() { OMP_NUM_THREADS=$1 OPENBLAS_NUM_THREADS=$1 MKL_NUM_THREADS=$1 "${@:2}"; }
G=${BASIS:-$PFX-gcd}; mkdir -p $G; [ "$GS" -gt 0 ] && echo "{\"predicted_s\": $GS}" > $G/config.json
cd $W/in
if [ "$GS" -gt 0 ]; then
  pin 4 timeout $((GS * 2 + 120)) $PY gcd_basis.py $L $IM $G --time-limit $GS --max-c 600 --eps $EPS > $G/stdout.txt 2> $G/stderr.txt < /dev/null
  bash calib_cert.sh $G $LC $IM final
fi
for v in "$@"; do
  R=$PFX-rip-$v; mkdir -p $R; echo "{\"predicted_s\": $RS}" > $R/config.json
  case $v in
    r0) args="--rounds 0" ;;
    path-grad) args="--rounds 40 --gen-at path --gen grad --gap0 3e-2" ;;
    path-newton) args="--rounds 12 --gen-at path --gen newton --gap0 3e-2 --modes 0 --neig 0" ;;
    path-newton-hi) args="--rounds 40 --gen-at path --gen newton --gap0 1 --modes 0 --neig 0" ;;
    path-grad-hi) args="--rounds 40 --gen-at path --gen grad --gap0 1" ;;
    r0-lift) args="--rounds 0 --lift 1e-8" ;;
    path-newton-lift) args="--rounds 12 --gen-at path --gen newton --gap0 3e-2 --modes 0 --neig 0 --lift 1e-8" ;;
    path-grad-lift) args="--rounds 40 --gen-at path --gen grad --gap0 3e-2 --lift 1e-8" ;;
  esac
  ( pin $TH timeout $((RS + 600)) $PY rip.py $G $R --time-limit $RS $args > $R/stdout.txt 2> $R/stderr.txt < /dev/null
    bash calib_cert.sh $R $LC $IM final; touch $R/DONE ) &
done
wait
[ "$GS" -gt 0 ] && touch $G/DONE
