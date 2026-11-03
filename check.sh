#!/usr/bin/env bash
# Solver regression check on the desktop CPU. Run it before every solver commit.
#
#   ./check.sh                  # about 1 minute
#   ./check.sh --full           # about 4 minutes, niced: full 1λ solves instead of 1λ iterate-match
#   ./check.sh --write-golden   # rewrite check/golden/ from this run (after an intended change)
#
# Five lanes run side by side, each on a few threads:
#   tight       ipm/ldos_ipm_gpu.py --device cpu: 0.5λ solved and certified; 1λ iterate-match
#   completion  completion/cipm.py: 0.5λ solved and certified; 1λ iterate-match
#   gcd         builder/check_agree.py, then gcd/fast.py at 0.5λ and 1λ, each certified
#   reference   ipm mirror iterate-match at 21 cells; the stored 1λ tight dual re-certified
#               in dense-ldos and sparse-ldos mode
#   modeconv    mode converter, 2/3λ square at λ/20 with the phase equalities and a 0.1
#               transmission floor: built, solved by ipm/sdpa_ipm.py, certified R-free with
#               the trace bound proven by the aux dual (docs/modeconv-frontier.md)
# Known values, Im χ 1e-2: 0.5λ 1.6465721696, 1λ 3.8100939958 (docs/l1-ldos-route.md);
# mode converter 0.9967174244.
# IPM duals must certify with no correction within 1e-8 of them. GCD duals must certify at
# or above them, within 1% at 0.5λ and 6% at 1λ (4% with --full).
#
# Needs the gitignored instance binaries listed under `need` below (builder/README.md
# rebuilds them) and dolphindes at 759ef85: DOLPHINDES_SRC, or a copy fetched into .cache/.
# Output: .cache/check/ (CHECK_OUT), one directory per step and results.jsonl.
set -uo pipefail
cd "$(dirname "$0")"
MODE=${1:-}
case "$MODE" in ""|--full|--write-golden) ;; *) echo "usage: ./check.sh [--full|--write-golden]" >&2; exit 64 ;; esac
OUT=${CHECK_OUT:-.cache/check}
rm -rf "$OUT"
mkdir -p "$OUT"
export PYTHONUNBUFFERED=1
# The full 1λ solves run past the desktop's 2-minute rule for a single job, so they run niced.
[ "$MODE" = --full ] && renice -n 10 $$ > /dev/null
T0=$SECONDS

REF05=1.6465721696
REF1=3.8100939958
REFMC=0.9967174244
D05_SPEC=ipm/specs/ldos-L0p5-imchi2.json
D05_G=instances/dense/g4-ldos-L0p5-imchi4.G.c128
D1_SPEC=ipm/specs/ldos-L1-imchi2.json
D1_G=instances/dense/ldos-L1.G.c128
F05=instances/field/field-L0p5-imchi2
F1=instances/field/field-L1-imchi2
SYM=research/memory/inst/symavg-L21-imchi2
Y1_TIGHT=runs/20261102T163626Z-c8a.16xlarge-l1route-L1-imchi2-eps1e-10-ipm/y_last.npy
CERT=certifier/bin/certify
GOLDEN_ITERS=10

need() {
  for f; do
    [ -f "$f" ] || { echo "missing $f; rebuild it with the commands in builder/README.md" >&2; exit 2; }
  done
}
need $D05_SPEC $D05_G $D1_SPEC $D1_G $F05.json $F05.U_val.bin $F05.sparse-spec.json $F1.json $F1.U_val.bin \
  $F1.sparse-spec.json $SYM.dense.json $SYM.G.c128 $Y1_TIGHT

if [ -z "${DOLPHINDES_SRC:-}" ]; then
  DOLPHINDES_SRC=$PWD/.cache/dolphindes-759ef85
  if [ ! -d "$DOLPHINDES_SRC/dolphindes" ]; then
    url=https://codeload.github.com/physical-design-bounds/dolphindes/tar.gz/759ef85ab2a29c628a4481619f7b52aff583a50f
    mkdir -p "$DOLPHINDES_SRC"
    curl -sSfL "$url" -o "$DOLPHINDES_SRC.tgz" || { echo "cannot fetch dolphindes; set DOLPHINDES_SRC" >&2; exit 2; }
    echo "f81e77e817d0509a34b8680bf8a0a5a0dcb9c575ecbcc30b5306e02ea08a05c7  $DOLPHINDES_SRC.tgz" | sha256sum -c --quiet - ||
      { echo "dolphindes tarball hash changed; set DOLPHINDES_SRC to a checkout at 759ef85" >&2; exit 2; }
    tar -xzf "$DOLPHINDES_SRC.tgz" -C "$DOLPHINDES_SRC" --strip-components=1
  fi
fi
export DOLPHINDES_SRC

# Build the certifier once, before the lanes call it in parallel.
nix develop ./certifier -c cargo build --release --quiet --manifest-path certifier/Cargo.toml ||
  { echo "certifier build failed" >&2; exit 2; }

# record NAME START_SECONDS < checker JSON: adds the step's seconds and appends to results.jsonl
record() {
  local line
  line=$(cat)
  [ -n "$line" ] || line="{\"check\": \"$1\", \"ok\": false, \"error\": \"no result\"}"
  jq -c --argjson s $((SECONDS - $2)) '. + {s: $s}' <<<"$line" >> "$OUT/results.jsonl"
}

golden() {   # NAME TRACE GOLDEN
  if [ "$MODE" = --write-golden ]; then
    jq -c 'select(.it != null and .dobj != null) | {it, pobj, dobj, pinf, dinf, mu, sigma, ap, ad}' "$2" |
      head -n $GOLDEN_ITERS > "$3"
    echo "{\"check\": \"$1\", \"ok\": true, \"golden_written\": \"$3\"}"
  else
    pod/py.sh check/trace_match.py "$1" "$2" "$3"
  fi
}

lane_tight() {
  export OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8
  local t r=$OUT/tight-L0p5
  t=$SECONDS
  pod/py.sh ipm/ldos_ipm_gpu.py --device cpu --spec $D05_SPEC --g $D05_G --eps 1e-10 --out $r > $r.log 2>&1
  $CERT dense-ldos --spec $D05_SPEC --g $D05_G --y $r/y.npy --threads 8 --out $r/cert.json > $r/cert.log 2>&1
  pod/py.sh check/expect.py "tight 0.5λ certified" $r/cert.json --ref $REF05 | record tight $t
  r=$OUT/tight-L1
  t=$SECONDS
  if [ "$MODE" = --full ]; then
    OMP_NUM_THREADS=16 OPENBLAS_NUM_THREADS=16 \
      pod/py.sh ipm/ldos_ipm_gpu.py --device cpu --spec $D1_SPEC --g $D1_G --eps 1e-10 --out $r > $r.log 2>&1
    $CERT dense-ldos --spec $D1_SPEC --g $D1_G --y $r/y.npy --threads 8 --out $r/cert.json > $r/cert.log 2>&1
    pod/py.sh check/expect.py "tight 1λ certified" $r/cert.json --ref $REF1 | record tight $t
  else
    pod/py.sh ipm/ldos_ipm_gpu.py --device cpu --spec $D1_SPEC --g $D1_G --eps 1e-10 --max-iter $GOLDEN_ITERS \
      --out $r > $r.log 2>&1
    golden "tight 1λ iterate-match" $r/trace.jsonl check/golden/tight-L1-imchi2.jsonl | record tight $t
  fi
}

lane_completion() {
  # numpy and scipy each load their own OpenBLAS, so 4 threads use 8 cores.
  export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4
  local t r=$OUT/completion-L0p5
  t=$SECONDS
  completion/run.sh completion/cipm.py --inst $F05.json --eps 1e-10 --x0 1000 --s0 1000 \
    --out $r > $r.log 2>&1
  $CERT sparse-ldos --spec $F05.sparse-spec.json --y $r/y.npy --threads 8 --out $r/cert.json > $r/cert.log 2>&1
  pod/py.sh check/expect.py "completion 0.5λ certified" $r/cert.json --ref $REF05 | record completion $t
  r=$OUT/completion-L1
  t=$SECONDS
  if [ "$MODE" = --full ]; then
    OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8 completion/run.sh completion/cipm.py --inst $F1.json \
      --eps 1e-10 --x0 1000 --s0 1000 --out $r > $r.log 2>&1
    $CERT sparse-ldos --spec $F1.sparse-spec.json --y $r/y.npy --threads 8 --out $r/cert.json > $r/cert.log 2>&1
    pod/py.sh check/expect.py "completion 1λ certified" $r/cert.json --ref $REF1 | record completion $t
  else
    completion/run.sh completion/cipm.py --inst $F1.json --eps 1e-10 --x0 1000 --s0 1000 \
      --max-iter $GOLDEN_ITERS --out $r > $r.log 2>&1
    golden "completion 1λ iterate-match" $r/trace.jsonl check/golden/completion-L1-imchi2.jsonl | record completion $t
  fi
}

lane_gcd() {
  export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2
  # GCD draws random eigensolver starts, so repeated runs differ; iteration caps keep the
  # result independent of desktop load, and the bands cover the spread seen (+2.2% to +4.1% at 1λ).
  local t r stop1="--max-iter 30" max1=0.06
  [ "$MODE" = --full ] && { stop1="--max-iter 60"; max1=0.04; }
  t=$SECONDS
  pod/py.sh builder/check_agree.py $F05.sparse-spec.json $F1.sparse-spec.json > $OUT/agree.log 2> $OUT/agree.err
  jq -sc '{check: "builder and gcd specs agree", ok: (length == 2 and all(.ok)), worst_E_inc_rel: (map(.E_inc_rel) | max)}' \
    $OUT/agree.log | record gcd $t
  for case in "0.5 0.01 $REF05 --max-iter 60" "1 $max1 $REF1 $stop1"; do
    read -r L maxrel ref stop <<<"$case"
    r=$OUT/gcd-L$L
    t=$SECONDS
    gcd/py.sh gcd/fast.py $L 1e-2 $r --ls fast --inner newton --max-c 600 $stop --time-limit 150 > $r.log 2>&1
    MARGIN=1e-4 gcd/cert_local.sh $r 1e-2 final > $r.cert.log 2>&1
    pod/py.sh check/expect.py "fast GCD ${L}λ certified" $r/certs/final/cert.json --ref $ref --above $maxrel |
      record gcd $t
  done
}

lane_reference() {
  export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4
  local t
  t=$SECONDS
  pod/py.sh ipm/mirror_match.py --spec $SYM.dense.json --g $SYM.G.c128 --iters 21 --exact-steps \
    --out $OUT/mirror21.json > $OUT/mirror21.log 2>&1
  pod/py.sh check/mirror_ok.py $OUT/mirror21.json | record reference $t
  t=$SECONDS
  $CERT dense-ldos --spec $D1_SPEC --g $D1_G --y $Y1_TIGHT --threads 4 --out $OUT/stored-L1-dense.json \
    > $OUT/stored-L1-dense.log 2>&1
  pod/py.sh check/expect.py "stored 1λ dual, dense-ldos" $OUT/stored-L1-dense.json --ref $REF1 | record reference $t
  t=$SECONDS
  $CERT sparse-ldos --spec $F1.sparse-spec.json --y $Y1_TIGHT --threads 4 --out $OUT/stored-L1-sparse.json \
    > $OUT/stored-L1-sparse.log 2>&1
  pod/py.sh check/expect.py "stored 1λ dual, sparse-ldos" $OUT/stored-L1-sparse.json --ref $REF1 | record reference $t
}

lane_modeconv() {
  local t=$SECONDS
  THREADS=4 MAIN_X0=100 BUILD_PY=pod/py.sh research/modeconv/floor_case.sh $OUT modeconv-t20-d2-t0.1 20 2/3 0.1 1e-9 \
    > $OUT/modeconv.log 2>&1
  pod/py.sh check/expect.py "mode converter 2/3λ floor certified" $OUT/modeconv-t20-d2-t0.1/cert.json --ref $REFMC \
    --trace-verified | record modeconv $t
}

lane_tight & lane_completion & lane_gcd & lane_reference & lane_modeconv &
wait

echo
jq -r '[(if .ok then "pass" else "FAIL" end), .check, (.bound // .worst // .worst_E_inc_rel // "" | tostring),
        "\(.s) s"] | @tsv' "$OUT/results.jsonl" | column -t -s $'\t'
n=$(wc -l < "$OUT/results.jsonl")
bad=$(jq -s 'map(select(.ok | not)) | length' "$OUT/results.jsonl")
echo "$((n - bad)) of $n checks passed in $((SECONDS - T0)) s (expected 11); logs in $OUT"
[ "$bad" -eq 0 ] && [ "$n" -eq 11 ]
