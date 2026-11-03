#!/usr/bin/env bash
# solver-ldos runs on a CPU pod (BOUNDS_POD_SLOT picks the slot), all jobs concurrently.
#
#   SDPAS="g5b-ldos-L1-imchi2 ..." scripts/pod_ldos.sh setup   # push sources and SDPA files; build
#   JOBS="tag:l_cells:theta:kappa:chi_im:threads:limit[:sdpa[:extra]] ..." scripts/pod_ldos.sh start
#   (extra: per-job flags with commas for spaces, e.g. --rho0,10)
#   scripts/pod_ldos.sh check
# A job with an SDPA name is certified against that file every CERT_EVERY iterations.
set -euo pipefail
HERE=$(cd "$(dirname "$0")/.." && pwd)
BOUNDS=$(cd "$HERE/../.." && pwd)
POD="$BOUNDS/pod/bounds_pod.sh"
STAMP=${STAMP:-$(date -u +%Y%m%dT%H%M%SZ)}
TYPE=${TYPE:-c8a.8xlarge}
CERT_EVERY=${CERT_EVERY:-20}
OPTS=${OPTS:---tol 1e-9 --max-outer 400 --max-inner 3000 --rho-factor 4 --lbfgs-mem 30 --patience 60}

case "${1:-}" in
  setup)
    "$POD" ssh "sudo mkdir -p /workspace && sudo chown ubuntu /workspace && mkdir -p /workspace/in /workspace/runs /workspace/src"
    tar -C "$BOUNDS" -czf /tmp/solver-rs-src.tgz --exclude=target --exclude=target-dev --exclude=runs --exclude=fixtures/green --transform "s,^archive/solver-rs,solver-rs," archive/solver-rs certifier/src certifier/Cargo.toml certifier/Cargo.lock
    files=(/tmp/solver-rs-src.tgz)
    for i in ${SDPAS:-}; do files+=("$BOUNDS/instances/$i.dat-s" "$BOUNDS/instances/$i.json"); done
    "$POD" push "${files[@]}"
    "$POD" ssh 'set -e; cd /workspace/src && tar xzf ../in/solver-rs-src.tgz
      command -v cargo >/dev/null || { curl -sSf https://sh.rustup.rs | sh -s -- -y --profile minimal >/dev/null; }
      . "$HOME/.cargo/env"
      (cd certifier && cargo build --release -q) && (cd solver-rs && cargo build --release -q)
      ls /workspace/in'
    ;;
  start)
    script="set -u"
    for j in ${JOBS:?}; do
      IFS=: read -r tag lc th ka ci thr lim sdpa extra <<<"$j"
      extra=${extra:-}; extra=${extra//,/ }
      P="runs/${STAMP}-${TYPE}-ldos-${tag}-solver-rs"
      cert=""
      [ -n "${sdpa:-}" ] && cert="--sdpa in/$sdpa.dat-s --meta in/$sdpa.json --certifier src/certifier/target/release/certify --certify-every $CERT_EVERY"
      script+="
mkdir -p $P
( timeout $((lim + 900)) src/solver-rs/target/release/solver-ldos --l-cells $lc --theta $th --kappa $ka --chi-im $ci --threads $thr --timed --time-limit $lim $OPTS $extra $cert --out $P > $P/stdout.txt 2> $P/stderr.txt; echo \$? > $P/exit-code ) &"
    done
    script+="
wait
echo done > runs/${STAMP}-ldos-DONE"
    printf '%s\n' "$script" > "/tmp/ldos-${STAMP}.sh"
    "$POD" push "/tmp/ldos-${STAMP}.sh"
    "$POD" ssh "cd /workspace && nohup bash in/ldos-${STAMP}.sh > ldos-${STAMP}.log 2>&1 < /dev/null & sleep 5; ls /workspace/runs"
    ;;
  check)
    "$POD" ssh "cd /workspace/runs; for d in *-ldos-*-solver-rs; do echo \"== \$d\"; [ -f \$d/summary.json ] && jq -c '{status,outer_iters,best_certified}' \$d/summary.json; [ -f \$d/trace.jsonl ] && tail -1 \$d/trace.jsonl | jq -c '{iter,inner_iters,rank,rho,pinf,dinf,predicted_certified}'; [ -f \$d/certify.jsonl ] && jq -sc 'map([.iter,.certified_bound])' \$d/certify.jsonl; tail -1 \$d/stderr.txt; done; ls *ldos-DONE 2>/dev/null; uptime"
    ;;
  *)
    sed -n '2,7p' "$0"; exit 1 ;;
esac
