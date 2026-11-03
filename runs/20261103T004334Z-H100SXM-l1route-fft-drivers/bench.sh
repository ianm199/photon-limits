#!/usr/bin/env bash
# Pod side: 3λ timing bursts. bench.sh TAG ITERS variant...   (variants: old fft dense fftlow)
set -u
cd /workspace
TAG=$1 IT=$2; shift 2
while pgrep -f "ldos_ipm_gpu" > /dev/null; do sleep 2; done
for v in "$@"; do
  P=runs/$(date -u +%Y%m%dT%H%M%SZ)-H100SXM-l1route-fft-L3-timing-$TAG-$v
  mkdir -p $P
  case $v in old) py=src/ipm/ldos_ipm_gpu_before.py; extra="";; dense) py=src/ipm/ldos_ipm_gpu.py; extra="--gop dense";;
    fft) py=src/ipm/ldos_ipm_gpu.py; extra="";; fftlow) py=src/ipm/ldos_ipm_gpu.py; extra="--lowmem";; esac
  echo "{\"solver\": \"$py\", \"predicted_s\": $((IT * 10 + 60)), \"max_iter\": $IT, \"args\": \"--eps 1e-8 $extra\"}" > $P/config.json
  PYTHONUNBUFFERED=1 timeout 600 /workspace/venv/bin/python -I $py --device gpu --spec in/dense/ldos-L3-imchi2-timing.json --g in/dense/ldos-L3.G.c128 --out $P --eps 1e-8 --max-iter $IT $extra > $P/stdout.txt 2> $P/stderr.txt
  echo "$v $(tail -n +2 $P/trace.jsonl | jq -s -c '[.[] | .iter_s]') $(tail -2 $P/trace.jsonl | head -1 | jq -c .phase_s) $(head -1 $P/trace.jsonl | jq -c '{lr_rank,setup_s,kmul_rel_err}')"
done
