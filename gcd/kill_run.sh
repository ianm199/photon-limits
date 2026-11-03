#!/usr/bin/env bash
# kill_run.sh L TAG : stop the GCD process, its cert loop and any proof for run gcd-L<L>-imchi1e-2-<TAG>
pat="gcd-L$1-imchi1e-2-$2"
for pid in $(ps -eo pid,args | awk -v p="$pat" 'index($0, p) && ($2 ~ /python|bash|certify|time/) {print $1}'); do
  [ "$pid" != "$$" ] && kill "$pid" 2>/dev/null && echo "killed $pid"
done
