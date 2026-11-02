#!/usr/bin/env bash
# make_aux.sh IN.dat-s M NSDP OUT.dat-s: the trace-bound SDP of a G1 file for
# verify2. Drops row nu = M and the old F_0, makes F_nu the new F_0, and
# removes LP position M-1 (row nu's own slack). Blocks [NSDP, -(M-1)] become
# [NSDP, -(M-2)]. A z with sum z_i F_i - F_0 PSD here proves
# tr(F_nu X) <= c^T z over the instance without row nu.
set -euo pipefail
in=$1; m=$2; nsdp=$3; out=$4
awk -v m="$m" -v nsdp="$nsdp" '
/^["*]/ && hdr==0 {next}
{ hdr=1; n++ }
n==1 { print "\"trace-bound SDP: rows 1.." m-1 ", F_0 = F_" m " without LP position " m-1; print m-1; next }
n==2 { print 2; next }
n==3 { print nsdp " -" m-2; next }
n==4 { s=$1; for (i=2;i<=m-1;i++) s=s" "$i; print s; next }
{ if ($1==0) next
  if ($1==m) { if ($2==2 && $3==m-1) next; $1=0; print; next }
  if ($2==2 && ($3>m-2||$4>m-2)) { print "unexpected LP entry: " $0 > "/dev/stderr"; exit 1 }
  print }' "$in" > "$out"
