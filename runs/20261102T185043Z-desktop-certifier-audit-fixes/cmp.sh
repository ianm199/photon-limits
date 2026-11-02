#!/usr/bin/env bash
# cmp.sh FILE...: compare old and new certified values as binary64 (raw literal text, %.17g via strtod).
cd .
for f in "$@"; do
  while read -r line; do
    cert=$(jq -r .cert <<<"$line")
    err=$(jq -r '.error // empty' <<<"$line")
    if [ -n "$err" ]; then echo "ERR $cert $err"; continue; fi
    new=$(jq -r .new <<<"$line")
    o=$(grep -o '"certified_objective": [^,]*' "$cert" | head -1 | awk '{print $2}')
    n=$(grep -o '"certified_objective": [^,]*' "$new" | head -1 | awk '{print $2}')
    op=$(grep -o '"certified_physical_bound": [^,]*' "$cert" | head -1 | awk '{print $2}')
    np=$(grep -o '"certified_physical_bound": [^,]*' "$new" | head -1 | awk '{print $2}')
    st=$(jq -r .status "$new")
    same=$(awk -v a="$o" -v b="$n" -v c="$op" -v d="$np" 'BEGIN{ x=sprintf("%.17g",a)==sprintf("%.17g",b); y=sprintf("%.17g",c)==sprintf("%.17g",d); print (x&&y)?"SAME":"DIFF" }')
    echo "$same $st $cert $o $n $op $np"
  done < "$f"
done
