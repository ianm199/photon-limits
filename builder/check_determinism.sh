#!/usr/bin/env bash
# Builds every instance twice into fresh temporary directories and checks that
# both builds and the committed metadata agree byte for byte (sha256).
# Usage: builder/env.sh builder/check_determinism.sh
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
root="$(dirname "$here")"
a="$(mktemp -d)"; b="$(mktemp -d)"
trap 'rm -rf "$a" "$b"' EXIT
python3 "$here/build.py" --out "$a" >/dev/null
python3 "$here/build_g4.py" --out "$a" >/dev/null
python3 "$here/build.py" --out "$b" >/dev/null
python3 "$here/build_g4.py" --out "$b" >/dev/null
status=0
for f in "$a"/*.dat-s; do
  n="$(basename "$f" .dat-s)"
  ha="$(sha256sum "$f" | cut -d' ' -f1)"
  hb="$(sha256sum "$b/$n.dat-s" | cut -d' ' -f1)"
  hm="$(python3 -c "import json,sys; print(json.load(open(sys.argv[1]))['sha256'])" "$root/instances/$n.json")"
  if [[ "$ha" == "$hb" && "$ha" == "$hm" ]]; then
    echo "OK   $n $ha"
  else
    echo "FAIL $n build1=$ha build2=$hb metadata=$hm"; status=1
  fi
done
exit $status
