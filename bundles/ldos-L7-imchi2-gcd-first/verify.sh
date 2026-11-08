#!/usr/bin/env bash
# Re-checks one proof bundle: every input against its sha256 in manifest.json,
# then every check in the manifest, comparing status, certified bound,
# objective and correction with the recorded values.
#
#   bundles/<name>/verify.sh            check; exit 0 when everything matches
#   bundles/<name>/verify.sh --record   run the checks and write their results
#                                       into manifest.json (make_bundle.sh does this)
#
# Large inputs live outside git as <sha256>.<ext>. They are looked up in
# $BUNDLE_BLOBS, then <bundle>/blobs/ (where the bundle's tarball unpacks
# them), then bundles/dist/blobs/.
#
# Tools: CERTIFY (default <repo>/certifier/bin/certify), VERIFY2 (default
# <repo>/verify2/env.sh python3 <repo>/verify2/verify2.py) for SDPA checks, and
# VERIFY2_SPARSE (default: VERIFY2 with verify2.py replaced by sparse_ldos.py) for
# verify2-sparse checks. CERTIFY_THREADS sets --threads for the certifier's
# dense-ldos and sparse-ldos modes and for verify2-sparse; their output does not
# depend on it. Needs bash, jq and sha256sum.
set -euo pipefail

here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
root="${BOUNDS_ROOT:-$(cd "$here/../.." && pwd)}"
manifest="$here/manifest.json"
record=0
[[ "${1:-}" == "--record" ]] && record=1

die() { echo "verify: $*" >&2; exit 2; }
[[ -f "$manifest" ]] || die "no manifest.json in $here"
command -v jq >/dev/null || die "needs jq"

name=$(jq -r .name "$manifest")
echo "bundle $name: $(jq -r .claim.text "$manifest")"

# Locate every input and check its hash.
declare -A path_of
fail=0
while IFS=$'\t' read -r role file sha bytes where; do
  if [[ "$where" == bundle ]]; then
    p="$here/inputs/$file"
  else
    p=""
    blob="$sha.${file##*.}"
    for cand in ${BUNDLE_BLOBS:+"$BUNDLE_BLOBS/$blob"} "$here/blobs/$blob" "$root/bundles/dist/blobs/$blob"; do
      [[ -f "$cand" ]] && { p="$cand"; break; }
    done
    [[ -n "$p" ]] || { echo "  MISSING $role ($file, $bytes bytes, sha256 $sha): unpack the bundle's tarball or set BUNDLE_BLOBS"; fail=1; continue; }
  fi
  got=$(sha256sum "$p" | cut -d' ' -f1)
  if [[ "$got" != "$sha" ]]; then
    echo "  HASH MISMATCH $role: $p has $got, manifest says $sha"; fail=1
  else
    echo "  ok  $role  $sha  $file"
  fi
  path_of[$role]="$p"
done < <(jq -r '.files[] | [.role, .name, .sha256, (.bytes|tostring), .location] | @tsv' "$manifest")
[[ $fail == 0 ]] || { echo "FAIL: inputs"; exit 1; }

certify="${CERTIFY:-$root/certifier/bin/certify}"
verify2="${VERIFY2:-$root/verify2/env.sh python3 $root/verify2/verify2.py}"
verify2_sparse="${VERIFY2_SPARSE:-${verify2%verify2.py}sparse_ldos.py}"
out="$here/outputs"
mkdir -p "$out"

nchecks=$(jq '.checks | length' "$manifest")
for ((k = 0; k < nchecks; k++)); do
  id=$(jq -r ".checks[$k].id" "$manifest")
  tool=$(jq -r ".checks[$k].tool" "$manifest")
  args=()
  while IFS= read -r a; do
    if [[ "$a" =~ ^\{([a-z_]+)\}$ ]]; then
      r="${BASH_REMATCH[1]}"; [[ -n "${path_of[$r]:-}" ]] || die "check $id: no input $r"
      args+=("${path_of[$r]}")
    else
      args+=("$a")
    fi
  done < <(jq -r ".checks[$k].args[]" "$manifest")
  case "$tool" in
    certify)
      if [[ -n "${CERTIFY_THREADS:-}" && ( "${args[0]}" == sparse-ldos || "${args[0]}" == dense-ldos ) ]]; then
        args+=(--threads "$CERTIFY_THREADS")
      fi
      cmd=("$certify" "${args[@]}" --out "$out/$id.json") ;;
    verify2) read -r -a v2 <<< "$verify2"; cmd=("${v2[@]}" "${args[@]}" --out "$out/$id.json") ;;
    verify2-sparse)
      read -r -a v2 <<< "$verify2_sparse"
      [[ -n "${CERTIFY_THREADS:-}" ]] && args+=(--threads "$CERTIFY_THREADS")
      cmd=(env OPENBLAS_NUM_THREADS="${OPENBLAS_NUM_THREADS:-1}" OMP_NUM_THREADS="${OMP_NUM_THREADS:-1}"
           "${v2[@]}" "${args[@]}" --out "$out/$id.json") ;;
    *) die "unknown tool $tool" ;;
  esac
  echo "  run $id: $tool ${args[*]##*/}"
  t0=$(date +%s)
  set +e
  nice -n 10 "${cmd[@]}" > "$out/$id.stdout" 2> "$out/$id.stderr"
  rc=$?
  set -e
  t1=$(date +%s)
  [[ -s "$out/$id.json" ]] || { echo "  FAIL $id: no output (exit $rc); see $out/$id.stderr"; fail=1; continue; }
  got=$(jq -c '{status, certified_physical_bound, certified_objective, correction_applied: .correction.applied}' "$out/$id.json")
  if [[ $record == 1 ]]; then
    src=$(jq -c '{name: .certifier.name, version: .certifier.version, source_sha256: .certifier.source_sha256}' "$out/$id.json")
    tmp=$(mktemp)
    jq --argjson k "$k" --argjson got "$got" --argjson src "$src" --argjson rc "$rc" --argjson s "$((t1 - t0))" \
      '.checks[$k].expect = $got | .checks[$k].exit_code = $rc | .checks[$k].wall_s = $s
       | if $src.source_sha256 != null then .checks[$k].tool_source_sha256 = $src.source_sha256 else . end' \
      "$manifest" > "$tmp" && mv "$tmp" "$manifest"
    mkdir -p "$here/results" && cp "$out/$id.json" "$here/results/$id.json"
    echo "  recorded $id in $((t1 - t0)) s: $got"
  else
    want=$(jq -c ".checks[$k].expect" "$manifest")
    if [[ "$got" == "$want" ]]; then
      echo "  PASS $id in $((t1 - t0)) s: $(jq -r .certified_physical_bound "$out/$id.json") ($(jq -r .status "$out/$id.json"))"
    else
      echo "  FAIL $id: got $got, manifest expects $want"; fail=1
    fi
    # The certifier records the hash of every input it read; they must be the bundle's.
    for h in $(jq -r '(.inputs // {}) | .[]' "$out/$id.json"); do
      jq -e --arg h "$h" '[.files[].sha256] | index($h) != null' "$manifest" >/dev/null \
        || { echo "  FAIL $id: certifier read an input with sha256 $h that the bundle does not list"; fail=1; }
    done
  fi
done

if [[ $fail == 0 ]]; then
  [[ $record == 1 ]] && echo "RECORDED $name" || echo "PASS $name"
else
  echo "FAIL $name"; exit 1
fi
