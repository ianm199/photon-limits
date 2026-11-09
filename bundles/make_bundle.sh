#!/usr/bin/env bash
# Builds proof bundles from bundles/claims.json.
#
#   bundles/make_bundle.sh NAME...        build these bundles
#   bundles/make_bundle.sh --all          build every bundle in claims.json
#   bundles/make_bundle.sh --tar NAME...  also write bundles/dist/NAME.tar.zst
#   bundles/make_bundle.sh --pack NAME... only write the tarballs of built bundles
#
# For each bundle it checks that every input file hashes to a value the source
# certificate recorded (and that the certificate recorded nothing else), copies
# files up to 1 MiB into bundles/NAME/inputs/, hard-links larger ones into
# bundles/dist/blobs/<sha256>.<ext>, writes manifest.json and verify.sh, and runs
# verify.sh --record to store the current checkers' results.
# Run from anywhere; paths in claims.json are relative to the bounds directory.
set -euo pipefail

root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
claims="$root/bundles/claims.json"
dist="$root/bundles/dist"
small_max=$((1024 * 1024))

die() { echo "make_bundle: $*" >&2; exit 2; }

tar=0
pack_only=0
names=()
for a in "$@"; do
  case "$a" in
    --tar) tar=1 ;;
    --pack) pack_only=1 ;;
    --all) mapfile -t names < <(jq -r '.bundles[].name' "$claims") ;;
    -*) die "unknown option $a" ;;
    *) names+=("$a") ;;
  esac
done
[[ ${#names[@]} -gt 0 ]] || die "usage: make_bundle.sh [--tar] (--all | NAME...)"

cd "$root"
# Away from a git checkout (on a pod), TOOLS_GIT gives "certifier_commit certifier_clean verify2_commit
# verify2_clean" as recorded on the machine that holds the repository.
if [[ -n "${TOOLS_GIT:-}" ]]; then
  read -r certifier_commit certifier_clean verify2_commit verify2_clean <<< "$TOOLS_GIT"
else
  certifier_commit=$(git log -1 --format=%H -- certifier/)
  certifier_clean=$([[ -z "$(git status --porcelain -- certifier/)" ]] && echo true || echo false)
  verify2_commit=$(git log -1 --format=%H -- verify2/)
  verify2_clean=$([[ -z "$(git status --porcelain -- verify2/)" ]] && echo true || echo false)
fi

# Writes bundles/dist/NAME.tar.zst: the bundle's tracked files plus its large
# inputs under NAME/blobs/, so it unpacks into bundles/ ready for verify.sh.
pack() {
  local name="$1" dir="$root/bundles/$1" stage sha ext
  [[ -f "$dir/manifest.json" ]] || die "$name has no manifest; build it first"
  stage=$(mktemp -d "$dist/.stage.XXXXXX")
  mkdir -p "$stage/$name/blobs"
  (cd "$root/bundles" && tar --exclude="$name/outputs" --exclude="$name/blobs" -cf - "$name") | tar -xf - -C "$stage"
  while IFS=$'\t' read -r sha ext; do
    ln "$dist/blobs/$sha.$ext" "$stage/$name/blobs/$sha.$ext" 2>/dev/null || cp "$dist/blobs/$sha.$ext" "$stage/$name/blobs/$sha.$ext"
  done < <(jq -r '.files[] | select(.location == "blob") | [.sha256, (.name | split(".") | last)] | @tsv' "$dir/manifest.json")
  tar --zstd -cf "$dist/$name.tar.zst" -C "$stage" "$name"
  rm -rf "$stage"
  echo "  tarball $dist/$name.tar.zst ($(stat -c %s "$dist/$name.tar.zst") bytes, sha256 $(sha256sum "$dist/$name.tar.zst" | cut -d' ' -f1))"
}

build() {
  local name="$1"
  local entry
  entry=$(jq -c --arg n "$name" '.bundles[] | select(.name == $n)' "$claims")
  [[ -n "$entry" ]] || die "$name is not in claims.json"
  local dir="$root/bundles/$name"
  echo "== $name"

  # Hashes the source certificates recorded for their inputs.
  local certs want
  certs=$(jq -r '[.source_cert] + [(.also_certs // {})[]] | .[]' <<< "$entry")
  want=$(for c in $certs; do [[ -f "$c" ]] || die "$name: missing certificate $c"; jq -r '.inputs[]' "$c"; done | sort -u)

  local files_json="[]" have=""
  local role src sha bytes ext fname where
  while IFS=$'\t' read -r role src; do
    [[ -f "$src" ]] || die "$name: missing input $role $src"
    sha=$(sha256sum "$src" | cut -d' ' -f1)
    bytes=$(stat -c %s "$src")
    grep -qx "$sha" <<< "$want" || die "$name: $role $src (sha256 $sha) is not an input of $certs"
    have+="$sha"$'\n'
    ext="${src##*.}"
    fname="$role.$ext"
    if (( bytes <= small_max )); then where=bundle; else where=blob; fi
    files_json=$(jq -c --arg r "$role" --arg f "$fname" --arg s "$sha" --argjson b "$bytes" \
      --arg w "$where" --arg o "$src" '. + [{role: $r, name: $f, sha256: $s, bytes: $b, location: $w, origin: $o}]' <<< "$files_json")
  done < <(jq -r '.files | to_entries[] | [.key, .value] | @tsv' <<< "$entry")
  local h
  for h in $want; do
    grep -qx "$h" <<< "$have" || die "$name: the certificates hashed an input ($h) that claims.json does not list"
  done

  rm -rf "$dir"
  mkdir -p "$dir/inputs" "$dir/source" "$dist/blobs"
  while IFS=$'\t' read -r fname src sha where; do
    if [[ "$where" == bundle ]]; then
      cp "$src" "$dir/inputs/$fname"
    elif [[ ! -f "$dist/blobs/$sha.${fname##*.}" ]]; then
      ln "$src" "$dist/blobs/$sha.${fname##*.}" 2>/dev/null || cp "$src" "$dist/blobs/$sha.${fname##*.}"
    fi
  done < <(jq -r '.[] | [.name, .origin, .sha256, .location] | @tsv' <<< "$files_json")

  local sources="[]" c base
  for c in $certs; do
    base="source/$(echo "$c" | tr '/' '_')"
    cp "$c" "$dir/$base"
    sources=$(jq -c --arg p "$c" --arg b "$base" --slurpfile j "$c" \
      '. + [{path: $p, copy: $b, status: $j[0].status, certified_physical_bound: $j[0].certified_physical_bound,
             certifier_source_sha256: ($j[0].certifier.source_sha256 // null)}]' <<< "$sources")
  done

  jq -n --argjson e "$entry" --argjson files "$files_json" --argjson sources "$sources" \
    --arg cc "$certifier_commit" --argjson cclean "$certifier_clean" \
    --arg vc "$verify2_commit" --argjson vclean "$verify2_clean" \
    --arg created "$(date -u +%Y-%m-%dT%H:%M:%SZ)" --arg host "$(hostname)" '
    {format: "photonics-bounds-bundle-v1",
     name: $e.name,
     claim: {text: $e.claim, shown: $e.shown, where: $e.where},
     source_certificates: $sources,
     files: $files,
     checks: [$e.checks[] | {id, tool, args}],
     tools: {certifier: {git_commit: $cc, tree_clean: $cclean, command: "certifier/bin/certify"},
             verify2: {git_commit: $vc, tree_clean: $vclean, command: "verify2/env.sh python3 verify2/verify2.py",
                       sparse_command: "verify2/env.sh python3 verify2/sparse_ldos.py"}},
     created: $created, host: $host}' > "$dir/manifest.json"
  cp "$root/bundles/verify.sh" "$dir/verify.sh"
  chmod +x "$dir/verify.sh"

  "$dir/verify.sh" --record

  # Say whether the current checkers reproduce the source certificate's bound.
  local tmp
  tmp=$(mktemp)
  jq '.source_matches = ((.checks[0].expect.certified_physical_bound) == (.source_certificates[0].certified_physical_bound))' \
    "$dir/manifest.json" > "$tmp" && mv "$tmp" "$dir/manifest.json"
  jq -r '"  source certificate \(.source_certificates[0].certified_physical_bound), now \(.checks[0].expect.certified_physical_bound) (same: \(.source_matches))"' "$dir/manifest.json"
  jq -e 'all(.checks[]; .expect.status == "certified")' "$dir/manifest.json" >/dev/null \
    || die "$name: a check did not certify; see $dir/outputs/"

  if [[ $tar == 1 ]]; then pack "$name"; fi
}

for n in "${names[@]}"; do
  if [[ $pack_only == 1 ]]; then pack "$n"; else build "$n"; fi
done
