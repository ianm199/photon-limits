#!/usr/bin/env bash
# Regenerates the dashboard's data files from ledger.jsonl, instance metadata,
# solver-rs traces, and the hand-kept JSON beside this script.
set -euo pipefail
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
root="$here/.."
out="$here/out"
mkdir -p "$out"
jq() { nix shell nixpkgs#jq -c jq "$@"; }
NSDP='def nsdp: if (.dims|type) == "object" then (([.dims.n_per_block // [], .dims.block_kind // []] | transpose | map(select(.[1] == "sdp") | .[0]) | max) // ((.dims.block_sizes // []) | map(select(. > 0)) | max)) else ((.dims // []) | map(select(. > 0)) | max) end; def dm: if (.dims|type) == "object" then .dims.m else null end; '

jq -s "$NSDP"'
  [.[] | {key: .name, value: {n_sdp: nsdp, m: dm}}] | from_entries' "$root"/instances/*.json > "$out/.sizes.json"

jq -s --slurpfile sizes "$out/.sizes.json" '
  [to_entries[] | select(.value.type != "pod") | .key as $i | .value |
   (.instance // "") as $inst |
   {id: ($i + 1),
    time: (.time // ""),
    instance: $inst,
    solver: (.solver // ""),
    hardware: ((.hardware // "") | if test("^L4") then "L4 GPU"
                elif test("c8a|cpu-pod") then "CPU pod"
                elif . == "cpu" then "Desktop CPU" else . end),
    status: ((.status // "") | tostring),
    raw_bound: ((.physical_bound // .objective) | if . == null then null else tonumber? end),
    certified_bound: (.certified_bound | if . == null then null else tonumber? end),
    delta: (.delta // null),
    seconds: (.gpu_solve_seconds // .wall_seconds // .solve_seconds // .seconds // null),
    gpu_seconds: (.gpu_solve_seconds // null),
    n_sdp: ($sizes[0][$inst].n_sdp // null),
    run_dir: (.run_dir // "")}]' "$root/ledger.jsonl" > "$out/runs.json"

jq -s '
  [.[] | select(.type == "pod") |
   {instance_id, slot: (.slot // "default"), instance_type,
    launched, terminated, hours, usd}]' "$root/ledger.jsonl" > "$out/pods.json"

jq -s "$NSDP"'
  [.[] | {instance: .name,
          family: (.name | capture("^(?<f>g[0-9]+[a-z]?-[a-z]+)").f // .name),
          n_sdp: nsdp,
          m: dm,
          im_chi: (.formulation.chi // null | if type == "array" then .[1] else . end),
          cert_cost_R: (.formulation.certification_cost_R // null),
          published: (.expected.value // .expected // null | if type == "number" then . else null end)}]' \
  "$root"/instances/*.json > "$out/instances.json"

# Anytime certified bound: every solver-rs run folder with checkpoint certificates and timing.
: > "$out/.anytime.jsonl"
find "$root/archive/solver-rs/runs" -name certify.jsonl | sort | while read -r cert; do
  dir="$(dirname "$cert")"
  [ -f "$dir/timing.jsonl" ] || continue
  run="${dir#"$root/archive/solver-rs/runs/"}"
  inst="$(jq -r '.instance // .sdpa // .input // empty' "$dir/config.json" 2>/dev/null | xargs -r basename | sed 's/\.dat-s$//' || true)"
  jq -c -n --arg run "$run" --arg inst "$inst" \
     --slurpfile c "$cert" --slurpfile t "$dir/timing.jsonl" '
     ($t | map({key: (.iter|tostring), value: (.elapsed_ns / 1e9)}) | from_entries) as $el |
     $c[] | select(.status == "certified") |
     {run: $run, instance: $inst, iter, elapsed_s: ($el[(.iter|tostring)] // null),
      certified_bound, raw_bound: .raw_objective}' >> "$out/.anytime.jsonl"
done
jq -s '[.[] | select(.elapsed_s != null)] | to_entries | map(.value + {id: (.key + 1)})' "$out/.anytime.jsonl" > "$out/anytime.json"

cp "$here/gates.json" "$here/g1_ladder.json" "$here/size_refs.json" "$out/"
rm -f "$out/.sizes.json" "$out/.anytime.jsonl"
ls -l "$out"
