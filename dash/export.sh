#!/usr/bin/env bash
# Regenerates the dashboard's data files from ledger.jsonl and the hand-kept JSON beside this script.
set -euo pipefail
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
root="$here/.."
out="$here/out"
mkdir -p "$out"
nix shell nixpkgs#jq -c jq -s '
  [to_entries[] | select(.value.type != "pod") | .key as $i | .value |
   {id: ($i + 1),
    time: (.time // ""),
    instance: (.instance // ""),
    solver: (.solver // ""),
    hardware: ((.hardware // "") | if test("^L4") then "L4 GPU"
                elif test("c8a|cpu-pod") then "CPU pod"
                elif . == "cpu" then "Desktop CPU" else . end),
    status: ((.status // "") | tostring),
    certified_bound: (.certified_bound | if . == null then null else tonumber? end),
    gpu_seconds: (.gpu_solve_seconds // null),
    run_dir: (.run_dir // "")}]' "$root/ledger.jsonl" > "$out/runs.json"
nix shell nixpkgs#jq -c jq -s '
  [.[] | select(.type == "pod") |
   {instance_id, slot: (.slot // "default"), instance_type,
    launched, terminated, hours, usd}]' "$root/ledger.jsonl" > "$out/pods.json"
cp "$here/gates.json" "$here/g1_ladder.json" "$out/"
ls -l "$out"
