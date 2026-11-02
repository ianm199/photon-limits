def track:
  if (.provider // "aws") == "runpod" then "RunPod GPUs"
  elif .slot == null or .slot == "default" or .slot == "smoke" or .slot == "gpu" then "Setup and first GPU runs (G2)"
  elif (.slot|test("^scale|^rd1560")) then "Stanford scaling (G5a)"
  elif (.slot|test("^solver")) then "Rust solver and frontier (G6a)"
  elif .slot == "g3" then "GPU type test (G3)"
  elif .slot == "builder" then "Problem builder"
  elif .slot == "g5b" then "LDOS head-to-head (G5b)"
  elif .slot == "rmath" then "R research"
  elif .slot == "bench" then "Benchmark harness"
  elif .slot == "ldos-l1" then "Inner-solve research"
  elif .slot == "audit" then "Correctness audit"
  else "Other" end;
[.[] | select(.type=="pod") | {track: track, provider: (if (.provider // "aws") == "runpod" then "RunPod" else "AWS" end), usd}]
| group_by(.track) | map({track: .[0].track, provider: .[0].provider, usd: ((map(.usd)|add)*100|round/100)}) | sort_by(-.usd)
