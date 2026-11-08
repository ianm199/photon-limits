# pod: short-lived cloud machines, a spend ledger and live progress

## Public API

    BOUNDS_POD_SLOT=NAME pod/bounds_pod.sh up [instance-type] [ttl-min]    # AWS
    BOUNDS_POD_SLOT=NAME pod/runpod_pod.sh up [gpu-type-id] [ttl-min]      # Runpod
    ... ssh [cmd] | push FILES | pull | status | check | down
    pod/watch.sh [--once] [slot...]

Every pod deletes itself at its TTL. `up` refuses when the ledger total plus the TTL
cost of every live pod would pass CAP_USD. `down` writes one line to ledger.jsonl.
`pull` copies the pod's runs/ into runs/. watch.sh prints one status line per live
run every 60 s from each run's trace.jsonl and config.json (`predicted_s`).

## Configuration

| Variable | Default | Meaning |
|---|---|---|
| BOUNDS_POD_SLOT | default | Independent pod name; state in pod/.secrets (gitignored) |
| CAP_USD, MAX_PODS | 200, 8 | Spend cap over the ledger, live pod limit |
| BOUNDS_AWS_PROFILE, AWS_REGION | sandbox, us-east-1 | AWS profile and region (bounds_pod.sh); an inherited AWS_PROFILE is ignored, and each pod keeps the profile it was launched with |
| BOUNDS_POD_OWNER | git user.email | Owner tag on AWS resources |
| RUNPOD_API_KEY_FILE | ~/.config/runpod/api_key | Runpod key, read on every call and passed to curl on a pipe |
| MIN_RAM_GB, GPU_COUNT | 8, 1 | Runpod: least container RAM per GPU a host must offer, and GPUs per pod (prices and the cap check scale with the count) |

## Files

| File | Role |
|---|---|
| bounds_pod.sh | AWS EC2 lifecycle; `install` and `solve` drive the archived cuLoRADS route |
| runpod_pod.sh | Runpod lifecycle with an on-pod TTL timer |
| watch.sh | Live status lines for every run on every pod |
| prices.json | Hourly prices used for the cap check and ledger lines |
| py.sh | Desktop Python (numpy, scipy, h5py) through nix |
