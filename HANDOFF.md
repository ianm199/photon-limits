# Photonic bounds on GPU: handoff

Goal: certified performance bounds for photonic design problems, computed with GPU
low-rank SDP solvers (cuLoRADS, cuHALLaR), checked by an independent fp64 certifier.
Background: ../reports/Photonics agent research opportunities.md (rank 1, section 3).

## Rules
- GPU spend cap: $200 total. Track every pod in ledger.jsonl. Ask Ian before exceeding.
- Pods: a sandbox AWS account (profile `sandbox`), fresh short-lived instances via pod/bounds_pod.sh,
  tagged Project=photonics-bounds, self-terminating TTL, no IAM roles. One pod at a time.
  Run `pod/bounds_pod.sh status` after every session.
- Do not touch other GPU hosts in the account.
- Only certified numbers are reported. Uncertified runs say "not certified".
- certifier/ is written independently of builder/ and solver code; solver work must not edit it.
- No emails, issues or comments to people. Draft them in docs/ for Ian.

## Layout
- builder/     instance builder (photonics problem -> SDPA .dat-s + metadata JSON) and CPU reference solves
- certifier/   independent fp64 certifier (SDPA file + dual vector -> certified bound)
- pod/         GPU pod lifecycle and solver runner
- instances/   generated .dat-s files + .json metadata, content-hashed
- runs/        one folder per run: <timestamp>-<hardware>-<instance>-<solver>
- ledger.jsonl one line per run: instance hash, solver, hardware, status, bound, certified bound, $ spent

## Certifier
Certifier: certifier/ at research-notes commit f0f234b, source_sha256 1e3cb43e7cf8756372696fd099d6310d8961800f0cc773dea5d029a1cb866c7e (reported in every result as certifier.source_sha256). Run `certifier/bin/certify --sdpa X.dat-s --meta X.json --y Y`; see certifier/README.md for the metadata schema and the guarantee.

## Gates
| Gate | Question | Status |
|---|---|---|
| G0 | CPU pipeline trustworthy: known-answer instances, deterministic files, certifier rejects planted bad duals | pending |
| G1 | Stanford 60x96 mode-converter bound 0.981 reproduced on CPU | pending |
| G2a | cuLoRADS runs on an L4 pod (driver, example) | passed 2026-11-01: L4, driver 595.112.07, both solvers run; conventions in pod/CONVENTIONS.md |
| G2 | Stanford instance on GPU matches CPU and certifies | pending |
| G3 | Same instance on a second GPU type: FP64-bound? | pending |
| G4 | Loss sweep 1e-1 -> 1e-4 certifies | pending |
| G5 | Size and rank sweep extrapolates to 100 lambda^2 | pending |
| G6 | Ceviche benchmark bound table, 100 lambda^2 case, 3D probe | pending |

## Log
- 2026-11-01: repo created; Ian approved $200 cap and fresh Sandbox g6.xlarge pods.
- 2026-11-01: certifier/ written in Rust (faer witnesses + verified residuals, exact rationals); 17 tests pass incl. 166 planted bad duals and an n=20,022 sparse block in ~1.0 s; commit f0f234b.
- 2026-11-01: pod/bounds_pod.sh written (up/status/ssh/install/push/solve/pull/down, ledger cap check). G2a pod session: g6.xlarge i-0d38944ed88590bb5, 20.5 min, $0.28 (ledger total $0.28 of $200); terminated and confirmed, key pair and security group deleted. AMI driver 595.112.07 (CUDA 13.2 API) is new enough for cuLoRADS (bundles 13.3); the AMI's LD_LIBRARY_PATH to cuda-13.2 made both solvers fail with symbol lookup errors until it was cleared.
- 2026-11-01: cuLoRADS v1.1.0 verify_install and run_example pass; cuHALLaR has no GitHub release (binary is a git-lfs file at OPTHALLaR/cuHALLaR@790680f, sha256 checked; executable is bin/cuHallar) and its --run_tests pass. Sign conventions pinned on 3 max-eig instances (dual = -y for both solvers, objective = -c.y, cuLoRADS dual is infeasible by about 5e-5, cuHALLaR bound is c.y + tau*theta): see pod/CONVENTIONS.md. Findings: cuHALLaR crashes on multi-block SDPA (merge blocks first) and stalled on the 5x5 instance; cuHALLaR's README restricts free use to academic work (ask Ian).
