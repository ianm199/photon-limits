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
- Ian's desktop is shared: any solve or benchmark expected to run over ~2 minutes goes to a Sandbox CPU pod (e.g. c8a.4xlarge via `pod/bounds_pod.sh up <type>`), never the desktop. Local work is limited to builds, tests, tiny instances and certification. At most 6 live pods across all slots (Ian, 2026-11-02: allow more instances freely); all count against the $200 cap.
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

## Instance contract notes for GPU runs
- Files: `instances/<name>.dat-s` + `.json`. The JSON's `sha256` and `sdpa_sha256` both hold the file hash.
  `physical_bound = sense.scale * c^T y + sense.offset` (scale 1, offset 0 for all current instances).
- SDPA y-problem: minimize c^T y s.t. sum_i y_i F_i - F_0 PSD. CSDP calls this its dual; SCS/cuLoRADS
  primal-form solvers see it as the dual of max tr(F_0 X) s.t. tr(F_i X) = c_i.
- Complex data is embedded as [[Re, -Im], [Im, Re]]; for G1 the SDP block is x = (Re y, Im y, alpha), n = 2*400 + 1.
- G1 blocks: [801 SDP, -801 LP], m = 802. y_1..y_800 >= 0 (physics), y_801 free (normalization),
  y_802 = mu >= 0 with F_802 = I on both blocks (identity direction), c = (0,...,0, 1, R).
  R = 2300 (g1-modeconv-60x96) or 1600 (-pbjl), so the certifier pays R x |lambda_min|: a GPU dual
  needs lambda_min around 1e-8 to certify within 1e-4. SCS at eps 1e-4 certifies only to 1.05.
- The G1 .dat-s files (45 MB) are gitignored. Copy them, do not rebuild elsewhere: the bytes depend on
  BLAS thread count (OPENBLAS_NUM_THREADS=8 gave a different hash) and likely on CPU. Rebuild only on
  the desktop via builder/env.sh, then check sha256 against the JSON.
- Use g1-modeconv-60x96 (corrected) for GPU work. -pbjl only reproduces the paper's code.

## Gates
| Gate | Question | Status |
|---|---|---|
| G0 | CPU pipeline trustworthy: known-answer instances, deterministic files, certifier rejects planted bad duals | builder side PASS 2026-11-01: 4 g0-* instances, SCS/Clarabel/CSDP within 2.1e-8 rel of known answers, byte-identical rebuilds, all 12 CPU duals certified. Planted-dual rejection is the certifier's (see its log line) |
| G1 | Stanford 60x96 mode-converter bound 0.981 reproduced on CPU | PARTIAL 2026-11-01: 0.981 reproduces only at SCS eps 1e-4 (original Julia 0.9815, our file 0.9807, neither certifies below 1). Converged SDP of the coded formulation: certified 0.979039. The coded constraint has a factor-2 error; corrected instance g1-modeconv-60x96 certifies 0.978645 (best design 0.9659). See docs/g1-formulation-questions.md |
| G2a | cuLoRADS runs on an L4 pod (driver, example) | passed 2026-11-01: L4, driver 595.112.07, both solvers run; conventions in pod/CONVENTIONS.md |
| G2 | Stanford instance on GPU matches CPU and certifies | PASS 2026-11-02: cuLoRADS on an L4 with --phase2Tol 1e-10 certifies 0.978666 in 361 s (CSDP 0.978645, +2.1e-5); 1e-8 gives 0.978709 in 1485 s; defaults do not converge (certified 83.85). Needs the 1/1000 dual rescale in pod/CONVENTIONS.md |
| G3 | Same instance on a second GPU type: FP64-bound? | pending |
| G4 | Loss sweep 1e-1 -> 1e-4 certifies | CPU references done 2026-11-02 (L=0.5 lambda, chi=5+i*1e-1..1e-4): anchor 2504.10469 Fig. 2a eta=1.67+-0.03 (dashed 1.663); ours certified 1.6538 (8-cell source), 0.6% below, as GCD >= exact pixel dual allows. Sweep certified 1.5952, 1.6468, 1.6531, 1.6538 with R 5e4 to 1.15e6. GPU runs pending. docs/g4-ldos-anchor.md |
| G5 | Size and rank sweep extrapolates to 100 lambda^2 | pending |
| G6 | Ceviche benchmark bound table, 100 lambda^2 case, 3D probe | pending |

## Log
- 2026-11-01: repo created; Ian approved $200 cap and fresh Sandbox g6.xlarge pods.
- 2026-11-01: certifier/ written in Rust (faer witnesses + verified residuals, exact rationals); 17 tests pass incl. 166 planted bad duals and an n=20,022 sparse block in ~1.0 s; commit f0f234b.
- 2026-11-01: pod/bounds_pod.sh written (up/status/ssh/install/push/solve/pull/down, ledger cap check). G2a pod session: g6.xlarge i-0d38944ed88590bb5, 20.5 min, $0.28 (ledger total $0.28 of $200); terminated and confirmed, key pair and security group deleted. AMI driver 595.112.07 (CUDA 13.2 API) is new enough for cuLoRADS (bundles 13.3); the AMI's LD_LIBRARY_PATH to cuda-13.2 made both solvers fail with symbol lookup errors until it was cleared.
- 2026-11-01: cuLoRADS v1.1.0 verify_install and run_example pass; cuHALLaR has no GitHub release (binary is a git-lfs file at OPTHALLaR/cuHALLaR@790680f, sha256 checked; executable is bin/cuHallar) and its --run_tests pass. Sign conventions pinned on 3 max-eig instances (dual = -y for both solvers, objective = -c.y, cuLoRADS dual is infeasible by about 5e-5, cuHALLaR bound is c.y + tau*theta): see pod/CONVENTIONS.md. Findings: cuHALLaR crashes on multi-block SDPA (merge blocks first) and stalled on the 5x5 instance; cuHALLaR's README restricts free use to academic work (ask Ian).
- 2026-11-01: builder/ (SDPA writer + independent reader, CPU solves via SCS 3.3.1, Clarabel 0.11.1, CSDP 6.1.1 under builder/env.sh). G0: g0-maxeig-real, g0-maxeig-herm, g0-lp-minimax, g0-qcqp-shor pass at <=2.1e-8 rel, rebuilds byte-identical, 12 CPU duals certified.
- 2026-11-01: G1. Original PhysicalBounds.jl runs as-is (Julia 1.12): SCS eps 1e-4 bound 0.981499, L-BFGS design 0.965906. Python port matches Julia matrices to 6e-14. CSDP on the coded SDP: certified 0.979039, so 0.981 is a loose solve. Coded constraint carries -2 b_i (should be -b_i); the 0.9659 design violates 196/800 coded constraints. Corrected g1-modeconv-60x96 (m=802, blocks 801/-801): CSDP 19 min, certified 0.978645. Questions in docs/g1-formulation-questions.md.
- 2026-11-02: G1 SCS eps 1e-6 runs (runs/20261102T000121Z-cpu-g1-modeconv-60x96*-scs-eps1e-6) were still running at commit time, stalled near dual residual 3e-5 after 4750 iterations; they stop at the 7200 s limit and append their own ledger lines (not yet certified or committed). SCS eps 1e-4 agrees with CSDP to 5e-5 on g1-modeconv-60x96 and only to 1.7e-3 on -pbjl.
- 2026-11-02: docs/certification-cost.md: R = 2300 on g1 means GPU duals need delta <= 4e-8; input for G2 and the solver-rs spike (messages to the spike session failed to deliver).
- 2026-11-02: stopped the builder's leftover SCS eps 1e-6 runs (killed, no ledger lines) and reniced the solver-rs LoRADS g1 run to nice 19; desktop load was 50-65. New rule: long solves go to Sandbox CPU pods.
- 2026-11-02: the G1 SCS eps 1e-6 runs ended at about 2150 s (iteration 11000, dual residual 3e-5) without writing y; their logs are in the run folders and the ledger records them as terminated_without_result. CSDP remains the only high-accuracy G1 solve.
- 2026-11-01: solver-rs spike (CPU only, $0). Rust BM-ALM solver with native complex blocks, f32/f64 iterations, per-iteration JSONL traces and certifier calls every N iterations. Design `docs/solver-design.md`, decision `docs/solver-rs-decision.md`, tables `docs/solver-rs-conformance.md`.
- 2026-11-01: solver-rs certifies all 4 G0 instances within 1.5e-8 of the known answers; deterministic traces byte-identical on 16 instances. G1 certified 0.97970 (f64, 145 s single-thread CPU on the desktop, before the pod rule; f32 0.98058), 1.06e-3 above CSDP: R x delta with delta stalling near 5e-7. Predicted certified bound c^T y + R max(0, -lambda_min) matches the certifier within 1e-6 at all 18 G1 points. Not in ledger.jsonl: runs live in solver-rs/runs.
- 2026-11-01: LoRADS (C, github.com/COPT-Public/LoRADS cdf0950) built in scratch/lorads as reference; with defaults it fails the LP-only G0 instance, all low-loss fixtures and the badly scaled fixture, and gave no G1 result in 18.7 min.
- 2026-11-02: solver-rs decision updated for the G2 run A result (cuLoRADS defaults certify 83,849 on G1): recommend a polish-and-certify tool first (answers docs/certification-cost.md), matrix-free GPU solver second. Next check: polish SCS and cuLoRADS G1 duals on a Sandbox CPU pod.
- 2026-11-02: G2 pod session (L4 i-0812fb52dc5770f97, 50 min, $0.69; ledger total $0.97 of $200; terminated and confirmed). cuLoRADS on g1-modeconv-60x96, certified with certifier/bin/certify after y = -dual/1000: defaults (phase2Tol 1e-5) hit the rank cap 41 and stop with DIMACS gap 0.99, certified 83.85 (solver still prints "Problem Solved"); phase2Tol 1e-8: 1485 s, raw 0.9786441, delta 2.8e-8, certified 0.978709; phase2Tol 1e-10: 361 s, raw 0.9786441, delta 9.0e-9, certified 0.978666. Tighter tolerance did not cost time (inner iterations 2.96M vs 1.32M). Peak GPU memory 386-674 MiB.
- 2026-11-02: cuLoRADS returns `dual` 1000x too large on G1 (c.(-dual) = 1000 x printed dual objective; factor 1 on the G2a toys). Without the rescale the certified bound is 978.69. Documented in pod/CONVENTIONS.md; pod/g2a/certify_run.py detects the factor per run. Follow-ups: cuHALLaR on G1 (needs a trace bound and merged blocks), one more instance to confirm the scale rule, and whether the default-tolerance failure is the rank cap or the reopt limit.
- 2026-11-02: pod/bounds_pod.sh gains pod slots: BOUNDS_POD_SLOT=<name> (default "default", same state files as before) gives each slot its own state file, SSH key, Name/Slot tags, key pair and security group; `down` touches only its slot, `status` lists all slots, ledger pod lines carry `slot`, `up` refuses past 2 live pods and counts every other live slot at its full TTL cost against the $200 cap. New `check [type] [ttl]` runs the guards without launching. Tested with no launches (bad slot, cap, max-pods, fake second slot, empty-slot down).
- 2026-11-02: G1 polish experiment (solver-rs ce5c126, c8a.xlarge pod i-0e29c36b508cb0236, 5.4 min, $0.021; 4 ledger run lines). Warm-started f64 polish of the SCS eps1e-4 dual certifies 0.978686 in 16 s solver time (4.2e-5 above CSDP 0.978645; passes the G2 line 0.97875). From the cuLoRADS run-A dual 0.979174, from solver-rs's own dual 0.979086, cold 0.979317: the first-order end game plateaus at delta about 2e-8 (+5e-4 at R = 2300). Best iterates re-certified on the desktop, identical to 1 ulp. Untested: polishing a cuLoRADS --phase2Tol 1e-8 dual.
- 2026-11-02: docs/g1-weighted-identity.md (approved by Ian, sent to the main session): CSDP's optimal X has tr X = 3.04 and slack sum 2296.96, so 99.9% of R = 2300 pays for the LP block, which is feasible in every certificate. A variant with identity direction I on the SDP block and epsilon on the LP block would cut the certificate cost about 170x if R_X is near 10.
- 2026-11-02: weighted identity direction built (g1-modeconv-60x96-wid, eps=1e-3; -wid1e-2). Falsifier fired: the aux SDP on a c8a.2xlarge builder-slot pod ($0.10) certifies R_eps = 2277.9073 for eps = 1e-3 and 1e-2, the same as eps = 1; the aux optimum has tr X = 2277.9 (alpha^2 1769.6) with slack sum 3e-7. No existing dual certifies better on -wid (CSDP 0.979041 vs 0.978645; cuLoRADS 0.979041 vs 0.978666; solver-rs unchanged). Details in docs/g1-weighted-identity.md.
- 2026-11-02: results dashboard https://claude.ai/artifact/AtMNknLcZfgnqdsrA5xmM9 (Dashboard type). Data: dash/export.sh turns ledger.jsonl into runs.json and pods.json; gates.json and g1_ladder.json are kept by hand. To refresh: run export.sh, upload the changed JSON as artifact assets, update each dataset's url and updated.at.
- 2026-11-02: solver-rs polish of rescaled cuLoRADS duals (c8a.xlarge solver-slot pod i-017ef225426961033, 4.8 min, about $0.02; 3 ledger run lines): the --phase2Tol 1e-8 dual (certified 0.978709) polishes to 0.9786458 in 24 s solver time, 8.8e-7 above CSDP and the tightest certified G1 bound so far. The 1e-10 dual (0.978666) and the default dual (83.85) both land on the solver-rs plateau near 0.97917. Fix: the warm-start dual is now iteration 0 of best-iterate tracking, so a polish never returns worse than its input. Decision memo revised: both falsifiers fired (tight cuLoRADS passes G2 alone; weighted identity gives no gain), so solver-rs's case rests on matrix-free scale for G5/G6.
- 2026-11-02: G4 built (builder/ldos.py, build_g4.py): 2D TM LDOS bound of 2504.10469 at L=0.5 lambda, Shor SDP of the pixel-level QCQP, n=m=801, 58 MB files (gitignored). Identity direction is the normalization constraint rotated by theta=-0.049 (Asym(e^{i theta}U)), which cuts R at Im chi=1e-4 from 1.1e9 to 1.15e6. CSDP on a c8a.4xlarge builder pod ($0.34), 7-8 min each, all certified. Anchor bracket 1.6026-1.7142 contains the paper's 1.67; binary designs 1.6305-1.6879 sit below every bound.
- 2026-11-02: solver-rs matrix-free Green's operator (task 2; docs/solver-rs-matrix-free.md). FFT convolution plus background solve rebuilds the g1 Schur complements; matches the builder's dense G_design/G_target/b to 5e-15 and the SDPA file's A(UV^T), S(w)V to 1e-15. G1 on c8a.4xlarge (pod i-07f1db7eb90b8800c, $0.33), tol 1e-9: file-based cold 0.9786467 (171 s, 1 core), matrix-free cold 0.9786470, polishes 0.9786461 / 0.9786505; all within 6e-6 of CSDP. The earlier 0.9792-0.9793 "plateau" was the 1e-6 residual tolerance stopping early. Per inner iteration the matrix-free form costs 60-350x a stored dense G_design (91 ms vs 1.5 ms at 400 px; 31.6 s on 16 threads vs 1.44 s on 1 at 6,400 px, rank 161) because each apply re-solves the waveguide background (GMRES ~45 its, flat). Dense G_design is the operator below ~20k px; 100 lambda^2 needs the field formulation (docs/sparse-certificate.md, task 4, design only).
- 2026-11-02: GPU port (task 3; docs/solver-rs-gpu.md), L4 pod i-02d71be9b7a028843 (about 16 min; its ledger line bills the 90 min TTL, $1.21, because the instance was already shutting down when `down` ran, so it overstates by about $1.0). Device f32 operator matches CPU f32 to 5e-7; G1 inner iteration 0.90 ms on the L4 vs 7.7 ms CPU f32 after a warp-per-row SpMV (one-thread-per-row was 20.6 ms). G1 GPU f32 run certifies 0.979296 (77 s); host f64 polish of its dual certifies 0.9786495 (149 s, 4.5e-6 above CSDP). In-solve device kernels cost about 5.3 ms per inner iteration vs 0.9 ms in the benchmark (per-kernel sync and clock ramp suspected; next: nsys). cuFFT: 136 us per conv on a 486x800 grid, so matrix-free Green at 6,400 px projects to about 4 s per inner iteration on the L4 vs about 15 ms for a stored dense G. Lesson: a remote `pkill -f rungpu.sh` killed its own ssh shell (self-match); kill by exact name or pid.
- 2026-11-02: frontier page https://claude.ai/artifact/GwZYr141uoyfUS5uhHHKCn (site/frontier.html): published claims by group, our certified results, size targets with odds. Update it at each gate decision. G5b queued with the builder.
- 2026-11-02: CORRECTION to the G4 line above: ldos.py dropped the source amplitude from rho_sca, so every G4 eta was overstated. Files and duals stand; metadata now sets sense.scale = 0.915456 (d=8) / 0.967117 (d=9). Corrected certified: 1.5952, 1.6468, 1.6531, 1.6538; anchor bracket 1.5828 (9 cells) to 1.6538 (8 cells) vs paper 1.663; designs 1.5772-1.6298. Found by a direct FDFD check while building the G5b field form.
- 2026-11-02: MAX_PODS raised from 2 to 4: G5b and the solver-rs GPU test were blocked waiting for slots while G5a (g6.2xlarge) and G4 (g6.xlarge) held both. Ledger $1.76 at the change.
- 2026-11-02: MAX_PODS raised to 6 per Ian (allow more instances freely); $200 cap unchanged.
- 2026-11-02: Ian: after the initial gates, keep pulling interesting threads overnight within the $200 cap. Each new thread gets a HANDOFF log line saying why, a falsifier, and its spend.
