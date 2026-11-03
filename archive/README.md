# archive

Superseded routes. Nothing here runs as part of a current route. Each directory
still runs from its new path, so every certificate it produced can be re-solved as
well as re-certified from its stored dual.

| Directory | Was | What it is, and why it is archived |
|---|---|---|
| solver-rs/ | solver-rs/ | Low-rank Burer–Monteiro ALM solver in Rust. Its inner L-BFGS stalls on LDOS past 0.5λ (docs/inner-solve-prior-art.md), and the tight IPM certifies those sizes (docs/l1-ldos-route.md). Build with `cargo build --release` in this directory. |
| culorads/ | pod/remote, pod/g2a, pod/g3, pod/g4, pod/CONVENTIONS.md | cuLoRADS and cuHALLaR install, solve and certify wrappers for gates G2–G4. The low-rank GPU solvers need `--phase2Tol 1e-10`, a per-run 1000× dual rescale, and ended in "Numerical Error" on all three 1λ G5b runs; the tight IPM and fast GCD replace them. `pod/bounds_pod.sh install` and `solve` still use culorads/remote. |
| g5a/ | pod/g5a | G5a mode-converter scaling: cuLoRADS jobs, solver-rs GPU runs and the null-space polish that certified 1600 px (docs/g5a-stanford-scaling.md). Archived with solver-rs and cuLoRADS. |
| gpu_bench/ | pod/gpu_bench | solver-rs inner-step benchmark across GPU types (docs/gpu-bench-runpod.md). Archived with solver-rs. |
| sparse-ipm/ | sparse-ipm/sparse_ipm.py, proto_ds.py, fit_growth.py, pod.sh | Field-coordinate IPM with dense X, and the dual-scaling prototype. The completion IPM (research/completion) takes the same steps with X stored only on the chordal extension: 19 GB against 49 GB at 3λ, and it certified 4λ on one H100. Dual scaling was refuted at 0.5λ (docs/sparse-ldos-ipm.md). The field operators the completion IPM shares with it are in research/completion/field.py; the instance builder is builder/ldos_field.py and its environment env/sparse.sh. |
