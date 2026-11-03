# solver-rs: next two steps

> Archived 2026-11-03 with solver-rs (now archive/solver-rs): its inner L-BFGS stalls on LDOS past 0.5λ (docs/inner-solve-prior-art.md). Current solvers: ipm/, completion/, gcd/ (README.md).

The hot-row fix (dc130be) passed its falsifier. Wall time per inner iteration is now mostly on the host: about 18.4 ms on the L40S at n = 3201, against 8.5 ms of device work. docs/archive/gpu-performance-plan.md (368195c) has the measurements behind the order below.

1. **Move the L-BFGS inner loop onto the device.** A device two-loop step measured 0.13 to 0.25 ms, against 5.5 to 7.8 ms on one host thread.
   - Falsifier: the host gap per inner iteration on an H100 stays above 1 ms after the move.
   - Gate: G1 at n = 801 certifies 0.978644 before and after, and the certifier-fixtures bench suite is unchanged.
2. **Use a structured operator.** Each pixel constraint is a row of G, and the dense normalization row is a low-rank Gram matrix, so each inner iteration becomes two fp64 GEMMs.
   - Falsifier: G extracted from the G1 file must match the sparse operator to 1e-13.

After step 2, rerun the three-GPU benchmark with archive/gpu_bench/remote.sh. That run decides whether we move off the L40S.

The 1560 px inner-solve failure, which matches L1, belongs to the inner-solve research agent. Its route lands in docs/l1-ldos-route.md.

## On hold (2026-11-02, evening)

The LDOS frontier moved to a structured interior-point method (docs/l1-ldos-route.md, docs/inner-solve-prior-art.md): the low-rank solver's stall is degeneracy at the optimum, which faster inner steps don't fix. Hold the device-loop and structured-operator work unless the mode converter needs the low-rank solver again.
