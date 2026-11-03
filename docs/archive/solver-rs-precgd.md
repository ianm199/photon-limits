# PrecGD in solver-rs (ml-systems-tricks #4)

> Archived 2026-11-03 with solver-rs (now archive/solver-rs): its inner L-BFGS stalls on LDOS past 0.5λ (docs/inner-solve-prior-art.md). Current solvers: ipm/, completion/, gcd/ (README.md).

2026-11-02, desktop, $0. Flag `--precgd` (with `--precgd-eta`) in `solver-solve`
and `solver-ldos`; off by default.

## What was tried

The inner L-BFGS takes (VᵀV + ηI)⁻¹ per symmetric block (1/(v² + η) per LP
entry) as its initial inverse Hessian, scaled by sᵀy / yᵀPy. η is
precgd_eta × ‖A(VVᵀ) − b‖ in solver units, recomputed every inner iteration.

Pass condition from the plan: inner iterations fall at least 3× at an
unchanged certified bound, on the low-loss fixtures and on G4 L = 0.5λ, Im χ = 1e-4.

## Result: falsifier fired

| Instance | Run | Outer / inner | Certified bound |
|---|---|---:|---:|
| lowloss-4 (planted 13021.8679) | default tolerance 1e-6 | 27 / 5,165 | 13023.0922 |
| | tolerance 1e-9 | 37 / 10,165 | 13021.8702 |
| | PrecGD η = 1 | 35 / 9,317 | 13021.8696 |
| | PrecGD η = 100 | 36 / 8,451 | 13022.8528 |
| lowloss-3 (planted 1302.96439) | tolerance 1e-9 | 16 / 1,122 | 1302.96442 |
| | PrecGD η = 1 | 15 / 832 | 1302.96560 |
| lowloss-1, -2 | PrecGD, any η | 2–8× more inner | unchanged |
| G4 L0.5 imchi4 (CSDP 1.6538) | baseline, tolerance 1e-9 | 50 / 19,362 | 1.7775 |
| | PrecGD η = 0.01, 1, 100 | 42–44 / 21,000–22,000 | 263–956 (diverged, pinf 29–230) |

- PrecGD does not cut inner iterations on any fixture. Without the sᵀy / yᵀPy
  scaling it was 3–5× worse.
- On G4 it diverges at every η tried.
- The earlier "lowloss-4 stalls 1.2 above the planted value" was the 1e-6
  residual tolerance. At tolerance 1e-9 the plain solver reaches the planted
  value; CSDP stops at the same 13023.09 as the 1e-6 run.
- So the low-loss inner-iteration growth does not come from the
  conditioning of VᵀV. The G4 stall (inner capped at 500, dinf 7.8e-4) is still
  open.

Runs: scratchpad only (not in ledger.jsonl); commands in the solver-rs
history. Reproduce with `solver-solve --sdpa fixtures/lowloss-4.dat-s --meta
fixtures/lowloss-4.json --certifier ../certifier/target/release/certify --precgd`.
