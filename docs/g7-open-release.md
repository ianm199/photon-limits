# G7: an open toolkit that turns money into bounds

## Goal

Publish an open-source toolkit for computing and proving photonic performance
bounds at scale. A group that wants a bigger or tighter bound should get it by
spending more compute, not by rebuilding the solver, the checker, or the cloud
tooling.

The field lists scale as its first open problem (Miller and Monticone, arXiv
2605.24738). The published groups scaled the cheap methods as far as their
tools allowed and stopped. This project's edge is engineering: GPU solvers, an
independent checker, and runs that report progress every minute. That edge only
matters to the field if others can use it.

## What the release contains

- **Problem builders.** The LDOS emitter (arXiv 2504.10469) and the Stanford
  mode converter (arXiv 2204.05243), each anchored to its published values,
  with a documented format so a new device can be added.
- **Solvers with a cost dial.** The tight per-pixel interior-point method on
  one or more GPUs, and the few-constraint method with a configurable number
  of constraints. The constraint count sets the tradeoff between cost and
  tightness.
- **The checker.** The Rust certifier in dense and sparse modes, plus the
  independent second checker. It accepts any solver's output, so groups can
  check results from their own code.
- **A cost table.** Measured time, memory, and dollars per size and method on
  named hardware, so a user can pick a budget and know what bound it buys.
- **Cloud tooling.** Self-deleting pods, a spend ledger, live progress
  traces, and run directories that record every input and output.
- **Open problem files and results.** Every instance and certificate behind a
  published number, so anyone can re-check it.

## Default route and the upgrade path

The project runs the cheap route by default: Princeton's few-constraint
method at about 200 constraints for large 2D bounds, with the tight
interior-point method as the ruler, for low loss, and for a first coarse 3D
device. The release keeps every dial exposed, so a group with a larger budget
can turn it up without new code:

- **Constraint count** in the few-constraint method, from 10 up to the full
  per-pixel count.
- **Tight interior point on more or bigger GPUs**, with the multi-GPU path and
  hardware notes (H100/H200, MI300X, B200 with emulated fp64) in the cost
  table.
- **3D resolution**, from a coarse 40 nm grid to finer ones, with memory and
  cost per step listed for each.

## Done when

- Someone outside the project installs it, runs a published case end to end
  on rented hardware, and gets the same proven bound.
- The README answers "I have $X: what is the largest bound I can prove?" from
  measured numbers.
- Each claimed result traces to a run directory and a certificate the checker
  accepts.

## Not in scope yet

- A hosted service. The release is code and data that people run themselves.
- Fabrication constraints inside the bound, which remain an open research
  problem.
