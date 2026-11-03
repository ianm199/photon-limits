# Overnight plan, 2026-11-03

Ian approved going deep on the memory-wall result (`docs/ml-systems-tricks.md`,
commit 8216c7a) overnight, with a little more budget if justified. The ledger
ceiling for the night is $180 (HANDOFF "Rules").

## Owners

- `ipm/`: the speed session until its 4λ H200 check ends (pod deadline
  06:40Z) and its commit lands. Then the memory-wall work owns it.
- `gcd/`: the fast-GCD session.
- `research/memory/`: the memory-wall work.

## Order of work, falsifier first at each step

1. **Completion IPM for real, on the CPU.** Store X only on the chordal
   extension, use the maximum-determinant completion, work in field
   coordinates, and add a primal-drift guard. Gate: certify 0.5λ, 1λ
   (3.8100940) and 2λ (12.693391) with iteration counts within about 30% of
   the dense IPM. Then measure memory and time per iteration against the
   dense IPM and project 4λ and 7λ.
2. **Mirror symmetry in the GPU IPM**, behind a flag. Gate: iterate-match
   checks plus certified odd-cell instances at 1λ and 2λ. Then time 3λ on one
   H100.
3. **If both pass:** port the completion IPM's Schur build and Cholesky to one
   GPU and run 4λ (exact 27.601784) end to end. Only then consider 7λ on one
   80 GB GPU.

## Limits

- $25 of pods for this work. Stop and report before the $180 ceiling.
- Self-deleting pods, a warm worker, cached instances, iterate-match checks,
  traces every 60 s, no blocking wait loops.
- No 8-GPU, multi-node or H200 runs.
- Commit path-limited as Ian, with no co-author trailer. Don't push.

## Queued after this

The repo cleanup (status table, flag rule, archive dead routes, one builder,
a 2-minute check script), structured for the eventual open-source libraries
(G7). It starts once `ipm/`, `gcd/` and `research/memory/` are quiet.
