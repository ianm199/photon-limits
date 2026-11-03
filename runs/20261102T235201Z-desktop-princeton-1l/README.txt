Princeton Fig. 2a 1λ check (docs/correctness-audit.md, "Follow-up 2"). Desktop runs, each capped near 2 min.
- gcd_L0p5.jsonl: dolphindes 759ef85 GCD (LDOS_gcd notebook settings, HS metric, dense QCQP) at L = 0.5λ, chi 5+1e-4j, d 0.2λ,
  every dual evaluation eigen-checked: 1031 evals, 0 indefinite, final eta 1.684189 (figure reads 1.687).
  The "below_pixel" count in its summary compares against the 1λ value and means nothing at 0.5λ.
- gcd_L1_hs.jsonl/.log: the same at 1λ, stopped by the 300 s timeout after 1254 evals (Cholesky PD at every one,
  lambda_min 1e-8 to 4e-6, lowest eta 35.76). The full run is the pod run gcd-L1-hs.
- ipm-L0p5-r40: control rebuild (audit/ldos_spec_knobs.py, lnR -30) of 0.5λ: eta 1.65309 (certified 1.6530915).
- ipm-L1-r20: 1λ at λ/20, 200 iterations, not converged: primal 5.881, dual 5.993 (well above 4.5733).
Pod runs (c8a.16xlarge, slot princeton, $1.76): runs/20261103T001722Z-c8a.16xlarge-princeton-1l-* (first pass,
default IPM start; d9 converged, the rest stalled or were killed, see their README.txt) and
runs/20261103T002922Z-c8a.16xlarge-princeton-1l-*-x1e5 (reruns with --x0 1e5 --s0 1e3 --dstall 1e-10, all converged).
- ipm-L0p5-{d9,L19,rechi4,imchi1e-3}: 0.5λ with one change (x0 1e5, s0 1e3): eta 1.58215 (d 9 cells), 1.61931 (19-cell design),
  1.53829 (Re chi 4), 1.65249 (Im chi 1e-3); stated setup 1.6530915.
