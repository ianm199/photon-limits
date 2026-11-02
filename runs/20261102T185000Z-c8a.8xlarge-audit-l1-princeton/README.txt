Correctness audit, Princeton 1 lambda consistency (slot audit, c8a.8xlarge, 34 min, $0.98).
- ipm-lnR30/: the 1 lambda, Im chi 1e-4 instance rebuilt from audit/ldos_forward.py with dolphindes' PML
  (lnR = -30) and solved with ipm/ldos_ipm.py: eta 4.573307 (dual), 4.573286 (primal).
- dolph.jsonl: dolphindes 0.2.2 (git 759ef85) pixel-level dual by Newton iterative splitting
  (dolph_run.py, the LDOS_gcd notebook recipe): notebook case chi 4+1e-4j L 0.5 d 0.1 -> 1.5328753 (notebook prints 1.5328761);
  chi 5+1e-4j d 0.2: L 0.5 eta 1.655647, L 1.0 eta 4.595511.
