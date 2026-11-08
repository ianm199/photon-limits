Merged-master re-certification of the 7λ axis tight dual (completion IPM, ε 1e-10,
field-sym-L281-imchi2; y_best.npy of runs/20261105T0148Z-H100-completion-L281m-eps1e-10), on the
AWS c8a.16xlarge pod of slot bund, 2026-11-08. Certifier built from master (source sha256 82cb6753…);
verify2 at d7e4e7d6. inputs.sha256 has the spec and y hashes.

- cert.json: `certify sparse-ldos --threads 16` on the raw dual. Certified 43.083377448529426 through
  the correction (t 1.2292861705648361e-7, σ 7.48e-13, error bound 6.10e-13), the same value and
  correction as the branch build 4278f5f1. 2.4 min, 5.7 GB.
- y_corr_k1.npy: y_best with y_nu set to the certificate's y_nu_corrected 0.04179077678349216 (the last
  entry; the only change). cert-ycorr-k1.json certifies it directly to the same value with no correction.
- v2dd-k1.*: `verify2/sparse_ldos.py --residual dd --threads 16` on y_corr_k1. Refused: σ 3.41e-12
  (half the Lanczos estimate 6.81e-12) against a residual bound of 5.55e-11. The computed residual
  alone is 2.48e-11. 5.6 min, 3.5 GB.
- v2dd-k1-dt1e-4.*: the same with `--delay-tol 1e-4 --delay-rounds 6`. Refused, residual bound 1.01e-8.
  v2dd-k1-dt1e-3.* is the same with `--delay-tol 1e-3`; it was stopped after 22 minutes in its first
  delay round.
- y_nu raised further, by 10 t and 100 t (cert-ycorr-k10, cert-ycorr-k100, v2dd-k10, v2dd-k100): the
  certifier refuses both (one negative pivot too many even after its own correction search), so F(y)
  on null(L) is not monotone in y_nu here. Their y files were not kept; each is y_best with
  y_nu = y_nu_raw + k t.

verify2 proves a shift σ only when σ exceeds its residual bound, 5.6e-11 at best on this witness.
This dual's smallest positive eigenvalue estimate is 6.8e-12, so it stays a one-checker result. bundles/ldos-L7-axis-imchi2-completion-eps1e-10
bundles the two certifier checks.
