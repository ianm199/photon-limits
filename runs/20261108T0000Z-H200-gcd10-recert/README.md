Re-certification of the 10λ fast-GCD duals of runs/20261104T0550Z-desktop-shift-selection
(spec and y there), on the Runpod H200 pod of slot twod, 2026-11-08.

- cert.json: `certify sparse-ldos --threads 16` built from branch certifier-underflow at d5b92407
  (source sha256 82cb6753…), on the raw GCD dual y. Certified through the correction.
- y_corr.npy: y with y_nu replaced by the certificate's y_nu_corrected (mk_ycorr in the session
  scratch: one assignment, checked against y_nu_raw).
- cert-ycorr.json: the same build on y_corr.npy; certified with no correction.
- e7-it25/v2.*: verify2/sparse_ldos.py on y_corr.npy, 16 threads; refused (error bound 5.8e-9
  against shift 1.89e-9; inertia count equal to the allowed number).

docs/2d-10lambda-2026-11-07.md has the review and the table.
