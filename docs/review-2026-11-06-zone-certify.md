unsound

Static review only; no numerical code was run. The residual method is mathematically sound, but the unrestricted finite-input and printed-decimal claims have counterexamples below. These do **not** establish that either supplied production number is below its exact dual. `zone_certify.py` matches the copy archived in the b4 run. Line references below use `zc = research/3d/zone_certify.py`, `sz = research/3d/sphere_zones.py`.

1. **High — finite inputs can silently lose the source term: `zc:207–212`.**
   `2*rho0` can overflow to infinity; division then returns finite zero, and the error budget, computed from that zero, misses the entire exact quotient.
   Analytical scalar example: `beta=1`, `U=O=PE=0`, `lam=0`, `g=-2^1023`, `rho0=2^1023`, `mult=2`. Exact `Q=1`, `r=1/2`, hence `D=9/8`; the checker sees `r=0` and certifies a value adjacent to 1.
   This behavior follows from [NumPy's complex division implementation](https://raw.githubusercontent.com/numpy/numpy/v2.3.4/numpy/_core/src/umath/loops.c.src), which forms a reciprocal scale. Checking only the resulting arrays for finiteness would miss it.
   **Fix:** check the denominator itself for positive finiteness, or use a scaled division with an explicit error enclosure. The current builder's fixed `RHO0` is ordinary-sized, so this particular counterexample does not apply to the two production runs.

2. **High for a literal decimal certificate — final serialization can round downward: `zc:61–62,278–280,470`.**
   The `Fraction` comparison and `nextafter` correctly round the **binary64 value** upward. `json.dumps` subsequently emits a shortest round-trip decimal, which need not be at or above that value ([Python float display](https://docs.python.org/3/tutorial/floatingpoint.html)).
   Analytical example using the same scalar setup, now `rho0=1`, `g=-11*2^-28`: `r=11*2^-29`, so `D=1+121*2^-59`. The small rounding budgets leave the returned float at `1+2^-52`, serialized as `1.0000000000000002`; that exact decimal is **below** the exact D.
   Decoding the JSON number back to binary64 recovers the valid binary bound; treating its printed digits as a real upper bound does not. The shortened nine-decimal values in the request likewise require a directed display rule.
   **Fix:** emit an exact hexadecimal/rational value with specified decoding semantics, or an outward decimal string checked against the exact `total`. Test the serialized decimal, not just the in-memory float.

3. **High, conditional — the arithmetic environment is an unchecked precondition: `zc:23–25,51–84,145,208–212`.**
   Full-precision, round-to-nearest binary64 operations with gradual underflow are needed. Denormals-as-zero (DAZ) can erase an input *before* multiplication by a large number; adding `TINY` at the output does not cover that amplification.
   Example: scalar `Q=1`, `g=0`, `rho0=1`, `PE=2^1023`, `l1=2^-1023`, `l2=0`, `mult=2`. Exact `r=-1`, `D=3/2`; DAZ can make both the RHS product and its magnitude budget zero, producing a certificate near 1.
   Merely naming BLAS does not guarantee the assumed arithmetic: reduced-precision or Strassen-like products require different bounds. Complex `abs` also needs a documented error bound; it is not an exact operation.
   **Fix:** state and enforce/record the supported NumPy/BLAS kernels, binary64 dtypes, rounding mode and denormal behavior, including worker threads; bound `hypot`/`sqrt` errors. Assert a dimension range for the `gamma`/`SAFE` proof. Reject unsupported environments or use verified primitives.

4. **Medium — the exact solver instance is rebuilt rather than authenticated: `zc:91–126,432,441–446,469`; `sz:619,641,684–696`.**
   Only multipliers are loaded; U/O/PE/g/beta/rho0 are regenerated through solver routines and only their hash is retained. There is no comparison to the solver's original array bytes. Different library versions, reduction orders or parameters can silently select another exact instance.
   Concrete configuration mismatches: the checker CLI always uses the radiative objective, whereas the solver supports `total`; checker source cutoff defaults to 64, solver cutoff to `max(lmax+32,64)`. A radiative beta can give a smaller D than the intended total-objective instance at the same multipliers.
   This is a provenance limitation, not an underbound of the instance actually rebuilt. The supplied lmax=24/radiative jobs agree on these defaults.
   **Fix:** persist and load the exact arrays plus shapes, dtypes, block identities, multiplicities, zone map and parameters; authenticate the solver/checker instance identically. Expose and verify objective/source settings.

5. **Medium — shared model metadata is trusted beyond the listed arrays: `zc:99–106,255–269`; `sz:139–152,242–262`.**
   Sharing block/overlap/source construction is legitimate when its stored outputs define the model; quadrature, source truncation, normalization or Green-function errors are then model errors, not missing arithmetic allowances.
   But block completeness and `mult` also define the dual: a wrong zero multiplicity suppresses a source contribution in both implementations and the reference. The self-test does not independently validate that metadata or the negative-m symmetry reduction.
   There is a concrete input hole: checker `--weights` has no choices; an unknown string falls through `weight_tensors` to phi-mixing weights while bypassing the explicit `kind == "full"` rejection. Those weights invalidate the stated justification for omitting negative m.
   **Fix:** whitelist supported weights; validate expected blocks and multiplicities and zero sources for unexcited blocks. For claims about the unreduced physical model, independently establish/check the negative-m transformation. This does not invalidate D defined solely on the supplied reduced blocks.

6. **Medium — the self-test can pass without exercising important failures: `zc:347–414`; self-test `trace.jsonl:1–6`.**
   It tests one structured lmax=3/nrad=3 instance (largest block 30), four points on one random ray, and scaled/noisy witnesses at the interior point. It does not test extreme exponents, hidden overflow, DAZ, decimal output, general complex cancellation, tensor/radial variants, or production-sized BLAS blocking.
   Near-wall labels do not establish that the small eigenvalue belongs to an excited block and couples to r; no blockwise residual terms are logged. The scaled-x bounds are extremely loose, so passing them is weak evidence for the small error terms.
   Refusal at every feasible test point is allowed by `r.get("bound_holds", True)`; `zip(mus,lmins)` checks only the visited prefix after refusal, despite the “every block” label. A false summary does not cause a nonzero process exit.
   **Fix:** assert expected certifications/refusals and block coverage, fail the process on test failure, and add targeted offline cases for each primitive, exceptional path, output format, and an excited near-null direction. No such tests were run in this review.

7. **Medium — the reference comparisons discard precision and are not enclosures: `zc:293–344,382,398–409`.**
   60-digit `mpmath` is a useful independent assembly/solve check, not an exact or interval oracle. `mu <= float(lm)` can accept a lower bound slightly above the true eigenvalue; the wrong-witness tests round both quadratic/reference values to float before comparing.
   The ordinary `Dub >= Dex` comparison retains mpmath precision, but still does not test the emitted decimal. Both paths inherit the same instance and multiplicity choices.
   **Fix:** retain high precision in comparisons, use exact/interval or analytically known cases to check inequalities, and compare the serialized result as an exact decimal. Check each local enclosure independently so generous downstream slack cannot conceal a bad primitive.

8. **Low — the displayed Q formula assumes exact Hermitian overlaps: `zc:11`; actual implementations `zc:159–164`, `sz:354`.**
   The implementations use `(L U)^H = U^H L^H`; the docstring writes `U^H L`. Stored quadrature floats need not be exactly Hermitian. The implementation matches `evaluate` even without that assumption, while the literal docstring can denote a different matrix.
   **Fix:** define Q using W and W^H, or explicitly enforce and specify exactly Hermitian stored overlaps.

9. **Informational — assembly and BLAS order checks pass under item 3's assumptions: `zc:139–164,184–188,208–212,228–235`.**
   A direct n-term real dot product has at most one product rounding and n−1 additions on any dependency path, so `gamma_n` covers arbitrary ordering/parenthesization. FMA does not worsen it; ordinary blocked and multithreaded OpenBLAS reductions remain covered. Thread count alone is not a defect ([Boldo et al., §4.6.1](https://doi.org/10.1017/S0962492922000101)).
   For the four-real-product complex multiplication, each component is bounded by `gamma_(n+1) |A||B|`, giving modulus factor `sqrt(2)`. The implemented `2*gamma_(n+2)` and outer `SAFE` cover it; it is not missing. The real scalar dot products in ea/eb need no extra sqrt(2).
   Onehot selection is exact with finite real inputs and gradual underflow. The kron accumulation allowance includes multiplication and accumulation; eL propagates through `eL @ |U|`. Hermitian-part rounding has an explicit component-sum budget, and the constructed Q is exactly Hermitian in round-to-nearest arithmetic.
   The magnitude products are rounded estimates, not themselves upper bounds as `cmatmul`'s wording suggests; callers inflate them. At the recorded dimensions, the factors have substantial slack for their own arithmetic. **Fix:** document the operation-count proof and admissible dimensions rather than relying on “SAFE=2” as a universal theorem.

10. **Informational — Cholesky, norms and quadratic identity checks pass conditionally: `zc:69–77,167–243`.**
    Any finite L gives PSD `L L^H`; its residual proves `lambda_min(Qexact) >= s − dnorm − ||eQ||F − shift_err`. Neither eigvalsh nor successful Cholesky is trusted as a proof. The chosen stored s can be arbitrary; its calculation needs no accuracy guarantee.
    The shift comment should use `u/(1−u)*|H_ii|`, but the implemented `2u` plus `up` covers that. Frobenius norm bounds spectral norm. For k nonnegative squared entries, the lower relative factor is at least `1−ku`; `1+gamma_(k+2)` with the `up` margins covers squaring/summation/sqrt rounding in the stated regime.
    Ordinary gradual-underflow losses are additive: `TINY=2^-1000` greatly exceeds operation-count times `2^-1074` here; adding it before sqrt also covers lost tiny squares. This is different from the DAZ input loss in item 3.
    With exact s=r−Qx, `r^H Q^-1 r = 2Re(r^H x) − x^H Qx + s^H Q^-1 s`. ey covers matvec plus eQ propagation; ea covers dot rounding plus er; eb covers dot rounding plus ey; es covers er+ey and residual subtraction. The norm sum and division by positive mu then give the stated bound for any finite x.
    `Fraction(float)` preserves the exact binary value, accumulation is rational, and the downward mu/upward D conversions are correct for finite representable results ([Fraction documentation](https://docs.python.org/3/library/fractions.html)). **Fix:** retain this structure; separately close exceptional-input and serialization gaps.

11. **Low — exceptional paths usually abort, rather than emit false finite certificates: `zc:171–192,239–240,260,278–280`.**
    NaN mu fails `mu > 0`; NaN/infinity passed to `Fraction`, norm overflow, and an out-of-range rational-to-float conversion generally raise. These are availability/reporting defects, not demonstrated finite underbounds. They do not rescue item 1, whose bad intermediate becomes finite again.
    **Fix:** validate finite inputs/intermediates and positive rho0, catch arithmetic failures into an explicit refusal, and use strict JSON without NaN/Infinity. Do not treat the existing nonstandard Infinity records for refused points as successful certificates.

12. **Informational — dual normalization and production scope: `zc:250–280,450–472`; `sz:349–377,473–474`.**
    Both use the same zone order and `r=-conj(g)/(2*rho0)−(l1−i*l2)PE`. Solver x is `Q^-1 r/2`, followed by `mult*Re(r^H x)/2`; hence the checker correctly uses `1+sum mult*r^H Q^-1 r/4`.
    For the supported tangential/diag model, only m=1 is excited and has mult=2; all m=0,…,lmax blocks are checked. Unexcited blocks contribute zero once Q is PD (PSD would suffice there); omitting their quadratic evaluation is correct. For supported mirror-even weights, the negative-m blocks are related by the angular-basis sign transformation, so their PD conditions duplicate the positive-m ones.
    In each production trace, line 2 refuses the original lam; line 12 reports the best point at backoff_rel=1e-10: b4 `15.834058023491314`, b8 `15.815265831277843`. These concern the saved `lam-certified.npy`, not the original multipliers. Rounding the backoff does not hurt a proof at the resulting stored vector.
    **Fix:** always identify that saved vector/hash and exact instance when quoting the result. No monotonicity argument transfers this certificate to lam0; anchor PSD assumptions and the inaccurate “largest block norm” comment (only m=1 is used) are not needed for certification at the new point.
