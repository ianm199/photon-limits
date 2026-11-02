Desktop, 2026-11-02, $0. Spectrum of the dual slack S(y) at certified IPM optima, and singular values of the stalled 1560 px solver-rs factor. Used by docs/inner-solve-prior-art.md.

    pod/py.sh <run>/s_spectrum.py $PWD/ipm ipm/specs/ldos-L0p5-imchi2.json instances/dense/g4-ldos-L0p5-imchi4.G.c128 <y>
    pod/py.sh <run>/s_spectrum.py $PWD/ipm ipm/specs/ldos-L1-imchi2.json instances/dense/ldos-L1.G.c128 <y>
    pod/py.sh <run>/s_small_eigs.py $PWD/ipm ipm/specs/ldos-L2-imchi2-k.json instances/dense/ldos-L2.G.c128 <y> 60
    pod/py.sh <run>/s_spectrum_sdpa.py $PWD/ipm instances/<g1 file>.dat-s <y>
    pod/py.sh <run>/v_svals.py <factors>/v_0000NN.npy ...

The y paths are in results.jsonl. Eigenvalues are relative to lambda_max(S). The floor equals the solver's eps shift.
