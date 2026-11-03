# research/memory: memory-wall falsifiers for the tight LDOS IPM

Prototypes behind docs/ml-systems-tricks.md. They import ipm/ldos_ipm.py and
do not edit it. Desktop runs only; each run stays under 2 minutes (the long
ones resume from `state.npz` in chunks).

| Script | Question | Environment |
|---|---|---|
| path_spectra.py | Is X, or X − μS⁻¹, low rank along the HKM path? | pod/py.sh |
| mirror_check.py | Is an instance, or a dual y, invariant under the design-row mirror? | pod/py.sh |
| sym_ipm.py | Mirror-reduced two-block HKM; `symmetrize` writes the mirror-averaged instance | pod/py.sh |
| chordal_fill.py | Chordal fill of the design-field pattern, 1λ to 10λ | sparse-ipm/run.sh (CHOLMOD) |
| completion_ipm.py | Dense emulation of an SDPA-C style completion IPM in field coordinates | sparse-ipm/run.sh |

## Rebuilding the instances

`inst/` holds the binaries (gitignored). Rebuild them from the repo root with
2–4 BLAS threads:

    pod/py.sh builder/ldos_g.py --L-cells 21 --imchi 1e-2 --out research/memory/inst --name sym-L21 --kappa-for 1e-2
    pod/py.sh ipm/make_spec.py --src research/memory/inst/sym-L21.spec.json --imchi 1e-2 \
        --kappa 663.4175741762443 --out research/memory/inst/sym-L21-imchi2.dense.json
    pod/py.sh research/memory/sym_ipm.py symmetrize --spec research/memory/inst/sym-L21-imchi2.dense.json \
        --g research/memory/inst/sym-L21.G.c128 --out research/memory/inst --name symavg-L21-imchi2

The same with `--L-cells 41` and κ 1337.8408527603092 gives the 1.025λ
instance. `--L-cells 30` and κ 834.9376485537708, without `symmetrize`, give
the 0.75λ instance of the completion test. The κ values are the builder's
θ = 0 rule, printed by `ldos_g.py --kappa-for`.

## Runs

    pod/py.sh research/memory/sym_ipm.py sym --spec research/memory/inst/symavg-L41-imchi2.dense.json \
        --g research/memory/inst/symavg-L41-imchi2.G.c128 --out RUN --time-limit 100 [--resume --max-iter 300]
    certifier/bin/certify dense-ldos --spec research/memory/inst/symavg-L41-imchi2.dense.json \
        --g research/memory/inst/symavg-L41-imchi2.G.c128 --y RUN/y.npy --threads 4

Run directories: runs/20261103T0100Z-desktop-memory-pathspectra-L0p5,
runs/20261103T0130Z-desktop-memory-sym-L21-{full,sym},
runs/20261103T0140Z-desktop-memory-sym-L41-{full,sym},
runs/20261103T0150Z-desktop-memory-chordal-fill.jsonl,
runs/20261103T0200Z-desktop-memory-completion-L0p5,
runs/20261103T0215Z-desktop-memory-{dense,completion}-L30.
