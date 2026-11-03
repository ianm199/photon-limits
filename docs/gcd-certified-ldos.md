# Certified LDOS bounds to 7λ from Princeton's dual method (2026-11-02)

We now have certified LDOS bounds at 6.5λ and 7λ, Im χ = 1e-2. Princeton's
largest published size is 6λ. The duals come from dolphindes (Princeton's
generalized constraint descent, GCD), and `certify sparse-ldos` proves each one
on our instance with no identity correction. Every number below re-certifies
bit for bit on the desktop with the pinned certifier (source_sha256
6478382b…).

## Results

The instance is the builder's G4/G5b convention: λ/40, 20 PML cells with
R = 1e-8, a 20-cell margin, the source 8 cells from the square on design row
L/2, and χ = 5 + 0.01i. We built it in field form with
gcd/make_spec_and_y.py. "Margin" is the certifier's proven shift over its
proof error. "Solve" is the GCD wall time along the warm-start chain that
produced the dual, on shared 32-vCPU pods.

| L | Pixels | Certified η | Gap above our IPM value | ε | Margin | Solve | Certify | $ (approx.) |
|---|---:|---:|---|---:|---:|---|---|---:|
| 1λ | 1,600 | **3.8759908** | +0.0659 (+1.7%) over 3.8100940 | 0 | 62,000× | 225 s | 0.9 s | 1.1 for 1λ and 2λ together |
| 2λ | 6,400 | **13.648049** | +0.955 (+7.5%) over 12.693391 | 0 | 2.2× | 21 min | 2.3 s | (above) |
| 2λ | 6,400 | 14.247506 | +1.554 (+12.2%) | 1e-4 | 600× | +2 min warm | 2.0 s | (above) |
| 4λ | 25,600 | **28.868136** | none (no IPM value) | 1e-5 | 1.05× | 65 min | 7.6 s | 1.4 |
| 5λ | 40,000 | **35.227645** | none | 1e-5 | 1.21× | 137 min | 24 s | 2.7 |
| 6.5λ | 67,600 | **48.392821** | none | 1e-4 | 2.7× | 138 min | 38 s | 2.7 |
| 7λ | 78,400 | **50.855664** | none | 1e-4 | 1.5× | 178 min | 46 s | 4.7 |

- **Sanity checks pass.** At 1λ and 2λ the certified values sit above the
  interior-point values (3.8100940 and 12.693391), as a dual from a smaller
  multiplier family must.
- **The 1λ dual is cross-checked.** With κ remapped to 1100, dense-ldos
  certifies 3.8759908484976303 against sparse-ldos's 3.8759908484976244,
  using the builder's G. The conversion and the field-form instance therefore
  agree with the Green's-form instance.
- **The bounds are loose by a few percent, set by GCD.** With 10 generalized
  constraints, GCD at 1λ stopped 7% above the optimum after 100 iterations.
  With 30 constraints it stopped 1.7% above. At 6.5λ and 7λ each iteration
  still lowered η by about 1% when the pods stopped.
- **Spend: about $12.5.** Pod gcd ran 4.12 h and gcd2 ran 3.13 h, both
  c8a.8xlarge at $1.72/hr. The per-size $ above split each pod's cost by the
  runs it carried.

## How the multipliers become a certificate

dolphindes adds λ_k C_k to its Lagrangian. For a diagonal projector d this is
C_d = −W Re Σ_j conj(d_j) conj(P_j) ℓ_j, with W = h² and the objective in
LDOS units. Our F(y) carries Re and Im of conj(P_j)ℓ_j with P scaled by
`scale`, and the objective is (η − 1)/scale. Matching the two Lagrangians
gives the following:

- the pixel multipliers are a_j = W Re d_j / (vac · scale³) and
  b_j = W Im d_j / (vac · scale³), where d = Σ_k λ_k diag(P_k);
- the normalization multiplier is y_m = (η_D − 1)/(scale · κ) · (1 + margin).

The 1λ certificate reproduces the GCD value to 9 digits with no correction,
so the map is exact.

## What it took to make GCD duals certifiable

1. **Strict feasibility from an ε-shifted objective.**
   - The problem: from 4λ up, raw GCD duals sit too close to the PSD boundary.
     The certifier's shift reached only 3e-9 to 5e-9, against a proof error of
     8e-9 to 3e-7.
   - Raising y_m does not fix this. Its F_ν mostly lifts the s entry. The
     certifier's own correction search either crawls (17 min at 7λ) or
     overshoots: one 5λ checkpoint certified at 270,580.
   - The fix: solve with the objective plus ε W‖P‖² (A0 = −εI in dolphindes'
     dense P basis). Every dual point then has Z ⪰ εW·I.
   - ε = 1e-5 sufficed to 5λ. At 7λ it left the shift unchanged at 4.5e-9,
     and ε = 1e-4 raised it to 2.2e-8.
   - The cost at 2λ: +4.4% for ε = 1e-4 and +51% for ε = 1e-3.
2. **Warm starts.** Each ε run starts from the previous run's combined
   multiplier diagonal. It is added as a third projector after [I, −iI] and
   reproduces the old bound at the first iteration.
3. **Setup speedup.** dolphindes' `get_GaaInv` solved A⁻¹B for every
   design column. Only the columns next to the background are nonzero, so
   gcd_run.py solves those alone: the same matrix to 1.6e-14
   (gcd/test_gaainv.py), and setup at 7λ drops to 19 s. It is adapted with
   attribution (gcd/DOLPHINDES_LICENSE).

## Margins are thin at large L

- The margin over proof error at the headline certificates is 1.05× to 2.7×
  from 4λ to 7λ. The certifier agent measured 300× at 0.5λ and 13× at 2λ.
- The proof error depends on β and on the dual. At 7λ it ranges from 8e-9 to
  4e-6 across β values for one dual.
- A run at 10λ, or at Im χ 1e-4, will need either a larger ε (cost grows
  with ‖P*‖²) or a smaller proof error. The certifier owners should look at
  two things:
  - why one dual's proof error spreads 500× across β;
  - why the y_m correction is the only repair direction when κ is large.
    gcd/make_spec_and_y.py uses κ = 1e11, which makes F_ν nearly pure s.

## Not done

- Im χ 1e-4. GCD is slower there, and the margin problem will be worse.
- Tighter duals. GCD had not converged at 4λ and above.
- The ledger. The AWS SSO token expired mid-run. The pods were shut down from
  inside at 00:56:40Z, and their state files record that TERMINATE_TIME.
  `BOUNDS_POD_SLOT=gcd pod/bounds_pod.sh down` and the same for gcd2, run
  after an SSO login, write the ledger lines at the true end time and delete
  the key pairs and security groups.

## Files

- gcd/gcd_run.py (GCD runner with checkpoints, ε and warm start),
  gcd/make_spec_and_y.py (instance and dual conversion), gcd/cert_loop.sh,
  gcd/launch.sh, gcd/restart_eps.sh, gcd/kill_run.sh, gcd/test_gaainv.py.
- dolphindes 0.2.2 at git 759ef85ab2a29c628a4481619f7b52aff583a50f (MIT,
  gcd/DOLPHINDES_LICENSE).
- Runs: runs/20261102T204900Z-c8a.8xlarge-gcd-ldos (1λ, 2λ, 4λ, 7λ) and
  runs/20261102T204900Z-c8a.8xlarge-gcd2-ldos (5λ, 6.5λ). Each `certs/<tag>`
  holds cert.json and cert.err, plus cert-head.json for the desktop
  re-certification. The headline certificates keep spec.json and y.npy.
