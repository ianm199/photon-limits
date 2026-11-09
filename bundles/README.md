# Proof bundles

A bundle lets anyone re-check one claimed bound with one command. It holds
the exact input files the certificate was computed from, the checkers' output
JSON, and a manifest with the sha256 of every file and the command for every
check.

```
bundles/<name>/verify.sh
```

`verify.sh` hashes every input against the manifest, re-runs each check
(certifier/ and, where it applies, verify2/), and compares the status,
certified physical bound, certified objective and whether a correction was
applied with the recorded values. It also checks that the certifier hashed
exactly the bundle's inputs. Exit code 0 means every check matched.

## Layout

```
bundles/<name>/
  manifest.json        claim, files with sha256, checks with expected results, tool versions
  verify.sh            the checker (identical in every bundle)
  inputs/              inputs up to 1 MiB (in git)
  results/<check>.json each check's output JSON when the bundle was made (in git)
  source/              the original certificate(s) the claim was first reported from
  blobs/               larger inputs, named <sha256>.<ext>, from the bundle's tarball (not in git)
  outputs/             written by verify.sh (not in git)
bundles/dist/blobs/    larger inputs on the machine that made the bundles (not in git)
bundles/dist/<name>.tar.zst   the whole bundle with its large inputs (not in git)
```

`manifest.json` (`photonics-bounds-bundle-v1`):

- `claim`: the number as shown, where it is shown, and what it is.
- `source_certificates`: the certificate the number was first reported from,
  with its certifier source hash. `source_matches` says whether the current
  certifier prints the same bound.
- `files`: role, file name, sha256, size, and whether it ships in git
  (`bundle`) or outside it (`blob`). `origin` is the path in this repository.
- `checks`: tool, arguments (`{role}` expands to that input's path), and the
  expected `status`, `certified_physical_bound`, `certified_objective` and
  `correction_applied`. `tool_source_sha256` is the certifier's own source hash.
- `tools`: the git commit of certifier/ and verify2/ when the bundle was made,
  and whether each tree was clean.

## Re-checking a bundle elsewhere

1. Clone this repository. certifier/bin/certify builds the Rust certifier
   through nix on first use. verify2/env.sh provides verify2's Python.
2. Download `<name>.tar.zst` and unpack it into `bundles/`:
   `tar --zstd -xf <name>.tar.zst -C bundles/`. Bundles with no large
   inputs need no tarball.
3. Run `bundles/<name>/verify.sh`. Set `CERTIFY_THREADS` to limit threads
   (the results do not depend on it), or `CERTIFY`/`VERIFY2` to use other
   builds of the checkers. Checks with tool `verify2-sparse` run
   verify2/sparse_ldos.py: `VERIFY2_SPARSE` overrides it, and by default it is
   `VERIFY2` with `verify2.py` replaced by `sparse_ldos.py`.

Bundles whose inputs are all small re-check from a clone alone.

## Making bundles

`bundles/claims.json` lists every bundle: the claim, the source certificate,
the path of each input, and the checks. `bundles/make_bundle.sh NAME` (or
`--all`) does the following:

- refuses unless every input hashes to a value its source certificates
  recorded, and they recorded nothing else;
- copies small inputs and hard-links large ones into `bundles/dist/blobs/`;
- writes the manifest and runs `verify.sh --record`;
- refuses if a check does not certify.

`--tar` also writes the tarball. `--pack NAME` writes only the tarball of a
bundle that is already built. Inputs are never rebuilt: a bundle exists only
when the bytes the certificate hashed are still on disk.

## The bundles

Values are the certified physical bounds the current checkers print. Every
bundle matched its source certificate's bound when it was made. Times are on
the desktop with 16 threads.

| Bundle | Shown | Certified bound (certifier) | verify2 | Large inputs | verify.sh |
|---|---|---|---|---:|---:|
| ldos-L0p5-imchi2-tight | 1.65 | 1.6465721695572666 | dd: same, margin 3.9e15 | none | 20 s |
| ldos-L1-imchi2-tight | 3.81 | 3.810093995839194 (sparse and dense) | dd: same, margin 2.2e12 | G 41 MB | 25 s |
| ldos-L1-imchi4-princeton | 4.573 | 4.573305135201875 (sparse and dense) | dd: same, margin 2.9e11 | G 41 MB | 25 s |
| ldos-L2-imchi2-tight | 12.69 | 12.693390763829062 | dd: 12.693390763829061, margin 2.6e7 | none | 45 s |
| ldos-L2p5-imchi2-sparse-ipm | 16.92 | 16.918908743836906 | dd: 16.918908743836905, margin 9.5e7 | none | 35 s |
| ldos-L3-imchi2-tight | 20.69 | 20.694912963058635 (dense) | | G 3.3 GB | 4 min, 7 GB |
| ldos-L4-imchi2-completion | 27.60 | 27.60178390307106 | dd: same, margin 2.0e6 | spec 1.1 MB | 80 s on 4 threads |
| ldos-L5-imchi2-gcd | 35.23 | 35.22764478035901 | dd: same, margin 4.0e5 | spec 1.7 MB | 2.5 min on pod threads |
| ldos-L6p5-imchi2-gcd | 48.39 | 48.39282063667613 | dd: same, margin 5.7e5 | spec 2.9 MB, y 1.1 MB | 4 min on pod threads |
| ldos-L7-imchi2-gcd-first | 50.86 | 50.85566361276596 | sparse: same | spec 3.4 MB, y 1.3 MB | 25 s |
| ldos-L7-imchi2-gcd-eps1e-4 | 46.33 | 46.332068545096441 | dd: same, margin 244 | spec 3.4 MB, y 1.3 MB | 6 min on pod threads |
| ldos-L7-imchi2-gcd-eps1e-5 | 43.69 | 43.68692110280283 | dd: same, margin 8.8e3 | spec 3.4 MB, y 1.3 MB | 4.5 min on pod threads |
| ldos-L7-axis-imchi2-completion-eps2e-8 | 43.62 | 43.62300273604818 | dd: same, margin 4.3e3 | spec 3.4 MB, y 1.3 MB | 5.5 min on pod threads |
| ldos-L7-axis-imchi2-completion-eps1e-10 | 43.08 | 43.083377448529426 (corrected y, and the corrected y′ directly) | dd: refused on y′, σ 3.4e-12 against error bound 5.6e-11 (runs/20261108T1706Z-c8a-bund-L281m-eps1e-10-recert); not a bundle check | spec 3.4 MB, y and y′ 1.3 MB each | 3.5 min on pod threads |
| ldos-L10-imchi2-gcd-eps3e-4 | 67.32 | 67.316660354035563 | sparse: same | spec 6.9 MB, y 2.6 MB | 73 s, 10 GB |
| ldos-L10-imchi2-gcd-eps1e-4 | 59.63 | 59.632339585071165 | sparse: same | spec 6.9 MB, y 2.6 MB | 69 s, 10 GB |
| ldos-L10-imchi2-gcd-eps1e-7 | 56.40 | 56.40340288924479 (corrected y, and the corrected y′ directly) | sparse: refused, error bound 3× the shift; dd (separate run, runs/20261108T130111Z-x3d-v2dd-L10): same, margin 19.3 | spec 6.9 MB, y and y′ 2.6 MB each | 13 min on 16 pod threads |
| ldos-L10-axis-imchi2-completion-blend | 55.55 | 55.549856119699826 | dd: refused on the weight 0.05 and 0.1 blends, residual bound 7.1e-10 against σ 6.2e-10 and 3.1e-8 against 1.1e-9 (runs/20261109T0300Z-c8a.16xlarge-negeig, q/008 and q/010); not a bundle check | spec 6.9 MB, y 2.6 MB | 54 s on 24 pod threads |
| ldos-L0p5-imchi4-lowloss | 1.653 | 1.6530915137294482 | SDPA: same | SDPA 58 MB | 4 s |
| ldos-L2-imchi4-lowloss | 205.1 | 205.11629476243178 (dense) | | G 655 MB | 47 s |
| ldos-L3-imchi4-lowloss | 687.2 | 687.1631559922779 (dense) | | G 3.3 GB | 4 min, 7 GB |
| ldos-L10-imchi4-gcd-lnR30 | 3376.67 | 3376.6701341388608 | not run (verify2 refuses every low-loss GCD dual through 7λ) | spec 6.9 MB, y 2.6 MB | 91 s on 60 pod threads |
| ldos-L7-imchi4-gcd | 2395.67 | 2395.670155382079 | dd: refused, residual bound 1.3e-5 against σ 9.1e-12 (`--delay-tol 1e-8`) | spec 3.4 MB, y 1.3 MB | 2 min on 6 pod threads |
| modeconv-60x96 | 0.9786 | 0.97864405155110013 | SDPA: same | SDPA 45 MB | 3 s |
| modeconv-60x96-phase | 0.9771 | 0.97706772598900505 | SDPA: same | SDPA 68 MB | 4 s |
| modeconv-60x96-published-code | 0.979 | 0.97903894795094782 (corrected) | SDPA: 0.9790383848265026 (corrected) | SDPA 45 MB | 4 s |
| modeconv-120x192 | 0.97479 | 0.9747946136319208 | SDPA: same | SDPA 781 MB | 68 s |

"same" means the same binary64 value. SDPA and dd entries are checks inside the bundle; dd is verify2/sparse_ldos.py --residual dd, and its margin is the shift over the error bound. Sparse entries are separate runs of verify2/sparse_ldos.py on the bundle's inputs (verify2/results/sparse_gate.jsonl, about 15 minutes at 10λ); they are not bundle checks. Both checkers correct the
published-code dual's y_nu; verify2's correction margin is smaller, so it
prints the lower bound (verify2/README.md, "Differences from certifier/").
The ladder bundles of the dense G at 1λ, 2λ and 3λ share one G file per size.

The 3λ dense checks exceed the desktop's two-minute budget and need 7 GB, as
the dense certifier does at that size. Their tarballs are 3.3 GB each and are
built on demand with `--pack`.

## Claims that cannot be bundled

These numbers were certified, but some input the certificate hashed is no
longer on disk. Rebuilding it would give different bytes, so no bundle
reproduces the original certificate.

| Claim | Certificate | Missing input | Why |
|---|---|---|---|
| 3λ fast GCD, 20.68942204331695 (README results table) | runs/20261103T0615Z-h100-gcdfast-L3-g-m15k1000/certs/best-m1e-4/cert.json | spec, sha256 b67c8e2e… | Built on the pod and deleted after conversion; a rebuild differs in the 15th digit of `scale` (sparse LU on another CPU) |
| 4λ fast GCD, 27.703615913011568 (README table; showcase "within 0.4% at 4λ") | runs/20261103T0615Z-h100-gcdfast-L4-g-m15k600-eps1e-5/certs/best/cert.json | spec, sha256 f2e10da7… | Same as 3λ fast GCD |
| 4λ tight interior point on one H200, dense, 27.601783938664042 (README table) | runs/20261102T205800Z-H200-l1route-L4-imchi2-eps2e-8-ipm-gpu/cert.json | G, sha256 b20bd852… (10.5 GB) | The 4λ Green's matrix was not kept. The showcase's 27.60 is bundled through the completion interior point (ldos-L4-imchi2-completion) |

Some numbers have several certificates. The bundle uses one whose inputs
exist, and these others cannot be bundled:

- 3λ tight 20.694912953915214 (runs/20261102T190104Z-H100SXM-l1route-L3-imchi2-eps1e-8-ipm-gpu): its spec (2187d2e1…) is gone. The bundle uses 20.694912963058635, which prints as the same 20.694913.
- 2λ low loss 205.11629456644624 (runs/20261102T230016Z-H100SXM-l1route-L2-imchi4-eps1e-12-x1e5-ipm-gpu): its G (a010951f…) is gone. The bundle uses 205.11629476243178.
- 0.5λ low loss 1.6530917779344094 (rmath/results/sf/g4-imchi4-csdp-np.cert.json): its y (d500be58…) is gone. The bundle uses 1.6530915137294482.

The 5λ and 6.5λ GCD inputs were reported deleted
(docs/certifier-sharpening.md, "Re-certification, not run"). The spec.json
and y.npy in their certificate directories hash to the values the certificates
recorded, so they are the originals. Both bundles re-certify to the last digit.

## Open work

- **The 10λ bundles have no verify2-dd bundle check.** They rely on separate
  verify2 runs (sparse_gate.jsonl, and the 10λ ε 1e-7 dd run in
  runs/20261108T130111Z-x3d-v2dd-L10). Adding the `verify2-dd` entry to their
  claims.json checks and re-recording needs a pod: about 13 minutes and
  64 GiB per bundle.
- **verify2 refuses the 7λ axis ε 1e-10 corrected dual.** Its smallest
  positive eigenvalue estimate is 6.8e-12, and the double-double residual
  bound is 5.6e-11 at best. A second check needs a better-conditioned dual or a
  sharper residual.
- **Thin margin at 10λ ε 3e-4 (67.32):** verify2 proves it with a margin of 8
  (shift 6.0e-8, error bound 7.4e-9). The showcase's 59.63 has 109. Before
  calling 67.32 independently checked in public, widen it with a larger
  `--delay-tol` or a triple-double residual (verify2/README.md, Limits).
- **The 3λ dense tarballs are not built:** 3.3 GB each.
  `bundles/make_bundle.sh --pack ldos-L3-imchi2-tight ldos-L3-imchi4-lowloss`
  when publishing; the desktop disk was 97% full on 2026-11-03.
