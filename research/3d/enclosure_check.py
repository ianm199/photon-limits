"""Floating diagnostics for derivation-2026-11-08-enclosures.md; NOT a certificate.

Default: base (lmax=8, nrad=16), auxiliary (12, 32), m=1, one thread.
JSONL goes only to stdout. Imports do not write bytecode or call module emitters.
--lmax/--nrad describe the BASE; --aux-* describe its finite complement probe.
--tails-only skips the dense auxiliary Q, useful for pod coupling-tail ladders.
All angular tail Grams use Parseval, so they include infinitely many orders.
Their evaluation, the Cholesky factor, and the K quadrature are floating point.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import sys
import time

for _key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
             "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[_key] = "1"
sys.dont_write_bytecode = True
# This directory contains select.py; load SciPy with the standard-library select.
HERE = Path(__file__).resolve().parent
sys.path = [p for p in sys.path if Path(p).resolve() != HERE]

import numpy as np
import scipy.linalg as sla
sys.path.insert(0, str(HERE))
import zone_certify as zc
import sphere_bound as sb

ROOT = Path(__file__).resolve().parents[2]
DEFAULT_LAM = ROOT / "runs/20261106T221835Z-x3d-xfer-n64-to-n128-edge/lam-certified.npy"
# Rounded seed is a new witness: its endpoint margin is recomputed, never assumed.
TAU = [0.01966, 0.01966, 0.01981, 0.02033, 0.02148, 0.02535,
       0.02819, 0.03633, 0.04339, 0.05118, 0.06021, 0.06236,
       0.06308, 0.06709, 0.08776, 0.11379, 0.11960]
T0 = time.perf_counter()


def emit(case, **kw):
    print(json.dumps(zc._strict(dict(case=case, arithmetic="float64_not_enclosed",
                                    wall_s=time.perf_counter() - T0, **kw)),
                     allow_nan=False), flush=True)


def herm(a):
    return (a + a.conj().T) / 2


def extreme(a, largest=False, b=None):
    j = len(a) - 1 if largest else 0
    return float(sla.eigh(herm(a), b, eigvals_only=True,
                          subset_by_index=[j, j], check_finite=True)[0])


def congruence_inverse_lower(L, G):
    """L^-1 G L^-*, retaining directional errors instead of 1/lambda_min(A)."""
    x = sla.solve_triangular(L, G, lower=True)
    return herm(sla.solve_triangular(L, x.conj().T, lower=True).conj().T)


def multiply_matrix(overlaps, coefficients):
    """Cellwise multiplier: coefficients shape (band*component, radial cell)."""
    nr = coefficients.shape[1]
    out = np.zeros((overlaps[0].shape[0] * nr,
                    overlaps[0].shape[1] * nr), dtype=complex)
    for cell in range(nr):
        out[cell::nr, cell::nr] = np.einsum("z,zab->ab", coefficients[:, cell], overlaps)
    return out


def static_N(l, edges):
    """Exact-integral formula (float evaluation) on physical L2(r^2 dr) cells.

    Components (Psi,Y), unlike commutator_probe's constant cells in L2(dr).
    """
    a, b = edges[:-1], edges[1:]
    vol = (b**3 - a**3) / 3
    n = len(a)
    C = np.zeros((n, n))
    for i in range(n):
        if a[i] == 0:
            t = 0.0
        elif l == 1:
            t = a[i]**3 * math.log(b[i] / a[i])
        else:
            t = a[i]**3 * (-math.expm1((l - 1) * math.log(a[i] / b[i]))) / (l - 1)
        C[i, i] = (vol[i] - t) / (l + 2)
        for j in range(i):
            if l == 1:
                C[i, j] = math.log(b[i] / a[i]) * vol[j]
            else:
                C[i, j] = (a[i]**3 * (b[j] / a[i])**(l + 2)
                           * (1 - (a[i] / b[i])**(l - 1))
                           * (1 - (a[j] / b[j])**(l + 2)) / ((l - 1) * (l + 2)))
    C /= np.sqrt(vol[:, None] * vol[None, :])
    nu = math.sqrt(l * (l + 1))
    u, v = np.array([l, -nu]), np.array([l + 1, nu])
    uv = np.outer(u, v) / (2 * l + 1)
    return herm(np.kron(uv, C) + np.kron(uv.T, C.T)
                + np.kron(np.diag([0., 1.]), np.eye(n)))


def dynamic_hs2(R, q):
    """3D ||K||_HS^2, old derivation (22), with the singularity cancelled.

    The 80-term Taylor evaluation and Gauss rule are diagnostics, not intervals.
    """
    xg, wg = np.polynomial.legendre.leggauss(q)
    t = R * (xg + 1)
    x = sb.K * t
    # (i x)^n/(n! t^2), starts at n=2; no division by a tiny t.
    term = np.full_like(t, -sb.K**2 / 2, dtype=complex)
    tang, rad = np.zeros_like(term), np.zeros_like(term)
    for n in range(2, 82):
        tang -= (n - 1)**2 * term / (4 * math.pi)
        rad -= 2 * (n - 1) * term / (4 * math.pi)
        term *= 1j * x / (n + 1)
    overlap = math.pi * (4 * R + t) * (2 * R - t)**2 / 12
    return float(4 * math.pi * R * np.dot(wg, overlap * (2 * abs(tang)**2 + abs(rad)**2)))


def source_tail2(M, R, d):
    """Old derivation (31): conservative analytic formula for BOTH m signs."""
    rs, X, xs = R + d, sb.K * R, sb.K * (R + d)
    q, n = (R / rs)**2, M + 1
    S0 = q**n / (1 - q)
    S1 = q**n * (n / (1 - q) + q / (1 - q)**2)
    S2 = q**n * (n*n / (1 - q) + 2*n*q / (1 - q)**2 + q*(1+q) / (1-q)**3)
    CX = (1 + X*X / 3)**2 + 1
    return R * math.exp(2 * xs + X*X / (2*M+5)) / (8*math.pi*rs*rs) * (
        X*X*S0 + CX*(S0 + 2*S1/xs + S2/(xs*xs)))


def split(nbase, nfine, abase, afine, R):
    edges = np.linspace(0, R, nfine + 1)
    vol = np.diff(edges**3) / 3
    factor = nfine // nbase
    pr = np.zeros((nfine, nbase))
    pc = np.zeros((nfine, nfine - nbase))
    for i in range(nbase):
        sl = slice(i*factor, (i+1)*factor)
        v = np.sqrt(vol[sl] / vol[sl].sum())
        pr[sl, i] = v
        pc[sl, i*(factor-1):(i+1)*(factor-1)] = sla.null_space(v[None, :])
    P = np.zeros((afine*nfine, abase*nbase))
    P[:abase*nfine] = np.kron(np.eye(abase), pr)
    E = sla.block_diag(np.kron(np.eye(abase), pc), np.eye((afine-abase)*nfine))
    return P, E


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--lmax", type=int, default=8)
    ap.add_argument("--nrad", type=int, default=16)
    ap.add_argument("--lam", type=Path, default=DEFAULT_LAM)
    ap.add_argument("--aux-lmax", type=int)
    ap.add_argument("--aux-nrad", type=int)
    ap.add_argument("--tail-lmax", type=int, nargs="+")
    ap.add_argument("--m", type=int, nargs="+", default=[1])
    ap.add_argument("--tails-only", action="store_true")
    ap.add_argument("--R", type=float, default=0.3)
    ap.add_argument("--d", type=float, default=0.1)
    ap.add_argument("--chi", type=complex, default=10+0.01j)
    ap.add_argument("--bands", type=int, default=4)
    ap.add_argument("--rzones", type=int, default=16)
    ap.add_argument("--backoff", type=float, default=2e-6)
    ap.add_argument("--qscale", type=float, default=1.9209,
                    help="fixed physical backoff scale; do not recompute per grid")
    ap.add_argument("--b", type=float, default=2.56249,
                    help="comparison b BEFORE backoff; shifted with the imaginary multiplier")
    ap.add_argument("--tau-file", type=Path, help="JSON array: tau at equally spaced zone edges")
    ap.add_argument("--quad", type=int, default=32,
                    help="K-tail quadrature only; base/fine assembly uses existing module defaults")
    ap.add_argument("--source-lmax", type=int, default=64)
    a = ap.parse_args()
    a.aux_lmax = a.aux_lmax or a.lmax + 4
    a.aux_nrad = a.aux_nrad or 2*a.nrad
    a.tail_lmax = a.tail_lmax or [a.aux_lmax, 2*a.aux_lmax]
    tau = np.asarray(json.loads(a.tau_file.read_text()) if a.tau_file else TAU, dtype=float)
    if (a.lmax < 1 or a.nrad < 1 or a.rzones < 1 or a.bands < 1 or a.quad < 4
            or a.R <= 0 or a.d <= 0 or a.chi.imag <= 0 or a.b < 0 or a.source_lmax < 1
            or a.nrad % a.rzones or a.aux_nrad % a.nrad or a.aux_lmax < a.lmax
            or any(m < 0 or m > a.lmax for m in a.m)
            or min(a.tail_lmax) < a.lmax or tau.shape != (a.rzones+1,)
            or not np.isfinite(tau).all() or np.min(tau) <= 0 or tau[0] != tau[1]):
        ap.error("require positive geometry/tau, aligned nested grids, J >= L, 0 <= m <= L, and tau[0]=tau[1]")
    if not a.tails_only and a.aux_nrad == a.nrad and a.aux_lmax == a.lmax:
        ap.error("the auxiliary complement must be nonempty")
    lam0 = np.load(a.lam, allow_pickle=False)
    Z = a.bands * 3 * a.rzones
    if lam0.shape != (2*Z,) or not np.isfinite(lam0).all():
        ap.error(f"expected {2*Z} finite diagonal-zone multiplier coefficients")
    be = np.linspace(0, math.pi, a.bands+1)
    bands = list(zip(be[:-1], be[1:]))
    lsrc = max(a.source_lmax, a.aux_lmax + 8)
    base = zc.build_instance(a.R, a.d, a.chi, a.lmax, a.nrad, be, "diag",
                             str(a.rzones), lsrc, stream=True)
    lam = lam0 + a.backoff*a.qscale*zc.anchor_dir(base)
    l1, l2 = lam[:Z].reshape(-1, a.rzones), lam[Z:].reshape(-1, a.rzones)
    effective_b = a.b + a.backoff*a.qscale/base["gamma"]
    if effective_b < 0:
        ap.error("effective b must be nonnegative")
    v = l1 - 1j*(l2-effective_b)
    D0 = base["beta"] - (1/a.chi).real*l1 + base["gamma"]*l2
    edges = np.linspace(0, a.R, a.nrad+1)
    tk = np.interp(edges, np.linspace(0, a.R, a.rzones+1), tau)
    rz = base["rz"]
    vals = [D0[:, rz] - ((l1[:, rz]+t)**2 + (l2[:, rz]-effective_b)**2)/(4*t)
            for t in (tk[:-1], tk[1:])]
    wcell = np.minimum(*vals)
    wmin = float(wcell.min())
    Aa = math.sqrt(float(tau.max()))
    Ma = float(np.max(abs(np.diff(tau)) / (2*a.R/a.rzones*np.sqrt(np.minimum(tau[:-1], tau[1:])))))
    khs2 = dynamic_hs2(a.R, a.quad)
    khs2_hi = dynamic_hs2(a.R, 2*a.quad)
    emit("configuration", lmax=a.lmax, nrad=a.nrad, aux_lmax=a.aux_lmax,
         aux_nrad=a.aux_nrad, tail_lmax=a.tail_lmax, m=a.m, lam=str(a.lam),
         lam_sha256=hashlib.sha256(a.lam.read_bytes()).hexdigest(),
         input_lam_bytes_sha256=hashlib.sha256(lam0.tobytes()).hexdigest(),
         effective_lam_bytes_sha256=hashlib.sha256(lam.tobytes()).hexdigest(),
         backoff=a.backoff, qscale=a.qscale, b=effective_b, b_before_backoff=a.b, tau=tau.tolist(),
         source_lmax=lsrc, K_tail_quad=a.quad, base_radial_quad=32,
         threads=1, scope="selected m only; no continuum positivity claim")
    emit("analytic_formula_diagnostics", w_min=wmin, w_max=float(wcell.max()), alpha0=1,
         A_a=Aa, M_a=Ma, V_norm=float(abs(v).max()),
         K_HS2=khs2_hi, K_HS2_quadrature_difference=abs(khs2_hi-khs2),
         H_angular_tail={str(J): Ma*a.R*(1/(J+3)+(J+2)/(J*(J+1)))
                         for J in sorted(set(a.tail_lmax + [128, 256, 1024]))},
         source_tail_norm_both_m={str(M): math.sqrt(source_tail2(M, a.R, a.d))
                                  for M in sorted(set([lsrc, 64, 96, 128]))})
    if wmin <= 0:
        emit("refused_weight", reason="endpoint lower envelope is not positive")
        return 2
    # Lower bounds in exact arithmetic for the HS energy captured through each l.
    # Floating cancellation is checked and exposed, not promoted to an enclosure.
    captured = [0.0]
    for l in range(1, max(a.tail_lmax)+1):
        GM, _ = sb.blocks(l, "M", a.R, a.nrad, q=a.quad)
        GN, _ = sb.blocks(l, "N", a.R, a.nrad, q=a.quad)
        KN = GN + static_N(l, edges)
        captured.append(captured[-1] + (2*l+1)*(np.vdot(GM, GM).real + np.vdot(KN, KN).real))
    failed = False
    for m in a.m:
        blk = base["block"](m)
        A, _ = zc.assemble(blk, lam[:Z], lam[Z:], base["beta"], base["rz"], base["nr"])
        mu = extreme(A)
        emit("base", m=m, ncolumns=len(A), lambda_min_A=mu)
        if mu <= 0:
            failed = True
            continue
        L = sla.cholesky(A, lower=True)
        full = multiply_matrix(blk["O"], abs(v[:, rz])**2)
        for J in a.tail_lmax:
            rect = zc.sz.overlaps_rect(m, J, a.lmax, bands, "diag")
            projected = multiply_matrix(rect, v[:, rz].conj())
            tail = herm(full - projected.conj().T @ projected)
            scaled = congruence_inverse_lower(L, tail)
            eig = sla.eigvalsh(scaled)
            rem = float(khs2_hi - captured[J])
            if rem < -1e-9*max(1., khs2_hi):
                raise ArithmeticError("captured K energy exceeds total; quadrature/cancellation failed")
            tkJ = math.sqrt(max(0., rem)/(2*J+3))
            delta = (1+tkJ)/2 * math.sqrt(max(0., float(eig[-1]))/wmin)
            emit("coupling_tail", m=m, J=J, ncolumns=len(A),
                 scaled_tail_gram_min=float(eig[0]), scaled_tail_gram_max=float(eig[-1]),
                 scaled_tail_gram_trace=float(np.trace(scaled).real), K_tail=tkJ,
                 delta_angular_only=delta, kappa_penalty_t_0p1=11*delta*delta,
                 missing=["verified base factor", "radial column error", "interval quadrature"],
                 note="all l>J via Parseval; this is an upper-bound formula evaluated in floats")
        if a.tails_only:
            continue
        fine = zc.build_instance(a.R, a.d, a.chi, a.aux_lmax, a.aux_nrad,
                                be, "diag", str(a.rzones), lsrc, stream=True)
        fb = fine["block"](m)
        Q, _ = zc.assemble(fb, lam[:Z], lam[Z:], fine["beta"], fine["rz"], fine["nr"])
        P, E = split(a.nrad, a.aux_nrad, blk["O"].shape[1], fb["O"].shape[1], a.R)
        Af, B, C = herm(P.T @ Q @ P), P.T @ Q @ E, herm(E.T @ Q @ E)
        assembly_gap = float(sla.norm(Af-A, "fro"))
        lf = sla.cholesky(Af, lower=True)
        cf = (lf, True)
        M = herm(B.conj().T @ sla.cho_solve(cf, B))
        Sigma = herm(C-M)
        wf = np.repeat(wcell, a.aux_nrad//a.nrad, axis=1)
        Wf = multiply_matrix(fb["O"], wf)
        We = herm(E.T @ Wf @ E)
        kap, cmin = extreme(Sigma, b=We), extreme(C)
        theta = extreme(M, True, C) if cmin > 0 else math.inf
        gamma2 = extreme(M, True, We)
        rec = dict(m=m, n_fine=len(Q), n_base=len(A), lambda_min_C=cmin,
                   lambda_min_Sigma=extreme(Sigma), kappa_finite=kap,
                   theta_rel=theta, gamma_B2_finite=gamma2,
                   base_compression_gap_fro=assembly_gap,
                   basis_orthogonality_fro=float(sla.norm(P.T @ E, "fro")))
        if fb["mult"] and kap > 0:
            r, _ = zc.rhs(fb, lam[:Z], lam[Z:], fine["rho0"])
            rS, rE = P.T @ r, E.T @ r
            x = sla.cho_solve(cf, rS)
            s = rE-B.conj().T @ x
            energy = float(np.vdot(s, sla.solve(We, s, assume_a="pos")).real)
            # Formula (E2), for this FINITE residual as a continuum field.
            # M_w^-1 remains an exact piecewise multiplier; no inverse of Wf.
            Rinv = multiply_matrix(fb["O"], 1/wf)
            sf = E @ s
            Gweight = herm(P.T @ Rinv @ P)
            tweight = P.T @ (Rinv @ sf)
            integral_energy = float(np.vdot(sf, Rinv @ sf).real)
            continuum_energy = integral_energy - float(np.vdot(
                tweight, sla.solve(Gweight, tweight, assume_a="pos")).real)
            exact = fb["mult"]/4 * float(np.vdot(s, sla.solve(Sigma, s, assume_a="pos")).real)
            weighted = fb["mult"]/4 * energy/kap
            Dbase = 1+fb["mult"]/4*float(np.vdot(rS, x).real)
            residual = rS-Af@x
            rec.update(D_base_including_vacuum=Dbase, D_schur_exact=exact,
                       D_weighted=weighted, D_weighted_total=Dbase+weighted,
                       weighted_energy=energy, looseness=weighted/exact,
                       finite_field_continuum_weight_energy=continuum_energy,
                       finite_field_integral_weight_energy=integral_energy,
                       D_continuum_weight_norm_proxy=fb["mult"]/4*continuum_energy/kap,
                       inverse_weight_ordering_slack=min(continuum_energy-energy,
                                                        integral_energy-continuum_energy),
                       solve_residual_energy=float(np.vdot(residual, sla.cho_solve(cf, residual)).real),
                       schur_identity_error=abs(Dbase+exact-(1+fb["mult"]/4*float(
                           np.vdot(r, sla.solve(Q, r, assume_a="pos")).real))))
        failed |= kap <= 0
        emit("finite_schur", **rec)
    emit("finished", status="finite_failure" if failed else "diagnostics_complete",
         continuum_certified=False)
    return 2 if failed else 0


if __name__ == "__main__":
    raise SystemExit(main())
