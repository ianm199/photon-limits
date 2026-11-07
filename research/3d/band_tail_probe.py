"""Angular energy of (Lambda1-i Lambda2) times the excited m=1 field; floating diagnostic.

  python -B -I research/3d/band_tail_probe.py --lam LAM.npy --band-smooth .05

Default field: incident E through lmax=8, in volume-normalized radial cells (16).
--field dual instead uses x=Q_1^-1 r_1 of that small finite model, without claiming
feasibility of the other blocks. No continuum/coupling-column enclosure is implied.
Energy beyond J is int |f-P_J f|^2 dOmega summed over radial cells, so all omitted
angular orders are included, with no subtraction of nearly equal total energies.
Both quadratures use exact phi integration; theta uses sz.band_quadrature, with a
second pass at twice the panel orders. --spectrum includes each degree's energy.

C-infinity compact ramps are not analytic: expect a root-exponential interior-edge
envelope, not a geometric asymptote. Unequal theta/phi coefficients at the poles
usually leave an algebraic tail. --pole-isotropize is an explicitly CHANGED multiplier
control: tie theta/phi in the first and last bands, leaving interior bands intact.
One thread is enforced before importing numerical libraries. Output is JSONL only.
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

for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
            "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[key] = "1"
sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path[:] = [p for p in sys.path if Path(p).resolve() != HERE]
import numpy as np
import scipy.linalg as sla
sys.path.insert(0, str(HERE))
import sphere_zones as sz
import zone_certify as zc


def frames_by_degree(m, lmax, th):
    """O(lmax*q) normalized Legendre recurrence, differentiated in theta.

    Same Condon-Shortley phase and (r,theta,phi) frame as sz.frame_components.
    Yield (l, C_l) without allocating a full high-order overlap matrix.
    """
    mu = abs(m)
    s, x = np.sin(th), np.cos(th)
    y, dy = sz.ylm(mu, m, th), sz.dylm(mu, m, th)
    ym, dym = np.zeros_like(th), np.zeros_like(th)
    for l in range(mu, lmax + 1):
        if l > mu:
            a = math.sqrt((4*l*l-1)/(l*l-mu*mu))
            b = 0 if l == mu+1 else math.sqrt((2*l+1)*((l-1)**2-mu*mu)/((2*l-3)*(l*l-mu*mu)))
            yn = a*x*y - b*ym
            dyn = a*(x*dy-s*y) - b*dym
            ym, dym, y, dy = y, dy, yn, dyn
        C = np.zeros((1 if l == 0 else 3, 3, len(th)), dtype=complex)
        C[-1, 0] = y
        if l:
            norm = math.sqrt(l*(l+1))
            C[0, 1], C[0, 2] = 1j*m*y/(s*norm), -dy/norm
            C[1, 1], C[1, 2] = dy/norm, 1j*m*y/(s*norm)
        yield l, C


def spectrum(field, coefficients, rz, bands, eps, lmax, cutoffs, q=None, refinement=1):
    """coefficients: (band, frame-component, radial-zone); field: (angular, cell)."""
    top = max(cutoffs)
    th, w, phi = sz.band_quadrature(bands, eps, 2*max(lmax, top), q, refinement)
    _, C = sz.frame_components(1, lmax, th)
    f = np.einsum("acq,an->cqn", C, field, optimize=True)
    f *= np.einsum("bq,bcn->cqn", phi, coefficients[:, :, rz], optimize=True)
    residual = f.copy()
    weighted = (f*w[None, :, None]).reshape(3*len(th), len(rz))
    total = float(np.einsum("cqn,q->", abs(f)**2, w))
    energies, tails = np.zeros(top+1), {}
    for l, C in frames_by_degree(1, top, th):
        cf = C.conj().reshape(len(C), -1) @ weighted
        energies[l] = float(np.sum(abs(cf)**2))
        residual -= (C.reshape(len(C), -1).T @ cf).reshape(f.shape)
        if l in cutoffs:
            tails[l] = float(np.einsum("cqn,q->", abs(residual)**2, w))
    return dict(total=total, energies=energies, tails=tails, nodes=len(th))


def excited_field(a, be, lam, rz):
    edges = np.linspace(0, a.R, a.nrad+1)
    if a.field == "incident":
        return sz.source_vec(1, a.lmax, edges, a.R, a.d, "tangential").reshape(-1, a.nrad)
    inst = zc.build_instance(a.R, a.d, a.chi, a.lmax, a.nrad, be, "diag", str(a.rzones),
                             a.source_lmax, stream=True, band_smooth=a.band_smooth)
    b = inst["block"](1)
    z = inst["na"]*inst["nr"]
    co = (lam[:z]-1j*lam[z:]).reshape(inst["na"], inst["nr"])
    L = sum(np.kron(O, np.diag(c[rz])) for O, c in zip(b["O"], co))
    V = L @ b["U"]
    Q = inst["beta"]*np.eye(len(V)) - (V+V.conj().T)/2
    r = -b["g"].conj()/(2*inst["rho0"]) - (lam[:z]-1j*lam[z:]) @ b["PE"]
    try:
        return sla.cho_solve(sla.cho_factor(Q, lower=True), r).reshape(-1, a.nrad)
    except sla.LinAlgError as exc:
        raise ValueError("small excited Q is not positive definite; use --anchor-shift or --field incident") from exc


def fits(rows):
    # Finite-window comparisons only; quadrature disagreement and roundoff mask the floor.
    good = [r for r in rows if r["energy"] > max(20*r["quad_abs_change"], 1e-24*r["total_energy"])]
    if len(good) < 3:
        return {"status": "too few resolved tails"}
    j = np.array([r["J"] for r in good])
    y = np.log([r["energy"] for r in good])
    out = {}
    for name, x in (("geometric", j), ("root_exponential", np.sqrt(j)), ("algebraic", np.log(j))):
        slope, offset = np.polyfit(x, y, 1)
        out[name] = {"log_energy_rmse": float(np.sqrt(np.mean((y-offset-slope*x)**2))),
                     "decay_coefficient": float(-slope)}
    out["best_finite_window_fit"] = min(out, key=lambda name: out[name]["log_energy_rmse"])
    out["warning"] = "finite-window fits are not asymptotic bounds"
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--lam", required=True, type=Path)
    ap.add_argument("--band-smooth", type=float, default=0.0, metavar="EPS")
    ap.add_argument("--bands", type=int, default=4)
    ap.add_argument("--band-edges-deg", type=float, nargs="+")
    ap.add_argument("--lmax", type=int, default=8)
    ap.add_argument("--nrad", type=int, default=16)
    ap.add_argument("--rzones", type=int, default=16)
    ap.add_argument("--J", type=int, nargs="+", default=list(range(32, 257, 32)))
    ap.add_argument("--quad", type=int, help="override nodes per panel; default uses angular order and panel width")
    ap.add_argument("--field", choices=["incident", "dual"], default="incident")
    ap.add_argument("--source-lmax", type=int, default=64, help="incident expansion in dual right-hand side")
    ap.add_argument("--part", choices=["complex", "real", "imag"], default="complex")
    ap.add_argument("--pole-isotropize", action="store_true", help="control experiment: change endpoint-band multipliers")
    ap.add_argument("--anchor-shift", type=float, default=0.0, help="absolute t: lambda2 += t/gamma before probing")
    ap.add_argument("--R", type=float, default=.3)
    ap.add_argument("--d", type=float, default=.1)
    ap.add_argument("--chi", type=complex, default=10+.01j)
    ap.add_argument("--spectrum", action="store_true", help="also emit energy at each degree through max(J)")
    a = ap.parse_args()
    if (min(a.lmax, a.nrad, a.bands, a.rzones, a.source_lmax, *a.J) < 1 or a.rzones > a.nrad
            or (a.quad is not None and a.quad < 1) or not math.isfinite(a.anchor_shift)
            or a.anchor_shift < 0 or a.chi.imag <= 0):
        ap.error("invalid sizes, quadrature, passive chi or anchor shift")
    be = np.radians(a.band_edges_deg) if a.band_edges_deg else np.linspace(0, math.pi, a.bands+1)
    if len(be) < 2 or be[0] != 0 or be[-1] != math.pi or np.any(np.diff(be) <= 0):
        ap.error("band edges must increase from 0 to 180 degrees")
    bands = list(zip(be[:-1], be[1:]))
    try:
        sz.validate_band_smooth(bands, a.band_smooth)
    except ValueError as exc:
        ap.error(str(exc))
    started = time.perf_counter()
    lam = np.load(a.lam, allow_pickle=False)
    shape = (2, len(bands), 3, a.rzones)
    if lam.shape != (math.prod(shape),) or np.iscomplexobj(lam) or not np.all(np.isfinite(lam)):
        ap.error(f"expected {math.prod(shape)} finite real diagonal-zone coefficients")
    input_sha = hashlib.sha256(lam.tobytes()).hexdigest()
    lam = np.asarray(lam, dtype=np.float64).copy().reshape(shape)
    lam[1] += a.anchor_shift / (a.chi.imag/abs(a.chi)**2)
    if a.pole_isotropize:
        for b in {0, len(bands)-1}:
            lam[:, b, 1:3] = np.mean(lam[:, b, 1:3], axis=1, keepdims=True)
    co = lam[0]-1j*lam[1] if a.part == "complex" else lam[0 if a.part == "real" else 1].astype(complex)
    rz = np.arange(a.nrad)*a.rzones//a.nrad
    try:
        field = excited_field(a, be, lam.ravel(), rz)
    except ValueError as exc:
        ap.error(str(exc))
    cuts = sorted(set(a.J))
    base = spectrum(field, co, rz, bands, a.band_smooth, a.lmax, cuts, a.quad)
    fine = spectrum(field, co, rz, bands, a.band_smooth, a.lmax, cuts, a.quad, refinement=2)
    print(json.dumps({"case": "band-tail-config", "arithmetic": "float64_not_enclosed",
                      **{k: str(v) if isinstance(v, (Path, complex)) else v for k, v in vars(a).items()},
                      "bands_rad": be.tolist(), "input_array_sha256": input_sha,
                      "effective_array_sha256": hashlib.sha256(lam.tobytes()).hexdigest(),
                      "pole_theta_phi_mismatch": [float(np.max(abs(co[b, 1]-co[b, 2]))) for b in (0, -1)],
                      "quad_nodes": [base["nodes"], fine["nodes"]], "energy_counts": "m=+1 only"}))
    rows, previous = [], None
    for j in cuts:
        e = fine["tails"][j]
        row = {"case": "band-tail", "J": j, "energy": e, "norm": math.sqrt(e),
               "relative_energy": e/fine["total"] if fine["total"] else None,
               "total_energy": fine["total"], "quad_abs_change": abs(e-base["tails"][j])}
        if previous and e > 0 and previous["energy"] > 0:
            rate = math.log(previous["energy"]/e)
            row.update(energy_decay_per_order=rate/(j-previous["J"]),
                       effective_energy_power=rate/math.log(j/previous["J"]))
        print(json.dumps(row, allow_nan=False))
        rows.append(row)
        previous = row
    if a.spectrum:
        print(json.dumps({"case": "band-spectrum", "energy_by_degree": fine["energies"].tolist()}))
    print(json.dumps({"case": "band-tail-fits", **fits(rows), "seconds": time.perf_counter()-started}))


if __name__ == "__main__":
    main()
