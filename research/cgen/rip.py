#!/usr/bin/env python3
"""Restricted interior point: the LDOS dual on span(P), by a dual log-barrier method, with
column-generation rounds that grow P.

The dual function is fast.py's D(lags) = c0 + S^H A^-1 S with A = A(P lags). Each iterate
minimizes phi = D - mu log det A by damped Newton and lowers mu along the central path. Every
iterate has A positive definite, so D(lags) is a valid bound and P lags converts to a full
pixel dual for `certify sparse-ldos`. At a centered point the restricted optimum lies in
[D - mu N, D].

Exact Newton steps use the dense R = A^-1 (n solves): with A_k = Sym(A1 diag(p_k) A2),
  d/dlags_k log det A = Re p_k^T diag(X),  X = A2 R A1,
  d2/dlags_k dlags_l (-log det A) = 1/2 Re [p_k^T (X o X^T) p_l + p_k^T (Y o Z^T) conj(p_l)],
with Y = A2 R A2^H and Z = A1^H R A1.

A round ends when mu N < --gap-tol |D|. The next round appends the full-space gradient field
q = viol - mu conj(diag X), its products with --modes cosine modes and the --neig smallest
eigenvector fields of A, and restarts at mu x --mu-restart.

Usage: gcd/py.sh research/cgen/rip.py BASIS_DIR OUT [--rounds R] [--time-limit S] [--resume] [--cold]
BASIS_DIR holds P.npy, lags.npy and result.json from gcd_basis.py.
"""
import argparse, json, os, sys, time
import numpy as np, scipy.linalg as la

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "gcd"))
import fast
from fast_setup import setup


class Barrier:
    def __init__(self, pb, dual):
        self.pb, self.f = pb, dual
        self.n = pb.n
        self.I = np.eye(pb.n, dtype=complex)

    def phi(self, lags, mu):
        ent = self.f.factor_at(lags)
        if ent is None:
            return np.inf, np.inf
        val = self.f(lags)[0]
        return val - mu * float(np.real(ent[1].logdet())), val

    def full_newton_field(self, lags, mu):
        """The pixel-level Newton direction of phi at P lags, as a complex field (dense 2N system;
        small sizes only, for testing what a column can gain)."""
        pb, P = self.pb, self.f.P
        n = self.n
        E = np.hstack([np.eye(n), 1j * np.eye(n)])
        val, gD, HD, x = self.f(lags, get_grad=True, get_hess=False)
        A, fac, d = self.f.factor_at(lags)
        R = self.f.chol.solve(fac, self.I)
        RA1 = (pb.A1.T @ R.T).T
        X = pb.A2 @ RA1; Z = pb.A1H @ RA1
        Y = pb.A2 @ (pb.A2H.T @ R.T).T
        M1, M2 = X * X.T, Y * Z.T
        HB = 0.5 * np.real(E.T @ M1 @ E + E.T @ M2 @ np.conj(E))
        y, u = pb.A2 @ x, pb.A1H @ x
        Ft = -0.5 * (pb.A1 @ (E * y[:, None])) + pb.A2H @ (np.conj(E) * (pb.s1 - 0.5 * u)[:, None])
        HDf = 2 * np.real(Ft.conj().T @ self.f.chol.solve(fac, Ft))
        w = y * np.conj(2 * pb.s1 - u) - mu * np.diag(X)
        g = np.real(E.T @ w)
        H = HDf + mu * HB
        s = 1 / np.sqrt(np.diag(H))
        ev, V = la.eigh(s[:, None] * H * s[None, :])
        keep = ev > 1e-13 * ev.max()
        dc = -s * (V[:, keep] @ ((V[:, keep].T @ (s * g)) / ev[keep]))
        return E @ dc, float(-g @ dc) / mu

    def newton(self, lags, mu):
        pb, P = self.pb, self.f.P
        val, gD, HD, x = self.f(lags, get_grad=True, get_hess=True)
        A, fac, d = self.f.factor_at(lags)
        t = time.perf_counter()
        R = self.f.chol.solve(fac, self.I)
        RA1 = (pb.A1.T @ R.T).T
        X = pb.A2 @ RA1
        Z = pb.A1H @ RA1
        del RA1
        Y = pb.A2 @ (pb.A2H.T @ R.T).T
        del R
        dX = np.diag(X).copy()
        t1 = time.perf_counter()
        H1 = P.T @ ((X * X.T) @ P)
        del X
        H2 = P.T @ ((Y * Z.T) @ np.conj(P))
        del Y, Z
        HB = 0.5 * np.real(H1 + H2)
        gB = np.real(P.T @ dX)
        self.ph = {"inverse_s": round(t1 - t, 2), "hess_s": round(time.perf_counter() - t1, 2)}
        H = HD + mu * HB
        g = gD - mu * gB
        return val, g, 0.5 * (H + H.T), x, dX

    def step(self, lags, mu):
        val, g, H, x, dX = self.newton(lags, mu)
        # Jacobi scaling, then an eigen-solve that drops directions below 1e-13 of the largest
        s = 1 / np.sqrt(np.maximum(np.diag(H), 1e-300))
        w, V = la.eigh(s[:, None] * H * s[None, :])
        keep = w > 1e-13 * w.max()
        dl = -s * (V[:, keep] @ ((V[:, keep].T @ (s * g)) / w[keep]))
        self.cond = float(w.max() / max(w.min(), 1e-300)); self.dropped = int((~keep).sum())
        # phi / mu = D / mu - log det A is the self-concordant function (t eliminated from
        # t / mu - log det F); its Newton decrement squared is g^T H^-1 g / mu
        dec = float(-g @ dl) / mu
        phi0, _ = self.phi(lags, mu)
        t, nb = 1.0, 0
        while True:
            ph, v = self.phi(lags + t * dl, mu)
            if ph <= phi0 + 1e-4 * t * float(g @ dl):
                break
            t *= 0.5; nb += 1
            if nb > 60:
                t, ph, v = 0.0, phi0, val
                break
        return lags + t * dl, dict(val=val, dec=dec, t=t, nback=nb, phi=ph, val_new=v), x, dX


def new_columns(pb, dual, P, lags, mu, x, dX, coords, modes, neig, gen="grad", bar=None):
    u, y = pb.A1H @ x, pb.A2 @ x
    q = (2 * pb.s1 - u) * np.conj(y) - mu * np.conj(dX)
    cols = [q]
    if gen == "newton":
        nf, fdec = bar.full_newton_field(lags, mu)
        print(f"full-space Newton decrement {fdec:.3e}")
        cols = [nf, q]
    if modes > 0:
        c = coords.astype(float); s = (c - c.min(0)) / np.maximum(c.max(0) - c.min(0), 1)
        M = int(np.ceil(np.sqrt(modes + 1)))
        ms = [np.cos(np.pi * a * s[:, 0]) * np.cos(np.pi * b * s[:, 1]) for a in range(M) for b in range(M) if a or b]
        cols += [q * m for m in ms[:modes]]
    if neig > 0:
        A, f, d = dual.factor_at(lags)
        import scipy.sparse.linalg as spla
        op = spla.LinearOperator(A.shape, matvec=lambda b: dual.chol.solve(f, b), dtype=complex)
        w, V = spla.eigsh(A, k=neig, sigma=0.0, which="LM", OPinv=op)
        cols += [(pb.A1H @ V[:, i]) * np.conj(pb.A2 @ V[:, i]) for i in range(neig)]
    # real Gram-Schmidt (coefficients are real), twice, against P and the kept columns
    scale = float(np.median(np.linalg.norm(P, axis=0)))
    keep = []
    for v in cols:
        B = np.column_stack([P] + keep)
        G = np.real(B.conj().T @ B)
        for _ in range(2):
            v = v - B @ la.solve(G, np.real(B.conj().T @ v), assume_a="pos")
        nv = np.linalg.norm(v)
        if nv > 1e-10 * np.linalg.norm(cols[0]):
            keep.append(v / nv * scale)
    return np.column_stack([P] + keep), np.concatenate([lags, np.zeros(len(keep))]), len(keep)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("basis"); ap.add_argument("out")
    ap.add_argument("--rounds", type=int, default=0, help="generation rounds after the first solve")
    ap.add_argument("--time-limit", type=float, default=110)
    ap.add_argument("--resume", action="store_true")
    ap.add_argument("--cold", action="store_true", help="start from scaled GCD multipliers at a large mu")
    ap.add_argument("--gap-tol", type=float, default=1e-7)
    ap.add_argument("--sigma", type=float, default=0.2)
    ap.add_argument("--mu-restart", type=float, default=10.0)
    ap.add_argument("--modes", type=int, default=15)
    ap.add_argument("--neig", type=int, default=2)
    ap.add_argument("--max-steps", type=int, default=400)
    ap.add_argument("--gap0", type=float, default=1e-3, help="first mu as a fraction of |D| / N")
    ap.add_argument("--warm-gap", type=float, default=1e-4, help="relative gap of the stored restart point")
    ap.add_argument("--restart", choices=("warm", "last"), default="warm")
    ap.add_argument("--gen", choices=("grad", "newton"), default="grad")
    ap.add_argument("--gen-at", choices=("end", "path"), default="end")
    ap.add_argument("--lift", type=float, default=0.0, help="raise lambda_min(A) / lambda_max(A) to this before starting")
    a = ap.parse_args()
    T0 = time.time()
    meta = json.load(open(os.path.join(a.basis, "result.json")))
    os.makedirs(a.out, exist_ok=True)
    tr = open(os.path.join(a.out, "trace.jsonl"), "a", buffering=1)
    trace = lambda **kw: tr.write(json.dumps({**kw, "wall": round(time.time() - T0, 2)}) + "\n")
    Q, VAC, n, mask, ei, info = setup(meta["L"], meta["imchi"], meta.get("eps", 0.0))
    pb = fast.Problem(Q, info); dual = fast.Dual(pb); bar = Barrier(pb, dual)
    coords = np.argwhere(mask)
    st_path = os.path.join(a.out, "state.npz")
    if a.resume and os.path.exists(st_path):
        st = np.load(st_path)
        P, lags, mu = st["P"], st["lags"], float(st["mu"])
        rnd, steps = int(st["round"]), int(st["steps"])
        warm = (st["warm_lags"], float(st["warm_mu"])) if "warm_mu" in st else None
    else:
        P, lags = np.load(os.path.join(a.basis, "P.npy")), np.load(os.path.join(a.basis, "lags.npy"))
        rnd, steps, mu = 0, 0, None
        if a.cold:
            # the subspace plus dolphindes' two global fields, started on the -i field alone
            one = np.ones(P.shape[0], complex) * float(np.median(np.linalg.norm(P, axis=0))) / np.sqrt(P.shape[0])
            P = np.column_stack([P, one, -1j * one])
            lags = np.zeros(P.shape[1]); lags[-1] = 0.1
            dual.set_P(P)
            while not dual.feasible(lags):
                lags[-1] *= 1.5
        if a.lift > 0 and not a.cold:
            # lift the start off the PSD wall: GCD's point can have lambda_min(A) at roundoff,
            # where the barrier's push-off direction is lost in the k x k solve
            import scipy.sparse.linalg as spla
            one = np.ones(P.shape[0], complex) * float(np.median(np.linalg.norm(P, axis=0))) / np.sqrt(P.shape[0])
            P = np.column_stack([P, -1j * one]); lags = np.concatenate([lags, [0.0]]); dual.set_P(P)
            hi = float(spla.eigsh(dual.factor_at(lags)[0], k=1, which="LA", return_eigenvectors=False)[0])
            tau = 1e-6
            while True:
                lo = float(dual.min_eig(lags)[1])
                if lo >= a.lift * hi:
                    break
                lags[-1] += tau; tau *= 2
            trace(phase="lift", lo=lo, hi=hi, coef=float(lags[-1]))
            print(f"lifted: lambda_min {lo:.3e} lambda_max {hi:.3e} coef {lags[-1]:.3e}")
        warm = None
    dual.set_P(P)
    assert dual.feasible(lags), "start is not dual feasible"
    if mu is None:
        val = dual(lags)[0]
        mu = a.gap0 * abs(val) / n
        trace(phase="start", eta=val / VAC, mu0=mu, k=int(P.shape[1]), n=n, eta_gcd=meta["eta"], cold=a.cold)
    stop = None
    while True:
        lags_new, info_s, x, dX = bar.step(lags, mu)
        steps += 1
        trace(phase="step", round=rnd, step=steps, k=int(P.shape[1]), mu=mu, eta=info_s["val"] / VAC,
              eta_new=info_s["val_new"] / VAC, lower=(info_s["val"] - mu * n) / VAC, dec=info_s["dec"],
              t=info_s["t"], nback=info_s["nback"], cond=bar.cond, dropped=bar.dropped, **bar.ph,
              factor=fast.NC["factor"])
        print(f"r{rnd} s{steps} k{P.shape[1]} mu {mu:.2e} eta {info_s['val'] / VAC:.8f} lower {(info_s['val'] - mu * n) / VAC:.8f} "
              f"dec {info_s['dec']:.2e} t {info_s['t']:.3g} cond {bar.cond:.1e} {bar.ph}")
        lags = lags_new
        if info_s["dec"] < 0.25 and warm is None and mu * n < a.warm_gap * abs(info_s["val_new"]):
            warm = (lags.copy(), mu)  # the well-centred restart point for the next round
        if info_s["dec"] < 0.25 and a.gen_at == "path" and rnd < a.rounds:
            # build-up: add columns at every centred mu, re-centre, then lower mu
            if getattr(bar, "_added_at", None) != mu:
                _, _, _, x, dX = bar.newton(lags, mu)
                P2, lags2, added = new_columns(pb, dual, P, lags, mu, x, dX, coords, a.modes, a.neig, a.gen, bar)
                dual.set_P(P2)
                if dual.feasible(lags2):
                    P, lags = P2, lags2; rnd += 1; bar._added_at = mu
                    val = dual(lags)[0]
                    trace(phase="round_start", round=rnd, k=int(P.shape[1]), added=added, mu=mu, eta=val / VAC)
                    print(f"path round {rnd}: k {P.shape[1]} mu {mu:.2e} eta {val / VAC:.8f}")
                    np.savez(st_path, P=P, lags=lags, mu=mu, round=rnd, steps=steps)
                    continue
                dual.set_P(P)
        if info_s["dec"] < 0.25:
            if mu * n < a.gap_tol * abs(info_s["val_new"]):
                val = dual(lags)[0]
                np.save(os.path.join(a.out, f"d_r{rnd}.npy"), P @ lags)
                trace(phase="round_done", round=rnd, step=steps, k=int(P.shape[1]), eta=val / VAC,
                      lower=(val - mu * n) / VAC, mu=mu, factor=fast.NC["factor"])
                print(f"round {rnd} done: k {P.shape[1]} eta {val / VAC:.8f} lower {(val - mu * n) / VAC:.8f} steps {steps}")
                if rnd >= a.rounds:
                    stop = "done"
                else:
                    _, _, _, x, dX = bar.newton(lags, mu)
                    P2, lags2, added = new_columns(pb, dual, P, lags, mu, x, dX, coords, a.modes, a.neig, a.gen, bar)
                    if a.restart == "warm" and warm is not None:
                        lags2 = np.concatenate([warm[0], np.zeros(P2.shape[1] - len(warm[0]))])
                    dual.set_P(P2)
                    if not dual.feasible(lags2):  # P2 lags2 rounds across the PSD wall
                        dual.set_P(P); stop = "round_start_infeasible"
                    P, lags = (P2, lags2) if stop is None else (P, lags)
                    rnd += 1
                    mu = warm[1] if (a.restart == "warm" and warm is not None) else mu * a.mu_restart
                    warm = None
                    trace(phase="round_start", round=rnd, k=int(P.shape[1]), added=added, mu=mu)
            else:
                mu *= a.sigma
        extra = dict(warm_lags=warm[0], warm_mu=warm[1]) if warm is not None else {}
        np.savez(st_path, P=P, lags=lags, mu=mu, round=rnd, steps=steps, **extra)
        if stop is None and steps >= a.max_steps:
            stop = "max_steps"
        if stop is None and time.time() - T0 > a.time_limit:
            stop = "time_limit"
        if stop:
            break
    val = dual(lags)[0]
    np.save(os.path.join(a.out, "d.npy"), P @ lags)
    res = dict(L=meta["L"], imchi=meta["imchi"], eps=meta.get("eps", 0.0), vac=VAC, dual=val, eta=val / VAC,
               lower=(val - mu * n) / VAC, mu=mu, k=int(P.shape[1]), round=rnd, steps=steps, stop=stop,
               eta_gcd=meta["eta"], threads=os.environ.get("OMP_NUM_THREADS"))
    json.dump(res, open(os.path.join(a.out, "result.json"), "w"), indent=1)
    trace(phase="exit", **res)
    print(json.dumps(res))


if __name__ == "__main__":
    main()
