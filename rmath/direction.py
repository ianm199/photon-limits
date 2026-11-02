"""Per-pixel identity direction for the LDOS family, by first-order optimization.

The aux SDP max{tr X : X_ss = 1, pixel constraints, X PSD} has the dual
    min kappa  s.t.  kappa E_ss + sum_j Re(conj(mu_j) C_j) - I  PSD,
with C_j = conj(P_j) l_j(w) the complex pixel constraint (Re and Im parts are
the G4 file's two rows). As a Hermitian form on w = (P, s) the multiplier
part is [[Q_mu, -b_mu], [-b_mu^H, 0]] with Q_mu = (D K + K^H D^H)/2,
D = diag(conj mu), K = I/chi - G, b_mu = (1/2) conj(mu) * E_i. For Q_mu > I
the smallest feasible kappa is
    R(mu) = 1 + b_mu^H (Q_mu - I)^-1 b_mu,
a convex function of mu. F_nu = kappa E_ss + sum_j Re(conj(mu_j) C_j) is then
positive definite with lambda_min >= 1 and c_nu = kappa, so R(mu) is the
certification cost. The gradient is g_j = conj(z_j) (E_j - (K z)_j),
z = (Q_mu - I)^-1 b_mu: the pixel-constraint residual of the worst-case
polarization. R(mu) at the optimum equals the complex Hermitian aux SDP value,
which bounds the real-embedding aux SDP value T* from above.
"""

from __future__ import annotations

import time

import numpy as np
import scipy.linalg as sla


class Direction:
    def __init__(self, G, E_i, chi):
        self.N = G.shape[0]
        self.K = np.eye(self.N, dtype=np.complex128) / chi - G
        self.E = np.asarray(E_i, dtype=np.complex128)
        self.nev = 0

    def Q(self, mu):
        DK = np.conj(mu)[:, None] * self.K
        return 0.5 * (DK + DK.conj().T)

    def value_grad(self, mu):
        self.nev += 1
        M = self.Q(mu) - np.eye(self.N)
        try:
            c = sla.cho_factor(M, lower=True, check_finite=False)
        except np.linalg.LinAlgError:
            return np.inf, None
        b = 0.5 * np.conj(mu) * self.E
        z = sla.cho_solve(c, b, check_finite=False)
        f = 1.0 + float(np.real(np.vdot(b, z)))
        g = np.conj(z) * (self.E - self.K @ z)
        return f, g

    def theta_start(self, theta):
        """The builder's rotated direction, mu_j = -i e^{-i theta}, scaled so Q_mu > I."""
        mu = -1j * np.exp(-1j * theta) * np.ones(self.N)
        lam = float(sla.eigh(self.Q(mu), eigvals_only=True, subset_by_index=[0, 0])[0])
        if lam <= 0:
            return None, lam
        # best scale for R(t mu) along the ray
        best = None
        for t in np.geomspace(1.0001 / lam, 1e4 / lam, 60):
            f, _ = self.value_grad(t * mu)
            if np.isfinite(f) and (best is None or f < best[0]):
                best = (f, t)
        return best[1] * mu, lam

    def optimize(self, mu0, maxiter=2000, log_every=0, mem=20, rtol=1e-10):
        """L-BFGS with an Armijo backtracking line search; points outside Q_mu > I
        count as failed steps, so iterates stay in the domain."""
        n = self.N
        t0 = time.time()
        x = np.concatenate([mu0.real, mu0.imag])

        def fg(v):
            f, g = self.value_grad(v[:n] + 1j * v[n:])
            if not np.isfinite(f):
                return np.inf, None
            return f, np.concatenate([g.real, g.imag])

        f, g = fg(x)
        S, Y = [], []
        stall = 0
        it = 0
        for it in range(1, maxiter + 1):
            q = g.copy()
            hist = []
            for s_, y_ in reversed(list(zip(S, Y))):
                r = 1.0 / (y_ @ s_)
                a_ = r * (s_ @ q)
                hist.append((a_, r, s_, y_))
                q -= a_ * y_
            if S:
                q *= (S[-1] @ Y[-1]) / (Y[-1] @ Y[-1])
            else:
                q *= 1e-3 * max(1.0, abs(f)) / max(g @ g, 1e-300)
            for a_, r, s_, y_ in reversed(hist):
                q += (a_ - r * (y_ @ q)) * s_
            d = -q
            if g @ d >= 0:
                S, Y = [], []
                d = -g * 1e-3 * max(1.0, abs(f)) / max(g @ g, 1e-300)
            step, ok = 1.0, False
            for _ in range(60):
                xn = x + step * d
                fn, gn = fg(xn)
                if np.isfinite(fn) and fn <= f + 1e-4 * step * (g @ d):
                    ok = True
                    break
                step *= 0.5
            if not ok:
                if S:
                    S, Y = [], []
                    continue
                break
            s_, y_ = xn - x, gn - g
            if s_ @ y_ > 1e-12 * np.linalg.norm(s_) * np.linalg.norm(y_):
                S.append(s_)
                Y.append(y_)
                if len(S) > mem:
                    S.pop(0)
                    Y.pop(0)
            rel = (f - fn) / max(abs(f), 1e-300)
            x, f, g = xn, fn, gn
            stall = stall + 1 if rel < rtol else 0
            if stall >= 10:
                break
            if log_every and it % log_every == 0:
                print(f"  it {it} R {f:.8g} {time.time() - t0:.0f}s", flush=True)
        mu = x[:n] + 1j * x[n:]
        return mu, f, dict(nit=it, nev=self.nev, seconds=round(time.time() - t0, 1))

    def certify(self, mu, kappa):
        """lambda_min of the full Hermitian form kappa E_ss + multiplier part - I (complex, size N + 1)."""
        n = self.N
        H = np.zeros((n + 1, n + 1), dtype=np.complex128)
        H[:n, :n] = self.Q(mu) - np.eye(n)
        b = 0.5 * np.conj(mu) * self.E
        H[:n, n] = -b
        H[n, :n] = -np.conj(b)
        H[n, n] = kappa - 1.0
        return float(sla.eigh(H, eigvals_only=True, subset_by_index=[0, 0])[0])
