"""Binary LDOS design search by single-pixel flips with rank-one updates.

Maximizes either ||P||^2 (the stored-polarization energy that sets the floor
on any valid trace bound R, since R >= 1 + ||P||^2 for every binary design)
or the LDOS enhancement eta. A = I - G D, D = diag(mask chi), E = A^-1 E_i,
B = A^-1 G. Flipping pixel k by delta (+chi or -chi) gives
E' = E + B[:, k] delta E_k / (1 - delta B[k, k]).
"""

from __future__ import annotations

import numpy as np


class FlipSearch:
    def __init__(self, prob, chi, mask, objective="norm2"):
        self.G, self.Ei, self.g = prob.G, prob.E_i, prob.g_src
        self.prob, self.chi, self.objective = prob, chi, objective
        self.reset(mask.astype(bool).copy())

    def reset(self, mask):
        N = self.G.shape[0]
        self.mask = mask
        A = np.eye(N) - self.G * (mask * self.chi)[None, :]
        self.B = np.linalg.solve(A, self.G)
        self.E = np.linalg.solve(A, self.Ei)

    def value(self, mask=None, E=None):
        mask = self.mask if mask is None else mask
        E = self.E if E is None else E
        P = mask * self.chi * E
        if self.objective == "norm2":
            return float(np.vdot(P, P).real)
        return 1.0 - 0.5 * self.prob.scale * float(np.real(self.g @ P)) / self.prob.rho_vac

    def candidates(self):
        """Objective after flipping each pixel k, vectorized."""
        chi, m, E, B = self.chi, self.mask.astype(float), self.E, self.B
        delta = np.where(self.mask, -chi, chi)
        ck = delta * E / (1 - delta * np.diag(B))           # E'(k) = E + B[:, k] ck[k]
        if self.objective == "norm2":
            a2 = abs(chi) ** 2
            base = a2 * np.sum(m * abs(E) ** 2)
            cross = (m * np.conj(E)) @ B                    # sum_j m_j conj(E_j) B_jk
            quad = m @ (abs(B) ** 2)                         # sum_j m_j |B_jk|^2
            tot = base + a2 * (2 * np.real(ck * cross) + abs(ck) ** 2 * quad)
            Ek_new = E + np.diag(B) * ck                      # new field at pixel k
            # pixel k's own term flips in or out
            own_old = m * a2 * abs(Ek_new) ** 2
            own_new = (1 - m) * a2 * abs(Ek_new) ** 2
            return tot - own_old + own_new
        w = -0.5 * self.prob.scale / self.prob.rho_vac
        gm = self.g * m * chi
        base = np.real(gm @ E)
        dE = np.real((gm @ B) * ck)
        Ek_new = E + np.diag(B) * ck
        own = np.real(self.g * chi * Ek_new) * np.where(self.mask, -1.0, 1.0)
        return 1.0 + w * (base + dE + own)

    def flip(self, k):
        chi = self.chi
        delta = -chi if self.mask[k] else chi
        den = 1 - delta * self.B[k, k]
        colB = self.B[:, k].copy()
        self.E = self.E + colB * (delta * self.E[k] / den)
        self.B = self.B + np.outer(colB, self.B[k, :]) * (delta / den)
        self.mask[k] = not self.mask[k]

    def climb(self, max_steps=100000, tol=1e-12):
        v = self.value()
        for _ in range(max_steps):
            cand = self.candidates()
            k = int(np.argmax(cand))
            if cand[k] <= v * (1 + tol):
                break
            self.flip(k)
            v = self.value()
        self.reset(self.mask)      # refresh to kill rank-one drift
        return self.value()


def search(prob, chi, objective="norm2", starts=8, seed=0, extra_starts=()):
    rng = np.random.default_rng(seed)
    N = prob.G.shape[0]
    inits = [np.zeros(N, bool), np.ones(N, bool)] + list(extra_starts)
    inits += [rng.random(N) < p for p in np.linspace(0.2, 0.8, starts)]
    best = None
    for m0 in inits:
        fs = FlipSearch(prob, chi, m0, objective)
        v = fs.climb()
        if best is None or v > best[0]:
            best = (v, fs.mask.copy())
    return best
