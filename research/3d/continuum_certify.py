"""Fail-closed continuum certificate driver. See the matching enclosure theorem.

--comparison implements a projected finite-rank continuum comparison, with
Cholesky witnesses, analytic compact tails and Parseval column tails. Its
default stored assembly verifies only the stored finite matrix. --comparison-
assembly arb encloses physical entries and all comparison remainders. A
selected-m comparison is never promoted to D_ball: the end-to-end driver still
needs all m and a useful verified residual energy. No user-supplied 'verified'
flags are accepted. See the derivation for the precise sufficient theorem.

Before a continuum comparison, a local principal-symbol test can prove the
multiplier infeasible independently of all compact-tail estimates. Use
--symbol-probe --symbol-finite for the cheap analytic and finite falsifiers.
--interface-probe adds exact radial-interface waves and can export necessary
linear optimizer cuts. A shared-tau disk failure is a method obstruction,
not a continuum infeasibility witness.

Default dimensions are intentionally small. --dry-plan does no block assembly.
Output is JSONL on stdout only; imported research modules are read-only.
"""
from __future__ import annotations

import argparse
from dataclasses import dataclass
from fractions import Fraction as F
from functools import lru_cache
import hashlib
import json
import math
import os
from pathlib import Path
import sys
import time

for _key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
             "BLIS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_key] = "1"
sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
DEFAULT_COMPARISON_LAM = HERE.parent.parent / "runs/20261108-H100-zo32-gpu/lam.npy"
sys.path = [p for p in sys.path if Path(p).resolve() != HERE]
import numpy as np
import scipy.linalg as sla
sys.path.insert(0, str(HERE))
import zone_certify as zc
import enclosure_check as ec

START = time.perf_counter()
BITS = 160
DEN = 1 << BITS


def floorq(x):
    return F((x.numerator * DEN) // x.denominator, DEN)


def ceilq(x):
    return -floorq(-x)


class RI:
    """Exact rational intervals, outward rounded to a fixed dyadic grid.

    No libm result is used to establish an enclosure. Powers, square roots,
    exponentials, and pi below have explicit integer/rational proofs.
    """
    def __init__(self, lo=0, hi=None):
        if isinstance(lo, RI):
            self.lo, self.hi = lo.lo, lo.hi
            return
        self.lo, self.hi = floorq(F(lo)), ceilq(F(lo if hi is None else hi))
        if self.lo > self.hi:
            raise ValueError("reversed interval")

    def __add__(self, y):
        y = RI(y)
        return RI(self.lo+y.lo, self.hi+y.hi)
    __radd__ = __add__

    def __neg__(self):
        return RI(-self.hi, -self.lo)

    def __sub__(self, y):
        return self + -RI(y)

    def __rsub__(self, y):
        return RI(y) + -self

    def __mul__(self, y):
        y = RI(y)
        v = [self.lo*y.lo, self.lo*y.hi, self.hi*y.lo, self.hi*y.hi]
        return RI(min(v), max(v))
    __rmul__ = __mul__

    def __truediv__(self, y):
        y = RI(y)
        if y.lo <= 0 <= y.hi:
            raise ArithmeticError("interval division through zero")
        return self * RI(1/y.hi, 1/y.lo)

    def __rtruediv__(self, y):
        return RI(y)/self

    def __pow__(self, n):
        if n < 0:
            return RI(1)/(self**(-n))
        result, x = RI(1), self
        while n:
            if n & 1:
                result = result*x
            x = x*x
            n //= 2
        return result

    def sqrt(self):
        if self.lo < 0:
            raise ArithmeticError("negative square-root interval")
        def lower(x):
            return math.isqrt((x.numerator << (2*BITS)) // x.denominator)
        a, b = lower(self.lo), lower(self.hi)
        return RI(F(a, DEN), F(b + (F(b, DEN)**2 < self.hi), DEN))

    def exp(self):
        if self.lo < 0:
            if self.hi <= 0:
                return RI(1)/(-self).exp()
            return RI(RI(self.lo).exp().lo, RI(self.hi).exp().hi)
        n = max(128, int(self.hi)+32)
        term, total = RI(1), RI(1)
        for j in range(1, n+1):
            term = term*self/j
            total = total+term
        ratio = self/(n+2)
        if ratio.hi >= 1:
            raise ArithmeticError("invalid exponential remainder")
        rem = term*self/(n+1)/(1-ratio)
        return total+RI(0, rem.hi)

    def abs_upper(self):
        return max(abs(self.lo), abs(self.hi))


@lru_cache(None)
def pi_interval():
    def atan_recip(d, n):
        x, total = RI(F(1, d)), RI(0)
        for j in range(n):
            total = total + (-1)**j * x**(2*j+1)/(2*j+1)
        rem = (x**(2*n+1)/(2*n+1)).hi
        return total+RI(-rem, rem)
    # Machin identity; each alternating-series remainder is enclosed.
    return 16*atan_recip(5, 48)-4*atan_recip(239, 16)


def float_up(x):
    x = F(x)
    y = float(x)
    if not math.isfinite(y):
        raise ArithmeticError("non-finite conversion")
    return math.nextafter(y, math.inf) if F(y) < x else y


def float_down(x):
    return -float_up(-F(x))


def bounds(x):
    if isinstance(x, RI):
        return {"lower": float_down(x.lo), "upper": float_up(x.hi),
                "lower_exact": str(x.lo), "upper_exact": str(x.hi)}
    return bounds(RI(x))


def emit(case, **kw):
    print(json.dumps(zc._strict(dict(case=case, wall_s=time.perf_counter()-START, **kw)),
                     allow_nan=False), flush=True)


@dataclass(frozen=True)
class Fact:
    name: str
    value: RI | None
    scope: str
    method: str


def assemble_claim(facts, all_blocks, kappa, residual, base, target):
    """Final theorem gate. Missing facts cannot be replaced by numeric CLI flags."""
    required = {"analytic_base", "continuum_comparison", "coupling_delta",
                "continuum_residual", "uniform_m_tail"}
    proved = {x.name for x in facts if x.scope == "continuum_verified" and x.value is not None}
    missing = sorted(required-proved)
    if not all_blocks:
        missing.append("all finite m blocks")
    if missing or kappa is None or kappa.lo <= 0 or residual is None or base is None:
        return {"status": "refused", "continuum_certified": False,
                "missing_hypotheses": missing, "positive_kappa": bool(kappa and kappa.lo > 0)}
    result = base + residual**2/(2*kappa)
    return {"status": "certified", "continuum_certified": True,
            "statement": "D_ball <= " + repr(float_up(result.hi)),
            "D_ball_upper": float_up(result.hi), "below_target": result.hi < F(target),
            "target": str(target)}


def source_tail(M, radius, distance):
    pi, R, rs = pi_interval(), RI(radius), RI(radius)+RI(distance)
    k, X, xs = 2*pi, 2*pi*R, 2*pi*rs
    q, n = (R/rs)**2, M+1
    s0 = q**n/(1-q)
    s1 = q**n*(n/(1-q)+q/(1-q)**2)
    s2 = q**n*(n*n/(1-q)+2*n*q/(1-q)**2+q*(1+q)/(1-q)**3)
    cx = (1+X**2/3)**2+1
    return (R*(2*xs+X**2/(2*M+5)).exp()/(8*pi*rs**2)
            *(X**2*s0+cx*(s0+2*s1/xs+s2/xs**2))).sqrt()


def dynamic_hs(radius, terms=40):
    """Verified global ||K||_HS, polynomial integration with a Taylor tail.

    Integrate |t k_t|^2 and |t k_r|^2 against the exact ball-overlap
    polynomial. Real/imaginary polynomial coefficients are real intervals.
    The HS norm of the remainder is added using Minkowski's inequality.
    """
    pi, R = pi_interval(), RI(radius)
    k, X = 2*pi, 4*pi*R
    polys = []
    for radial in (False, True):
        real, imag = {}, {}
        for n in range(2, terms+1):
            c = -(2*(n-1) if radial else (n-1)**2)*k**n/(4*pi*math.factorial(n))
            dest = real if n % 2 == 0 else imag
            dest[n-2] = (-1)**(n//2)*c
        polys.append((real, imag))
    def moment(p):
        z = 2*R
        return pi/12*(16*R**3*z**(p+1)/(p+1)
                       -12*R**2*z**(p+2)/(p+2)+z**(p+4)/(p+4))
    total = RI(0)
    for weight, parts in zip((2, 1), polys):
        for pol in parts:
            for i, ci in pol.items():
                for j, cj in pol.items():
                    total += 4*pi*weight*ci*cj*moment(i+j)
    q = X/(terms+2)*RI(F(terms+1, terms))**2
    if q.hi >= 1 or total.lo < 0:
        raise ArithmeticError("K series precision/remainder failed")
    first = k**2/(4*pi)*X**(terms-1)/math.factorial(terms+1)/(1-q)
    et, er = terms**2*first, 2*terms*first
    tail = (4*pi**2*R**4*(2*et**2+er**2)).sqrt()
    norm = total.sqrt()
    return RI(max(F(0), norm.lo-tail.hi), norm.hi+tail.hi)


def scalar_enclosures(a, lam, tau, b):
    R, chi_r, chi_i = RI(a.R), RI(a.chi_real), RI(a.chi_imag)
    gamma = chi_i/(chi_r**2+chi_i**2)
    alpha, beta = chi_r/(chi_r**2+chi_i**2), 3*gamma
    nr, na = a.rzones, 3*a.bands
    l1, l2 = lam[:na*nr].reshape(na, nr), lam[na*nr:].reshape(na, nr)
    wlo, whi = [], []
    for cell in range(a.nrad):
        zone = cell*nr//a.nrad
        ts = []
        for edge in (cell, cell+1):
            pos = F(edge*nr, a.nrad)
            j = min(pos.numerator//pos.denominator, nr-1)
            ts.append(RI(tau[j])+(pos-j)*(RI(tau[j+1])-RI(tau[j])))
        for z in range(na):
            v = []
            for t in ts:
                x, y = RI(float(l1[z, zone])), RI(float(l2[z, zone]))
                v.append(beta-alpha*x+gamma*y-((x+t)**2+(y-RI(b))**2)/(4*t))
            wlo.append(min(x.lo for x in v))
            whi.append(min(x.hi for x in v))
    Aa = RI(max(F(t) for t in tau)).sqrt()
    Ma = max((RI(abs(F(tau[i+1])-F(tau[i])))/(2*R/nr*
              RI(min(F(tau[i]), F(tau[i+1]))).sqrt())).hi for i in range(nr))
    vn = max((RI(float(x))**2+(RI(float(y))-RI(b))**2).sqrt().hi
             for x, y in zip(l1.flat, l2.flat))
    ln = max((RI(float(x))**2+RI(float(y))**2).sqrt().hi for x, y in zip(l1.flat, l2.flat))
    Khs = dynamic_hs(a.R)
    J = a.tail_lmax
    th = RI(Ma)*R*(F(1, J+3)+F(J+2, J*(J+1)))
    tk = Khs/RI(2*J+3).sqrt()
    # Full-norm fallback, rigorously valid but generally much too pessimistic.
    Hfull = 2*Aa
    Zfull = 3*Aa*Hfull+Hfull**2+RI(vn)*Khs
    # W is the exact binary64 lower-envelope array used by every later Gram.
    # Its minimum may be one ulp below the rational endpoint; use that minimum.
    wcell = np.asarray([float_down(x) for x in wlo]).reshape(a.nrad, na).T
    data = dict(w_min=RI(float(wcell.min())), w_max=RI(float(wcell.max())), A_a=Aa, M_a=RI(Ma),
                V_norm=RI(vn), Lambda_norm=RI(ln), K_HS=Khs,
                H_angular_tail=th, K_angular_tail=tk, compact_full_norm=Zfull,
                global_Q_lower=RI(min(wlo))-Zfull,
                source_tail_both_m=source_tail(a.source_lmax, a.R, a.d))
    data["Q_norm_bound"] = beta+RI(ln)*(1/(chi_r**2+chi_i**2).sqrt()+1+Khs)
    data["source_total_bound_both_m"] = source_tail(0, a.R, a.d)
    emit("analytic_constants", scope="continuum_verified", method="directed dyadic rational arithmetic",
         constants={key: bounds(val) for key, val in data.items()},
         compact_radial_reserve="global fallback here; --comparison-assembly arb also computes projected HS residuals")
    if data["w_min"].lo > 0:
        emit("compact_fallback", scope="continuum_verified",
             C_over_W_lower=bounds(1-Zfull/data["w_min"]),
             method="discard all positive terms; bound the whole compact remainder",
             proves_complement_positive=(1-Zfull/data["w_min"]).lo > 0,
             warning="a negative lower bound is inconclusive, not a negative direction")
    return data, wcell


# Exact rational angular polynomials, shared by Arb assembly and local tests.
def padd(p, q):
    z = dict(p)
    for n, c in q.items():
        z[n] = z.get(n, 0)+c
    return {n: c for n, c in z.items() if c != 0}


def pmul(p, q):
    z = {}
    for i, a in p.items():
        for j, b in q.items():
            z[i+j] = z.get(i+j, 0)+a*b
    return {n: c for n, c in z.items() if c != 0}


def pscale(p, x):
    return {n: c*x for n, c in p.items() if c*x != 0}


def ipow(n):
    # Python complex ** may use transcendental evaluation at large exponents.
    return (1, 1j, -1, -1j)[n % 4]


@lru_cache(None)
def angular_polynomial(l, m, comp, physical):
    P = {l-2*j: F((-1)**j*math.factorial(2*l-2*j),
                    2**l*math.factorial(j)*math.factorial(l-j)*math.factorial(l-2*j))
         for j in range(l//2+1)}
    D = {n-m: c*F(math.factorial(n), math.factorial(n-m)) for n, c in P.items() if n >= m}
    norm = F((2*l+1)*math.factorial(l-m), math.factorial(l+m))
    if comp == "Y":
        return (D, m, norm, 1) if physical == 0 else ({}, 0, F(0), 1)
    if physical == 0:
        return {}, 0, F(0), 1
    norm /= l*(l+1)
    if m == 0:
        dy = {n-1: -n*c for n, c in D.items() if n}
        pp, power = dy, 1
        if (comp == "P" and physical == 1) or (comp == "T" and physical == 2):
            return pp, power, norm, 1 if comp == "P" else -1
        return {}, 0, F(0), 1
    derivative = {n-1: n*c for n, c in D.items() if n}
    dy = padd({n+1: m*c for n, c in D.items()}, pscale(pmul({0: 1, 2: -1}, derivative), -1))
    if comp == "P":
        return (dy, m-1, norm, 1) if physical == 1 else (pscale(D, m), m-1, norm, 1j)
    return (pscale(D, m), m-1, norm, 1j) if physical == 1 else (dy, m-1, norm, -1)


def arb_fraction(x):
    """Exact finite dyadic endpoint from python-flint, without decimal formatting."""
    man, ex = x.man_exp()
    return F(int(man)) * F(2)**int(ex)


class ArbAssembly:
    """Full interval assembly by analytic integration of convergent series.

    This avoids an unverified 32-versus-64 Gauss error estimate. Every radial
    entry is an integrated finite Laurent polynomial plus an explicit tail.
    """
    def __init__(self, a):
        from flint import arb, acb, acb_mat, ctx
        ctx.prec = max(a.bits, 4*max(a.lmax, a.tail_lmax, a.source_lmax)+128)
        if hasattr(ctx, "threads"):
            ctx.threads = 1
        self.arb, self.acb, self.acb_mat, self.a = arb, acb, acb_mat, a
        self.pi, self.k = arb.pi(), 2*arb.pi()
        self.R, self.d = arb(a.R), arb(a.d)
        self.edges = [self.R*i/a.nrad for i in range(a.nrad+1)]
        self.vol = [(self.edges[i+1]**3-self.edges[i]**3)/3 for i in range(a.nrad)]
        self.angular_cache, self.radial_cache = {}, {}
        self.smooth_moment_cache = {}

    def smooth_moments(self, degree):
        """Arb integrals of x^n phi_b(acos x), including all ramp end tails.

        Integrate meromorphic functions on an interior ramp, split at t=1/2.
        The omitted t<eta and t>1-eta strips have an explicit exponential
        envelope. No smooth-band quadrature difference is used as an error.
        """
        if degree in self.smooth_moment_cache:
            return self.smooth_moment_cache[degree]
        eps = self.arb(self.a.band_smooth)
        edges = [self.pi*j/self.a.bands for j in range(self.a.bands+1)]
        moments = [[(edges[b].cos()**(n+1)-edges[b+1].cos()**(n+1))/(n+1)
                    for n in range(degree+1)] for b in range(self.a.bands)]
        # Far smaller than conversion errors, even after polynomial cancellation.
        eta = self.arb(1)/(8*max(self.a.bits, 4*degree+128))
        end_error = 4*eps*eta*(-1/eta+1/(1-eta)).exp()
        for b, edge in enumerate(edges[1:-1]):
            for n in range(degree+1):
                correction = self.acb(0)
                for lo, hi, step in ((eta, self.arb(.5), 0), (self.arb(.5), 1-eta, 1)):
                    def integrand(t, analytic, n=n, step=step, edge=edge):
                        theta = edge+eps*(2*t-1)
                        u, v = (-1/t).exp(), (-1/(1-t)).exp()
                        return 2*eps*theta.sin()*theta.cos()**n*(u/(u+v)-step)
                    correction += self.acb.integral(integrand, lo, hi)
                correction = self.widen(correction, end_error).real
                moments[b][n] -= correction
                moments[b+1][n] += correction
        self.smooth_moment_cache[degree] = moments
        return moments

    def real(self, x):
        return self.arb(x.numerator)/x.denominator if isinstance(x, F) else self.arb(x)

    def ri(self, x):
        return RI(arb_fraction(x.lower()), arb_fraction(x.upper()))

    def pair(self, x):
        x = self.acb(x)
        re, im = float(x.real.mid()), float(x.imag.mid())
        # The verifier permits normal binary64 inputs. Absorb any subnormal
        # midpoint into the ball radius rather than silently dropping it.
        c = complex(0. if abs(re) < 2.**-1022 else re,
                    0. if abs(im) < 2.**-1022 else im)
        er = (x-self.acb(c)).abs_upper()
        return c, float_up(arb_fraction(er))

    def pack(self, values):
        arr = np.asarray(values, dtype=object)
        mid, rad = np.zeros(arr.shape, complex), np.zeros(arr.shape)
        for idx in np.ndindex(arr.shape):
            mid[idx], rad[idx] = self.pair(arr[idx])
        return mid, rad

    def widen(self, x, err):
        e = self.real(err).abs_upper()
        return self.acb(x)+self.acb(self.arb(0, e), self.arb(0, e))

    def overlaps(self, m, left, right):
        key = m, left, right
        if key in self.angular_cache:
            return self.angular_cache[key]
        il, ir = zc.sz.angular_index(m, left), zc.sz.angular_index(m, right)
        edges = [(self.arb(j)/self.a.bands).cos_pi() for j in range(self.a.bands+1)]
        out = np.empty((3*self.a.bands, len(il), len(ir)), dtype=object)
        # Polynomial coefficient matrices and exact weighted moments avoid
        # Python pairwise convolutions. All matrix products remain Arb balls.
        for phys in range(3):
            pl = [angular_polynomial(l, m, c, phys) for l, c in il]
            pr = [angular_polynomial(l, m, c, phys) for l, c in ir]
            powers = {p[1] for p in pl+pr if p[0]}
            if len(powers) != 1:
                raise ArithmeticError("unexpected angular weight power")
            power = powers.pop()
            dl = max(max(p[0], default=0) for p in pl)
            dr = max(max(p[0], default=0) for p in pr)
            def coefficients(ps, degree):
                vals = []
                for p, _, norm, phase in ps:
                    factor = self.real(norm/2).sqrt()*self.acb(phase)
                    vals.append([factor*self.real(p.get(j, F(0))) for j in range(degree+1)])
                return self.acb_mat(vals)
            Cl, Cr = coefficients(pl, dl), coefficients(pr, dr)
            for band in range(self.a.bands):
                hi, lo = edges[band], edges[band+1]
                degree = dl+dr+2*power
                basic = (self.smooth_moments(2*max(left, right)+2)[band][:degree+1]
                         if getattr(self.a, "band_smooth", 0.) else
                         [(hi**(j+1)-lo**(j+1))/(j+1) for j in range(degree+1)])
                moments = [sum(((-1)**t*math.comb(power, t)*basic[j+2*t]
                                for t in range(power+1)), self.arb(0)) for j in range(dl+dr+1)]
                H = self.acb_mat([[moments[i+j] for j in range(dr+1)] for i in range(dl+1)])
                gram = (Cl.conjugate()*H)*Cr.transpose()
                for i in range(len(il)):
                    for j in range(len(ir)):
                        out[3*band+phys, i, j] = gram[i, j]
        result = self.pack(out)
        self.angular_cache[key] = result
        return result

    def series(self, l, sector):
        """(regular polynomial/error, outgoing polynomial/error), component lists."""
        P, T = self.a.series_terms, self.a.exp_terms
        X = self.k*self.R
        df = math.prod(range(1, 2*l+2, 2))
        js, je, hs, he = [], [], [], []
        hbase = {}
        for q in range(l+1):
            A = F(math.factorial(l+q), 2**q*math.factorial(q)*math.factorial(l-q))
            hbase[-q-1] = self.acb(ipow(q-l-1))*self.real(A)
        for component in range(1 if sector == "M" else 2):
            jp, coeff = {}, F(1, df)
            for p in range(P+2):
                power = l+2*p if sector == "M" else l+2*p-1
                mult = self.arb(1) if sector == "M" else (
                    self.arb(l+2*p+1) if component == 0 else self.arb(l*(l+1)).sqrt())
                val = self.real(coeff)*mult*self.k**power
                if p <= P:
                    jp[power] = self.acb(val)
                else:
                    ratio = X**2/(2*(P+2)*(2*l+2*P+5))
                    if sector == "N" and component == 0:
                        ratio *= self.arb(l+2*P+5)/(l+2*P+3)
                    if not ratio < 1:
                        raise ArithmeticError("regular Bessel remainder ratio")
                    je.append({power: val.abs_upper()/(1-ratio)})
                coeff *= F(-1, 2*(p+1)*(2*l+2*p+3))
            js.append(jp)
            hb = {}
            for power, v in hbase.items():
                if sector == "M":
                    hb[power] = v
                elif component == 0:
                    hb = padd(hb, {power: self.acb(1j)*v, power-1: (power+1)*v})
                else:
                    hb[power-1] = self.arb(l*(l+1)).sqrt()*v
            hb = {p: v*self.k**p for p, v in hb.items()}
            ep = {p: self.acb(1j)**p*self.k**p/math.factorial(p) for p in range(T+1)}
            hs.append(pmul(hb, ep))
            ratio = X/(T+2)
            if not ratio < 1:
                raise ArithmeticError("outgoing exponential remainder ratio")
            rem = self.k**(T+1)/math.factorial(T+1)/(1-ratio)
            he.append({p+T+1: v.abs_upper()*rem for p, v in hb.items()})
        return js, je, hs, he

    def moment(self, p, lo, hi):
        if p == -1:
            if not lo > 0:
                raise ArithmeticError("unremoved logarithmic endpoint")
            return (hi/lo).log()
        if p < -1 and not lo > 0:
            raise ArithmeticError("unremoved singular power")
        return (hi**(p+1)-lo**(p+1))/(p+1)

    def integral(self, p, lo, hi):
        return sum((v*self.moment(n+2, lo, hi) for n, v in p.items()), self.acb(0))

    def triangle(self, p, q, lo, hi):
        # Weighted ordered integral: r>s, measure r^2 s^2 dr ds.
        answer, moments = self.acb(0), {}
        def mom(n):
            if n not in moments:
                moments[n] = self.moment(n, lo, hi)
            return moments[n]
        for h, ch in p.items():
            for j, cj in q.items():
                if j+3 <= 0 or h+j+6 <= 0:
                    raise ArithmeticError("triangle has an unremoved singularity")
                part = mom(h+j+5)
                if lo > 0:
                    part -= lo**(j+3)*mom(h+2)
                answer += ch*cj*part/(j+3)
        return answer

    def radial(self, l, sector, green=True):
        key = l, sector, green
        if key in self.radial_cache:
            return self.radial_cache[key]
        js, je, hs, he = self.series(l, sector)
        nc, nr = len(js), self.a.nrad
        J = [[None]*nr for _ in range(nc)]
        H = [[None]*nr for _ in range(nc)]
        for c in range(nc):
            for i in range(nr):
                lo, hi = self.edges[i:i+2]
                J[c][i] = self.widen(self.integral(js[c], lo, hi),
                                      self.integral(je[c], lo, hi).real)
                if green and i:
                    H[c][i] = self.widen(self.integral(hs[c], lo, hi),
                                          self.integral(he[c], lo, hi).real)
        u = [J[c][i]/self.vol[i].sqrt() for c in range(nc) for i in range(nr)]
        G = None
        if green:
            G = np.empty((nc*nr, nc*nr), dtype=object)
            for c in range(nc):
                for d in range(nc):
                    ah = {p: x.abs_upper() for p, x in hs[c].items()}
                    aj = {p: x.abs_upper() for p, x in js[d].items()}
                    ahd = {p: x.abs_upper() for p, x in hs[d].items()}
                    ajc = {p: x.abs_upper() for p, x in js[c].items()}
                    for i in range(nr):
                        for j in range(nr):
                            if i > j:
                                g = H[c][i]*J[d][j]/(self.vol[i]*self.vol[j]).sqrt()
                            elif i < j:
                                g = J[c][i]*H[d][j]/(self.vol[i]*self.vol[j]).sqrt()
                            else:
                                lo, hi = self.edges[i:i+2]
                                g = self.triangle(hs[c], js[d], lo, hi)+self.triangle(hs[d], js[c], lo, hi)
                                err = self.acb(0)
                                for hp, jp in ((ah, je[d]), (he[c], aj), (he[c], je[d]),
                                               (ahd, je[c]), (he[d], ajc), (he[d], je[c])):
                                    err += self.triangle(hp, jp, lo, hi)
                                g = self.widen(g, err.real)/self.vol[i]
                            G[c*nr+i, d*nr+j] = self.acb(1j)*self.k**3*g
                            if sector == "N" and c == d == 1 and i == j:
                                G[c*nr+i, d*nr+j] -= 1
        result = (self.pack(G) if green else None, u)
        self.radial_cache[key] = result
        return result

    def source_fields(self, L):
        nr = self.a.nrad
        E, f = [], []
        xs = self.k*(self.R+self.d)
        for l in range(1, L+1):
            coeff = (self.arb(2*l+1)/(16*self.pi)).sqrt()
            # Finite outgoing Hankel formula evaluated without quadrature.
            h, dh = self.acb(0), self.acb(0)
            for q in range(l+1):
                c = self.acb(1j)**(q-l-1)*self.real(F(math.factorial(l+q),
                    2**q*math.factorial(q)*math.factorial(l-q)))
                h += c*xs**(-q-1)
                dh += c*(self.acb(1j)*xs**(-q-1)-q*xs**(-q-2))
            h *= (self.acb(1j)*xs).exp()
            dh *= (self.acb(1j)*xs).exp()
            for sector in ("M", "N"):
                _, u = self.radial(l, sector, green=False)
                s = self.acb(1j)*coeff*h if sector == "M" else -coeff*dh
                t = -self.acb(1j)*coeff*h if sector == "M" else -coeff*dh
                for uj in u:
                    E.append(-self.k**2*s*uj)
                    g = self.acb(1j)*self.k**3*t*uj
                    f.append(-g.conjugate()/(2*self.pi/3))
        assert len(E) == 3*L*nr
        return self.pack(E), self.pack(f)

    def block(self, m):
        L, nr = self.a.lmax, self.a.nrad
        idx = zc.sz.angular_index(m, L)
        n = len(idx)*nr
        U, eU = np.zeros((n, n), complex), np.zeros((n, n))
        chi = self.acb(self.arb(self.a.chi_real), self.arb(self.a.chi_imag))
        inv, einv = self.pair(1/chi)
        pos = 0
        for l in sorted({l for l, _ in idx}):
            if l == 0:
                U[pos:pos+nr, pos:pos+nr] = np.eye(nr)*(1+inv)
                eU[pos:pos+nr, pos:pos+nr] = np.eye(nr)*(einv+8*zc.U*abs(1+inv))
                pos += nr
                continue
            for sector, size in (("M", nr), ("N", 2*nr)):
                ((g, eg), _) = self.radial(l, sector)
                sl = slice(pos, pos+size)
                U[sl, sl], eU[sl, sl] = -g, eg
                for i in range(pos, pos+size):
                    U[i, i] += inv
                    eU[i, i] = float_up(F(eU[i, i])+F(einv)+F(8*zc.U)*F(abs(U[i, i])))
                pos += size
        O, eO = self.overlaps(m, L, L)
        return {"m": m, "U": U, "O": O, "g": np.zeros(n, complex), "PE": None,
                "mult": 2 if m == 1 else 0}, eU, eO


def add_up(x, y, ops=zc.CPU):
    xp = ops.xp
    return xp.nextafter(x+y, math.inf)+zc.TINY


def mul_up(x, y, ops=zc.CPU):
    """Upward nonnegative scalar/elementwise product, including underflow."""
    return ops.xp.nextafter(x*y, math.inf)+zc.TINY


def abs_up(x, ops=zc.CPU):
    return ops.xp.nextafter(ops.abs(x)*(1+8*zc.U), math.inf)+zc.TINY


def positive_product(x, y, ops=zc.CPU):
    if x.shape[-1] != y.shape[0]:
        raise ValueError("product dimensions")
    n = x.shape[-1]
    gu = float_up(F(n, 2**53)/(1-F(n, 2**53)))
    # Exact gamma upper bound and a second outward rounding after division.
    denominator = float_down(1-F(gu))
    if denominator <= 0:
        raise ArithmeticError("gamma_n precondition")
    out = ops.dot(x, y)
    return ops.xp.nextafter((out+zc.TINY)/denominator, math.inf)+zc.TINY


def complex_product(A, eA, B, eB, ops=zc.CPU):
    """Disc error matrices; verified complex product using four real products."""
    c, ac = zc.cmatmul(A, B, ops)
    n = A.shape[-1]
    rnd = zc.SAFE*(2*zc.gam(n+2)*ac*(1+zc.gam(n))+zc.TINY)
    error = add_up(rnd, positive_product(abs_up(A, ops), eB, ops), ops)
    error = add_up(error, positive_product(eA, abs_up(B, ops), ops), ops)
    error = add_up(error, positive_product(eA, eB, ops), ops)
    return c, error


def subtract(A, eA, B, eB, ops=zc.CPU):
    c = A-B
    err = add_up(eA, eB, ops)
    return c, add_up(err, 4*zc.U*abs_up(c, ops)+zc.TINY, ops)


def multiplier(O, eO, coefficients):
    """Complex multiplier, with all assembly rounding and overlap uncertainty."""
    nr, na = coefficients.shape[1], O.shape[1]
    mid = np.zeros((na*nr, O.shape[2]*nr), complex)
    err = np.zeros(mid.shape)
    for i in range(nr):
        sl = (slice(i, None, nr), slice(i, None, nr))
        for z, coefficient in enumerate(coefficients[:, i]):
            p = O[z]*coefficient
            ep = add_up(mul_up(abs_up(np.asarray(coefficient)), eO[z]), 8*zc.U*abs_up(p))
            v = mid[sl]+p
            err[sl] = add_up(add_up(err[sl], ep), 4*zc.U*abs_up(v))
            mid[sl] = v
    return mid, err


def physical_Q(builder, blk, eU, eO, lam, ops):
    """Feed analytic input error into zone_certify's existing entrywise eQ.

    Analytic error products use U's exact l-block structure on CPU or GPU;
    only the final entrywise error matrix is dense. The stored midpoint
    assembly remains zone_certify's own implementation.
    """
    a, xp = builder.a, ops.xp
    nr, nz = a.nrad, 3*a.bands*a.rzones
    rz = np.arange(nr)*a.rzones//nr
    chi = builder.acb(builder.arb(a.chi_real), builder.arb(a.chi_imag))
    gamma = -(1/chi).imag
    beta, ebeta = builder.pair(3*gamma)
    beta = beta.real
    device_blk = ops.block(blk)
    Q, eQ = zc.assemble(device_blk, lam[:nz], lam[nz:], beta, rz, a.rzones, ops)
    del device_blk
    n = len(blk["U"])
    extra = xp.zeros((n, n))
    coef = abs(lam[:nz].reshape(-1, a.rzones))+abs(lam[nz:].reshape(-1, a.rzones))
    coef = np.nextafter(coef, math.inf)
    Oabs = abs_up(blk["O"])
    for start, end in zc.block_slices(blk, nr):
        first, last = start//nr, end//nr
        aL, eL = np.zeros((n, end-start)), np.zeros((n, end-start))
        for cell in range(nr):
            zcidx = rz[cell]
            for z in range(len(coef)):
                row = slice(cell, None, nr)
                col = slice(cell, None, nr)
                aL[row, col] = add_up(aL[row, col],
                                      np.nextafter(coef[z, zcidx]*Oabs[z, :, first:last], math.inf))
                eL[row, col] = add_up(eL[row, col],
                                      np.nextafter(coef[z, zcidx]*eO[z, :, first:last], math.inf))
        u, eu = xp.asarray(blk["U"][start:end, start:end]), xp.asarray(eU[start:end, start:end])
        al, el = xp.asarray(aL), xp.asarray(eL)
        extra[:, start:end] = add_up(positive_product(al, eu, ops),
                                     positive_product(el, add_up(abs_up(u, ops), eu, ops), ops), ops)
        del u, eu, al, el, aL, eL
    # Q=beta I-Herm(Lambda U). Half of a symmetric modulus enclosure.
    for s in range(0, n, zc.TILE):
        e = min(s+zc.TILE, n)
        part = xp.nextafter((extra[s:e]+extra[:, s:e].T)/2, math.inf)+zc.TINY
        eQ[s:e] = add_up(eQ[s:e], part, ops)
    ii = xp.arange(n)
    eQ[ii, ii] = add_up(eQ[ii, ii], ebeta, ops)
    del extra
    ops.clear()
    return Q, eQ


def physical_rhs(builder, lam, scalar):
    a = builder.a
    (E, eE), (f, ef) = builder.source_fields(a.source_lmax)
    O, eO = builder.overlaps(1, a.lmax, a.source_lmax)
    nz = 3*a.bands*a.rzones
    rz = np.arange(a.nrad)*a.rzones//a.nrad
    coeff = (lam[:nz]-1j*lam[nz:]).reshape(-1, a.rzones)[:, rz]
    # Assemble each radial column independently to avoid a large rectangular kron.
    nc, ns = 3*a.lmax, 3*a.source_lmax
    E, eE = E.reshape(ns, a.nrad), eE.reshape(ns, a.nrad)
    out, err = np.zeros((nc, a.nrad), complex), np.zeros((nc, a.nrad))
    for cell in range(a.nrad):
        A, eA = multiplier(O, eO, coeff[:, cell:cell+1])
        y, ey = complex_product(A, eA, E[:, cell, None], eE[:, cell, None])
        out[:, cell], err[:, cell] = y[:, 0], ey[:, 0]
    out, err = subtract(f[:nc*a.nrad], ef[:nc*a.nrad], out.reshape(-1), err.reshape(-1))
    # The omitted source can fold into the retained modes through multiplication.
    src = (scalar["Lambda_norm"]*scalar["source_tail_both_m"]/RI(2).sqrt()).hi
    err = add_up(err, float_up(src))
    return out, err


def verified_upper_eigenvalue(H, eH, ops=zc.CPU):
    """Largest eigenvalue upper bound: shift witness, with a Frobenius fallback."""
    n, xp = len(H), ops.xp
    # A Hermitian centre is required; include the symmetrization rounding.
    Hh = (H+H.conj().T)/2
    eH = add_up(add_up(eH, eH.T, ops)/2, 4*zc.U*abs_up(Hh, ops), ops)
    rough = zc.fnorm_up(add_up(abs_up(Hh, ops), eH, ops), ops)
    if ops.device == "gpu":
        # Avoid a full GPU eigendecomposition; the norm is already a proof.
        return RI(rough), {"method": "verified Frobenius upper bound"}
    try:
        estimate = float(sla.eigh(Hh, eigvals_only=True, subset_by_index=[n-1, n-1])[0])
    except np.linalg.LinAlgError:
        estimate = float(sla.eigvalsh(Hh, driver="evd")[-1])
    estimate = max(0., estimate)
    for slack in (1e-6, 1e-3, .1):
        lam = float_up(F(estimate)+F(slack)*max(F(estimate), F(1, 10**12))+F(zc.fnorm_up(eH)))
        C, eC = subtract(lam*np.eye(n, dtype=complex), np.zeros((n, n)), Hh, eH)
        mu, info = zc.lambda_min_lower(C, eC)
        if mu > 0:
            return RI(lam), {"method": "Cholesky witness for lambda I-H", "mu": mu, **info}
    return RI(rough), {"method": "verified Frobenius fallback"}


def verified_generalized(A, eA, W, eW, ops=zc.CPU):
    """Finite-only generalized lower bound; never a continuum extension."""
    if ops.device == "gpu":
        return None, {"status": "skipped", "reason": "finite generalized diagnostic is CPU-only"}
    guess = float(sla.eigh(ec.herm(A), ec.herm(W), eigvals_only=True, subset_by_index=[0, 0])[0])
    for frac in (.99, .9, .5):
        kappa = float_down(F(guess)*F(frac))
        if kappa <= 0:
            continue
        scaled = kappa*W
        es = add_up(mul_up(abs(kappa), eW), 4*zc.U*abs_up(scaled))
        H, eH = subtract(A, eA, scaled, es)
        mu, info = zc.lambda_min_lower(H, eH)
        if mu > 0:
            return RI(kappa), {"status": "verified_finite_only", "mu": mu, "float_candidate": guess, **info}
    return None, {"status": "refused", "float_candidate": guess}


def coupling_delta(builder, m, Q, eQ, lam, scalar, ops):
    """Verified E15/E16 for exact analytic columns E13 (no radial projection).

    The inverse of the floating Cholesky factor is itself residual-checked.
    CPU reference path. Its exact column Gram in obligation 2 is still needed.
    """
    if ops.device != "cpu":
        emit("coupling_delta", m=m, scope="missing",
             reason="scaled-tail Gram currently has a CPU reference implementation only")
        return None
    a, n = builder.a, len(Q)
    L = sla.cholesky(Q, lower=True)
    Z = sla.solve_triangular(L, np.eye(n), lower=True)
    zeros = np.zeros_like(eQ)
    ZL, eZL = complex_product(Z, zeros, L, zeros)
    rZ, erZ = subtract(np.eye(n, dtype=complex), zeros, ZL, eZL)
    eta = RI(zc.fnorm_up(add_up(abs_up(rZ), erZ)))
    if eta.hi >= 1:
        raise ArithmeticError("factor inverse residual >= 1")
    LL, eLL = complex_product(L, zeros, L.conj().T, zeros)
    difference, ed = subtract(Q, eQ, LL, eLL)
    h, eh = complex_product(Z, zeros, difference, ed)
    h, eh = complex_product(h, eh, Z.conj().T, zeros)
    epsA = RI(zc.fnorm_up(add_up(abs_up(h), eh)))/(1-eta)**2
    if epsA.hi >= 1:
        raise ArithmeticError("relative analytic base-factor error >= 1")
    nz = 3*a.bands*a.rzones
    rz = np.arange(a.nrad)*a.rzones//a.nrad
    l1, l2 = lam[:nz].reshape(-1, a.rzones), lam[nz:].reshape(-1, a.rzones)
    # Subtraction l2-b is enclosed with Arb before conversion to coefficients.
    vb = np.empty(l1.shape, object)
    vb2 = np.empty(l1.shape, object)
    for idx in np.ndindex(l1.shape):
        v = builder.acb(builder.arb(float(l1[idx])), -(builder.arb(float(l2[idx]))-builder.arb(a.effective_b)))
        vb[idx], vb2[idx] = v.conjugate(), v.abs_upper()**2
    vc, ve = builder.pack(vb)
    # Use |V|^2 balls, rather than squaring an upper bound, for Parseval subtraction.
    for idx in np.ndindex(l1.shape):
        v = vb[idx]
        vb2[idx] = v.real**2+v.imag**2
    v2, ev2 = builder.pack(vb2)
    O, eO = builder.overlaps(m, a.lmax, a.lmax)
    full, efull = multiplier(O, eO, v2[:, rz])
    # Additional uncertainty from rounded multiplier coefficients.
    for cell in range(a.nrad):
        sl = (slice(cell, None, a.nrad), slice(cell, None, a.nrad))
        for z in range(len(v2)):
            efull[sl] = add_up(efull[sl], mul_up(ev2[z, rz[cell]], add_up(abs_up(O[z]), eO[z])))
    Or, eOr = builder.overlaps(m, a.tail_lmax, a.lmax)
    rectangular, er = multiplier(Or, eOr, vc[:, rz])
    for cell in range(a.nrad):
        sl = (slice(cell, None, a.nrad), slice(cell, None, a.nrad))
        for z in range(len(vc)):
            er[sl] = add_up(er[sl], mul_up(ve[z, rz[cell]], add_up(abs_up(Or[z]), eOr[z])))
    proj, ep = complex_product(rectangular.conj().T, er.T, rectangular, er)
    T, eT = subtract(full, efull, proj, ep)
    h, eh = complex_product(Z, zeros, T, eT)
    h, eh = complex_product(h, eh, Z.conj().T, zeros)
    top, proof = verified_upper_eigenvalue(h, eh)
    top = top/((1-epsA)*(1-eta)**2)
    delta = (1+scalar["K_angular_tail"])/2*(top/scalar["w_min"]).sqrt()
    emit("coupling_delta", m=m, scope="continuum_verified", method="E13-E16, analytic radial columns",
         delta=bounds(delta), scaled_tail_gram_norm=bounds(top), epsilon_A=bounds(epsA),
         inverse_factor_residual=bounds(eta), spectral_proof=proof,
         radial_column_error=0, radial_column_error_reason="columns defined as exact analytic fields; not cell projections",
         remaining_dependency="the continuum Gram of these exact columns is not yet assembled")
    return delta


def full_norm_fallback(scalar, mu, rhs_energy=None):
    """All-radial/all-angular Schur and residual bounds, with no truncation.

    This intentionally crude alternative can be evaluated before a sharp
    continuum Gram exists. It includes every multiplication interface by
    L-infinity operator norms. At the requested witness its kappa is negative.
    For the residual take x=0 in E18, tilde(e_E)=0 and bound the entire field.
    Thus no omitted band tail is silently assigned zero.
    """
    w, q = scalar["w_min"], scalar["Q_norm_bound"]
    kap = 1-scalar["compact_full_norm"]/w-q**2/(RI(mu)*w)
    if rhs_energy is None:
        return kap, None
    rnorm = (3+scalar["Lambda_norm"])*scalar["source_total_bound_both_m"]/RI(2).sqrt()
    gamma_B = q/(RI(mu)*w).sqrt()
    rho = rnorm/w.sqrt()+gamma_B*RI(rhs_energy).sqrt()
    emit("continuum_residual_fallback", scope="continuum_verified",
         residual_norm=bounds(rho), source_and_multiplier_norm=bounds(rnorm),
         gamma_B=bounds(gamma_B), base_residual_energy=bounds(RI(rhs_energy)),
         approximate_solution="zero; E_w=0; the entire residual is enclosed as error",
         source_tail="E21 with M=0 bounds the complete source",
         band_tail="all orders included by the exact L-infinity multiplier norm; no tail truncation",
         useful_for_target=False,
         sharp_residual_energy="not implemented; this fallback preserves no cancellation")
    return kap, rho


class OM:
    """Matrix midpoint with a verified spectral-norm error bound.

    Dense CPU reference. Floating inputs with zero radius mean exactly those
    binary64 entries, never an assertion about their physical quadrature.
    """
    def __init__(self, x, error=0):
        self.x = np.asarray(x, complex)
        self.e = F(error)
        if (self.e < 0 or not zc._range_ok(self.x)
                or (max(self.x.shape, default=0)**2+2)*zc.U*2**20 >= 1):
            raise ArithmeticError("invalid operator enclosure")

    @classmethod
    def entries(cls, x, error):
        return cls(x, F(zc.fnorm_up(np.asarray(error, float))))

    @property
    def H(self):
        return OM(self.x.conj().T, self.e)

    def frob(self):
        return F(zc.fnorm_up(abs_up(self.x)))+self.e

    def midnorm(self):
        if not self.x.size:
            return F(0)
        if not hasattr(self, "_midnorm"):
            ab = abs_up(self.x)
            n = max(self.x.shape)+4
            gamma = F(n, 2**53)/(1-F(n, 2**53))
            one = F(float(np.max(np.sum(ab, axis=0))))/(1-gamma)+F(zc.TINY)
            inf = F(float(np.max(np.sum(ab, axis=1))))/(1-gamma)+F(zc.TINY)
            self._midnorm = min(F(zc.fnorm_up(ab)), (RI(one)*RI(inf)).sqrt().hi)
        return self._midnorm

    def __add__(self, b):
        if not isinstance(b, OM):
            b = OM(b)
        x = self.x+b.x
        rnd = F(zc.fnorm_up(4*zc.U*abs_up(x)+zc.TINY))
        return OM(x, self.e+b.e+rnd)

    def __neg__(self):
        return OM(-self.x, self.e)

    def __sub__(self, b):
        return self+-b

    def __matmul__(self, b):
        x, ab = zc.cmatmul(self.x, b.x)
        n = self.x.shape[-1]
        er = zc.SAFE*(2*zc.gam(n+2)*ab*(1+zc.gam(n))+zc.TINY)
        e = F(zc.fnorm_up(er))+self.midnorm()*b.e+self.e*b.midnorm()+self.e*b.e
        return OM(x, e)

    def scale(self, s):
        s = float(s)
        x = s*self.x
        er = F(zc.fnorm_up(4*zc.U*abs_up(x)+zc.TINY))
        return OM(x, abs(F(s))*self.e+er)

    def herm(self):
        return (self+self.H).scale(.5)

    def upper(self):
        top, proof = verified_upper_eigenvalue(self.x, np.zeros(self.x.shape))
        return RI(top.hi+self.e), proof

    def norm(self):
        # Eigenvalue candidate is untrusted; the shifted Cholesky is the proof.
        if not self.x.size:
            return RI(0)
        gram = self.H@self if self.x.shape[1] <= self.x.shape[0] else self@self.H
        top, _ = gram.herm().upper()
        return RI(min((RI(max(F(0), top.hi)).sqrt()).hi, self.midnorm()+self.e))


def enclosed_inverse(H, lower):
    """Enclose an inverse using a known analytic positive lower bound."""
    lower = F(lower)
    if lower <= 0:
        raise ArithmeticError("inverse needs a proved positive lower bound")
    X = OM(sla.solve(ec.herm(H.x), np.eye(len(H.x)), assume_a="pos"))
    residual = OM(np.eye(len(H.x)))-H@X
    return OM(X.x, residual.frob()/lower)


def exact_nested_split(nbase, nfine, abase, afine):
    """Enclosed algebraic Householder split in physical volume-normalized cells.

    Radius cancels from all volume ratios. The represented exact P,E are
    orthonormal, include the whole coarse basis, and include new angular modes.
    """
    if nfine % nbase or afine < abase:
        raise ValueError("auxiliary space must contain the base")
    f = nfine//nbase
    pr, er = np.zeros((nfine, nbase)), np.zeros((nfine, nbase))
    pc, ec_ = np.zeros((nfine, nfine-nbase)), np.zeros((nfine, nfine-nbase))
    def put(x, e, index, ball):
        mid = float((ball.lo+ball.hi)/2)
        x[index] = mid
        e[index] = float_up(max(abs(ball.lo-F(mid)), abs(ball.hi-F(mid))))
    for i in range(nbase):
        weights = [RI(F((j+1)**3-j**3, ((i+1)*f)**3-(i*f)**3)).sqrt()
                   for j in range(i*f, (i+1)*f)]
        for j, v in enumerate(weights):
            put(pr, er, (i*f+j, i), v)
        if f == 1:
            continue
        u = [RI(int(j == 0))-v for j, v in enumerate(weights)]
        den = sum((v*v for v in u), RI(0))
        for j in range(f):
            for k in range(1, f):
                put(pc, ec_, (i*f+j, i*(f-1)+k-1), RI(int(j == k))-2*u[j]*u[k]/den)
    P = np.zeros((afine*nfine, abase*nbase))
    ep = np.zeros(P.shape)
    P[:abase*nfine] = np.kron(np.eye(abase), pr)
    ep[:abase*nfine] = np.kron(np.eye(abase), er)
    E = sla.block_diag(np.kron(np.eye(abase), pc), np.eye((afine-abase)*nfine))
    ee = sla.block_diag(np.kron(np.eye(abase), ec_), np.zeros(((afine-abase)*nfine,)*2))
    return OM.entries(P, ep), OM.entries(E, ee)


def finite_schur_witness(A, B, C, W, proposed=None, coupling_factor=1., candidate_M=None):
    """Verified generalized Schur lower bound, using an augmented Cholesky.

    Proves C-coupling_factor*B* A^-1 B >= kappa W. Inverses and
    eigensolvers only choose the trial kappa. The proof tests the full block
    matrix; entry integration uncertainty is included in the scalar radius.
    """
    M = candidate_M if candidate_M is not None else (
        B.x.conj().T@sla.solve(ec.herm(A.x), B.x, assume_a="pos") if len(A.x) else np.zeros(C.x.shape))
    S = ec.herm(C.x-coupling_factor*M)
    guess = float(pencil_vectors(S, sla.cholesky(ec.herm(W.x), lower=True), 1)[0][0])
    candidates = [proposed] if proposed is not None else [guess-abs(guess)*t-1e-7 for t in (.001, .01, .1)]
    bs = RI(coupling_factor).sqrt()
    sc = float((bs.lo+bs.hi)/2)
    bscaled = B.scale(sc)
    bscaled.e += max(abs(bs.lo-F(sc)), abs(bs.hi-F(sc)))*B.frob()
    for trial in candidates:
        trial = float(trial)
        H = C-W.scale(trial)
        block = np.block([[A.x, bscaled.x], [bscaled.x.conj().T, H.x]])
        radius = A.e+2*bscaled.e+H.e
        lower, proof = zc.lambda_min_lower(ec.herm(block), np.zeros(block.shape))
        rounding = F(zc.fnorm_up(4*zc.U*abs_up(block)+zc.TINY))
        if F(lower) > radius+rounding:
            return RI(trial), dict(status="verified_finite", candidate=guess,
                                  block_lambda_min=lower, operator_radius=float_up(radius+rounding), **proof)
    return None, dict(status="refused_finite", candidate=guess,
                      operator_radius=float_up(radius+rounding), block_lambda_min=lower)


def schur_rayleigh_upper(A, B, C, W, M, inverse_B, coupling_factor=1.):
    """A verified upper bound on the least generalized Schur eigenvalue.

    Any augmented test vector gives an upper bound, so the candidate solve
    need not be trusted. This is also a finite obstruction witness.
    """
    _, vectors = pencil_vectors(C.x-coupling_factor*M, sla.cholesky(ec.herm(W.x), lower=True), 1)
    v = vectors[:, :1]
    root = RI(coupling_factor).sqrt()
    s = float((root.lo+root.hi)/2)
    bs = B.scale(s)
    bs.e += max(abs(root.lo-F(s)), abs(root.hi-F(s)))*B.midnorm()
    x = -s*inverse_B@v if len(A.x) else np.zeros((0, 1), complex)
    y = OM(np.vstack((x, v)))
    H = OM(np.block([[A.x, bs.x], [bs.x.conj().T, C.x]]), A.e+2*bs.e+C.e)
    numerator = y.H@H@y
    denominator = OM(v).H@W@OM(v)
    num = RI(F(float(numerator.x[0, 0].real))-numerator.e,
             F(float(numerator.x[0, 0].real))+numerator.e)
    den = RI(F(float(denominator.x[0, 0].real))-denominator.e,
             F(float(denominator.x[0, 0].real))+denominator.e)
    if den.lo <= 0:
        raise ArithmeticError("Rayleigh denominator not proved positive")
    return num/den


def oracle_profile(Sigma, W, s, ranks):
    """Untrusted direction selection and residual-specific oracle diagnostic."""
    mu, U = sla.eigh(ec.herm(Sigma), ec.herm(W))
    if not np.any(s):
        return dict(kappa_F=float(mu[0]), source_excited=False), U, np.arange(len(mu))
    if mu[0] <= 0:
        return {}, U, np.arange(len(mu))
    c2 = abs(U.conj().T@s)**2
    gain = c2*(1/mu[0]-1/mu)
    order = np.argsort(gain)[::-1]
    exact = float(np.sum(c2/mu))
    curve = (c2.sum()/mu[0]-np.r_[0., np.cumsum(gain[order])])/exact
    report = dict(kappa_F=float(mu[0]), looseness=float(curve[0]),
                  rank_for_2x=int(np.flatnonzero(curve <= 2)[0]),
                  rank_profile={str(k): float(curve[min(k, len(mu))]) for k in ranks})
    return report, U, order


def pencil_vectors(H, Wfactor, count):
    """Untrusted candidates; use a standard Hermitian solver after whitening.

    Avoid the generalized subset driver, which returned LAPACK's 'Internal
    Error' on a local 1152-dimensional comparison. Nothing here is a proof.
    """
    C = ec.congruence_inverse_lower(Wfactor, ec.herm(H))
    count = min(count, len(C))
    try:
        values, vectors = sla.eigh(C, subset_by_index=[0, count-1], driver="evx")
    except np.linalg.LinAlgError:
        # Some LAPACK builds also reject clustered standard subset pencils.
        # A full decomposition is a slower candidate generator, never a proof.
        values, vectors = sla.eigh(C, driver="evd")
        values, vectors = values[:count], vectors[:, :count]
    return values, sla.solve_triangular(Wfactor.conj().T, vectors, lower=False)


def choose_square_columns(X, E, W, Z, M, ranks, mode="coercivity", oracle=None, batch=8):
    """Choose Y in the INPUT of X*. The exact binary64 Y is a contraction.

    Coercivity mode grows along the worst generalized comparison direction,
    mapping it through X. Oracle mode maps residual-ranked Schur directions.
    Rank selection is untrusted; a residual-checked Gram upper bound scales
    every proposed Y to prove YY* <= I before its positive square is used.
    """
    XE = X.x@E.x
    rankmax = min(max(ranks, default=0), len(X.x))
    Y = np.zeros((len(X.x), 0), complex)
    chosen, records = {0: OM(Y)}, []
    proposals = []
    Wfactor = sla.cholesky(ec.herm(W.x), lower=True)
    for k in range(rankmax):
        if mode == "oracle" and oracle is not None and k < oracle.shape[1]:
            v = oracle[:, k]
        else:
            if not proposals:
                d = XE.conj().T@Y
                test = ec.herm(W.x+Z.x-M+d@d.conj().T)
                _, vectors = pencil_vectors(test, Wfactor, batch)
                proposals = list(vectors.T.copy())
            v = proposals.pop(0)
        y = XE@v
        if Y.shape[1]:
            for _ in range(2):
                y -= Y@(Y.conj().T@y)
        yn = sla.norm(y)
        if yn < 1e-13:
            records.append(dict(stopped_at_rank=Y.shape[1], requested_max=rankmax,
                                reason="chosen direction has no remaining X-image; increase rank or change selection"))
            break
        Y = np.column_stack((Y, y/yn))
        if k+1 in ranks:
            ub, _ = (OM(Y).H@OM(Y)).herm().upper()
            scale = float_down((1/RI(max(F(1), ub.hi)).sqrt()).lo)
            candidate = Y*scale
            # Binary64 multiplication defines the actual witness. Recheck it.
            for _ in range(3):
                norm2, _ = (OM(candidate).H@OM(candidate)).herm().upper()
                if norm2.hi <= 1:
                    break
                candidate *= float_down((1/RI(norm2.hi).sqrt()).lo)*(1-16*zc.U)
            else:
                raise ArithmeticError("could not verify square-column contraction")
            chosen[k+1] = OM(candidate)
            records.append(dict(rank=k+1, YYstar_upper=float_up(norm2.hi), method=mode))
    return chosen, records


def comparison_stored_data(a, lam, tau, m):
    """Fast finite-model falsifier; physical integration is explicitly FLOAT."""
    nr, J = a.aux_nrad, a.aux_lmax
    be = np.linspace(0, math.pi, a.bands+1)
    inst = zc.build_instance(float(a.R), float(a.d), complex(float(a.chi_real), float(a.chi_imag)),
                             J, nr, be, "diag", str(a.rzones), max(a.source_lmax, J+8),
                             stream=True, band_smooth=a.band_smooth)
    blk = inst["block"](m)
    nz = 3*a.bands*a.rzones
    qm, qe = zc.assemble(blk, lam[:nz], lam[nz:], inst["beta"], inst["rz"], inst["nr"])
    Q = OM.entries(qm, qe)
    edges = np.linspace(0, float(a.R), nr+1)
    volume = np.diff(edges**3)/3
    rbar = np.diff(edges**4)/4/volume
    tc = np.interp(rbar, np.linspace(0, float(a.R), len(tau)), tau)
    idx = zc.sz.angular_index(m, J)
    N = np.zeros(qm.shape)
    extra, pos = [], 0
    for l in sorted({l for l, _ in idx}):
        if l == 0:
            N[:nr, :nr] = np.eye(nr)
            pos += nr
            continue
        N[pos+nr:pos+3*nr, pos+nr:pos+3*nr] = ec.static_N(l, edges)
        v = np.array([l+1, math.sqrt(l*(l+1))])/(math.sqrt(l+1)*float(a.R)**(l+.5))
        moment = np.diff(edges**(l+2))/(l+2)/np.sqrt(volume)
        zeta = np.outer(v, moment).reshape(-1)*math.sqrt(l*(l+1))/(2*l+1)
        d = np.zeros(len(qm), complex)
        d[pos+nr:pos+3*nr] = np.tile(np.sqrt(tc), 2)*zeta
        extra.append(d)
        for sector, off, size in (("M", 0, nr), ("N", nr, 2*nr)):
            _, u = ec.sb.blocks(l, sector, float(a.R), nr)
            d = np.zeros(len(qm), complex)
            d[pos+off:pos+off+size] = math.sqrt(a.effective_b*ec.sb.K**3)*u
            extra.append(d)
        pos += 3*nr
    N, A = OM(N), OM(np.diag(np.tile(np.sqrt(tc), len(idx))))
    Ai = OM(np.diag(1/np.diag(A.x)))
    invchi = 1/complex(float(a.chi_real), float(a.chi_imag))
    G = OM(invchi*np.eye(len(qm))-blk["U"])
    K = G+N
    co = (lam[:nz]-1j*(lam[nz:]-a.effective_b)).reshape(-1, a.rzones)[:, inst["rz"]]
    vm, ve = multiplier(blk["O"], np.zeros(blk["O"].shape), co)
    V = OM.entries(vm, ve)
    H = N@A-A@N
    Z = (H@A-A@H).scale(.5)+A@N@H-H@N@A+H@H+(V@K).herm()
    X = A@N-(Ai@V.H+A).scale(.5)
    D = OM(np.column_stack(extra)) if extra else OM(np.zeros((len(qm), 0)))
    r = zc.rhs(blk, lam[:nz], lam[nz:], inst["rho0"])[0] if m == 1 else np.zeros(len(qm), complex)
    return dict(Q=Q, X=X, Z=Z.herm(), extra=D, O=blk["O"], eO=np.zeros(blk["O"].shape),
                rhs=r, nr=nr, J=J, angular=len(idx), physical_verified=False,
                scope="stored_float_operator_only; Green/angular/radial integration not enclosed")


def frobenius_interval(x):
    """Two-sided norm enclosure for an exact binary64 matrix."""
    s = float(np.sum(x.real*x.real)+np.sum(x.imag*x.imag))
    n = 4*x.size+8
    gamma = F(n, 2**53)/(1-F(n, 2**53))
    lo = max(F(0), F(s)/(1+gamma)-F(zc.TINY))
    hi = F(s)/(1-gamma)+F(zc.TINY)
    return RI(lo, hi).sqrt()


class ComparisonArb(ArbAssembly):
    """Analytic radial ingredients for the projected continuum comparison."""
    def __init__(self, a, tau):
        super().__init__(a)
        self.tau, self.ap, self.ip, self.tp = tau, [], [], []
        self.ea, self.ei = F(0), F(0)
        for z in range(a.rzones):
            t0, t1 = F(tau[z]), F(tau[z+1])
            mid = (t0+t1)/2
            slope = self.real(t1-t0)*a.rzones/self.R
            line = {0: self.real(t0)-slope*self.R*z/a.rzones, 1: slope}
            self.tp.append(line)
            q = pscale(padd(line, {0: -self.real(mid)}), 1/self.real(mid))
            radius = RI(abs(t1-t0)/(t1+t0))
            for alpha, destination in ((F(1, 2), self.ap), (F(-1, 2), self.ip)):
                coefficient, poly, power = F(1), {}, {0: self.arb(1)}
                prefactor = self.real(mid).sqrt() if alpha > 0 else 1/self.real(mid).sqrt()
                for j in range(a.tau_terms+1):
                    poly = padd(poly, pscale(power, prefactor*self.real(coefficient)))
                    power = pmul(power, q)
                    coefficient *= (alpha-j)/(j+1)
                destination.append(poly)
                factor = RI(mid).sqrt() if alpha > 0 else 1/RI(mid).sqrt()
                error = factor*abs(coefficient)*radius**(a.tau_terms+1)/(1-radius)
                if alpha > 0:
                    self.ea = max(self.ea, error.hi)
                else:
                    self.ei = max(self.ei, error.hi)

    def polynomial_integral(self, p, exponent, lo, hi):
        return sum((v*self.moment(j+exponent, lo, hi) for j, v in p.items()), self.arb(0))

    def ordered(self, p, q, h, j, lo, hi):
        """Integral r^h s^j p(r)q(s), lo<s<r<hi; permits log moments."""
        answer = self.arb(0)
        for u, cu in p.items():
            for v, cv in q.items():
                if j+v+1 <= 0:
                    raise ArithmeticError("inner power is not integrable")
                part = self.moment(h+u+j+v+1, lo, hi)
                if lo > 0:
                    part -= lo**(j+v+1)*self.moment(h+u, lo, hi)
                answer += cu*cv*part/(j+v+1)
        return answer

    def averages(self):
        av, iv, tv, invt = [], [], [], []
        for i in range(self.a.nrad):
            z = i*self.a.rzones//self.a.nrad
            lo, hi = self.edges[i:i+2]
            vol = self.vol[i]
            av.append(self.widen(self.polynomial_integral(self.ap[z], 2, lo, hi)/vol, self.ea))
            iv.append(self.widen(self.polynomial_integral(self.ip[z], 2, lo, hi)/vol, self.ei))
            tv.append(self.polynomial_integral(self.tp[z], 2, lo, hi)/vol)
            d, c = self.tp[z][0], self.tp[z][1]
            if F(self.tau[z]) == F(self.tau[z+1]):
                invt.append(1/self.real(F(self.tau[z])))
            else:
                integ = (hi**2-lo**2)/(2*c)-d*(hi-lo)/c**2+d**2/c**3*((d+c*hi)/(d+c*lo)).log()
                invt.append(integ/vol)
        return [self.pack(x) for x in (av, iv, tv, invt)]

    def static(self, l):
        nr = self.a.nrad
        root = self.arb(l*(l+1)).sqrt()
        u, v = [self.arb(l), -root], [self.arb(l+1), root]
        N, H = np.empty((2*nr, 2*nr), object), np.empty((2*nr, 2*nr), object)
        for index in np.ndindex(N.shape):
            N[index], H[index] = self.arb(0), self.arb(0)
        out, inside, oa, ia = [], [], [], []
        for i in range(nr):
            lo, hi = self.edges[i:i+2]
            p = self.ap[i*self.a.rzones//nr]
            out.append(self.moment(-l, lo, hi) if i else None)
            oa.append(self.polynomial_integral(p, -l, lo, hi) if i else None)
            inside.append(self.moment(l+1, lo, hi))
            ia.append(self.polynomial_integral(p, l+1, lo, hi))
        for i in range(nr):
            lo, hi = self.edges[i:i+2]
            p = self.ap[i*self.a.rzones//nr]
            for j in range(i+1):
                if i == j:
                    cN = self.ordered({0: self.arb(1)}, {0: self.arb(1)}, -l, l+1, lo, hi)/self.vol[i]
                    cH = self.arb(0) if i == 0 else (
                        self.ordered({0: self.arb(1)}, p, -l, l+1, lo, hi)
                        -self.ordered(p, {0: self.arb(1)}, -l, l+1, lo, hi))/self.vol[i]
                else:
                    den = (self.vol[i]*self.vol[j]).sqrt()
                    cN, cH = out[i]*inside[j]/den, (out[i]*ia[j]-oa[i]*inside[j])/den
                for c in range(2):
                    for d in range(2):
                        uv = u[c]*v[d]/(2*l+1)
                        N[c*nr+i, d*nr+j] += uv*cN
                        N[d*nr+j, c*nr+i] += uv*cN
                        H[c*nr+i, d*nr+j] += uv*cH
                        H[d*nr+j, c*nr+i] -= uv*cH
            N[nr+i, nr+i] += 1
        eta = self.arb(l*(l+1))/(2*l+1)**2
        coef = [v[c]/(self.arb(l+1).sqrt()*self.R**l*self.R.sqrt())*eta.sqrt() for c in range(2)]
        zeta, azeta = [], []
        total_a = self.arb(0)
        for c in range(2):
            for i in range(nr):
                lo, hi = self.edges[i:i+2]
                z = i*self.a.rzones//nr
                zeta.append(coef[c]*inside[i]/self.vol[i].sqrt())
                azeta.append(coef[c]*self.widen(self.polynomial_integral(self.ap[z], l+1, lo, hi),
                                                self.real(self.ea)*inside[i])/self.vol[i].sqrt())
                total_a += coef[c]**2*self.polynomial_integral(self.tp[z], 2*l, lo, hi)
        # Exact HS norm of [N,a_polynomial], using the tau zones, not fine cells.
        hs = self.arb(0)
        ze = [self.R*z/self.a.rzones for z in range(self.a.rzones+1)]
        one = {0: self.arb(1)}
        for i, p in enumerate(self.ap):
            if i == 0:
                continue  # a is exactly constant on the whole origin zone
            lo, hi = ze[i:i+2]
            p2 = pmul(p, p)
            hs += (self.ordered(one, p2, -2*l-2, 2*l, lo, hi)
                   +self.ordered(p2, one, -2*l-2, 2*l, lo, hi)
                   -2*self.ordered(p, p, -2*l-2, 2*l, lo, hi))
            for j in range(i):
                sj, tj = ze[j:j+2]
                q = self.ap[j]
                hs += (self.moment(-2*l-2, lo, hi)*self.polynomial_integral(pmul(q, q), 2*l, sj, tj)
                       +self.polynomial_integral(p2, -2*l-2, lo, hi)*self.moment(2*l, sj, tj)
                       -2*self.polynomial_integral(p, -2*l-2, lo, hi)*self.polynomial_integral(q, 2*l, sj, tj))
        hs *= 2*l*(l+1)
        return self.pack(N), self.pack(H), self.pack(zeta), self.pack(azeta), self.ri(total_a), self.ri(hs)

    def regular_norm2(self, l, sector):
        js, je, _, _ = self.series(l, sector)
        value = self.arb(0)
        for p, e in zip(js, je):
            ap = {i: c.abs_upper() for i, c in p.items()}
            norm = self.integral(pmul(p, {i: c.conjugate() for i, c in p.items()}), 0, self.R).real
            error = self.integral(padd(pscale(pmul(ap, e), 2), pmul(e, e)), 0, self.R).real
            value += self.widen(norm, error).real
        return self.ri(value)


def diagonal_enclosure(pair, copies):
    x, error = pair
    return OM.entries(np.diag(np.tile(x, copies)), np.diag(np.tile(error, copies)))


def comparison_arb_data(a, lam, tau, m, scalar):
    import copy
    b = copy.copy(a)
    b.nrad, b.lmax = a.aux_nrad, a.aux_lmax
    b.source_lmax = max(a.source_lmax, b.lmax+8)
    builder = ComparisonArb(b, tau)
    blk, eU, eO = builder.block(m)
    qm, qe = physical_Q(builder, blk, eU, eO, lam, zc.CPU)
    n, nr = len(qm), b.nrad
    N, en, H, K = np.zeros((n, n), complex), np.zeros((n, n)), np.zeros((n, n), complex), np.zeros((n, n), complex)
    extra, exerr, extra_tail, stat, rad, rad_tail = [], [], [], [], [], []
    epsh, ekmatrix, kcapture, pos = [], F(0), RI(0), 0
    nidx = len(zc.sz.angular_index(m, b.lmax))
    all_radial = {}
    def norm_remainder(total, captured, name):
        value = total.hi-captured**2
        if value < 0:
            raise ArithmeticError(f"negative verified norm remainder: {name}")
        return value
    for l in range(1, b.lmax+1):
        npair, hpair, zp, azp, aznorm, hnorm = builder.static(l)
        nm, ne = npair
        hm0, he = hpair
        hm = (hm0-hm0.T)/2
        herr = F(zc.fnorm_up(add_up(he, abs_up(hm-hm0)
                                             +8*zc.U*(abs_up(hm)+abs_up(hm0)))))
        captured_h = max(F(0), frobenius_interval(hm).lo-herr)
        hrad = RI(norm_remainder(hnorm, captured_h, "commutator")).sqrt()+2*RI(builder.ea)+RI(herr)
        epsh.append(hrad.hi)
        kparts, kerrors = [], []
        for sector in ("M", "N"):
            ((gm, ge), _) = builder.radial(l, sector)
            kk = OM.entries(gm, ge)+(OM.entries(nm, ne) if sector == "N" else OM(np.zeros(gm.shape)))
            # Here kk.e is also a Frobenius error: only entry-radius
            # conversion and addition occurred. General OM product errors
            # are spectral and must NOT be used for this HS subtraction.
            kparts.append(kk.x)
            kerrors.append(kk.e)
            captured = max(F(0), frobenius_interval(kk.x).lo-kk.e)
            kcapture += (2*l+1)*RI(captured)**2
        ekmatrix = max(ekmatrix, sum(kerrors))
        all_radial[l] = npair, hm, zp, azp, aznorm, kparts
    idx = zc.sz.angular_index(m, b.lmax)
    for l in sorted({l for l, _ in idx}):
        if l == 0:
            N[:nr, :nr] = np.eye(nr)
            pos += nr
            continue
        (nm, ne), hm, zp, azp, aznorm, kp = all_radial[l]
        sl = slice(pos+nr, pos+3*nr)
        N[sl, sl], en[sl, sl], H[sl, sl] = nm, ne, hm
        K[pos:pos+nr, pos:pos+nr], K[sl, sl] = kp
        for pair, target in ((zp, stat), (azp, extra)):
            x, ex = pair
            col, err = np.zeros(n, complex), np.zeros(n)
            col[sl], err[sl] = x, ex
            target.append((col, err) if target is stat else col)
            if target is extra:
                exerr.append(err)
                normlo = max(F(0), frobenius_interval(x).lo-F(zc.fnorm_up(ex)))
                extra_tail.append(norm_remainder(aznorm, normlo, "static positive column"))
        for sector, off, size in (("M", 0, nr), ("N", nr, 2*nr)):
            (_, ub) = builder.radial(l, sector)
            scale = (builder.real(F(a.effective_b))*builder.k**3).sqrt()
            pair = builder.pack([scale*u for u in ub])
            x, ex = pair
            col, err = np.zeros(n, complex), np.zeros(n)
            col[pos+off:pos+off+size], err[pos+off:pos+off+size] = x, ex
            total = RI(a.effective_b)*(2*pi_interval())**3*builder.regular_norm2(l, sector)
            normlo = max(F(0), frobenius_interval(x).lo-F(zc.fnorm_up(ex)))
            tail = norm_remainder(total, normlo, "radiation column")
            extra.append(col); exerr.append(err); extra_tail.append(tail)
            rad.append((col, err)); rad_tail.append(tail)
        pos += 3*nr
    N, H, K = OM.entries(N, en), OM(H), OM(K)
    av, iv, tv, invt = builder.averages()
    A, Ai, Tau, InvTau = [diagonal_enclosure(p, nidx) for p in (av, iv, tv, invt)]
    nz = 3*a.bands*a.rzones
    rz = np.arange(nr)*a.rzones//nr
    l1, l2 = lam[:nz].reshape(-1, a.rzones), lam[nz:].reshape(-1, a.rzones)
    coefficients = np.empty(l1.shape, object)
    squares, d0co, d0sq = np.empty(l1.shape, object), np.empty(l1.shape, object), np.empty(l1.shape, object)
    invchi = 1/builder.acb(builder.arb(a.chi_real), builder.arb(a.chi_imag))
    for index in np.ndindex(l1.shape):
        v = builder.acb(float(l1[index]), a.effective_b)-builder.acb(0, float(l2[index]))
        d = -3*invchi.imag-invchi.real*float(l1[index])-invchi.imag*float(l2[index])
        coefficients[index], squares[index], d0co[index], d0sq[index] = v, v.real**2+v.imag**2, d, d**2
    def multballs(values):
        co, ce = builder.pack(values)
        mm, me = multiplier(blk["O"], eO, co[:, rz])
        # Pointwise coefficient error, inflated for overlaps' input error.
        delta = max(F(float(x)) for x in ce.flat)
        return OM.entries(mm, me)+OM(np.zeros(mm.shape), delta)
    V, V2, D0, D02 = map(multballs, (coefficients, squares, d0co, d0sq))
    Cmul = (Ai@V+A).scale(.5)
    C2 = (InvTau@V2+V+V.H+Tau).scale(.25)
    X = A@N-Cmul.H
    Z = (H@A-A@H).scale(.5)+A@N@H-H@N@A+H@H+(V@K).herm()
    Ds = OM.entries(np.column_stack([d[0] for d in stat]), np.column_stack([d[1] for d in stat]))
    Dr = OM.entries(np.column_stack([d[0] for d in rad]), np.column_stack([d[1] for d in rad]))
    De = OM.entries(np.column_stack(extra), np.column_stack(exerr))
    residualK = scalar["K_HS"]**2-kcapture
    if residualK.hi < 0:
        raise ArithmeticError("captured K HS energy exceeds total enclosure")
    epsK = RI(max(F(0), residualK.hi)/3).sqrt()+RI(ekmatrix)
    hangular = scalar["M_a"]*RI(a.R)*(F(1, b.lmax+3)+F(b.lmax+2, b.lmax*(b.lmax+1)))
    epsH = RI(max([hangular.hi]+epsh))
    r = physical_rhs(builder, lam, scalar)[0] if m == 1 else np.zeros(n, complex)
    return dict(Q=OM.entries(qm, qe), X=X, Z=Z.herm(), extra=De, O=blk["O"], eO=eO,
                rhs=r, nr=nr, J=b.lmax, angular=nidx, physical_verified=True,
                scope="analytic_operator_entries_enclosed_with_Arb",
                N=N, H=H, K=K, a=A, V=V, V2=V2, Cmul=Cmul,
                leak_a=(Tau-A@A).herm(), leak_N=(N-Ds@Ds.H-N@N).herm(),
                leak_V=(V2-V.H@V).herm(), leak_Vstar=(V2-V@V.H).herm(),
                leak_C=(C2-Cmul.H@Cmul).herm(),
                leak_D0=(D02-D0@D0).herm(),
                epsH=epsH, epsH_radial=RI(max(epsh)), epsK=epsK, hangular=hangular,
                jangular=structured_commutator_tail(tau, b.lmax)["J_a_angular_tail"],
                kangular=RI(max(F(0), residualK.hi)/(2*b.lmax+3)).sqrt(),
                extra_tail=RI(sum(extra_tail)), radiation=Dr, radiation_tail=rad_tail,
                tau_polynomial_error=RI(builder.ea), captured_K_HS2=kcapture)


def comparison_tail_reserve(a, data, scalar, P, E, A, Ysquare, kappa_finite):
    """A complete sufficient continuum extension of the finite comparison.

    All multiplication leaks are Parseval Grams, including every omitted
    angular order and radial function. Smooth bands use valid Jensen upper
    Grams. K uses a global HS projection residual; H uses per-l HS residuals
    and a uniform angular bound. No observed convergence rate enters.
    """
    def leak(name, Y):
        if not Y.x.size:
            return RI(0)
        gram = (Y.H@data["leak_"+name]@Y).herm()
        value, _ = gram.upper()
        if value.hi < 0:
            raise ArithmeticError("negative upper endpoint for a Parseval Gram")
        return RI(value.hi).sqrt()
    H, N, K, aa, V = (data[k] for k in ("H", "N", "K", "a", "V"))
    w, Aa, vn = scalar["w_min"], scalar["A_a"], scalar["V_norm"]
    eh, ek = data["epsH"], data["epsK"]
    if "compact_reserves" not in data:
        hnorm = H.norm()
        # a and N preserve l: the retained-l radial error and the omitted-l
        # double commutator act on orthogonal blocks. Take their maximum,
        # not a global H error amplified by 3||a|| on every angular order.
        er = data["epsH_radial"]
        jradial = 3*Aa*er+(2*hnorm+er)*er
        jangular_old = 3*Aa*data["hangular"]+data["hangular"]**2
        jangular = min(data["jangular"].hi, jangular_old.hi)
        jerror = RI(max(jradial.hi, jangular))
        zcompact = (jerror+vn*ek)/w
        zproject = (leak("a", H)+2*leak("a", N@H)+2*Aa*leak("N", H)+leak("V", K))/w
        data["compact_reserves"] = zcompact, zproject
    zcompact, zproject = data["compact_reserves"]
    ex = leak("a", Ysquare)+leak("N", aa@Ysquare)+leak("C", Ysquare)
    # Use the exact binary64 coefficients actually used in the finite witness.
    s = RI(1-F(float(1-a.square_slack)))
    t = RI(F(float(1+a.coupling_slack))-1)
    zsquare = (1/s-1)*(ex**2+data["extra_tail"])/w
    if not hasattr(P, "coupling_reserve"):
        defect, delta = RI(0), RI(0)
        if len(A.x):
            L = sla.cholesky(ec.herm(A.x), lower=True)
            Zinv = OM(sla.solve_triangular(L, np.eye(len(L)), lower=True))
            defect = (OM(np.eye(len(L)))-Zinv@A@Zinv.H).herm().norm()
            if defect.hi >= 1:
                raise ArithmeticError("relative base factor witness failed")
            scale = float_up((1/(1-defect)).sqrt().hi)
            Y = P@Zinv.H.scale(scale)
            ny, vy, ky = N@Y, V.H@Y, K@Y
            vtail, ntail = leak("Vstar", Y), leak("N", Y)
            yn, vyn = Y.norm(), vy.norm()
            qr = leak("D0", Y)+(leak("V", ny)+vn*ntail+leak("N", vy)+vtail
                                 +leak("V", ky)+vn*ek*yn+ek*vyn+scalar["K_HS"]*vtail)/2
            # Radiation-column tails are orthogonal in l and M/N sector.
            Dr = data["radiation"]
            radgram = OM(np.diag([float_up(x) for x in data["radiation_tail"]]))
            ry = Dr.H@Y
            radtop, _ = (ry.H@radgram@ry).herm().upper()
            qr += RI(max(F(0), radtop.hi)).sqrt()
            delta = qr/w.sqrt()
        P.coupling_reserve = defect, delta
    defect, delta = P.coupling_reserve
    zcoupling = (1+1/t)*delta**2
    kappa = RI(min(F(1), kappa_finite.lo))-zcompact-zproject-zsquare-zcoupling
    ht, kt = data["hangular"], data["kangular"]
    jt = RI(min(data["jangular"].hi, (3*Aa*ht+ht**2).hi))
    tail_kappa = 1-(jt+vn*kt)/w
    constants = dict(epsilon_H=eh, epsilon_K=ek, compact_reserve=zcompact,
                     epsilon_H_retained_angular_radial=data["epsH_radial"],
                     J_a_angular_upper=jt,
                     projection_reserve=zproject, positive_square_reserve=zsquare,
                     square_column_error=ex, coupling_delta=delta, coupling_reserve=zcoupling,
                     factor_relative_defect=defect, kappa=kappa, uniform_m_tail_kappa=tail_kappa,
                     captured_K_HS2=data["captured_K_HS2"], tau_polynomial_error=data["tau_polynomial_error"])
    return dict(continuum_status="verified_positive_selected_m" if kappa.lo > 0 else "verified_bound_nonpositive",
                schur_comparison_verified=True,
                statement="Sigma_m >= kappa_lower W_0,m (selected m; independent of source)",
                enclosure_constants={k: bounds(v) for k, v in constants.items()},
                all_m_verified=False,
                note="selected-m Schur lower bound only; a ball certificate still needs every m and the residual")


def comparison_run(a, lam, tau):
    """Finite comparison falsifier and (with Arb data) continuum extension."""
    import copy
    ms = list(range(a.aux_lmax+1)) if a.all_m else a.m or [1]
    proved, uniform_tails = {}, []
    ranks = sorted(set([0]+a.p0_rank))
    weight_args = copy.copy(a)
    weight_args.nrad = a.aux_nrad if a.weight_grid == "aux" else a.nrad
    scalar, wc = scalar_enclosures(weight_args, lam, tau, a.effective_b)
    if scalar["w_min"].lo <= 0:
        raise ArithmeticError("weight not proved positive")
    wf = np.repeat(wc, a.aux_nrad//weight_args.nrad, axis=1)
    j = a.aux_lmax
    ht = scalar["M_a"]*RI(a.R)*(F(1, j+3)+F(j+2, j*(j+1)))
    old_jtail = 3*scalar["A_a"]*ht+ht**2
    structured = structured_commutator_tail(tau, j)
    jt = RI(min(structured["J_a_angular_tail"].hi, old_jtail.hi))
    # A lower bound on what OUR scalar reserve policy spends, not a lower
    # bound on the physical norm. Radial, K and column errors cost more.
    compulsory = jt/scalar["w_min"]
    impossible = compulsory.lo >= 1
    emit("comparison_tail_preflight", aux_lmax=j, H_angular_upper=bounds(ht),
         J_a_angular_upper=bounds(jt),
         structured_commutator={k: bounds(v) for k, v in structured.items()},
         previous_commutator_policy_reserve=bounds(old_jtail/scalar["w_min"]),
         compulsory_compact_reserve=bounds(compulsory),
         best_possible_kappa_upper=bounds(1-compulsory),
         this_reserve_policy_cannot_close=impossible,
         scope="verified analytic constants; obstruction to this global-norm reserve, not to physical coercivity")
    if a.analytic_only or (a.comparison_assembly == "arb" and impossible and not a.evaluate_failing_reserve):
        emit("comparison_summary", obligation2_certified=False, continuum_certified=False,
             reason="analytic preflight only" if a.analytic_only else
                    "stopped before costly Arb assembly: compulsory reserve exceeds 1; use --evaluate-failing-reserve only to audit the nonpositive bound")
        return 2
    for m in ms:
        emit("comparison_start", m=m, base_nrad=a.nrad, aux_nrad=a.aux_nrad,
             base_lmax=a.lmax, aux_lmax=a.aux_lmax, assembly=a.comparison_assembly,
             ranks=ranks, band_smooth=a.band_smooth, device="cpu",
             pole_isotropic=all(np.array_equal(part[3*b+1], part[3*b+2])
                               for part in np.split(lam.reshape(2*3*a.bands, a.rzones), 2)
                               for b in (0, a.bands-1)))
        data = comparison_stored_data(a, lam, tau, m) if a.comparison_assembly == "stored" else comparison_arb_data(a, lam, tau, m, scalar)
        wm, ew = multiplier(data["O"], data["eO"], wf)
        im, ei = multiplier(data["O"], data["eO"], 1/wf)
        # 1/wf is a rounded division: enclose it before multiplying overlaps.
        rounding_inverse = np.max(abs(1/wf))*4*zc.U
        Winv = OM.entries(im, ei)
        Winv.e += F(float_up(F(rounding_inverse)))*sum(OM(o).frob() for o in data["O"])
        W = OM.entries(wm, ew)
        for nb in a.base_ladder or [a.nrad]:
            if a.aux_nrad % nb:
                raise ValueError("every base ladder entry must divide aux-nrad")
            P, E = exact_nested_split(nb, a.aux_nrad, len(zc.sz.angular_index(m, a.lmax)), data["angular"])
            Q, X, Z, D = (data[k] for k in ("Q", "X", "Z", "extra"))
            A, B, C = (P.H@Q@P).herm(), P.H@Q@E, (E.H@Q@E).herm()
            We = (E.H@W@E).herm()
            # Upper bound on E*W_0^-1 E: discard the finite constraint term.
            # Smooth-band inverse also uses scalar Jensen: 1/sum(phi*w)<=sum(phi/w).
            Gram = (E.H@Winv@E).herm()
            if data["physical_verified"]:
                gram_lower = 1/scalar["w_max"].hi
            else:
                gl, _ = zc.lambda_min_lower(Gram.x, np.zeros(Gram.x.shape))
                gram_lower = F(gl)-Gram.e
            Geff = enclosed_inverse(Gram, gram_lower).herm()
            inverse_B = sla.solve(ec.herm(A.x), B.x, assume_a="pos") if len(A.x) else np.zeros(B.x.shape)
            M = ec.herm(B.x.conj().T@inverse_B) if len(A.x) else np.zeros(C.x.shape)
            kapF, proofF = finite_schur_witness(A, B, C, We, candidate_M=M)
            upperF = schur_rayleigh_upper(A, B, C, We, M, inverse_B)
            if kapF:
                kapF = RI(kapF.lo, upperF.hi)
            Sigma = ec.herm(C.x-M)
            rS, rE = P.x.conj().T@data["rhs"], E.x.conj().T@data["rhs"]
            residual = rE-B.x.conj().T@sla.solve(ec.herm(A.x), rS, assume_a="pos") if len(A.x) else rE
            oracle, directions, order = oracle_profile(Sigma, We.x, residual, ranks)
            emit("finite_schur_verified", m=m, nbase=nb, scope=data["scope"],
                 kappa_F=bounds(kapF) if kapF else None, proof=proofF,
                 oracle_float=oracle, continuum_certified=False)
            Ze = (E.H@(Z+(D@D.H).scale(1-a.square_slack))@E).herm()
            chosen, contracts = choose_square_columns(X, E, Geff, Ze, (1+a.coupling_slack)*M,
                                                       ranks, a.p0_choose, directions[:, order], a.p0_batch)
            emit("positive_square_columns", m=m, nbase=nb, proof=contracts,
                 definition="P0=X* Y Y* X; exact binary64 Y in the auxiliary input space; YY*<=I")
            for rank, Y in chosen.items():
                witness = dict(columns=Y.x.shape[1], input_dimension=Y.x.shape[0],
                               sha256=hashlib.sha256(Y.x.tobytes()).hexdigest())
                if a.p0_dir is not None:
                    a.p0_dir.mkdir(parents=True, exist_ok=True)
                    path = a.p0_dir/f"Y-m{m}-n{nb}-rank{rank}.npy"
                    with path.open("xb") as handle:
                        np.save(handle, Y.x, allow_pickle=False)
                    witness["path"] = str(path)
                U = E.H@X.H@Y
                low = Geff+Ze+(U@U.H).scale(1-a.square_slack)
                kap0, pr = finite_schur_witness(A, B, low, Geff, coupling_factor=1+a.coupling_slack, candidate_M=M)
                upper0 = schur_rayleigh_upper(A, B, low, Geff, M, inverse_B, 1+a.coupling_slack)
                rec = dict(m=m, nbase=nb, rank=rank, scope=data["scope"],
                           kappa_before_tails=bounds(kap0) if kap0 else None, proof=pr,
                           kappa_comparison_upper=bounds(upper0),
                           finite_obstruction_to_half_kappa_F=bool(kapF and upper0.hi < kapF.lo/2),
                           square_witness=witness,
                           continuum_certified=False,
                           fraction_of_kappa_F=float(kap0.lo/kapF.hi) if kap0 and kapF and kapF.lo > 0 else None)
                if data["physical_verified"] and kap0:
                    rec.update(comparison_tail_reserve(a, data, scalar, P, E, A, Y, kap0))
                    kl = F(rec["enclosure_constants"]["kappa"]["lower_exact"])
                    old = proved.setdefault(nb, {}).get(m, kl)
                    proved[nb][m] = max(old, kl)
                    uniform_tails.append(F(rec["enclosure_constants"]["uniform_m_tail_kappa"]["lower_exact"]))
                    rec["fraction_after_tails_of_kappa_F"] = float(kl/kapF.hi) if kapF and kapF.lo > 0 else None
                else:
                    rec["continuum_status"] = "refused: physical finite entries and analytic column tails not enclosed on stored mode"
                emit("continuum_comparison", **rec)
    for nb in a.base_ladder or [a.nrad]:
        complete = set(proved.get(nb, {})) == set(range(a.aux_lmax+1)) and bool(uniform_tails)
        kglobal = min([*proved[nb].values(), *uniform_tails]) if complete else None
        emit("comparison_summary", nbase=nb, requested_m=ms,
             obligation2_certified=bool(complete and kglobal > 0), continuum_certified=False,
             all_m_enclosed=complete, kappa_global=bounds(RI(kglobal)) if complete else None,
             statement="Sigma >= kappa_global W_0 on the full complement" if complete else
                       "no all-m continuum statement; selected blocks or stored finite model only",
             reason="D_ball also requires the verified base objective and continuum residual")
    return 0


def square_interval(x):
    x = RI(x)
    return RI(0 if x.lo <= 0 <= x.hi else min(x.lo*x.lo, x.hi*x.hi),
              max(x.lo*x.lo, x.hi*x.hi))


def structured_commutator_tail(tau, J):
    """Uniform ||J_a,l||, l>J, retaining the double-commutator identity.

    J_a = [N,[N,tau]]/2 + [a,[a,N-N^2]]/2.
    In logarithmic radius the two static polarization vectors are
    orthogonal. The first commutator is an off-diagonal Volterra operator:
    its norm is <= D*sqrt(l(l+1))/(l+1/2)^2, D=max r|tau'|.
    The second term is a rank-three perturbation of the boundary rank-one
    operator. Its moments give the O(l^-2) remainder below. This is an
    UNWEIGHTED J_a tail, not a Z reserve or a positivity claim.
    """
    t = [F(x) for x in tau]
    if J < 1 or len(t) < 2 or min(t) <= 0:
        raise ValueError("positive tau and J>=1 required")
    nz, l = len(t)-1, J+1
    D = max((j+1)*abs(t[j+1]-t[j]) for j in range(nz))
    MR = max((RI(nz*abs(t[j+1]-t[j]))/(2*RI(min(t[j], t[j+1])).sqrt())).hi
             for j in range(nz))
    p = RI(F(2*l+1, 2))
    leading = RI(D)*RI(l*(l+1)).sqrt()/(2*p*p)
    moments = RI(F(24, math.prod(2*l+j for j in range(2, 6)))).sqrt()+F(2, (2*l+2)*(2*l+3))
    boundary = RI(MR)**2*moments/4  # eta_l <= 1/4 uniformly in l
    return dict(D_log_tau=RI(D), M_a_times_R=RI(MR),
                double_commutator=leading, boundary_rank_three=boundary,
                J_a_angular_tail=leading+boundary)


def symbol_edges(a):
    """Exact polar edges as fractions of pi, including nonuniform probes."""
    supplied = getattr(a, "band_edges_deg", None)
    return ([F(x)/180 for x in supplied] if supplied else
            [F(j, a.bands) for j in range(a.bands+1)])


def symbol_site_weights(a, site):
    """Enclose the smooth partition at the midpoint of a polar band.

    For the usual EPS=.1 these are exact 0/1 plateau weights. Broad
    overlapping ramps use directed exponential enclosures. A strip touching
    a ramp endpoint gets [0,1], never an unevaluated singular exponential.
    """
    if not a.band_smooth:
        return [RI(int(b == site)) for b in range(a.bands)]
    edges = symbol_edges(a)
    theta, eps = pi_interval()*(edges[site]+edges[site+1])/2, RI(a.band_smooth)
    steps = [RI(1)]
    for j in range(1, a.bands):
        t = (theta-pi_interval()*edges[j]+eps)/(2*eps)
        if t.hi <= 0:
            value = RI(0)
        elif t.lo >= 1:
            value = RI(1)
        elif t.lo <= 0 or t.hi >= 1:
            value = RI(0, 1)
        else:
            # Avoid a huge Taylor evaluation near a flat endpoint.
            exponent = 1/t-1/(1-t)
            if exponent.lo > 128:
                value = RI(0, (1/RI(128).exp()).hi)
            elif exponent.hi < -128:
                error = (1/RI(128).exp()).hi
                value = RI(1-error, 1)
            else:
                value = 1/(1+exponent.exp())
        steps.append(value)
    steps.append(RI(0))
    return [RI(max(F(0), (steps[b]-steps[b+1]).lo),
               min(F(1), (steps[b]-steps[b+1]).hi)) for b in range(a.bands)]


def principal_symbol_preflight(a, lam):
    """Verified local necessary condition for positivity on the full ball.

    Q has principal symbol D0-Herm(Lambda uu^T), Lambda=lambda1-i lambda2.
    A negative Rayleigh quotient is a continuum obstruction: localized
    oscillatory packets annihilate every compact remainder and finite base.
    Searching finitely many directions can disprove positivity, never prove it.
    No Bessel, Green quadrature, eigensolver, or fitted tau is trusted here.
    """
    cr, ci = F(a.chi_real), F(a.chi_imag)
    alpha, gamma = cr/(cr*cr+ci*ci), ci/(cr*cr+ci*ci)
    beta = 3*gamma
    nz = 3*a.bands*a.rzones
    raw = [lam[:nz].reshape(a.bands, 3, a.rzones),
           lam[nz:].reshape(a.bands, 3, a.rzones)]
    sites = []
    ratios = sorted({(u, v) for u in range(17) for v in range(17)
                     if (u or v) and math.gcd(u, v) == 1})
    uv = np.asarray(ratios, float)
    pr = uv[:, 0]**2/np.sum(uv**2, axis=1)
    best = None
    disk_candidate = None
    for site in range(a.bands):
        phi = symbol_site_weights(a, site)
        for zone in range(a.rzones):
            vals = [[sum((phi[b]*float(raw[k][b, c, zone]) for b in range(a.bands)), RI(0))
                     for c in range(3)] for k in range(2)]
            l1, l2 = vals
            d = [RI(beta)-alpha*l1[c]+gamma*l2[c] for c in range(3)]
            sites.append(dict(site=site, zone=zone, phi=phi, l1=l1, l2=l2, d=d))
            f1, f2, fd = [np.asarray([float((x.lo+x.hi)/2) for x in row]) for row in (l1, l2, d)]
            for i, j in ((0, 1), (0, 2), (1, 2)):
                aa, bb = fd[i]-f1[i]*pr, fd[j]-f1[j]*(1-pr)
                off4 = ((f1[i]+f1[j])**2+(f2[i]-f2[j])**2)*pr*(1-pr)
                trial = .5*(aa+bb-np.sqrt((aa-bb)**2+off4))
                k = int(np.argmin(trial))
                if best is None or trial[k] < best[0]:
                    best = float(trial[k]), len(sites)-1, i, j, *ratios[k]
    # Pairwise disk obstruction to any common radial tau and constant b.
    # Only a candidate is selected in float; the chosen separation is enclosed.
    for knot in range(a.rzones+1):
        entries = [(s, c) for s in sites if s["zone"] in (knot-1, knot) for c in range(3)]
        centres, radii = [], []
        for s, c in entries:
            d, x, y = [float((v.lo+v.hi)/2) for v in (s["d"][c], s["l1"][c], s["l2"][c])]
            centres.append((2*d-x, y))
            radii.append(math.sqrt(max(0., 4*d*(d-x))))
        cc, rr = np.asarray(centres), np.asarray(radii)
        distance = np.sqrt(np.sum((cc[:, None]-cc[None, :])**2, axis=-1))-rr[:, None]-rr[None, :]
        np.fill_diagonal(distance, -np.inf)
        i, j = np.unravel_index(np.argmax(distance), distance.shape)
        if disk_candidate is None or distance[i, j] > disk_candidate[0]:
            disk_candidate = float(distance[i, j]), knot, entries[i], entries[j]
    _, sid, i, j, u, v = best
    s = sites[sid]
    p, q, h = F(u*u, u*u+v*v), F(v*v, u*u+v*v), F(u*v, u*u+v*v)
    aa, bb = s["d"][i]-p*s["l1"][i], s["d"][j]-q*s["l1"][j]
    cross = square_interval(s["l1"][i]+s["l1"][j])+square_interval(s["l2"][i]-s["l2"][j])
    eigen = (aa+bb-(square_interval(aa-bb)+h*h*cross).sqrt())/2
    # The eigenvector is only a candidate. Its exact binary64 entries define
    # a rational linear cut in the multiplier coordinates.
    lv1 = np.asarray([float((x.lo+x.hi)/2) for x in s["l1"]])
    lv2 = np.asarray([float((x.lo+x.hi)/2) for x in s["l2"]])
    pp = np.zeros((3, 3))
    pp[i, i], pp[j, j], pp[i, j], pp[j, i] = float(p), float(q), float(h), float(h)
    dmid = float(beta)-float(alpha)*lv1+float(gamma)*lv2
    symbol = np.diag(dmid)-ec.herm((lv1-1j*lv2)[:, None]*pp)
    _, vectors = sla.eigh(symbol)
    z = vectors[:, 0]
    zr, zi = [F(float(x)) for x in z.real], [F(float(x)) for x in z.imag]
    P = [[F(0) for _ in range(3)] for _ in range(3)]
    P[i][i], P[j][j], P[i][j], P[j][i] = p, q, h, h
    norm2 = sum(x*x+y*y for x, y in zip(zr, zi))
    c1, c2 = [], []
    for k in range(3):
        prr = sum(P[k][t]*zr[t] for t in range(3))
        pii = sum(P[k][t]*zi[t] for t in range(3))
        nj = zr[k]**2+zi[k]**2
        tr, ti = zr[k]*prr+zi[k]*pii, zr[k]*pii-zi[k]*prr
        c1.append((-alpha*nj-tr)/norm2)
        c2.append((gamma*nj-ti)/norm2)
    rayleigh = RI(beta)+sum((c1[k]*s["l1"][k]+c2[k]*s["l2"][k] for k in range(3)), RI(0))
    cut = []
    for band, phi in enumerate(s["phi"]):
        for k in range(3):
            for offset, coefficient in ((0, c1[k]), (nz, c2[k])):
                value = RI(coefficient)*phi
                if value.lo == value.hi == 0:
                    continue
                row = dict(index=offset+(3*band+k)*a.rzones+s["zone"], coefficient=bounds(value))
                if phi.lo == phi.hi:
                    row["exact_fraction"] = str(coefficient*phi.lo)
                cut.append(row)
    _, knot, (s0, c0), (s1, c1_) = disk_candidate
    radii = []
    for sx, cx in ((s0, c0), (s1, c1_)):
        d, x = sx["d"][cx], sx["l1"][cx]
        r2 = 4*d*(d-x)
        if r2.lo < 0:
            radii = None
            break
        radii.append(r2.sqrt())
    disk = dict(status="not_enclosed")
    if radii is not None:
        dx = 2*s0["d"][c0]-s0["l1"][c0]-2*s1["d"][c1_]+s1["l1"][c1_]
        dy = s0["l2"][c0]-s1["l2"][c1_]
        gap = (square_interval(dx)+square_interval(dy)).sqrt()-sum(radii, RI(0))
        disk = dict(status="verified_disjoint" if gap.lo > 0 else "no_pair_obstruction",
                    knot=knot, gap=bounds(gap),
                    entries=[dict(zone=sx["zone"], angular_site=sx["site"], component=cx)
                             for sx, cx in ((s0, c0), (s1, c1_))],
                    consequence="no scalar radial tau can give nonnegative F_tau at all these points, for any b"
                                if gap.lo > 0 else "pair search does not prove feasibility")
    direction = [0, 0, 0]
    direction[i], direction[j] = u, v
    record = dict(scope="continuum_verified_negative_witness" if rayleigh.hi < 0 else "search_only",
                  status="verified_negative_symbol" if rayleigh.hi < 0 else "no_negative_witness_found",
                  positivity_proved=False, continuum_certified=False,
                  zone=s["zone"], angular_site=s["site"],
                  radius_over_R=str(F(2*s["zone"]+1, 2*a.rzones)),
                  theta_over_pi=str((symbol_edges(a)[s["site"]]+symbol_edges(a)[s["site"]+1])/2),
                  frame_order=["r", "theta", "phi"], direction_integer=direction,
                  two_component_eigenvalue=bounds(eigen), rayleigh=bounds(rayleigh),
                  polarization_real=z.real.tolist(), polarization_imag=z.imag.tolist(),
                  linear_cut=dict(sense="constant + sum coefficient_i * lambda_i >= 0",
                                  constant_exact=str(beta), entries=cut),
                  tau_disk_test=disk, minimum_uniform_Q_shift_needed=bounds(RI(max(F(0), -rayleigh.hi))),
                  proof="localized oscillatory wave packets; N has Fourier symbol uu^T, K is compact",
                  input_scope="exact binary64 effective multipliers and exact physical decimals")
    return record


def finite_symbol_probes(a, lam, symbol_record):
    """Small finite falsifiers, supported in one radial zone, high m.

    This is a valid trial subspace, NOT the whole-ball nrad grid. Green and
    angular integration remain float. Arithmetic of its Rayleigh quotient
    is enclosed separately. High-l radial resolution must grow with l.
    """
    nz, zone = 3*a.bands*a.rzones, symbol_record["zone"]
    edges = np.linspace(float(a.R)*zone/a.rzones, float(a.R)*(zone+1)/a.rzones, a.nrad+1)
    be = np.asarray([float(x)*math.pi for x in symbol_edges(a)])
    for J in a.symbol_cutoffs:
        m, nr = J-a.symbol_width, a.nrad
        idx = zc.sz.angular_index(m, J)
        n = len(idx)*nr
        tick = time.perf_counter()
        G = np.zeros((n, n), complex)
        pos = 0
        for l in range(m, J+1):
            gm, _ = ec.sb.blocks(l, "M", float(a.R), nr, q=a.symbol_quad, edges=edges)
            gn, _ = ec.sb.blocks(l, "N", float(a.R), nr, q=a.symbol_quad, edges=edges)
            G[pos:pos+nr, pos:pos+nr], G[pos+nr:pos+3*nr, pos+nr:pos+3*nr] = gm, gn
            pos += 3*nr
        chi = complex(float(a.chi_real), float(a.chi_imag))
        O = np.asarray(zc.sz.overlaps_tensor(m, J, list(zip(be[:-1], be[1:])), "diag",
                       q=(2*J+16)*max(1, a.symbol_quad//32), band_smooth=a.band_smooth)[1])
        blk = dict(U=np.eye(n)/chi-G, O=O, m=m)
        Q, eQ = zc.assemble(blk, lam[:nz], lam[nz:], -3*(1/chi).imag,
                            np.full(nr, zone), a.rzones)
        try:
            values, vectors = sla.eigh(ec.herm(Q), subset_by_index=[0, 0], driver="evx")
        except np.linalg.LinAlgError:
            values, vectors = sla.eigh(ec.herm(Q), driver="evd")
        x = OM(vectors[:, :1])
        num = x.H@OM.entries(Q, eQ)@x
        den = x.H@x
        quotient = RI(F(float(num.x[0, 0].real))-num.e, F(float(num.x[0, 0].real))+num.e)/RI(
            F(float(den.x[0, 0].real))-den.e, F(float(den.x[0, 0].real))+den.e)
        emit("symbol_finite_probe", J=J, m=m, zone=zone, radial_cells_in_zone=nr,
             matrix_dimension=n, angular_width=a.symbol_width, radial_quad=a.symbol_quad,
             in_base_complement=m > a.lmax, eigenvalue_float=float(values[0]),
             rayleigh_stored_enclosed=bounds(quotient), negative_stored_direction=quotient.hi < 0,
             physical_entries_enclosed=False, scope="stored_finite_operator_only",
             seconds=time.perf_counter()-tick, continuum_certified=False)


def selftest():
    p = pi_interval()
    assert p.lo < F("3.14159265358979323846264338327950288419716939937511") < p.hi
    assert RI(2).sqrt().lo**2 <= 2 <= RI(2).sqrt().hi**2
    assert RI(1).exp().lo < F("2.71828182845904523536028747135266249775724709369996") < RI(1).exp().hi
    # Verify the theorem gate refuses *every* missing obligation and nonpositive kappa.
    names = ["analytic_base", "continuum_comparison", "coupling_delta", "continuum_residual", "uniform_m_tail"]
    facts = [Fact(n, RI(1), "continuum_verified", "synthetic self-test") for n in names]
    for j in range(len(facts)):
        assert not assemble_claim(facts[:j]+facts[j+1:], True, RI(1), RI(1), RI(16), "20.8")["continuum_certified"]
    assert not assemble_claim(facts, False, RI(1), RI(1), RI(16), "20.8")["continuum_certified"]
    assert not assemble_claim(facts, True, RI(-1), RI(1), RI(16), "20.8")["continuum_certified"]
    assert assemble_claim(facts, True, RI(1), RI(1), RI(16), "20.8")["D_ball_upper"] >= 16.5
    float_fact = Fact("analytic_base", RI(16), "float", "unverified")
    assert not assemble_claim([float_fact, *facts[1:]], True, RI(1), RI(1), RI(16), "20.8")["continuum_certified"]
    env = zc.check_environment()
    A = np.array([[2, .1j], [-.1j, 3]], complex)
    eps = np.full((2, 2), 1e-13)
    kap, _ = verified_generalized(A, eps, np.eye(2), np.zeros((2, 2)))
    assert kap and kap.lo > 0
    upper, _ = verified_upper_eigenvalue(A, eps)
    assert float(upper.hi) >= sla.eigvalsh(A)[-1]
    # Validate the polynomial conventions independently of the Arb backend.
    th = np.array([.19, .71, 1.33, 2.16, 2.83])
    for m in range(4):
        idx, C = zc.sz.frame_components(m, 7, th)
        for i, (l, component) in enumerate(idx):
            for physical in range(3):
                p, power, norm, phase = angular_polynomial(l, m, component, physical)
                x = np.cos(th)
                v = sum((float(c)*x**j for j, c in p.items()), np.zeros_like(th))
                v = (-1)**m*phase*math.sqrt(float(norm)/(4*math.pi))*np.sin(th)**power*v
                assert np.max(abs(v-C[i, physical])) < 2e-12
    # Exact rational dot products test the floating error machinery, including
    # cancellation; these are independent of the numerical eigensolver.
    rng = np.random.default_rng(20261108)
    X = rng.normal(size=(3, 7))+1j*rng.normal(size=(3, 7))
    Y = rng.normal(size=(7, 2))+1j*rng.normal(size=(7, 2))
    C, eC = complex_product(X, np.zeros(X.shape), Y, np.zeros(Y.shape))
    for i, j in np.ndindex(C.shape):
        re, im = F(0), F(0)
        for x, y in zip(X[i], Y[:, j]):
            re += F(float(x.real))*F(float(y.real))-F(float(x.imag))*F(float(y.imag))
            im += F(float(x.real))*F(float(y.imag))+F(float(x.imag))*F(float(y.real))
        error2 = (re-F(float(C[i, j].real)))**2+(im-F(float(C[i, j].imag)))**2
        assert error2 <= F(float(eC[i, j]))**2
    # K integral and source formulas cross-check against independently written floats.
    kh = dynamic_hs("0.3")
    assert abs(float(kh.hi)**2-ec.dynamic_hs2(.3, 64)) < 1e-11
    es = source_tail(96, "0.3", "0.1")
    assert abs(float(es.hi)/math.sqrt(ec.source_tail2(96, .3, .1))-1) < 1e-12
    # The new comparison verifies algebraic subspaces and both sides of a
    # generalized Schur eigenvalue, including a genuinely negative example.
    P, E = exact_nested_split(2, 8, 2, 3)
    PE = OM(np.column_stack((P.x, E.x)), P.e+E.e)
    assert (PE.H@PE-OM(np.eye(24))).norm().hi < F("1e-10")
    aa, bb, ww = OM(np.diag([2., 3.])), OM(np.array([[.2j, .3], [.1, -.4j]])), OM(np.diag([.7, 1.2]))
    cc = OM(np.diag([.4, 1.8]))
    ib = sla.solve(aa.x, bb.x)
    mm = bb.x.conj().T@ib
    for shift in (0., -2.):
        test = cc+ww.scale(shift)
        lo, _ = finite_schur_witness(aa, bb, test, ww, candidate_M=mm)
        hi = schur_rayleigh_upper(aa, bb, test, ww, mm, ib)
        exact = sla.eigvalsh(test.x-mm, ww.x)[0]
        assert float(lo.lo) <= exact <= float(hi.hi)+1e-15
    # All omitted directions, including radial ones, are present in this
    # finite Parseval model. An explicit projection checks the Gram identity.
    rr = rng.normal(size=(9, 9))+1j*rng.normal(size=(9, 9))
    vv = rr+rr.conj().T
    leak = OM(vv[:5, :]).__matmul__(OM(vv[:, :5]))-OM(vv[:5, :5])@OM(vv[:5, :5])
    tail = vv[5:, :5]
    assert sla.norm(leak.x-tail.conj().T@tail, 2) <= float(leak.e)+1e-12
    # The reorganized compact term is an algebraic identity for every N.
    nn = OM(np.array([[.2, .1j], [-.1j, .7]]))
    ar = OM(np.diag([.9, 1.3]))
    tt, hh = ar@ar, nn@ar-ar@nn
    original = (hh@ar-ar@hh).scale(.5)+ar@nn@hh-hh@nn@ar+hh@hh
    comm, boundary = nn@tt-tt@nn, nn-nn@nn
    rearranged = (nn@comm-comm@nn).scale(.5)+(boundary@tt).herm()-ar@boundary@ar
    assert sla.norm(original.x-rearranged.x, 2) < float(original.e+rearranged.e)
    tails = [structured_commutator_tail([.02, .02, .1], j)["J_a_angular_tail"] for j in (8, 64, 128)]
    assert tails[0].lo > tails[1].hi > tails[2].hi > 0
    assert structured_commutator_tail([.1, .1], 64)["J_a_angular_tail"].hi == 0
    # Exact rational symbol cuts, including smooth partitions, are independent
    # of all special-function quadrature and the untrusted candidate solver.
    from types import SimpleNamespace
    fixture = SimpleNamespace(chi_real="10", chi_imag=".01", bands=4, rzones=2, band_smooth=0.)
    iso = np.r_[np.full(24, -.1), np.full(24, 2.5)]
    good = principal_symbol_preflight(fixture, iso)
    assert good["status"] == "no_negative_witness_found"
    bad = np.r_[np.tile(np.repeat([-.3, -.2, -.05], 2), 4), np.full(24, 2.5)]
    failure = principal_symbol_preflight(fixture, bad)
    assert failure["status"] == "verified_negative_symbol"
    assert failure["tau_disk_test"]["status"] == "verified_disjoint"
    cut = failure["linear_cut"]
    exact = F(cut["constant_exact"])+sum(F(row["exact_fraction"])*F(float(bad[row["index"]]))
                                        for row in cut["entries"])
    assert F(failure["rayleigh"]["lower_exact"]) <= exact <= F(failure["rayleigh"]["upper_exact"]) < 0
    fixture.band_smooth = .6
    assert principal_symbol_preflight(fixture, bad)["status"] == "verified_negative_symbol"
    fixture.band_edges_deg, fixture.bands, fixture.band_smooth = ["0", "10", "45", "90", "135", "170", "180"], 6, .04
    caps = np.r_[np.tile(np.repeat([-.3, -.2, -.05], 2), 6), np.full(36, 2.5)]
    assert principal_symbol_preflight(fixture, caps)["status"] == "verified_negative_symbol"
    import interface_cuts
    interface_checks = interface_cuts.selftest()
    emit("selftest", status="passed", arithmetic=env,
         interface_checks=interface_checks,
         tests=["rational transcendental bounds", "all theorem refusal branches", "synthetic completed theorem",
                "finite generalized Cholesky witness", "upper eigenvalue witness", "angular polynomial conventions",
                "exact rational complex-product error", "K and source cross-checks",
                "enclosed nested Householder split", "Schur lower/upper obstruction witnesses",
                "full projection Parseval identity", "double-commutator identity and analytic angular bound",
                "exact rational principal-symbol cut", "tau-disk obstruction", "smooth overlapping symbol partition",
                "nonuniform polar-cap symbol partition", "interface Fourier kernel and exact optimizer cuts"],
         continuum_certified=False)


def arb_selftest(a):
    import copy
    b = copy.copy(a)
    b.nrad, b.lmax, b.source_lmax, b.tail_lmax = 2, 2, 4, 4
    build = ArbAssembly(b)
    max_gap = 0.
    for l in (1, 2):
        for sector in ("M", "N"):
            ((G, eG), u) = build.radial(l, sector)
            reference, ur = ec.sb.blocks(l, sector, float(a.R), 2, q=48)
            uc, eu = build.pack(u)
            gap = float(np.max(abs(G-reference)))
            assert gap <= float(np.max(eG))+2e-12
            assert np.max(abs(uc-ur)) <= np.max(eu)+2e-13
            max_gap = max(max_gap, gap)
    for m in (0, 1, 2):
        O, eO = build.overlaps(m, 4, 4)
        be = np.linspace(0, math.pi, a.bands+1)
        Of = np.asarray(zc.sz.overlaps_tensor(m, 4, list(zip(be[:-1], be[1:])), "diag",
                                             band_smooth=a.band_smooth)[1])
        assert np.max(abs(O-Of)) <= np.max(eO)+2e-12
    # New radial comparison formulas: independent floating static kernel,
    # polynomial commutator contraction, and exact N-N^2 rank-one identity.
    b.nrad, b.rzones = 4, 2
    cb = ComparisonArb(b, [1., 1., 1.2])
    edges = np.linspace(0, float(b.R), 5)
    for l in (1, 2):
        (nn, ne), (hh, he), (zz, ze), _, _, hsq = cb.static(l)
        assert np.max(abs(nn-ec.static_N(l, edges))) <= np.max(ne)+3e-13
        assert np.max(abs(hh+hh.T)) <= 2*np.max(he)+1e-14
        assert F(float(np.sum(abs(hh)**2))) <= hsq.hi+F("1e-13")
        ng = (OM.entries(nn, ne)-OM.entries(zz, ze)@OM.entries(zz, ze).H
              -OM.entries(nn, ne)@OM.entries(nn, ne)).herm()
        assert sla.eigvalsh(ng.x)[0] >= -float(ng.e)-1e-12
    emit("arb_selftest", status="passed", max_radial_float_crosscheck_gap=max_gap,
         comparison_radial_crosschecks=True, band_smooth=a.band_smooth,
         note="cross-checks test implementation; enclosures use Arb and analytic series remainders")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--lmax", type=int, default=2)
    ap.add_argument("--nrad", type=int, default=16)
    ap.add_argument("--lam", type=Path, default=DEFAULT_COMPARISON_LAM)
    ap.add_argument("--rzones", type=int, default=16)
    ap.add_argument("--bands", type=int, default=4)
    ap.add_argument("--R", default="0.3", help="exact decimal radius")
    ap.add_argument("--d", default="0.1", help="exact decimal source gap")
    ap.add_argument("--chi-real", default="10")
    ap.add_argument("--chi-imag", default="0.01")
    ap.add_argument("--backoff", type=float, default=0.)
    ap.add_argument("--qscale", type=float, default=1.9209, help="fixed scale, never recomputed per mesh")
    ap.add_argument("--b", type=float, default=2.56249, help="pre-backoff comparison witness")
    ap.add_argument("--tau-file", type=Path)
    ap.add_argument("--export-effective-lam", type=Path,
                    help="create a NEW npy with the fixed-scale backoff, report its hash, then exit")
    ap.add_argument("--source-lmax", type=int, default=16)
    ap.add_argument("--tail-lmax", type=int, default=None)
    ap.add_argument("--series-terms", type=int, default=24)
    ap.add_argument("--exp-terms", type=int, default=64)
    ap.add_argument("--bits", type=int, default=256)
    ap.add_argument("--m", type=int, nargs="+", help="diagnostic subset; final gate requires all blocks")
    ap.add_argument("--all-m", action="store_true", help="comparison: verify m=0 through aux-lmax, plus analytic uniform tail")
    ap.add_argument("--device", choices=["cpu", "gpu"], default="cpu")
    ap.add_argument("--dry-plan", action="store_true")
    ap.add_argument("--analytic-only", action="store_true")
    ap.add_argument("--base-only", action="store_true")
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--selftest-arb", action="store_true")
    ap.add_argument("--target", default="20.8")
    ap.add_argument("--comparison", action="store_true", help="obligation 2 finite-rank comparison and falsifiers")
    ap.add_argument("--comparison-assembly", choices=["stored", "arb"], default="stored")
    ap.add_argument("--aux-lmax", type=int)
    ap.add_argument("--aux-nrad", type=int)
    ap.add_argument("--base-ladder", type=int, nargs="+")
    ap.add_argument("--p0-rank", type=int, nargs="+", default=[0, 8, 24])
    ap.add_argument("--p0-choose", choices=["coercivity", "oracle"], default="coercivity")
    ap.add_argument("--p0-batch", type=int, default=8)
    ap.add_argument("--p0-dir", type=Path, help="save exact binary64 input columns in NEW .npy files")
    ap.add_argument("--weight-grid", choices=["base", "aux"], default="aux")
    ap.add_argument("--band-smooth", type=float, default=0.)
    ap.add_argument("--tau-fit", type=float)
    ap.add_argument("--square-slack", type=float, default=.01)
    ap.add_argument("--coupling-slack", type=float, default=.01)
    ap.add_argument("--tau-terms", type=int, default=16)
    ap.add_argument("--evaluate-failing-reserve", action="store_true",
                    help="Arb audit: evaluate full nonpositive comparison despite a proved preflight obstruction")
    ap.add_argument("--symbol-probe", action="store_true",
                    help="verified principal-symbol and tau-disk falsifiers; does not prove positivity")
    ap.add_argument("--interface-probe", action="store_true",
                    help="verified radial-interface trial waves, independent of shared radial tau")
    ap.add_argument("--interface-cuts-out", type=Path,
                    help="write a NEW exact-rational interface cut file for zone_opt_with_interface_cuts.py")
    ap.add_argument("--interface-max-cuts", type=int, default=64)
    ap.add_argument("--symbol-aux", type=Path, help="saved site-local E34 auxiliaries; default beside lam.npy")
    ap.add_argument("--symbol-margin", default="0.000001", help="exact decimal floor for saved E34 lift audit")
    ap.add_argument("--band-edges-deg", nargs="+",
                    help="decimal polar edges, separate or quoted/comma-separated; symbol/interface probes")
    ap.add_argument("--symbol-finite", action="store_true",
                    help="also test high-m finite matrices supported in the worst radial zone")
    ap.add_argument("--symbol-cutoffs", type=int, nargs="+", default=[64, 128])
    ap.add_argument("--symbol-width", type=int, default=8, help="retain l=m,...,J, with m=J-width")
    ap.add_argument("--symbol-quad", type=int, default=32, help="floating diagnostic radial quadrature order")
    a = ap.parse_args()
    if a.band_edges_deg:
        from band_edge_args import decimal_band_edges
        try:
            a.band_edges_deg = decimal_band_edges(a.band_edges_deg)
            edges = [F(x) for x in a.band_edges_deg]
        except ValueError as error:
            ap.error(str(error))
        if (not (a.symbol_probe or a.interface_probe) or a.comparison or len(edges) < 2 or edges[0] != 0
                or edges[-1] != 180 or any(x >= y for x, y in zip(edges, edges[1:]))):
            ap.error("nonuniform edges require a symbol/interface probe without --comparison and edges 0,...,180")
        a.bands = len(edges)-1
    a.tail_lmax = a.tail_lmax or a.lmax+4
    a.aux_lmax = a.aux_lmax or a.lmax
    a.aux_nrad = a.aux_nrad or 2*a.nrad
    if (a.interface_cuts_out and not a.interface_probe) or a.interface_max_cuts < 1 or F(a.symbol_margin) <= 0:
        ap.error("cut output requires --interface-probe; max-cuts and symbol-margin must be positive")
    if a.interface_probe and (a.rzones < 2 or a.comparison or a.base_only):
        ap.error("interface probes require at least two zones and run separately from base/comparison assembly")
    if a.all_m and (not a.comparison or a.m):
        ap.error("--all-m is a comparison option and cannot be combined with --m")
    if (a.symbol_width < 0 or min(a.symbol_cutoffs) <= a.symbol_width+1 or a.symbol_quad < 8
            or (a.symbol_finite and not a.symbol_probe)):
        ap.error("symbol probes need J-width>=2, quad>=8, and --symbol-finite requires --symbol-probe")
    if (a.lmax < 1 or a.nrad < 1 or a.rzones < 1 or a.bands < 1 or a.nrad % a.rzones
            or a.source_lmax < a.lmax or a.tail_lmax < a.lmax or a.bits < 80
            or min(a.series_terms, a.exp_terms) < 4
            or min(F(a.R), F(a.d), F(a.chi_imag), F(a.target)) <= 0
            or not all(math.isfinite(v) for v in (a.backoff, a.qscale, a.b))
            or (a.m is not None and (len(set(a.m)) != len(a.m) or min(a.m) < 0
                                    or max(a.m) > (a.aux_lmax if a.comparison else a.lmax)))):
        ap.error("invalid geometry, cutoff, witness, or nested radial-zone grid")
    if (a.aux_lmax < a.lmax or a.aux_nrad % a.nrad or a.aux_nrad % a.rzones
            or min(a.p0_rank) < 0 or not 0 < a.square_slack < 1 or a.coupling_slack <= 0
            or a.tau_terms < 2 or a.p0_batch < 1 or (a.base_ladder and min(a.base_ladder) < 1)
            or not math.isfinite(a.coupling_slack)
            or (a.tau_fit is not None and not math.isfinite(a.tau_fit))):
        ap.error("invalid comparison grid, ranks or positive-square/coupling slack")
    if a.comparison and (a.device != "cpu" or
                         any(nb % a.rzones or nb > a.aux_nrad or a.aux_nrad % nb
                             or (nb == a.aux_nrad and a.aux_lmax == a.lmax)
                             for nb in a.base_ladder or [a.nrad])):
        ap.error("comparison uses the CPU reference and needs a proper, zone-aligned nested base")
    angular_edges = [float(x)*math.pi for x in symbol_edges(a)]
    zc.sz.validate_band_smooth(list(zip(angular_edges[:-1], angular_edges[1:])), a.band_smooth)
    if a.band_smooth and not (a.comparison or a.symbol_probe or a.interface_probe):
        ap.error("smooth bands require --comparison or a symbol/interface probe")
    if a.selftest:
        selftest()
        return 0
    if a.dry_plan:
        if a.interface_probe:
            emit("interface_plan", matrix_dimension=4, bands=a.bands, rzones=a.rzones,
                 trial_matrices=1620*a.bands*(a.rzones-1), threads=1,
                 note="rational half-line Newton integrals; no physical quadrature", continuum_certified=False)
            return 0
        if a.symbol_probe:
            n = 3*(a.symbol_width+1)*a.nrad
            emit("symbol_plan", cutoffs=a.symbol_cutoffs, finite_probe=a.symbol_finite,
                 matrix_dimension=n, numerical_threads=1,
                 note="nrad cells in one radial zone, not a whole-ball nrad mesh",
                 continuum_certified=False)
            return 0
        if a.comparison:
            n = max(len(zc.sz.angular_index(m, a.aux_lmax))*a.aux_nrad for m in a.m or [1])
            arrays = 48 if a.comparison_assembly == "arb" else 28
            emit("comparison_plan", device="cpu", threads=1, n_aux=n,
                 assembly=a.comparison_assembly,
                 estimated_peak_GB=(arrays*16*n*n+8*2**30)/1e9,
                 memory_estimate="conservative dense reference; includes temporary Grams, no GPU implementation",
                 local_timing_reference="lmax 8, aux 64, bases 16/32, ranks 0/24/64/128: 48.3 seconds (stored)",
                 timing_warning="Arb assembly and full tail Grams unbenchmarked; see derivation ranges",
                 continuum_certified=False)
            return 0
        plan = zc.memory_plan(a.lmax, a.nrad, 3*a.bands, a.rzones)
        n = plan["n_max"]
        emit("continuum_plan", device=a.device, base_plan=plan,
             continuum_extra_dense_real_arrays=2,
             conservative_base_peak_GB=(plan["planned_peak_bytes"]+16*n*n)/1e9,
             interval_backend="python-flint (Arb/acb)",
             assembly="analytic Laurent-polynomial integrals plus explicit Bessel/exponential remainders",
             stages={"analytic_constants": "implemented, directed rational",
                     "analytic_base": "implemented, Arb assembly + zone_certify entrywise arithmetic",
                     "finite_generalized_witness": "implemented CPU reference; finite-only",
                     "coupling_delta": "implemented CPU reference, exact analytic column definition",
                     "continuum_comparison_gram": "separate --comparison CPU reference; not joined to this gate",
                     "refined_compact_radial_reserve": "implemented in --comparison-assembly arb; unexecuted locally",
                     "continuum_residual_energy": "full-field norm fallback only; sharp energy NOT IMPLEMENTED"},
             would_certify=False, reason="no timing or acceptance claim for missing continuum stages")
        return 0
    if a.selftest_arb:
        try:
            arb_selftest(a)
            return 0
        except ImportError as exc:
            emit("arb_selftest", status="refused", reason=str(exc), install="python -m pip install python-flint")
            return 2
    lam0 = np.load(a.lam, allow_pickle=False)
    Z = 3*a.bands*a.rzones
    if lam0.shape != (2*Z,) or lam0.dtype != np.float64 or not zc._range_ok(lam0):
        ap.error("multiplier shape/nonfinite input")
    chi_float = complex(float(a.chi_real), float(a.chi_imag))
    gm_float = chi_float.imag/abs(chi_float)**2
    # The resulting binary64 array defines the exact effective multiplier.
    anchor = np.r_[np.zeros(Z), np.full(Z, 1/gm_float)]
    lam = lam0+a.backoff*a.qscale*anchor
    a.effective_b = a.b+a.backoff*a.qscale/gm_float
    if a.symbol_probe or a.interface_probe or (not a.base_only and not a.export_effective_lam):
        emit("symbol_instance", lam=str(a.lam), backoff=a.backoff, fixed_qscale=a.qscale,
             input_array_sha256=hashlib.sha256(lam0.tobytes()).hexdigest(),
             effective_array_sha256=hashlib.sha256(lam.tobytes()).hexdigest(),
             base_lmax=a.lmax, base_nrad=a.nrad, band_smooth=a.band_smooth,
             band_edges_over_pi=[str(x) for x in symbol_edges(a)],
             physical_decimals=dict(R=a.R, chi_real=a.chi_real, chi_imag=a.chi_imag),
             driver_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
             threads=1, continuum_certified=False)
        symbol = principal_symbol_preflight(a, lam)
        emit("principal_symbol", **symbol)
        negative = symbol["status"] == "verified_negative_symbol"
        disk_failure = symbol["tau_disk_test"]["status"] == "verified_disjoint"
        if a.interface_probe:
            from interface_cuts import scan, write_bundle, verify_site_lift
            geom = dict(bands=a.bands, rzones=a.rzones, weights="diag",
                        band_edges_over_pi=[str(x) for x in symbol_edges(a)],
                        band_smooth_exact=str(F(a.band_smooth)), chi_decimals=[a.chi_real, a.chi_imag])
            auxpath = a.symbol_aux or a.lam.with_name("symbol-aux.npy")
            if auxpath.exists():
                aux = np.load(auxpath, allow_pickle=False).reshape(-1, 2).copy()
                aux[:, 1] += a.backoff*a.qscale/gm_float
                verified = verify_site_lift(lam, aux, geom, a.symbol_margin)
                emit("site_local_E34_lift", exact_lift_verified=verified, margin=a.symbol_margin,
                     aux=str(auxpath), auxiliary_sha256=hashlib.sha256(aux.tobytes()).hexdigest(),
                     scope="every band vertex and every direction; convexity covers smooth ramps",
                     continuum_certified=False)
            else:
                emit("site_local_E34_lift", exact_lift_verified=False, reason="auxiliary file absent",
                     continuum_certified=False)
            report, bundle = scan(lam, geom, a.interface_max_cuts)
            emit("radial_interface", **report, continuum_certified=False)
            if a.interface_cuts_out:
                write_bundle(a.interface_cuts_out, bundle)
                emit("interface_cuts_written", path=str(a.interface_cuts_out), count=len(bundle["cuts"]),
                     scope="necessary conditions only; coefficients reconstructed from exact trial waves")
            failed = negative or report["status"] == "verified_negative_interface"
            emit("interface_probe_summary", continuum_certified=False, obligation2_certified=False,
                 necessary_condition_failed=failed, shared_radial_tau_method_failed=disk_failure,
                 reserve_by_J={str(j): None for j in a.symbol_cutoffs},
                 reason="verified continuum infeasibility" if failed else
                        "finite interface search is inconclusive; no positive continuum comparison proved")
            return 2 if failed else 0
        if a.symbol_probe and a.symbol_finite:
            emit("symbol_probe_arithmetic_environment", **zc.check_environment())
            finite_symbol_probes(a, lam, symbol)
        if negative or (disk_failure and not a.symbol_probe):
            emit("compact_reserve_unavailable", requested_cutoffs=a.symbol_cutoffs,
                 reserve_by_J={str(j): None for j in a.symbol_cutoffs},
                 reason="verified negative continuum principal symbol; no positive complement bound exists"
                        if negative else "no positive radial-tau F_tau weight exists",
                 continuum_certified=False, obligation2_certified=False)
            return 2
        if a.symbol_probe:
            emit("symbol_search_finished", continuum_certified=False,
                 shared_radial_tau_method_failed=disk_failure,
                 status="no obstruction found in this finite search; positivity is NOT proved")
            return 0
    tau = json.loads(a.tau_file.read_text()) if a.tau_file else ec.TAU
    if a.tau_fit is not None:
        import commutator_probe as cpb
        margin = cpb.Margin(str(a.lam), chi_float, nb=a.bands, nr=a.rzones)
        margin.l1, margin.l2 = lam[:Z].reshape(-1, a.rzones).T, lam[Z:].reshape(-1, a.rzones).T
        margin.d = margin.beta-margin.alpha*margin.l1+margin.gamma*margin.l2
        best = None
        for btrial in np.linspace(a.effective_b*.8, a.effective_b*1.2, 41):
            fitted = margin.flattest(a.tau_fit, btrial)
            if fitted is not None:
                cost = cpb.tau_stats(fitted)["max_r_dtau"]
                if best is None or cost < best[0]:
                    best = cost, float(btrial), list(fitted)
        if best is None:
            raise ArithmeticError("floating tau fitter found no witness")
        _, a.effective_b, tau = best
    if len(tau) != a.rzones+1 or min(F(t) for t in tau) <= 0 or F(tau[0]) != F(tau[1]):
        ap.error("tau must have nr+1 positive knots and be constant on the origin zone")
    if a.effective_b < 0:
        ap.error("comparison b must be nonnegative")
    emit("continuum_instance", lmax=a.lmax, nrad=a.nrad, source_lmax=a.source_lmax,
         tail_lmax=a.tail_lmax, target=a.target, threads=1,
         input_array_sha256=hashlib.sha256(lam0.tobytes()).hexdigest(),
         effective_array_sha256=hashlib.sha256(lam.tobytes()).hexdigest(),
         backoff=a.backoff, fixed_qscale=a.qscale, effective_b=a.effective_b,
         tau=tau, exact_physical_decimals={"R": a.R, "d": a.d, "chi_real": a.chi_real, "chi_imag": a.chi_imag},
         arb_bits=max(a.bits, 4*max(a.lmax, a.tail_lmax, a.source_lmax)+128),
         series_terms=a.series_terms, exponential_terms=a.exp_terms,
         driver_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
         verifier_sha256=hashlib.sha256(Path(zc.__file__).read_bytes()).hexdigest(),
         effective_multiplier_convention="exact reals denoted by reported binary64 array hash")
    if a.export_effective_lam:
        with a.export_effective_lam.open("xb") as f:
            np.save(f, lam, allow_pickle=False)
        emit("effective_multiplier_export", path=str(a.export_effective_lam),
             continuum_certified=False, zone_certify_backoff=0,
             reason="export freezes the fixed qscale; it is not a certificate")
        return 0
    if a.comparison:
        emit("comparison_arithmetic_environment", **zc.check_environment())
        return comparison_run(a, lam, tau)
    scalar, wcell = scalar_enclosures(a, lam, tau, a.effective_b)
    facts = []
    missing = ["all-m positive comparison outputs from --comparison, with matching exact inputs",
               "connection of comparison outputs to this gate", "sharp continuum residual energy (full-norm fallback exists)"]
    if scalar["w_min"].lo <= 0:
        emit("continuum_certificate", status="refused", continuum_certified=False, reason="weight not proved positive")
        return 2
    if a.analytic_only:
        emit("continuum_certificate", **assemble_claim(facts, False, None, None, None, a.target),
             details=missing)
        return 2
    try:
        builder = ArbAssembly(a)
    except ImportError as exc:
        emit("analytic_base", scope="missing", reason=str(exc), install="python -m pip install python-flint")
        emit("continuum_certificate", **assemble_claim(facts, False, None, None, None, a.target),
             details=missing+["python-flint unavailable; analytic base was not run"])
        return 2
    emit("arithmetic_environment", **zc.check_environment())
    ops = zc.Arithmetic(a.device)
    if a.device == "gpu":
        # Check this driver's extra real error arrays as well as zone_certify's plan.
        plan = zc.memory_plan(a.lmax, a.nrad, 3*a.bands, a.rzones)
        free, total = ops.xp.cuda.runtime.memGetInfo()
        required = plan["planned_peak_bytes"]+16*plan["n_max"]**2
        if free < required:
            raise ArithmeticError(f"continuum entrywise errors need {required} GPU bytes; free {free}")
        zc.check_environment_gpu(ops, [(3*a.lmax+1)*a.nrad, 3*a.lmax*a.nrad])
    ms = a.m if a.m is not None else list(range(a.lmax+1))
    dbase, good, deltas, kappas, rho_fallback = F(1), [], {}, [], None
    for m in ms:
        tick = time.perf_counter()
        emit("analytic_assembly_start", m=m, columns=len(zc.sz.angular_index(m, a.lmax))*a.nrad)
        blk, eU, eO = builder.block(m)
        # This driver assembles its source separately; validate matrix arithmetic inputs.
        if any(not zc._range_ok(blk[k]) for k in ("U", "O")):
            raise ArithmeticError("analytic midpoint outside zone_certify range preconditions")
        if (len(blk["U"])**2+2)*zc.U*2**20 >= 1:
            raise ArithmeticError("matrix exceeds SAFE precondition")
        Q, eQ = physical_Q(builder, blk, eU, eO, lam, ops)
        mu, info = zc.lambda_min_lower(Q, eQ, ops=ops)
        emit("analytic_base_block", m=m, scope="continuum_verified" if mu > 0 else "refused",
             mu=mu, proof=info, seconds=time.perf_counter()-tick,
             assembly="Arb analytic integrals; Bessel and exponential remainder; analytic angular overlaps")
        if mu <= 0:
            continue
        good.append(m)
        kap_fallback, _ = full_norm_fallback(scalar, mu)
        kappas.append(kap_fallback)
        emit("continuum_schur_fallback", m=m, scope="continuum_verified",
             kappa_lower=bounds(kap_fallback), positive=kap_fallback.lo > 0,
             method="C >= W-||Z|| I; B*A^-1 B <= ||Q||^2/mu I",
             radial_tail="entire compact norm, including every radial frequency",
             sharp_continuum_comparison_gram="run separately with --comparison; not joined to this gate")
        if m == 1:
            r, er = physical_rhs(builder, lam, scalar)
            ub, qi = zc.quad_upper(Q, eQ, ops.xp.asarray(r), ops.xp.asarray(er), mu, ops=ops)
            dbase += ub/2
            _, rho_fallback = full_norm_fallback(scalar, mu, max(F(0), ub))
            emit("analytic_base_value", scope="continuum_verified", d_S_upper=float_up(dbase),
                 includes_vacuum=True, source_tail_included=True, quadratic_proof=qi)
        if not a.base_only and a.device == "cpu":
            W, eW = multiplier(blk["O"], eO, wcell)
            kap, proof = verified_generalized(Q, eQ, W, eW)
            emit("finite_generalized", m=m, scope="finite_base_only", kappa=bounds(kap) if kap else None,
                 proof=proof, warning="this is A versus its base weight, not the continuum Schur complement")
            deltas[m] = coupling_delta(builder, m, Q, eQ, lam, scalar, ops)
        del Q, eQ, blk, eU, eO
        ops.clear()
    all_blocks = set(good) == set(range(a.lmax+1))
    if all_blocks:
        facts.append(Fact("analytic_base", RI(dbase), "continuum_verified", "Arb + residual-checked factorization"))
        facts.append(Fact("continuum_comparison", RI(min(k.lo for k in kappas)),
                          "continuum_verified", "full-norm fallback; no sharp comparison Gram"))
    if rho_fallback is not None:
        facts.append(Fact("continuum_residual", rho_fallback, "continuum_verified", "full-field norm fallback"))
    if 1 in deltas:
        facts.append(Fact("coupling_delta", deltas[1], "continuum_verified", "scaled Parseval Gram"))
    tail_kappa = 1-scalar["compact_full_norm"]/scalar["w_min"]
    if tail_kappa.lo > 0:
        facts.append(Fact("uniform_m_tail", tail_kappa, "continuum_verified", "global compact norm"))
    kappa = RI(min([tail_kappa.lo]+[k.lo for k in kappas])) if all_blocks else None
    # No guessed '10% reserve'. The full-norm alternative must itself prove
    # positivity, or a sharper continuum Gram/residual producer must be added.
    conclusion = assemble_claim(facts, all_blocks, kappa, rho_fallback,
                                RI(dbase) if all_blocks else None, a.target)
    emit("continuum_certificate", **conclusion,
         unavailable_sharp_enclosures=missing, verified_m=good, requested_m=ms,
         analytic_base_upper=float_up(dbase) if all_blocks else None,
         method="full-norm alternative; projected comparison is a separate --comparison run")
    return 0 if conclusion["continuum_certified"] else 2


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except (ArithmeticError, ValueError, OverflowError, OSError, ImportError, np.linalg.LinAlgError) as exc:
        emit("continuum_certificate", status="refused", continuum_certified=False,
             reason=f"{type(exc).__name__}: {exc}")
        raise SystemExit(2)
