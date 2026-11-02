"""Power-law fits cost = a * n^k on log-log axes, with 95% intervals."""

from __future__ import annotations

import math

import numpy as np
from scipy import stats


def powerlaw(ns, ts) -> dict | None:
    """OLS of log t on log n. Returns k, a, interval half-widths and a predictor.

    Needs 3 or more points for an interval; with 2 it returns the slope only.
    """
    x = np.log(np.asarray(ns, dtype=float))
    y = np.log(np.asarray(ts, dtype=float))
    p = len(x)
    if p < 2 or np.ptp(x) == 0:
        return None
    xm = x.mean()
    sxx = float(((x - xm) ** 2).sum())
    k = float(((x - xm) * (y - y.mean())).sum() / sxx)
    b = float(y.mean() - k * xm)
    resid = y - (b + k * x)
    out = {"k": k, "a": math.exp(b), "points": p, "n_min": float(np.exp(x.min())), "n_max": float(np.exp(x.max())),
           "k_lo": None, "k_hi": None, "rms_log_resid": float(math.sqrt((resid ** 2).mean()))}
    if p >= 3:
        s = math.sqrt(float((resid ** 2).sum()) / (p - 2))
        tq = float(stats.t.ppf(0.975, p - 2))
        se_k = s / math.sqrt(sxx)
        out.update({"k_lo": k - tq * se_k, "k_hi": k + tq * se_k, "_s": s, "_tq": tq})
    out["_xm"], out["_sxx"], out["_b"] = xm, sxx, b
    return out


def predict(f: dict, n: float) -> tuple[float, float | None, float | None]:
    """Fitted cost at n and its 95% confidence interval (of the fitted mean)."""
    x0 = math.log(n)
    mu = f["_b"] + f["k"] * x0
    if f.get("_s") is None:
        return math.exp(mu), None, None
    se = f["_s"] * math.sqrt(1.0 / f["points"] + (x0 - f["_xm"]) ** 2 / f["_sxx"])
    return math.exp(mu), math.exp(mu - f["_tq"] * se), math.exp(mu + f["_tq"] * se)


def public(f: dict | None) -> dict | None:
    if f is None:
        return None
    return {k: v for k, v in f.items() if not k.startswith("_")}
