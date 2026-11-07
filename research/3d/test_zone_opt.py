"""Tiny independent checks; OMP_NUM_THREADS=1 python -I research/3d/test_zone_opt.py.

--device gpu repeats the same checks on CuPy; intended as the first H100 gate.
No large optimization or SQP comparison runs here.
"""
from __future__ import annotations

import argparse
import os
from pathlib import Path
import sys
import tempfile

HERE = str(Path(__file__).resolve().parent)
sys.path[:] = [p for p in sys.path if os.path.abspath(p) != HERE]
import numpy as np
import scipy.linalg as sla
sys.path.insert(0, HERE)
import zone_opt as zo


def dense_reference(inst, lam, t):
    """Intentionally slow, unstructured derivative matrices for tiny tests only."""
    z, p = len(lam) // 2, len(lam)
    value, grad, hess = 1.0, np.zeros(p), np.zeros((p, p))
    for b in inst["blocks"]:
        U = b["U"]
        n = len(U)
        Pis = [np.kron(O, np.diag(inst["rz"] == k)) for O in b["O"] for k in range(inst["nr"])]
        W = np.stack([P @ U for P in Pis])
        dQ = np.concatenate((-0.5 * (W + W.conj().transpose(0, 2, 1)),
                             -0.5 / 1j * (W - W.conj().transpose(0, 2, 1))))
        Q = inst["beta"] * np.eye(n) + np.einsum("i,ijk->jk", lam, dQ)
        X = np.linalg.inv(Q)
        value -= t * np.linalg.slogdet(Q)[1]
        for i in range(p):
            grad[i] -= t * np.trace(X @ dQ[i]).real
            for j in range(p):
                hess[i, j] += t * np.trace(X @ dQ[i] @ X @ dQ[j]).real
        if b["mult"]:
            dr = np.concatenate((-b["PE"], 1j * b["PE"]))
            r = -b["g"].conj() / (2 * inst["rho0"]) + lam @ dr
            y = X @ r
            v = dr - np.einsum("ijk,k->ij", dQ, y)
            value += b["mult"] / 4 * np.vdot(r, y).real
            for i in range(p):
                grad[i] += b["mult"] / 4 * (2 * np.vdot(dr[i], y) - np.vdot(y, dQ[i] @ y)).real
                for j in range(p):
                    hess[i, j] += b["mult"] / 2 * np.vdot(v[i], X @ v[j]).real
    return value, grad, hess


def synthetic():
    rng = np.random.default_rng(71)
    blocks, N, B, R = [], 3, 3, 2
    for m, A in ((0, 4), (1, 3)):
        sizes = [N, 3*N] if m == 0 else [3*N]
        parts = []
        for n in sizes:
            parts.append((0.3-1j) * np.eye(n) + 0.01 * (rng.normal(size=(n,n)) + 1j*rng.normal(size=(n,n))))
        U = sla.block_diag(*parts)
        O = rng.normal(size=(B,A,A)) + 1j*rng.normal(size=(B,A,A))
        # Deliberately non-Hermitian, including imaginary diagonal entries.
        O = O + 0.97 * O.conj().transpose(0,2,1)
        n = len(U)
        PE = None if m == 0 else rng.normal(size=(B*R,n)) + 1j*rng.normal(size=(B*R,n))
        blocks.append(dict(m=m, U=U, O=O, PE=PE, g=rng.normal(size=n)+1j*rng.normal(size=n),
                           mult=0 if m == 0 else 2, l_sizes=sizes))
    inst = dict(blocks=blocks, ms=[0,1], beta=2.0, rho0=1.0, gamma=1.0,
                rz=np.array([0,0,1]), nr=R, na=B, diag_on=np.ones(B))
    return inst, rng.normal(size=2*B*R)*0.01


def run(device="cpu", verbose=True):
    ops = zo.Backend(device)
    inst, lam = synthetic()
    ev = zo.Evaluator(zo.Source(inst), ops, tile_mib=0.01, eig_steps=12)
    for t in (0.0, 0.17):
        got = ev(lam, t, derivatives=True, eigenvalues=True)
        F, g, H = dense_reference(inst, lam, t)
        np.testing.assert_allclose(got["F"], F, rtol=2e-12, atol=2e-12)
        np.testing.assert_allclose(ops.host(got["g"]), g, rtol=2e-11, atol=2e-11)
        np.testing.assert_allclose(ops.host(got["H"]), H, rtol=2e-11, atol=2e-11)
        v = np.random.default_rng(9).normal(size=len(lam))
        h = 1e-6
        plus, minus = ev(lam+h*v, t, True), ev(lam-h*v, t, True)
        np.testing.assert_allclose((plus["F"]-minus["F"])/(2*h), g@v, rtol=2e-7, atol=1e-8)
        np.testing.assert_allclose(ops.host((plus["g"]-minus["g"])/(2*h)), H@v, rtol=2e-7, atol=1e-8)
    # Actual instance: same builder, corrected source and scalar normalization.
    inst = zo.zc.build_instance(0.3, 0.1, 10+0.01j, 2, 3, np.linspace(0,np.pi,3),
                                "diag", "2", 12, stream=False)
    ev = zo.Evaluator(zo.Source(inst), ops, tile_mib=0.02, eig_method="exact")
    lam = 1e-6 * zo.zc.anchor_dir(inst)
    got = ev(lam, 1e-7, True, True)
    F, g, H = dense_reference(inst, lam, 1e-7)
    np.testing.assert_allclose(got["F"], F, rtol=1e-10)
    np.testing.assert_allclose(ops.host(got["g"]), g, rtol=2e-9, atol=1e-6)
    np.testing.assert_allclose(ops.host(got["H"]), H, rtol=2e-9, atol=1e-3)
    for m, b in enumerate(inst["blocks"]):
        Q, _ = zo.zc.assemble(b, lam[:len(lam)//2], lam[len(lam)//2:], inst["beta"], inst["rz"], inst["nr"])
        Qfast = zo.assemble(ev.source.load(m, ops), ops.xp.asarray(lam), inst, ops.xp)
        np.testing.assert_allclose(ops.host(Qfast), Q, rtol=2e-13, atol=1e-17)
        np.testing.assert_allclose(got["blocks"][m]["lambda_min"], np.linalg.eigvalsh(Q)[0], rtol=1e-10)
    with tempfile.TemporaryDirectory(prefix="zone-opt-test-") as td:
        records = []
        scans = zo.backoff_scan(lam, ev, [0, 1e-9], "absolute", records.append, Path(td))
        for i, rec in enumerate(scans):
            saved = np.load(Path(td) / rec["lam"])
            np.testing.assert_array_equal(saved, lam + [0,1e-9][i] * zo.zc.anchor_dir(inst))
            np.testing.assert_allclose(rec["D"], ev(saved, 0)["D"], rtol=1e-11)
    bad = -zo.zc.anchor_dir(inst)
    assert not ev(bad, 0)["feasible"]
    step, dec2, ridge, residual = zo.newton_step(got["g"], got["H"], ops)
    assert dec2 > 0 and residual < 1e-5
    assert np.all(np.isfinite(step))
    # End-to-end miniature problem: both barrier modes must reach the same D,
    # and the adaptive mode must activate the obstructing unexcited m=0 block.
    a = zo.parser().parse_args(["--lmax", "3", "--nrad", "3", "--bands", "2",
                               "--source-lmax", "12", "--eig-steps", "3"])
    inst = zo.zc.build_instance(a.R, a.d, a.chi, 3, 3, np.linspace(0,np.pi,3),
                                "diag", "cell", 12, stream=True)
    source = zo.Source(inst)
    start = zo.shell_start(a, inst)
    results = []
    for mode in ("adaptive", "all"):
        a.barrier_blocks = mode
        ev = zo.Evaluator(source, ops, eig_steps=3)
        records = []
        _, result = zo.optimize(start.copy(), ev, a, records.append)
        assert result["status"] == "converged", result
        assert all(r["lambda_min"] > 0 for r in result["blocks"])
        if mode == "adaptive":
            assert any(r.get("activate_m") == 0 for r in records)
        results.append(result["D"])
    np.testing.assert_allclose(results[0], results[1], rtol=1e-8)
    if verbose:
        print(f"PASS ({device}): dense exact derivatives, directional differences, non-Hermitian overlaps, "
              "uneven radial zones, stored-instance Q, eigenvalues, backoffs, infeasibility, Newton solve "
              "and adaptive/full-barrier convergence")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--device", choices=["cpu", "gpu"], default="cpu")
    run(p.parse_args().device)
