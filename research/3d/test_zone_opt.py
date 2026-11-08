"""Tiny independent checks; OMP_NUM_THREADS=1 python -I research/3d/test_zone_opt.py.

--device gpu repeats the same checks on CuPy; intended as the first H100 gate.
--check-case adds the lmax=8,nrad=16 continuation regression, without Clarabel.
--diagnose-lam retains the legacy finite-only diagnostic, without the E34 lift.
"""
from __future__ import annotations

import argparse
from collections import Counter
import json
import os
from pathlib import Path
import sys
import tempfile
from types import SimpleNamespace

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


def parameter_checks(ops):
    rng = np.random.default_rng(951)
    for bands in (1, 2, 4):
        for weights in ("iso", "pol", "diag", "sym"):
            mapping = zo.Parameters(bands, weights, 2, True)
            T = np.eye(mapping.size)[mapping.group]
            full = rng.normal(size=mapping.full_size)
            reduced = mapping.project(full)
            np.testing.assert_allclose(mapping.expand(reduced), T @ np.linalg.lstsq(T, full, rcond=None)[0])
            np.testing.assert_array_equal(mapping.project(mapping.expand(reduced)), reduced)
            if weights in ("iso", "pol"):
                np.testing.assert_array_equal(mapping.expand(reduced), full)
            H = rng.normal(size=(mapping.full_size, mapping.full_size))
            H = H @ H.T
            np.testing.assert_allclose(ops.host(mapping.gradient(ops.xp.asarray(full), ops.xp)), T.T @ full)
            np.testing.assert_allclose(ops.host(mapping.hessian(ops.xp.asarray(H), ops.xp)), T.T @ H @ T,
                                       rtol=1e-12, atol=1e-12)
    # Independent dense derivatives and finite differences after reduction,
    # including the affine initialization in REDUCED coordinates.
    inst, full = synthetic()
    mapping = zo.Parameters(1, "diag", inst["nr"], True)
    p = mapping.project(full)
    T = np.eye(mapping.size)[mapping.group]
    ev = zo.Evaluator(zo.Source(inst), ops, tile_mib=0.01, parameters=mapping)
    F, g, H = dense_reference(inst, mapping.expand(p), 0.17)
    got = ev(p, 0.17, True)
    np.testing.assert_allclose(got["F"], F, rtol=2e-12)
    np.testing.assert_allclose(ops.host(got["g"]), T.T @ g, rtol=2e-11, atol=2e-11)
    np.testing.assert_allclose(ops.host(got["H"]), T.T @ H @ T, rtol=2e-11, atol=2e-11)
    ev.linear = got["g"] / 0.17
    ev.linear_reference = ops.xp.asarray(p).copy()
    got = ev(p, 0.17, True)
    np.testing.assert_allclose(ops.host(got["g"]), 0, atol=1e-13)
    h, v = 1e-5, rng.normal(size=mapping.size)
    plus, minus = ev(p+h*v, 0.17, True), ev(p-h*v, 0.17, True)
    np.testing.assert_allclose(ops.host((plus["g"]-minus["g"])/(2*h)), T.T @ H @ T @ v, rtol=1e-7)
    np.testing.assert_allclose((plus["F"]-minus["F"])/(2*h), 0, atol=1e-6)
    np.testing.assert_allclose(ops.host((ev(p,0.17+h,True)["g"]-ev(p,0.17-h,True)["g"])/(2*h)),
                               ops.host(got["barrier_g"]), rtol=1e-9)
    # A feasible full point whose orthogonal tying projection is INFEASIBLE:
    # U=-iI, O=(I,2I,-I), beta=1. theta=-1, phi=-3 gives Q=2I;
    # their average -2 gives Q=-I. The isotropic anchor raises Q by 2s I.
    b = inst["blocks"][0]
    A, n = b["O"].shape[1], len(b["U"])
    fixture = {**inst, "beta": 1., "ms": [0],
               "blocks": [{**b, "U": -1j*np.eye(n), "O": np.stack((np.eye(A), 2*np.eye(A), -np.eye(A))),
                           "mult": 0, "PE": None}]}
    full = np.zeros(mapping.full_size)
    full.reshape(2,3,inst["nr"])[1,1:] = np.array([-1., -3.])[:,None]
    ordinary = zo.Evaluator(zo.Source(fixture), ops)
    restricted = zo.Evaluator(ordinary.source, ops, parameters=mapping)
    assert ordinary(full, 0)["feasible"]
    projected = mapping.project(full)
    assert not restricted(projected, 0)["feasible"]
    records = []
    repaired, _ = zo.repair_start(projected, restricted, records.append)
    assert records[-1]["initial_failed_m"] == 0 and records[-1]["anchor_shift"] > 0
    assert ordinary(mapping.expand(repaired), 0)["feasible"]
    np.testing.assert_array_equal(mapping.project(mapping.expand(repaired)), repaired)
    # Planning needs no CuPy. Reduced solves retain full derivative storage;
    # tile workspace and an explicit per-iteration scenario must be accounted.
    small = zo.cost_plan(24, 64, 12, 16, 320, 64)
    large = zo.cost_plan(24, 128, 12, 16, 320, 128)
    assert small["multipliers"] == 384 and small["free_parameters"] == 320
    assert small["predicted_device_GB"] < large["predicted_device_GB"] < 30
    assert large["iteration_scenarios"][1]["barrier_blocks"] == [0, 1]
    assert large["iteration_scenarios"][1]["predicted_amortized_iteration_seconds"][0] > 0
    with tempfile.TemporaryDirectory(prefix="zone-opt-load-") as td:
        path = Path(td) / "lam.npy"
        np.save(path, full)
        np.testing.assert_array_equal(zo.load_multiplier(path, len(full)), full)
        for invalid in (full[:-1], full.astype(complex), np.full(len(full), np.nan)):
            np.save(path, invalid)
            try:
                zo.load_multiplier(path, len(full))
            except ValueError:
                pass
            else:
                raise AssertionError("invalid warm multiplier accepted")


def symbol_checks(ops):
    rng = np.random.default_rng(813)
    sy = zo.SymbolConstraint(1,2,"diag",10+.01j)
    lam = np.r_[-.2+.002*rng.normal(size=6), 2.5+.002*rng.normal(size=6)]
    x = sy.initialize(lam)
    got = sy.evaluate(ops.xp.asarray(x), ops, True)
    assert got["feasible"]
    # Independent affine 2x2 matrices, inverse/trace derivatives; no determinant
    # differentiation or site-index assembly from the implementation is reused.
    def matrices(x):
        aa, vv = x[:6].reshape(3,2), x[6:12].reshape(3,2)
        aux = x[12:].reshape(2,2)
        result = []
        for r in range(2):
            tau, b = aux[r]
            for j in range(3):
                d = sy.beta-sy.alpha*aa[j,r]+sy.gamma*vv[j,r]-sy.margin
                off = (tau+aa[j,r]+1j*(b-vv[j,r]))/2
                result.append(np.array([[d,off],[off.conjugate(),tau]]))
        return result
    Ms, zero = matrices(x), matrices(np.zeros_like(x))
    deriv = np.asarray([[v-v0 for v,v0 in zip(matrices(e),zero)] for e in np.eye(len(x))])
    grad, H, value = np.zeros_like(x), np.zeros((len(x),len(x))), 0.
    for j,M in enumerate(Ms):
        X = np.linalg.inv(M)
        value -= np.linalg.slogdet(M)[1]
        for i in range(len(x)):
            grad[i] -= np.trace(X@deriv[i,j]).real
            for k in range(len(x)):
                H[i,k] += np.trace(X@deriv[i,j]@X@deriv[k,j]).real
    np.testing.assert_allclose(got["barrier"], value, rtol=2e-13)
    np.testing.assert_allclose(ops.host(got["g"]), grad, rtol=2e-11, atol=2e-11)
    np.testing.assert_allclose(ops.host(got["H"]), H, rtol=2e-11, atol=2e-10)
    v,h = rng.normal(size=len(x)), 1e-6
    plus,minus = [sy.evaluate(ops.xp.asarray(x+sign*h*v),ops,True) for sign in (1,-1)]
    np.testing.assert_allclose((plus["barrier"]-minus["barrier"])/(2*h),grad@v,rtol=2e-7)
    np.testing.assert_allclose(ops.host((plus["g"]-minus["g"])/(2*h)),H@v,rtol=2e-7)
    # A primal/dual gap checks the global simplex minimization, including
    # interior three-component minima. Finite directional samples alone cannot.
    many = zo.SymbolConstraint(1,500,"diag",10+.01j)
    sample = rng.normal(size=many.lam_size)
    upper,lower,_ = many.minimum(sample)
    assert np.max(upper-lower) < 1e-10 and np.min(upper-lower) > -1e-12
    iso = zo.SymbolConstraint(1,1,"diag",10+.01j)
    for a in (-.2,0.,.2):
        sample = np.r_[np.full(3,a), np.full(3,2.5)]
        u,l,_ = iso.minimum(sample)
        exact = iso.beta-iso.alpha*a+iso.gamma*2.5-max(a,0)
        np.testing.assert_allclose(u,exact,atol=1e-14)
        assert float(u[0]-l[0]) < 1e-10
    # Ramps are convex combinations, also when several transition strips overlap.
    sy = zo.SymbolConstraint(4,2,"diag",10+.01j)
    sample = np.r_[-.2+.001*rng.normal(size=24),2.5+.001*rng.normal(size=24)]
    minimum = sy.minimum(sample)[0].min()
    coeff = sample.reshape(2,4,3,2)
    bands = list(zip(np.linspace(0,np.pi,5)[:-1],np.linspace(0,np.pi,5)[1:]))
    for eps in (.1,.6):
        phi = zo.zc.sz.band_partition(np.linspace(0,np.pi,101),bands,eps)
        np.testing.assert_allclose(phi.sum(axis=0),1,atol=1e-15)
        assert np.min(phi) >= 0
        for k in range(101):
            point = np.einsum("b,hbjr->hjr",phi[:,k],coeff).ravel()
            assert zo.SymbolConstraint(1,2,"diag",10+.01j).minimum(point)[0].min() >= minimum-1e-12


def symbol_witnesses(required=False):
    """Read-only agreement with the other agent's exact-rational witness code."""
    root = Path(HERE).parents[1]
    paths = [root/"runs/20261108-H100-zo64-gpu/lam.npy",
             root/"runs/20261106T212434Z-x3d-cert4-b4/lam-certified.npy"]
    if not all(p.exists() for p in paths):
        if required:
            raise FileNotFoundError("copy the zo64 and old SQP witness files before this check")
        return
    import continuum_certify as cc
    fixture = SimpleNamespace(chi_real="10",chi_imag=".01",bands=4,rzones=16,band_smooth=0.)
    sy = zo.SymbolConstraint(4,16,"diag",10+.01j)
    reports = []
    for name,path,expected in zip(("zo64","old_sqp"),paths,(False,True)):
        lam = np.load(path)
        report, other = sy.report(lam), cc.principal_symbol_preflight(fixture,lam)
        assert report["symbol_feasible"] == expected
        exact_lift = sy.verify_lift(lam,sy.initialize(lam)[sy.lam_size:])
        assert exact_lift == expected
        assert (other["status"] != "verified_negative_symbol") == expected
        # Evaluate precisely the saved direction and polarization, not our
        # minimizing direction, to explain any difference between minima.
        b,r = other["angular_site"],other["zone"]
        a,v = sy.components(lam)
        i = b*16+r
        u = np.asarray(other["direction_integer"],float)
        P = np.outer(u,u)/(u@u)
        z = np.array(other["polarization_real"])+1j*np.array(other["polarization_imag"])
        M = np.diag(sy.beta-sy.alpha*a[i]+sy.gamma*v[i])
        LP = (a[i]-1j*v[i])[:,None]*P
        Q = M-(LP+LP.conj().T)/2
        rayleigh = float(np.vdot(z,Q@z).real/np.vdot(z,z).real)
        exact = cc.F(other["linear_cut"]["constant_exact"])
        exact += sum(cc.F(e["exact_fraction"])*cc.F(float(lam[e["index"]])) for e in other["linear_cut"]["entries"])
        assert cc.F(other["rayleigh"]["lower_exact"]) <= exact <= cc.F(other["rayleigh"]["upper_exact"])
        np.testing.assert_allclose(rayleigh,float(exact),rtol=1e-12,atol=1e-15)
        assert report["symbol_min"] <= rayleigh+1e-14
        reports.append({"name":name,"symbol_min":report["symbol_min"],"accepted":expected,
                        "exact_lift_verified":exact_lift,
                        "same_witness_rayleigh":rayleigh,"other_rayleigh_upper":float(cc.F(other["rayleigh"]["upper_exact"])),
                        "other_status":other["status"]})
    print(json.dumps({"symbol_witness_agreement":reports}),flush=True)


def run(device="cpu", verbose=True):
    ops = zo.Backend(device)
    parameter_checks(ops)
    symbol_checks(ops)
    symbol_witnesses()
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
        if t:
            dt = 1e-5
            gp, gm = ev(lam, t+dt, True)["g"], ev(lam, t-dt, True)["g"]
            np.testing.assert_allclose(ops.host((gp-gm)/(2*dt)), ops.host(got["barrier_g"]),
                                       rtol=2e-9, atol=1e-9)
    # An affine initialization must have exactly the same curvature and value
    # of D, with the stated changes in gradient and t derivative.
    plain = ev(lam, 0.17, True)
    ev.linear = ops.xp.asarray(np.random.default_rng(81).normal(size=len(lam)))
    ev.linear_reference = ops.xp.asarray(lam).copy()
    shifted = ev(lam, 0.17, True)
    np.testing.assert_allclose(ops.host(shifted["H"]), ops.host(plain["H"]), rtol=1e-13)
    assert shifted["D"] == plain["D"] and shifted["F"] == plain["F"]
    np.testing.assert_allclose(ops.host(shifted["g"]), ops.host(plain["g"]-0.17*ev.linear))
    np.testing.assert_allclose(ops.host(shifted["barrier_g"]), ops.host(plain["barrier_g"]-ev.linear))
    h, v = 1e-6, np.random.default_rng(19).normal(size=len(lam))
    np.testing.assert_allclose((ev(lam+h*v,0.17)["F"]-ev(lam-h*v,0.17)["F"])/(2*h),
                               ops.host(shifted["g"])@v, rtol=2e-7, atol=1e-8)
    np.testing.assert_allclose(ops.host((ev(lam,0.17+h,True)["g"]-ev(lam,0.17-h,True)["g"])/(2*h)),
                               ops.host(shifted["barrier_g"]), rtol=2e-7, atol=1e-8)
    ev.linear = ev.linear_reference = None
    # Actual instance: same builder, corrected source and scalar normalization.
    inst = zo.zc.build_instance(0.3, 0.1, 10+0.01j, 2, 3, np.linspace(0,np.pi,3),
                                "diag", "2", 12, stream=False, band_smooth=0.1)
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
    # Both finite-barrier modes reach the same constrained objective while
    # retaining all finite-block and always-active symbol constraints.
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
        full_lam, result = zo.optimize(start.copy(), ev, a, records.append)
        assert result["status"] == "converged", result
        assert result["initialization_complete"]
        assert all(r["lambda_min"] > 0 for r in result["blocks"])
        assert result["symbol_feasible"] and result["symbol_min_lower"] > a.symbol_margin
        assert result["symbol_exact_lift_verified"]
        assert all(r["symbol_lift_slack_min"] > 0 for r in records if r.get("case") == "iteration")
        predictors = [r for r in records if r.get("action") == "predict_barrier"]
        assert predictors
        assert all(r["predictor_normalized_decrement_squared"] <= a.predictor_tol for r in predictors)
        assert all(a.barrier_factor - 1e-15 <= r["barrier_ratio"] < 1 for r in predictors)
        assert any(r.get("derivatives_reused") for r in records)
        assert any(r.get("action") == "finish_initialization" for r in records)
        assert not any(r.get("action") == "converged" and r["initialization_homotopy"] for r in records)
        results.append(result["D"])
    np.testing.assert_allclose(results[0], results[1], rtol=1e-8)
    # Pole-isotropic solve: shell and anchor are in range(T). Every checkpoint
    # and every backoff must retain the exact ties in the ordinary full layout.
    a.pole_iso, a.barrier_blocks = True, "adaptive"
    mapping = zo.Parameters(2, "diag", 3, True)
    for vector in (start, zo.zc.anchor_dir(inst)):
        np.testing.assert_array_equal(mapping.expand(mapping.project(vector)), vector)
    # Reduced SQP uses summed O/PE coefficients for the SAME restricted dual.
    _, Os, PEs, diag_on = zo.sqp_coordinates(source, a)
    small_inst = {**inst, "na": len(diag_on), "diag_on": diag_on,
                  "blocks": [{**b, "U": source.dense(m), "O": Os[m], "PE": PEs[m]}
                             for m, b in enumerate(source.blocks)]}
    small_inst.pop("block", None)
    reduced_ev = zo.Evaluator(zo.Source(small_inst), ops)
    trial = start + 1e-5 * zo.zc.anchor_dir(inst)
    np.testing.assert_allclose(reduced_ev(mapping.project(trial), 0)["D"], ev(trial, 0)["D"], rtol=2e-12)
    with tempfile.TemporaryDirectory(prefix="zone-opt-tied-") as td:
        records = []
        tied_lam, result = zo.optimize(full_lam, ev, a, records.append, Path(td))
        assert result["status"] == "converged" and result["initialization_complete"], result
        assert result["D"] >= results[0] - 1e-7
        assert result["free_multipliers"] == mapping.size
        assert result["free_parameters"] == mapping.size+12
        for path in Path(td).glob("lam*.npy"):
            saved = np.load(path)
            assert saved.shape == full_lam.shape
            np.testing.assert_array_equal(saved, mapping.expand(mapping.project(saved)))
        np.testing.assert_allclose(ev(tied_lam, 0)["D"], result["D"], rtol=1e-9)
        zo.backoff_scan(tied_lam, ev, [1e-9], "absolute", lambda r: None, Path(td))
        saved = np.load(Path(td) / "lam-backoff-00.npy")
        np.testing.assert_array_equal(saved, mapping.expand(mapping.project(saved)))
        # Warm transfer doubles cells with fixed zones, changes EPS, and runs
        # the actual project/restore/optimize path on the target instance.
        a.nrad, a.rzones, a.band_smooth = 6, "3", 0.05
        a.warm_from = str(Path(td) / "lam.npy")
        fine = zo.zc.build_instance(a.R, a.d, a.chi, 3, 6, np.linspace(0,np.pi,3),
                                    "diag", "3", 12, stream=True, band_smooth=a.band_smooth)
        fine_ev = zo.Evaluator(zo.Source(fine), ops, eig_steps=3)
        warm, result = zo.optimize(zo.load_multiplier(a.warm_from, mapping.full_size), fine_ev, a, lambda r: None)
        assert result["status"] == "converged", result
        np.testing.assert_array_equal(warm, mapping.expand(mapping.project(warm)))
        assert fine_ev(warm, 0)["feasible"]
    # Deliberately infeasible projected input: repair along the same anchor
    # must operate in reduced coordinates and preserve ties exactly.
    tied_ev = zo.Evaluator(source, ops, parameters=mapping)
    bad = mapping.project(-zo.zc.anchor_dir(inst))
    assert not tied_ev(bad, 0)["feasible"]
    restored, _ = zo.repair_start(bad, tied_ev, lambda r: None)
    assert tied_ev(restored, 0)["feasible"]
    # An auxiliary center is not a solution of the original problem, even if
    # an intentionally loose gap tolerance would otherwise permit stopping.
    a.max_iters, a.gap_tol = 1, 1e30
    a.warm_from = None
    _, incomplete = zo.optimize(start.copy(), zo.Evaluator(source, ops, eig_steps=3), a, lambda r: None)
    assert incomplete["status"] != "converged" and not incomplete["initialization_complete"]
    if verbose:
        print(f"PASS ({device}): dense exact derivatives, directional differences, non-Hermitian overlaps, "
              "uneven radial zones, stored-instance Q, eigenvalues, backoffs, infeasibility, Newton solve "
              "and adaptive/full-barrier convergence; reduced derivatives, polar ties, warm grid transfer, "
              "E34 dense derivatives, all-direction minimization and exact rational lift verification")


def check_instance(device):
    a = zo.parser().parse_args(["--lmax", "8", "--nrad", "16", "--source-lmax", "64"])
    inst = zo.zc.build_instance(a.R, a.d, a.chi, a.lmax, a.nrad, np.linspace(0, np.pi, 5),
                                "diag", "cell", a.source_lmax, stream=True, band_smooth=a.band_smooth)
    source = zo.Source(inst)
    return a, zo.Evaluator(source, zo.Backend(device))


def diagnose_saved(path, device, t, active):
    """Legacy finite-only checks at the old pod iterate, without symbol lifting.

    Finite differences at very small h lose accuracy near the semidefinite wall;
    print a sweep rather than treating the smallest h as ground truth.
    """
    _, ev = check_instance(device)
    ev.active = set(active)
    lam = np.load(path, allow_pickle=False)
    out = ev(lam, t, True, True)
    assert out["feasible"]
    step, dec2, ridge, residual = zo.newton_step(out["g"], out["H"], ev.ops)
    g, H = ev.ops.host(out["g"]), ev.ops.host(out["H"])
    scale = np.sqrt(np.diag(H))
    Hv, curvature = H @ step, float(step @ H @ step)
    samples = []
    for h in (1.0, 1e-2, 1e-3, 1e-4):
        plus, minus = ev(lam+h*step, t, True), ev(lam-h*step, t, True)
        sample = {"h": h, "plus_feasible": plus["feasible"], "minus_feasible": minus["feasible"],
                  "plus_failed_m": plus.get("failed_m"), "minus_failed_m": minus.get("failed_m")}
        if plus["feasible"]:
            sample["actual_over_predicted"] = (out["F"]-plus["F"]) / (h*dec2 - 0.5*h*h*curvature)
        if plus["feasible"] and minus["feasible"]:
            fdg = (plus["F"]-minus["F"])/(2*h)
            fdHv = ev.ops.host((plus["g"]-minus["g"])/(2*h))
            sample.update(gradient_direction_relative_error=abs(fdg-g@step)/abs(g@step),
                          hessian_direction_relative_error=float(np.linalg.norm(fdHv-Hv)/np.linalg.norm(Hv)))
        samples.append(sample)
    print(json.dumps(dict(scope="legacy_finite_only_no_symbol_lift", D=out["D"], barrier_t=t, active=active, decrement_squared=dec2,
                          normalized_decrement_squared=dec2/t, ridge=ridge, solve_residual=residual,
                          equilibrated_hessian_condition=float(np.linalg.cond(H/scale[:, None]/scale[None, :])),
                          lam_min=float(lam.min()), lam_max=float(lam.max()), lam_norm=float(np.linalg.norm(lam)),
                          step_norm=float(np.linalg.norm(step)), blocks=out["blocks"], differences=samples), indent=2))


def check_case(device):
    """Regression for the 250-iteration, stage-zero stall reported by the user."""
    a, ev = check_instance(device)
    records = []
    lam, result = zo.optimize(zo.shell_start(a, ev.inst), ev, a, records.append)
    assert result["status"] == "converged", result
    assert result["initialization_complete"] and result["iterations"] < 150, result
    assert 14.32689 < result["D"] < 16, result
    assert result["symbol_feasible"] and result["symbol_min_lower"] > a.symbol_margin
    assert result["symbol_exact_lift_verified"]
    assert all(b["lambda_min"] > 0 for b in result["blocks"])
    # Independent stored-matrix assembly/value, without the structured assembly
    # or objective kernels used by the optimizer. No SQP/Clarabel dependency.
    cross_D = 1.0
    for m in ev.inst["ms"]:
        b = ev.inst["block"](m)
        Q, _ = zo.zc.assemble(b, lam[:len(lam)//2], lam[len(lam)//2:], ev.inst["beta"],
                              ev.inst["rz"], ev.inst["nr"])
        L = sla.cholesky(Q, lower=True, check_finite=False)
        if b["mult"]:
            r, _ = zo.zc.rhs(b, lam[:len(lam)//2], lam[len(lam)//2:], ev.inst["rho0"])
            cross_D += b["mult"] * np.vdot(r, sla.cho_solve((L, True), r)).real / 4
    np.testing.assert_allclose(result["D"], cross_D, rtol=1e-9)
    iters = [r for r in records if r["case"] == "iteration"]
    predictors = [r for r in iters if r["action"] == "predict_barrier"]
    assert all(r["predictor_normalized_decrement_squared"] <= a.predictor_tol for r in predictors)
    corrections = Counter(r["stage"] for r in iters if r["action"] == "step")
    # The new neighborhood guard must keep ordinary continuation stages short.
    activated = {r["stage"] for r in iters if r["action"] == "activate_block"} | {0}
    assert max(c for stage, c in corrections.items() if stage not in activated) <= 4, corrections
    first_center = next(r["iteration"] for r in iters if r["centered"])
    assert first_center == 0
    initialization_end = next(r["iteration"] for r in iters if r["action"] == "finish_initialization")
    print(json.dumps({**result, "cross_D": cross_D, "first_center_iteration": first_center,
                      "initialization_end_iteration": initialization_end,
                      "correction_steps_by_stage": dict(corrections)}, indent=2))


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--device", choices=["cpu", "gpu"], default="cpu")
    p.add_argument("--check-case", action="store_true")
    p.add_argument("--symbol-witnesses", action="store_true")
    p.add_argument("--diagnose-lam")
    p.add_argument("--diagnose-t", type=float, default=0.002190365330033402)
    p.add_argument("--diagnose-blocks", type=int, nargs="+", default=[1, 2])
    args = p.parse_args()
    if args.symbol_witnesses:
        symbol_witnesses(required=True)
    elif args.diagnose_lam:
        diagnose_saved(args.diagnose_lam, args.device, args.diagnose_t, args.diagnose_blocks)
    else:
        run(args.device)
        if args.check_case:
            check_case(args.device)
