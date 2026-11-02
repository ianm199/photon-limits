"""Component adapters: run one rung, return one metrics record (schema v1).

Each adapter knows how to invoke a component's CLI, where its own trace
lives, and how to turn that into phases. Where a component emits no phase
timing (the certifier today), bench derives phase shares from perf call-chain
samples and labels them source "perf".
"""

from __future__ import annotations

import json
import os
from pathlib import Path

import synth
from common import BOUNDS, CACHE, SCHEMA, perf_available, perf_phases, run_measured, sha256_file, utc_iso

PERF_HZ = 499

# Ordered (phase, regex over call-chain frames). First match wins.
CERTIFIER_PERF_RULES = [
    ("residual", r"certify::bound::residual_bound|dense_bound::.*residual"),
    ("factor", r"factorize_numeric_llt|certify::bound::sparse::\{closure|cholesky::llt|cholesky_recursion|::llt::|SparseFactorizer>::factor"),
    ("symbolic", r"factorize_symbolic_cholesky|SparseFactorizer>::new"),
    ("extract", r"SparseFactorizer>::extract"),
    ("estimate", r"self_adjoint_eigenvalues|evd::|gershgorin"),
    # faer's GEMM microkernels keep no frame pointer, so their chain stops at
    # the leaf. Only the witness factor and the dense-path eigensolve call
    # GEMM; above n_real = 1000 (sparse path) they are all factor.
    ("factor", r"^(gemm_v0_|nano_gemm)|^__mem(set|move)\w* < certify::bound::lambda_min_lower"),
    ("fill", r"certify::bound::(dense|shifted)\b"),
    ("assemble", r"certify::assemble::|dense_assemble::"),
    ("parse", r"certify::sdpa::|certify::inputs::|dense_input::"),
    ("exact", r"num_bigint|num_rational|certify::exact::"),
    ("hash", r"sha2::"),
]


def base_record(suite: str, tier: str, component: str, mode: str, run_id: str, host: dict,
                source: dict, repeat: int) -> dict:
    return {
        "schema": SCHEMA,
        "run_id": run_id,
        "suite": suite,
        "tier": tier,
        "time": utc_iso(),
        "component": component,
        "mode": mode,
        "source": source,
        "host": host,
        "threads": {"used": 1, "env": {k: os.environ[k] for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS") if k in os.environ}},
        "repeat": repeat,
        "instance": {},
        "work": {"unit": "run", "count": 1},
        "wall_s": None,
        "cpu_s": None,
        "phase_total_s": None,
        "load1": {"before": None, "after": None},
        "phases": [],
        "flops": None,
        "flop_rate": None,
        "bytes_moved": None,
        "mem": {"peak_rss_bytes": None, "peak_gpu_bytes": None},
        "result": {},
        "exit_code": None,
        "notes": [],
    }


def _finish_phases(rec: dict) -> None:
    total = sum(p["seconds"] for p in rec["phases"]) or None
    rec["phase_total_s"] = total
    for p in rec["phases"]:
        p["share"] = (p["seconds"] / total) if total else None
        if p.get("flops") and p["seconds"] > 0:
            p["flop_rate"] = p["flops"] / p["seconds"]
        if p.get("bytes") and p["seconds"] > 0:
            p["byte_rate"] = p["bytes"] / p["seconds"]
    flops = [p["flops"] for p in rec["phases"] if p.get("flops")]
    if flops:
        rec["flops"] = sum(flops)
        rec["flop_rate"] = rec["flops"] / total if total else None
    by = [p["bytes"] for p in rec["phases"] if p.get("bytes")]
    if by:
        rec["bytes_moved"] = sum(by)


# ---------------------------------------------------------------- certifier

def _certifier_result(cert: dict, reference: float | None) -> dict:
    blocks = cert.get("blocks") or []
    d = cert.get("d")
    c_nu = cert.get("c_nu")
    methods = sorted({(b.get("method") or "").split(":")[0] for b in blocks if b.get("size", 0) > 1})
    out = {
        "status": cert.get("status"),
        "raw_bound": cert.get("raw_objective"),
        "certified_bound": cert.get("certified_physical_bound"),
        "delta": cert.get("delta"),
        "R": (c_nu / d) if (c_nu is not None and d) else None,
        "c_nu": c_nu,
        "d": d,
        "correction_applied": (cert.get("correction") or {}).get("applied"),
        "correction_attempts": (cert.get("correction") or {}).get("attempts"),
        "proof_slack_max": max((b.get("proof_slack") or 0.0 for b in blocks), default=None),
        "method": "+".join(methods) or None,
        "certifier_source_sha256": (cert.get("certifier") or {}).get("source_sha256"),
        "reference": reference,
        "gap_to_reference": None,
    }
    if reference is not None and out["certified_bound"] is not None:
        out["gap_to_reference"] = out["certified_bound"] - reference
    return out


def run_certifier(rung, ctx) -> dict:
    """rung: an int n (synthetic) or a dict (instance files)."""
    rec = base_record(ctx.suite, ctx.tier, "certifier", "sdpa", ctx.run_id, ctx.host, ctx.source, ctx.repeat)
    if isinstance(rung, int):
        inst = synth.instance(CACHE, ctx.spec["family"], rung)
        sdpa, meta, y = Path(inst["sdpa"]), Path(inst["meta"]), Path(inst["y_path"])
        n, n_real = inst["n"], inst["n_real"]
        rec["instance"] = {"id": inst["id"], "family": inst["family"], "sha256": inst["sha256"],
                           "size": {"n": n, "n_real": n_real, "m": 1}}
        reference = inst["reference"]
        rec["result"]["reference_kind"] = "exact lambda_max(A) from numpy eigvalsh"
    else:
        sdpa, meta, y = (BOUNDS / rung[k] for k in ("sdpa", "meta", "y"))
        ref_cert = json.loads((BOUNDS / rung["reference_certificate"]).read_text())
        reference = ref_cert.get("certified_physical_bound")
        sizes = [abs(b) for b in ref_cert.get("block_sizes", [])]
        n_real = max(sizes) if sizes else None
        size = {"n_real": n_real, "m": ref_cert.get("m"), "blocks": ref_cert.get("block_sizes")}
        size.update(rung.get("size") or {"n": n_real})
        rec["instance"] = {"id": rung["id"], "family": rung.get("family", "file"), "sha256": json.loads(meta.read_text()).get("sdpa_sha256"),
                           "size": size}
        n = size["n"]
    rec["instance"]["files"] = {"sdpa_bytes": sdpa.stat().st_size}
    rec["work"] = {"unit": "certificate", "count": 1}

    out_json = ctx.out_dir / f"cert-{rec['instance']['id']}-r{ctx.repeat}.json"
    use_perf = ctx.perf and perf_available()
    perf_data = ctx.out_dir / f"perf-{rec['instance']['id']}-r{ctx.repeat}.data" if use_perf else None
    cmd = [ctx.bins["certify"], "--sdpa", str(sdpa), "--meta", str(meta), "--y", str(y), "--out", str(out_json)]
    m = run_measured(cmd, ctx.out_dir, f"cert-{rec['instance']['id']}-r{ctx.repeat}", perf_out=perf_data, perf_hz=PERF_HZ, timeout=ctx.timeout)
    rec.update({"wall_s": m.wall_s, "cpu_s": m.cpu_s, "exit_code": m.rc, "load1": {"before": m.load_before, "after": m.load_after}})
    rec["mem"]["peak_rss_bytes"] = m.maxrss_bytes
    cert = json.loads(out_json.read_text()) if out_json.exists() else {"status": f"no output (exit {m.rc})"}
    rec["result"].update(_certifier_result(cert, reference))

    counts, total = {}, 0
    if perf_data and perf_data.exists():
        counts, total = perf_phases(perf_data, CERTIFIER_PERF_RULES)
        perf_data.unlink()
    if total:
        rec["notes"].append(f"phases from perf task-clock call chains: {total} samples at {PERF_HZ} Hz, seconds = samples / Hz (on-CPU time)")
        passes = 2 if rec["result"].get("correction_applied") else 1
        for name in ["parse", "assemble", "estimate", "symbolic", "factor", "extract", "fill", "residual", "exact", "hash", "other"]:
            c = counts.get(name, 0)
            if not c:
                continue
            ph = {"name": name, "seconds": c / PERF_HZ, "clock": "task-clock", "samples": c, "source": "perf"}
            dense_factor = isinstance(rung, int) or "dense" in (rec["result"].get("method") or "")
            if name == "residual" and n_real and dense_factor:
                # A dense lower factor gives sum_j (j+1)(N-j) ~ N^3/6 products per
                # residual; 2 flops (GEMM convention) and 16 bytes (value + row
                # index read from L) per product. One residual per pass.
                prods = passes * n_real ** 3 / 6.0
                ph["flops"] = 2.0 * prods
                ph["bytes"] = 16.0 * prods
                ph["model"] = f"{passes} residual pass(es) over a dense lower factor, N = {n_real}"
            if name == "parse":
                ph["bytes"] = float(rec["instance"]["files"]["sdpa_bytes"])
            rec["phases"].append(ph)
    else:
        rec["phases"].append({"name": "process", "seconds": m.wall_s, "clock": "wall", "source": "process"})
        rec["notes"].append("no perf samples (perf unavailable or run under one sample): total wall only")
    _finish_phases(rec)
    return rec


# ------------------------------------------------------ certifier dense-ldos

# The dense mode logs "[  t s, rss x GB] message" after each step. A step's
# time runs from the previous line to its own line.
DENSE_STEPS = [
    ("read", r"^read inputs"),
    ("alloc", r"^allocated work matrix"),
    ("factor", r"^factor at"),
    ("estimate", r"^(inverse iteration|block Krylov) estimate"),
    ("residual", r"^residual done"),
    # Below the iterative-estimate size a whole proof logs one line, so its
    # factor and residual fall into these.
    ("proof_F_nu", r"^F_nu:"),
    ("proof_F(y)", r"^F\(y\):"),
    ("proof_F(y')", r"^F\(y'\) attempt"),
    ("finish", r"^done"),
]


def _dense_instance(ctx, n_px: int) -> dict:
    import subprocess

    d = CACHE / "instances" / f"dense-synth-{n_px}"
    spec = d / f"synth-{n_px}.spec.json"
    if not spec.exists():
        ex = ctx.bins.get("dense_synth")
        subprocess.run([ex, str(n_px), str(d)], check=True, capture_output=True)
    return {"spec": spec, "g": d / f"synth-{n_px}.G.bin", "y": d / f"synth-{n_px}.y.txt",
            "sigma": float((d / f"synth-{n_px}.sigma.txt").read_text()), "sha256": sha256_file(spec)}


def run_certifier_dense(rung, ctx) -> dict:
    import re

    rec = base_record(ctx.suite, ctx.tier, "certifier", "dense-ldos", ctx.run_id, ctx.host, ctx.source, ctx.repeat)
    # Threads depend on the host, not the tier, so one host's ladder is one series.
    threads = int(ctx.spec.get("threads", {}).get("pod" if ctx.host.get("pod") else "desktop", 1))
    rec["threads"]["used"] = threads
    n_px = int(rung)
    inst = _dense_instance(ctx, n_px)
    rec["instance"] = {"id": f"dense-synth-{n_px}", "family": "dense-synth", "sha256": inst["sha256"],
                       "size": {"n": n_px + 1, "pixels": n_px, "m": 2 * n_px + 1},
                       "files": {"g_bytes": inst["g"].stat().st_size}}
    rec["work"] = {"unit": "certificate", "count": 1}
    out_json = ctx.out_dir / f"cert-dense-{n_px}-r{ctx.repeat}.json"
    cmd = [ctx.bins["certify"], "dense-ldos", "--spec", str(inst["spec"]), "--g", str(inst["g"]), "--y", str(inst["y"]),
           "--threads", str(threads), "--out", str(out_json)]
    m = run_measured(cmd, ctx.out_dir, f"cert-dense-{n_px}-r{ctx.repeat}", timeout=ctx.timeout)
    rec.update({"wall_s": m.wall_s, "cpu_s": m.cpu_s, "exit_code": m.rc, "load1": {"before": m.load_before, "after": m.load_after}})
    rec["mem"]["peak_rss_bytes"] = m.maxrss_bytes
    cert = json.loads(out_json.read_text()) if out_json.exists() else {"status": f"no output (exit {m.rc})"}
    rec["result"].update(_certifier_result(cert, inst["sigma"]))
    rec["result"]["reference_kind"] = "sigma from the certifier's synthetic construction"
    rec["result"]["method"] = "dense-ldos"  # refined below from the step log
    secs: dict[str, float] = {}
    calls: dict[str, int] = {}
    prev = 0.0
    for line in m.stderr.splitlines():
        mm = re.match(r"\[\s*([0-9.]+) s, rss [0-9.]+ GB\] (.*)", line)
        if not mm:
            continue
        t, msg = float(mm.group(1)), mm.group(2)
        name = next((p for p, rx in DENSE_STEPS if re.search(rx, msg)), "other")
        secs[name] = secs.get(name, 0.0) + (t - prev)
        calls[name] = calls.get(name, 0) + 1
        prev = t
    if secs:
        secs["exit"] = max(m.wall_s - prev, 0.0)
        n = n_px + 1
        for name, s in secs.items():
            ph = {"name": name, "seconds": s, "clock": "wall", "calls": calls.get(name), "source": "self"}
            if name == "factor":
                ph["flops"] = calls[name] * 4.0 * n ** 3 / 3.0
                ph["model"] = "complex Cholesky, 4n^3/3 real flops per attempt (includes in-place assembly)"
            if name == "residual":
                ph["flops"] = calls[name] * 4.0 * n ** 3 / 3.0
                ph["model"] = "complex L L^H lower triangle, 4n^3/3 real flops per pass"
            rec["phases"].append(ph)
        rec["notes"].append("phases from the dense mode's stderr step log; each step runs from the previous line")
        # The iterative path logs its factor attempts; the dense-eigensolve path does not.
        rec["result"]["method"] = "dense-ldos-" + ("iterative" if calls.get("factor") else "eigh")
    else:
        rec["phases"].append({"name": "process", "seconds": m.wall_s, "clock": "wall", "source": "process"})
    _finish_phases(rec)
    return rec


# ---------------------------------------------------------------- solver-rs

def run_solver_operator(rung: dict, ctx) -> dict:
    rec = base_record(ctx.suite, ctx.tier, "solver-rs", "operator-bench", ctx.run_id, ctx.host, ctx.source, ctx.repeat)
    sdpa = BOUNDS / rung["sdpa"]
    cmd = [ctx.bins["solver-bench"], "--sdpa", str(sdpa), "--rank", str(rung["rank"]), "--reps", str(rung["reps"]),
           "--precision", rung.get("precision", "f64")]
    if rung.get("complex_native"):
        cmd.append("--complex-native")
    m = run_measured(cmd, ctx.out_dir, f"opbench-{rung['id']}-r{ctx.repeat}", timeout=ctx.timeout)
    rec.update({"wall_s": m.wall_s, "cpu_s": m.cpu_s, "exit_code": m.rc, "load1": {"before": m.load_before, "after": m.load_after}})
    rec["mem"]["peak_rss_bytes"] = m.maxrss_bytes
    size = dict(rung.get("size") or {})
    rec["instance"] = {"id": rung["id"], "family": rung.get("family", "file"), "sha256": None, "size": size, "files": {"sdpa_bytes": sdpa.stat().st_size}}
    if m.rc != 0:
        rec["result"] = {"status": f"failed (exit {m.rc})", "stderr_tail": m.stderr[-400:]}
        return rec
    b = json.loads(m.stdout.strip().splitlines()[-1])
    reps = b["reps"]
    size.update({"n_block": b["n"], "rank": b["rank"]})
    rec["instance"]["size"] = size
    rec["work"] = {"unit": "inner_iteration", "count": reps,
                   "definition": "apply_a(V, D) + apply_a(D, D) + apply_s(w, V), as in solver-bench"}
    for k in b["kernels"]:
        rec["phases"].append({"name": k["kernel"], "seconds": k["ns_per_iter"] * reps / 1e9, "clock": "wall",
                              "flops": k["flops_per_iter"] * reps, "source": "self"})
    rec["result"] = {"status": "ok", "precision": b["precision"], "block_kind": b["block_kind"],
                     "operator_bytes": b["operator_bytes"], "factor_bytes": b["factor_bytes"]}
    rec["mem"]["operator_bytes"] = b["operator_bytes"]
    _finish_phases(rec)
    return rec


def run_solver_solve(rung: dict, ctx) -> dict:
    rec = base_record(ctx.suite, ctx.tier, "solver-rs", "solve", ctx.run_id, ctx.host, ctx.source, ctx.repeat)
    sdpa, meta = BOUNDS / rung["sdpa"], BOUNDS / rung["meta"]
    run_dir = ctx.out_dir / f"solve-{rung['id']}-r{ctx.repeat}"
    cmd = [ctx.bins["solver-solve"], "--sdpa", str(sdpa), "--meta", str(meta), "--out", str(run_dir),
           "--certifier", ctx.certifier_bin] + list(rung.get("args", []))
    if "--certify-every" not in cmd:
        cmd += ["--certify-every", "1000000"]
    m = run_measured(cmd, ctx.out_dir, f"solve-{rung['id']}-r{ctx.repeat}", timeout=ctx.timeout)
    rec.update({"wall_s": m.wall_s, "cpu_s": m.cpu_s, "exit_code": m.rc, "load1": {"before": m.load_before, "after": m.load_after}})
    rec["mem"]["peak_rss_bytes"] = m.maxrss_bytes
    meta_j = json.loads(meta.read_text())
    rec["instance"] = {"id": rung["id"], "family": rung.get("family", "file"), "sha256": meta_j.get("sdpa_sha256"),
                       "size": dict(rung.get("size") or {}), "files": {"sdpa_bytes": sdpa.stat().st_size}}
    timing = [json.loads(x) for x in (run_dir / "timing.jsonl").read_text().splitlines()] if (run_dir / "timing.jsonl").exists() else []
    trace = [json.loads(x) for x in (run_dir / "trace.jsonl").read_text().splitlines()] if (run_dir / "trace.jsonl").exists() else []
    summ = json.loads((run_dir / "summary.json").read_text()) if (run_dir / "summary.json").exists() else {}
    ns, flops, calls = {}, {}, {}
    untimed = 0
    iter_ns = 0
    for t in timing:
        iter_ns += t.get("iter_ns", 0)
        untimed += t.get("untimed_ns", 0)
        for k in t.get("kernels", []):
            ns[k["kernel"]] = ns.get(k["kernel"], 0) + k["ns"]
    for t in trace:
        for k in t.get("kernels", []):
            flops[k["kernel"]] = flops.get(k["kernel"], 0) + k["flops"]
            calls[k["kernel"]] = calls.get(k["kernel"], 0) + k["calls"]
    for k, v in ns.items():
        rec["phases"].append({"name": k, "seconds": v / 1e9, "clock": "wall", "flops": float(flops.get(k, 0)) or None,
                              "calls": calls.get(k), "source": "self"})
    if untimed:
        rec["phases"].append({"name": "untimed_in_iter", "seconds": untimed / 1e9, "clock": "wall", "source": "self"})
    outside = m.wall_s - iter_ns / 1e9
    rec["phases"].append({"name": "setup_and_certify", "seconds": max(outside, 0.0), "clock": "wall", "source": "derived",
                          "model": "process wall minus the sum of iter_ns: file read, model build, certifier calls"})
    inner = sum(t.get("inner_iters", 0) for t in trace)
    rank = trace[-1].get("rank") if trace else None
    size = rec["instance"]["size"]
    size["rank"] = rank
    rec["work"] = {"unit": "solve", "count": 1, "outer_iters": len(trace), "inner_iters": inner}
    fc = summ.get("final_certificate") or {}
    best = summ.get("best_certified") or {}
    ref = rung.get("reference")
    cert_b = best.get("certified_bound") or fc.get("certified_bound")
    rec["result"] = {
        "status": summ.get("status") or f"exit {m.rc}",
        "raw_bound": summ.get("raw_physical_bound"),
        "certified_bound": cert_b,
        "certified_status": fc.get("status"),
        "delta": None,
        "R": None,
        "pinf": summ.get("pinf"), "dinf": summ.get("dinf"), "gap": summ.get("gap"),
        "reference": ref,
        "gap_to_reference": (cert_b - ref) if (cert_b is not None and ref is not None) else None,
        "certifier_source_sha256": fc.get("certifier_source_sha256"),
    }
    by = trace[-1].get("bytes") if trace else None
    if by:
        rec["mem"]["resident_bytes"] = by
    _finish_phases(rec)
    return rec


ADAPTERS = {
    "certifier-dense": run_certifier_dense,
    "certifier-synth": run_certifier,
    "certifier-file": run_certifier,
    "solver-operator": run_solver_operator,
    "solver-solve": run_solver_solve,
}
