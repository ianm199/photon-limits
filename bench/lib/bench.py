"""bench/run and bench/report entry point."""

from __future__ import annotations

import os

# Instance generation must be single-threaded and deterministic; set before numpy loads.
for _k in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_k, "1")

import argparse  # noqa: E402
import json  # noqa: E402
import sys  # noqa: E402
import time  # noqa: E402
from pathlib import Path  # noqa: E402
from types import SimpleNamespace  # noqa: E402

import adapters  # noqa: E402
import build  # noqa: E402
import report  # noqa: E402
from common import BASELINES, BENCH, RESULTS, host_info, read_jsonl, utc_stamp, write_jsonl  # noqa: E402

DESKTOP_BUDGET_S = 120


def cmd_run(a) -> int:
    ladder = json.loads((BENCH / "ladder.json").read_text())
    if a.suite not in ladder["suites"]:
        print(f"unknown suite {a.suite!r}; suites: {', '.join(ladder['suites'])}", file=sys.stderr)
        return 64
    spec = ladder["suites"][a.suite]
    if a.tier not in spec["tiers"]:
        print(f"suite {a.suite} has no tier {a.tier!r}; tiers: {', '.join(spec['tiers'])}", file=sys.stderr)
        return 64
    on_pod = bool(os.environ.get("BENCH_POD_TYPE"))
    if a.timeout is None:
        a.timeout = None if a.tier == "pod" else 600.0
    if a.tier == "pod" and not (on_pod or a.allow_long):
        print("tier 'pod' runs on a Sandbox pod (bench/pod.sh), not the shared desktop. "
              "Pass --allow-long only on a machine you own.", file=sys.stderr)
        return 64
    rungs = spec["tiers"][a.tier]
    if a.rungs:
        want = a.rungs.split(",")
        rungs = [r for r in rungs if str(r if isinstance(r, int) else r["id"]) in want]
    comp = spec["component"]
    t_build = time.perf_counter()
    built = build.build(comp, a.ref)
    certifier_bin = None
    if spec["kind"] == "solver-solve":
        certifier_bin = build.build("certifier", a.certifier_ref)["bin"]["certify"]
    print(f"built {comp} at {a.ref} ({built['source']['git_sha'][:12]}{' dirty' if built['source']['dirty'] else ''}) "
          f"in {time.perf_counter() - t_build:.0f} s", file=sys.stderr)
    run_id = f"{utc_stamp()}-{a.suite}-{a.tier}"
    out_dir = Path(a.out) if a.out else RESULTS / run_id
    out_dir.mkdir(parents=True, exist_ok=True)
    host = host_info()
    metrics = out_dir / "metrics.jsonl"
    t0 = time.perf_counter()
    recs = []
    for rung in rungs:
        for rep in range(a.repeat):
            elapsed = time.perf_counter() - t0
            if not on_pod and not a.allow_long and elapsed > DESKTOP_BUDGET_S:
                print(f"stopping: {elapsed:.0f} s used of the {DESKTOP_BUDGET_S} s desktop budget", file=sys.stderr)
                break
            ctx = SimpleNamespace(suite=a.suite, tier=a.tier, run_id=run_id, host=host, source=built["source"],
                                  repeat=rep, out_dir=out_dir, bins=built["bin"], perf=not a.no_perf,
                                  timeout=a.timeout, spec=spec, certifier_bin=certifier_bin)
            rec = adapters.ADAPTERS[spec["kind"]](rung, ctx)
            write_jsonl(metrics, [rec])
            recs.append(rec)
            res = rec.get("result") or {}
            cnt = rec["work"].get("count") or 1
            top = sorted(rec["phases"], key=lambda p: -p["seconds"])[:3]
            print(f"  {rec['instance']['id']:<34} r{rep} {report.human_s((rec['phase_total_s'] or 0) / cnt):>9}/{rec['work']['unit']}  "
                  + "  ".join(f"{p['name']} {p['share'] * 100:.0f}%" for p in top if p.get("share") is not None)
                  + f"  {res.get('status', '')} {res.get('certified_bound', '')}", file=sys.stderr)
        else:
            continue
        break
    print(f"metrics: {metrics}", file=sys.stderr)
    if a.record_baseline:
        path = BASELINES / f"{a.suite}.jsonl"
        keep = [r for r in read_jsonl(path)
                if not (r["tier"] == a.tier and r["host"]["cpu_model"] == host["cpu_model"])]
        write_jsonl(path, keep + recs, mode="w")
        print(f"baseline recorded: {path}", file=sys.stderr)
    md = report.report([str(out_dir)], out_dir, None)
    print(f"report: {md}", file=sys.stderr)
    return 0


def cmd_report(a) -> int:
    out = Path(a.out) if a.out else (Path(a.inputs[0]) if a.inputs and Path(a.inputs[0]).is_dir() else BENCH / "results" / f"{utc_stamp()}-report")
    md = report.report(a.inputs, out, a.baseline)
    print(md.read_text())
    print(f"report: {md}", file=sys.stderr)
    return 0


def main() -> int:
    p = argparse.ArgumentParser(prog="bench")
    sub = p.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run", help="run a suite at one tier of the size ladder")
    r.add_argument("suite")
    r.add_argument("--tier", default="fast")
    r.add_argument("--ref", default="worktree", help="'worktree' (default) or a git ref of the component")
    r.add_argument("--certifier-ref", default="HEAD", help="certifier used by solver runs")
    r.add_argument("--repeat", type=int, default=1)
    r.add_argument("--rungs", help="comma-separated subset: n values or instance ids")
    r.add_argument("--no-perf", action="store_true")
    r.add_argument("--timeout", type=float, help="seconds per rung; default 600, none on the pod tier")
    r.add_argument("--out")
    r.add_argument("--record-baseline", action="store_true")
    r.add_argument("--allow-long", action="store_true", help="lift the desktop time budget")
    q = sub.add_parser("report", help="fit, extrapolate and flag regressions")
    q.add_argument("inputs", nargs="*", help="result dirs or metrics.jsonl; default: every baseline")
    q.add_argument("--baseline", nargs="*", help="baseline metrics; default: baselines/<suite>.jsonl")
    q.add_argument("--out")
    a = p.parse_args()
    return cmd_run(a) if a.cmd == "run" else cmd_report(a)


if __name__ == "__main__":
    sys.exit(main())
