"""Warm-started necessary-interface cutting planes; never a ball certificate.

Each round runs the unchanged zone_opt through the existing interface-cut
adapter, rationally checks E34 and all accumulated cuts, and exports EVERY
negative site/plane witness returned by interface_cuts.scan (no 64-cut cap).
The oracle searches the fixed rational wave grid and selects its worst
candidate per band/interface/tangent plane. No-negative means only that this
finite falsifier passed, not that the interface operator is positive.

The final point is always sent to zone_certify, even at a round limit. Its
certificate concerns the stored finite model. The possibly backed-off point
is re-audited independently. Exit 0 requires a converged optimizer, a passed
final falsifier, exact E34/cut checks, and a stored-model certificate. Exit 2
means incomplete/refused, with artifacts retained; no positive continuum
claim is made in either case. All output files are new; use a fresh RUN_DIR.
"""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
from fractions import Fraction as F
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
# This directory contains historical modules named like stdlib modules.
sys.path = [p for p in sys.path if Path(p).resolve() != HERE]
import subprocess
import numpy as np
sys.path.insert(0, str(HERE))
import interface_cuts as ic
from band_edge_args import decimal_band_edges


def write_json(path, obj):
    with Path(path).open("x") as handle:
        json.dump(obj, handle, indent=2, allow_nan=False)
        handle.write("\n")


def save_array(path, array):
    with Path(path).open("xb") as handle:
        np.save(handle, array, allow_pickle=False)


def array_hash(lam):
    return hashlib.sha256(np.ascontiguousarray(lam).tobytes()).hexdigest()


def cut_key(cut):
    # Reconstructed, canonical exact coefficients; never deduplicate by an
    # approximate vector or a tolerance that could discard a violated cut.
    return json.dumps([cut["constant_exact"], cut["entries"]], sort_keys=True)


def merge_cuts(destination, incoming):
    ic.validate_bundle(incoming)
    if destination["geometry"] != incoming["geometry"]:
        raise ValueError("cut geometry/susceptibility differs from the requested model")
    seen = {cut_key(cut) for cut in destination["cuts"]}
    added = 0
    for cut in incoming["cuts"]:
        key = cut_key(cut)
        if key not in seen:
            destination["cuts"].append(cut)
            seen.add(key)
            added += 1
    return added


def probe_point(lam, aux, bundle, margin, symbol_margin):
    """Only exact replay can accept an E34 lift/cut or declare a violation."""
    geom = bundle["geometry"]
    if lam.shape != (6*geom["bands"]*geom["rzones"],) or not np.isfinite(lam).all():
        raise ValueError("wrong multiplier shape or nonfinite multiplier")
    values = ic.validate_bundle(bundle, lam)
    lifted = aux is not None and np.isfinite(aux).all() and ic.verify_site_lift(lam, aux, geom, symbol_margin)
    report, new = ic.scan(lam, geom, max_cuts=2*geom["bands"]*(geom["rzones"]-1))
    if report["exported_cut_count"] != report["negative_site_plane_witnesses"]:
        raise ArithmeticError("separation oracle truncated its negative witnesses")
    return dict(E34_exact_verified=bool(lifted),
                enforced_cuts_exact_verified=all(x > F(margin) for x in values),
                enforced_cut_minimum=ic.outward(min(values)) if values else None,
                enforced_cut_count=len(values), multiplier_sha256=array_hash(lam),
                interface=report, continuum_certified=False), new


def read_events(path):
    events = []
    for line in Path(path).read_text().splitlines():
        try:
            value = json.loads(line)
        except json.JSONDecodeError:
            continue
        if isinstance(value, dict):
            events.append(value)
    return events


def final_success(stop, audit, certified, all_cuts_verified):
    return bool(stop == "no_negative_witness_found" and certified and audit
                and audit["E34_exact_verified"] and audit["enforced_cuts_exact_verified"]
                and all_cuts_verified and not audit["interface"]["negative_site_plane_witnesses"])


def parser():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--lam", "--warm-from", dest="lam", type=Path, required=True)
    p.add_argument("--interface-cuts", nargs="*", type=Path, default=[])
    p.add_argument("--run-dir", type=Path, default=os.environ.get("RUN_DIR"))
    p.add_argument("--lmax", type=int, default=8)
    p.add_argument("--nrad", type=int, default=16)
    p.add_argument("--rzones", type=int, default=16)
    p.add_argument("--bands", type=int, default=4)
    p.add_argument("--band-edges-deg", nargs="+")
    p.add_argument("--band-smooth", type=float, default=0.)
    p.add_argument("--pole-iso", action="store_true")
    p.add_argument("--R", default="0.3")
    p.add_argument("--d", default="0.1")
    p.add_argument("--chi-real", default="10")
    p.add_argument("--chi-imag", default="0.01")
    p.add_argument("--symbol-margin", default="0.000001")
    p.add_argument("--interface-margin", default="0.000001")
    p.add_argument("--source-lmax", type=int)
    p.add_argument("--device", choices=["cpu", "gpu"], default="cpu")
    p.add_argument("--cert-device", choices=["cpu", "gpu"], help="default: optimizer device")
    p.add_argument("--max-rounds", type=int, default=8)
    p.add_argument("--optimizer-max-iters", type=int, default=250)
    p.add_argument("--gap-tol", type=float, default=1e-8)
    p.add_argument("--barrier-start", type=float, help="optional zone_opt initial barrier parameter")
    p.add_argument("--cert-backoff", type=float, nargs="+",
                   default=[0., 1e-12, 1e-11, 1e-10, 3e-10, 1e-9, 3e-9, 1e-8, 1e-7, 1e-6])
    p.add_argument("--stage-timeout", type=float, help="seconds per optimizer/certifier subprocess")
    p.add_argument("--dry-plan", action="store_true", help="validate layout and print commands; do not create output")
    return p


def main(argv=None):
    p = parser()
    a = p.parse_args(argv)
    try:
        if a.band_edges_deg:
            a.band_edges_deg = decimal_band_edges(a.band_edges_deg)
            a.bands = len(a.band_edges_deg)-1
            # zone_opt/adapter parse these as float and then printed decimal;
            # refuse a geometry mismatch rather than prove a different model.
            if any(F(s) != F(str(float(s))) for s in a.band_edges_deg):
                raise ValueError("edge precision exceeds the optimizer's decimal round-trip precision")
        a.source_lmax = a.source_lmax or max(a.lmax+32, 64)
        if (min(a.lmax, a.nrad, a.rzones-1, a.bands, a.max_rounds, a.optimizer_max_iters) < 1
                or a.nrad % a.rzones or a.source_lmax < a.lmax or not math.isfinite(a.band_smooth)
                or a.band_smooth < 0 or not 0 < a.gap_tol < math.inf
                or (a.barrier_start is not None and not 0 < a.barrier_start < math.inf)
                or (a.stage_timeout is not None and not 0 < a.stage_timeout < math.inf)
                or any(not 0 <= b < math.inf for b in a.cert_backoff)):
            raise ValueError("invalid dimensions, cutoffs, tolerances or backoffs")
        for name in ("R", "d", "chi_real", "chi_imag", "symbol_margin", "interface_margin"):
            val = getattr(a, name)
            if not math.isfinite(float(val)) or F(val) != F(str(float(val))):
                raise ValueError(f"{name} must round-trip through the optimizer's decimal parser")
        if min(F(a.R), F(a.d), F(a.chi_imag), F(a.symbol_margin)) <= 0 or F(a.interface_margin) < 0:
            raise ValueError("positive geometry, loss and E34 margin; nonnegative cut margin required")
        edges = ([F(s)/180 for s in a.band_edges_deg] if a.band_edges_deg else
                 [F(j, a.bands) for j in range(a.bands+1)])
        if any(F(a.band_smooth) >= 3*(y-x)/2 for x, y in zip(edges, edges[1:])):
            raise ValueError("oracle needs a proved plateau in every band; reduce band-smooth")
        geom = dict(bands=a.bands, rzones=a.rzones, weights="diag",
                    band_edges_over_pi=list(map(str, edges)), band_smooth_exact=str(F(a.band_smooth)),
                    chi_decimals=[str(float(a.chi_real)), str(float(a.chi_imag))])
        bundle = dict(schema=ic.SCHEMA, geometry=geom, cuts=[],
                      scope="necessary radial-interface cuts; not a sufficient positivity certificate")
        for path in a.interface_cuts:
            incoming = ic.load_bundle(path)
            # Susceptibility decimal spellings are immaterial; all other
            # geometry must match exactly, including smoothing binary64.
            if list(map(F, incoming["geometry"]["chi_decimals"])) != list(map(F, geom["chi_decimals"])):
                raise ValueError("cut susceptibility differs from the requested model")
            incoming["geometry"]["chi_decimals"] = geom["chi_decimals"].copy()
            merge_cuts(bundle, incoming)
        lam = np.load(a.lam, allow_pickle=False)
        if lam.shape != (6*a.bands*a.rzones,) or lam.dtype != np.float64 or not np.isfinite(lam).all():
            raise ValueError("warm start must be a finite full float64 diag multiplier of the requested shape")
    except (ValueError, OSError, ZeroDivisionError) as error:
        p.error(str(error))

    chi = str(complex(float(a.chi_real), float(a.chi_imag)))
    common = ["--R", a.R, "--d", a.d, "--chi", chi, "--lmax", str(a.lmax),
              "--nrad", str(a.nrad), "--rzones", str(a.rzones), "--bands", str(a.bands),
              "--weights", "diag", "--source-lmax", str(a.source_lmax), "--band-smooth", str(a.band_smooth)]
    if a.band_edges_deg:
        common += ["--band-edges-deg", *a.band_edges_deg]
    opt_args = [*common, "--device", a.device, "--symbol-margin", a.symbol_margin,
                "--max-iters", str(a.optimizer_max_iters), "--gap-tol", str(a.gap_tol), "--backoff"]
    if a.pole_iso:
        opt_args += ["--pole-iso"]
    if a.barrier_start is not None:
        opt_args += ["--barrier-start", str(a.barrier_start)]
    cert_args = [*common, "--device", a.cert_device or a.device, "--stream", "--screen",
                 "--backoff", *map(str, a.cert_backoff)]
    if a.dry_plan:
        print(json.dumps(dict(case="cut_loop_plan", geometry=geom, max_rounds=a.max_rounds,
                              initial_cut_count=len(bundle["cuts"]), optimizer_args=opt_args,
                              certifier_args=cert_args, trial_matrices=1620*a.bands*(a.rzones-1),
                              continuum_certified=False), allow_nan=False))
        return 0

    run = (a.run_dir or Path(f"runs/{datetime.now(timezone.utc):%Y%m%dT%H%M%S.%fZ}-interface-cut-loop")).resolve()
    run.mkdir(parents=True, exist_ok=True)
    start = time.perf_counter()
    # Exclusive create prevents accidentally extending or overwriting a run.
    with (run/"trace.jsonl").open("x") as trace:
        def emit(case, **kwargs):
            record = dict(case=case, wall_s=time.perf_counter()-start, **kwargs)
            line = json.dumps(record, allow_nan=False)
            trace.write(line+"\n")
            trace.flush()
            print(line, flush=True)

        def stage(script, args, log, stage_dir):
            # Isolated mode keeps research/3d/select.py from shadowing stdlib
            # select while SciPy imports. Each worker adds HERE itself later.
            command = [sys.executable, "-I", "-B", str(HERE/script), *map(str, args)]
            env = dict(os.environ, RUN_DIR=str(stage_dir), PYTHONDONTWRITEBYTECODE="1")
            emit("stage_start", command=command, log=str(log))
            then = time.perf_counter()
            try:
                with log.open("x") as output:
                    result = subprocess.run(command, stdout=output, stderr=subprocess.STDOUT,
                                            env=env, timeout=a.stage_timeout, check=False)
                code = result.returncode
            except subprocess.TimeoutExpired:
                code = 124
            emit("stage_end", script=script, exit_code=code, seconds=time.perf_counter()-then)
            return code

        configuration = {key: str(value) if isinstance(value, Path) else value for key, value in vars(a).items()}
        configuration["interface_cuts"] = list(map(str, a.interface_cuts))
        write_json(run/"cut-loop-config.json", dict(arguments=configuration, geometry=geom, threads=1,
                   input_sha256=array_hash(lam), source_sha256={name: hashlib.sha256((HERE/name).read_bytes()).hexdigest()
                   for name in ("interface_cut_loop.py", "interface_cuts.py", "zone_opt_with_interface_cuts.py",
                                "zone_opt.py", "zone_certify.py", "band_edge_args.py")}))
        auxpath = a.lam.with_name("symbol-aux.npy")
        aux = np.load(auxpath, allow_pickle=False) if auxpath.exists() else None
        seed, new = probe_point(lam, aux, bundle, a.interface_margin, a.symbol_margin)
        added = merge_cuts(bundle, new)
        ic.write_bundle(run/"seed-witnesses.json", new)
        emit("seed_probe", cuts_added=added, cut_count=len(bundle["cuts"]), **seed)
        warm = a.lam.resolve()
        last_aux, last_lam = aux, lam
        stop, rounds = "round_limit", 0
        for index in range(a.max_rounds):
            directory = run/f"round-{index:03d}"
            directory.mkdir()
            cuts_in = directory/"cuts-in.json"
            ic.write_bundle(cuts_in, bundle)
            count_in = len(bundle["cuts"])
            optdir = directory/"opt"
            extra = (["--interface-cuts", cuts_in, "--interface-margin", a.interface_margin] if count_in else [])
            script = "zone_opt_with_interface_cuts.py" if count_in else "zone_opt.py"
            code = stage(script, [*extra, *opt_args, "--warm-from", warm, "--run-dir", optdir],
                         directory/"opt.log", optdir)
            resultpath, point = optdir/"result.json", optdir/"lam.npy"
            if not (resultpath.exists() and point.exists()):
                stop = "optimizer_failed"
                emit("cut_round", round=index, D_float=None, cut_count_before=count_in,
                     cut_count_after=count_in, cuts_added=0, worst_witness=None,
                     optimizer_exit_code=code, status=stop)
                break
            result = json.loads(resultpath.read_text())
            last_lam = np.load(point, allow_pickle=False)
            apath = optdir/"symbol-aux.npy"
            last_aux = np.load(apath, allow_pickle=False) if apath.exists() else None
            audit, new = probe_point(last_lam, last_aux, bundle, a.interface_margin, a.symbol_margin)
            ic.write_bundle(directory/"new-witnesses.json", new)
            write_json(directory/"probe.json", audit)
            added = merge_cuts(bundle, new)
            ic.write_bundle(directory/"cuts-out.json", bundle)
            rounds += 1
            warm = point
            emit("cut_round", round=index, D_float=result.get("D"), optimizer_status=result.get("status"),
                 optimizer_exit_code=code, cut_count_before=count_in, cut_count_after=len(bundle["cuts"]),
                 cuts_added=added, worst_witness=audit["interface"]["worst_witness"],
                 worst_rayleigh=audit["interface"]["minimum_trial_rayleigh"],
                 E34_exact_verified=audit["E34_exact_verified"],
                 enforced_cuts_exact_verified=audit["enforced_cuts_exact_verified"],
                 negative_witness_count=len(new["cuts"]), multiplier_sha256=array_hash(last_lam))
            if not audit["E34_exact_verified"] or not audit["enforced_cuts_exact_verified"]:
                stop = "exact_constraint_check_failed"
                break
            if code != 0 or result.get("status") != "converged":
                stop = "optimizer_incomplete"
                break
            if not new["cuts"]:
                stop = "no_negative_witness_found"
                break
            if not added:
                stop = "separation_stalled"
                break

        # Always attempt the finite certificate of the last available point.
        # At a limit the saved cut set can contain cuts this point violates.
        save_array(run/"lam.npy", last_lam)
        if last_aux is not None:
            save_array(run/"symbol-aux.npy", last_aux)
        certdir = run/"finite-cert"
        certdir.mkdir()
        certcode = stage("zone_certify.py", [*cert_args, "--lam", run/"lam.npy"], run/"cert.log", certdir)
        events = [r for r in read_events(run/"cert.log") if r.get("case") == "zone-certificate"]
        cert = events[-1] if events else dict(status="refused", reason="no certificate record")
        certified = (certcode == 0 and cert.get("status") == "certified"
                     and (certdir/"lam-certified.npy").exists())
        final_audit = None
        final_point = last_lam
        if certified:
            final_point = np.load(certdir/"lam-certified.npy", allow_pickle=False)
            if array_hash(final_point) != cert.get("lam_certified_sha256"):
                raise ArithmeticError("certificate/multiplier hash mismatch")
            save_array(run/"lam-certified.npy", final_point)
            # Backoff changes lambda2 and the b lift. A shifted float lift is
            # just a candidate; accept only after rational replay. If it fails,
            # ask the unchanged E34 minimizer for a fresh candidate and replay.
            cert_aux = None if last_aux is None else last_aux.reshape(a.bands, a.rzones, 2).copy()
            if cert_aux is not None:
                delta = (final_point-last_lam).reshape(2, a.bands, 3, a.rzones)[1]
                cert_aux[:, :, 1] += delta.mean(axis=1)
            if cert_aux is None or not ic.verify_site_lift(final_point, cert_aux, geom, a.symbol_margin):
                import zone_opt as zo
                symbol = zo.SymbolConstraint(a.bands, a.rzones, "diag", complex(chi), float(a.symbol_margin))
                cert_aux = symbol.initialize(final_point)[len(final_point):].reshape(a.bands, a.rzones, 2)
            save_array(run/"symbol-aux-certified.npy", cert_aux)
            final_audit, new = probe_point(final_point, cert_aux, bundle, a.interface_margin, a.symbol_margin)
            ic.write_bundle(run/"certified-point-witnesses.json", new)
            added = merge_cuts(bundle, new)
            write_json(run/"certified-point-probe.json", final_audit)
            emit("certified_point_probe", cuts_added=added, **final_audit)
        ic.write_bundle(run/"interface-cuts.json", bundle)
        values = ic.validate_bundle(bundle, final_point)
        all_cuts_verified = all(x > F(a.interface_margin) for x in values)
        passed = final_success(stop, final_audit, certified, all_cuts_verified)
        summary = dict(status="finite_falsifier_passed" if passed else "incomplete", stop_reason=stop,
                       completed_rounds=rounds, cut_count=len(bundle["cuts"]),
                       finite_stored_model_certified=certified, final_point_is_certified=certified,
                       D_finite_certified=cert.get("D_certified") if certified else None,
                       final_multiplier_sha256=array_hash(final_point),
                       final_all_saved_cuts_above_margin=all_cuts_verified,
                       final_cut_minimum=ic.outward(min(values)) if values else None,
                       E34_exact_verified=bool(final_audit and final_audit["E34_exact_verified"]),
                       no_negative_interface_witness_found=bool(final_audit and not final_audit["interface"]["negative_site_plane_witnesses"]),
                       continuum_certified=False, obligation2_certified=False,
                       scope="finite necessary-condition search plus certificate of stored finite model only")
        write_json(run/"summary.json", summary)
        emit("cut_loop_summary", **summary)
        return 0 if passed else 2


if __name__ == "__main__":
    raise SystemExit(main())
