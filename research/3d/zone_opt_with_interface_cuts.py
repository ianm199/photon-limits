"""Read-only adapter adding exact-witness interface cuts to zone_opt's barrier.

Usage: zone_opt_with_interface_cuts.py --interface-cuts CUTS.json [CUTS2.json]
       [--interface-margin 1e-6] <ordinary zone_opt arguments>

zone_opt.py is imported unchanged. The adapter augments SymbolConstraint's
barrier, restoration, barrier degree, reporting and final rational check.
Optimizer arithmetic is float. Passing these necessary cuts is not a
continuum certificate, nor a proof of the complete interface operator.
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

for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[name] = "1"
sys.dont_write_bytecode = True
HERE=Path(__file__).resolve().parent
sys.path=[p for p in sys.path if Path(p).resolve()!=HERE]
import numpy as np
sys.path.insert(0,str(HERE))
import zone_opt as zo
import interface_cuts as ic


def augmented_class(bundle, margin):
    Base=zo.SymbolConstraint
    exact_margin=F(margin)
    if exact_margin < 0:
        raise ValueError("interface margin must be nonnegative")
    class InterfaceConstraint(Base):
        def __init__(self,bands,nr,weights,chi,margin=1e-6):
            super().__init__(bands,nr,weights,chi,margin)
            geom=bundle["geometry"]
            if (bands,nr,weights)!=(geom["bands"],geom["rzones"],"diag") or tuple(map(F,self.chi_decimals))!=tuple(map(F,geom["chi_decimals"])):
                raise ValueError("optimizer and cut layout/susceptibility differ")
            self.cut_margin=float(exact_margin)
            self.C=np.zeros((len(bundle["cuts"]),self.size))
            self.c=np.zeros(len(bundle["cuts"]))
            for i,cut in enumerate(bundle["cuts"]):
                self.c[i]=float(F(cut["constant_exact"]))
                for row in cut["entries"]:
                    self.C[i,row["index"]]=float(F(row["coefficient_exact"]))
            self.nu+=len(self.c)
            self.device_cuts={}

        def cut_terms(self,x,ops,derivatives=False):
            xp=ops.xp
            if ops.device not in self.device_cuts:
                self.device_cuts[ops.device]=(xp.asarray(self.C),xp.asarray(self.c))
            C,c=self.device_cuts[ops.device]
            slack=c+C@x-self.cut_margin
            if not bool(xp.all(xp.isfinite(slack)) & xp.all(slack>0)):
                return dict(feasible=False,failed_interface_cuts=True)
            out=dict(feasible=True,barrier=-float(xp.log(slack).sum()),minimum=float(slack.min()))
            if derivatives:
                scaled=C/slack[:,None]
                out.update(g=-scaled.sum(axis=0),H=scaled.T@scaled)
            return out

        def evaluate(self,x,ops,derivatives=False):
            cut=self.cut_terms(x,ops,derivatives)
            if not cut["feasible"]:
                return cut
            out=super().evaluate(x,ops,derivatives)
            if out["feasible"]:
                out["barrier"]+=cut["barrier"]
                if derivatives:
                    out["g"]+=cut["g"]
                    out["H"]+=cut["H"]
            return out

        def report(self,lam):
            out=super().report(lam)
            values=self.c+self.C[:,:self.lam_size]@lam
            lo=float(values.min())
            exact=ic.validate_bundle(bundle,lam)
            out.update(interface_cut_count=len(values),interface_rayleigh_min_float=lo,
                       interface_margin=float(exact_margin),interface_exact_cuts_verified=all(v>exact_margin for v in exact),
                       principal_only_min_lower=out["symbol_min_lower"],
                       principal_only_feasible=out["symbol_feasible"])
            # Existing restoration adds t I. Translate the interface deficit
            # to the common report convention used by optimize().
            out["symbol_min_lower"]=min(out["symbol_min_lower"],lo-self.cut_margin+self.margin)
            out["symbol_feasible"] &= lo>self.cut_margin
            out["symbol_scope"]="all-direction E34 plus finite interface cuts; float search, separate exact checks"
            return out

        def verify_lift(self,lam,aux):
            return super().verify_lift(lam,aux) and all(v>exact_margin for v in ic.validate_bundle(bundle,lam))
    return InterfaceConstraint


def selftest(bundle,margin):
    """Verify derivative hooks, exact rejection, restoration and normalization."""
    Class=augmented_class(bundle,margin)
    geom=bundle["geometry"]
    obj=Class(geom["bands"],geom["rzones"],"diag",complex(*map(float,geom["chi_decimals"])))
    nz=obj.lam_size//2
    lam=np.r_[np.full(nz,-.1),np.full(nz,2.5)]
    x=obj.initialize(lam)
    ops=zo.Backend("cpu")
    terms=obj.cut_terms(x,ops,True)
    assert terms["feasible"] and obj.verify_lift(lam,x[obj.lam_size:])
    rng=np.random.default_rng(20261109)
    d=rng.normal(size=obj.size);d/=np.linalg.norm(d)
    step=1e-5
    left,right=obj.cut_terms(x-step*d,ops,True),obj.cut_terms(x+step*d,ops,True)
    gradient_error=abs((right["barrier"]-left["barrier"])/(2*step)-terms["g"]@d)
    hessian_error=np.max(abs((right["g"]-left["g"])/(2*step)-terms["H"]@d))
    assert gradient_error<1e-6 and hessian_error<1e-5
    base=zo.SymbolConstraint(geom["bands"],geom["rzones"],"diag",complex(*map(float,geom["chi_decimals"])))
    full=obj.evaluate(x,ops,True); plain=base.evaluate(x,ops,True)
    assert abs(full["barrier"]-plain["barrier"]-terms["barrier"])<1e-9
    assert np.max(abs(full["g"]-plain["g"]-terms["g"]))<1e-9
    assert np.max(abs(full["H"]-plain["H"]-terms["H"]))<1e-8
    shift=np.r_[np.zeros(nz),np.full(nz,.001/obj.gamma)]
    before=ic.validate_bundle(bundle,lam); after=ic.validate_bundle(bundle,lam+shift)
    assert max(abs(float(b-a)-.001) for a,b in zip(before,after))<1e-15
    print(json.dumps(dict(case="interface_adapter_selftest",passed=True,gradient_error=gradient_error,
                         hessian_error=hessian_error,cut_count=len(bundle["cuts"]))))


def main():
    parser=argparse.ArgumentParser(add_help=False)
    parser.add_argument("--interface-cuts",type=Path,nargs="+",required=True)
    parser.add_argument("--interface-margin",default="0.000001")
    parser.add_argument("--interface-selftest",action="store_true")
    own,rest=parser.parse_known_args()
    bundles=[ic.load_bundle(path) for path in own.interface_cuts]
    bundle=dict(bundles[0]);bundle["cuts"]=[]
    seen=set()
    for item in bundles:
        if item["geometry"]!=bundle["geometry"]:
            raise SystemExit("all cut files must have identical geometry and susceptibility")
        for cut in item["cuts"]:
            key=json.dumps([cut["constant_exact"],cut["entries"]],sort_keys=True)
            if key not in seen:
                bundle["cuts"].append(cut);seen.add(key)
    if not bundle["cuts"]:
        raise SystemExit("no interface cuts supplied")
    if own.interface_selftest:
        selftest(bundle,own.interface_margin)
        return
    a=zo.parser().parse_args(rest)
    if a.check or a.sqp_reference:
        raise SystemExit("use --interface-selftest; zone_opt --check replaces the requested geometry")
    geom=bundle["geometry"]
    edges=([F(str(x))/180 for x in a.band_edges_deg] if a.band_edges_deg else
           [F(j,a.bands) for j in range(a.bands+1)])
    if edges!=list(map(F,geom["band_edges_over_pi"])) or F(a.band_smooth)!=F(geom["band_smooth_exact"]):
        raise SystemExit("band edges/smoothing must match the exact cut file")
    if F(own.interface_margin)<0 or not math.isfinite(float(F(own.interface_margin))):
        raise SystemExit("invalid interface margin")
    provenance=dict(schema=ic.SCHEMA,cut_count=len(bundle["cuts"]),interface_margin=own.interface_margin,
                    files=[dict(path=str(p),sha256=hashlib.sha256(p.read_bytes()).hexdigest()) for p in own.interface_cuts],
                    optimizer_sha256=hashlib.sha256(Path(zo.__file__).read_bytes()).hexdigest(),
                    adapter_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                    helper_sha256=hashlib.sha256(Path(ic.__file__).read_bytes()).hexdigest(),
                    scope="finite necessary cuts; not a full interface or continuum certificate")
    print(json.dumps(dict(case="interface_cut_adapter",**provenance)),flush=True)
    zo.SymbolConstraint=augmented_class(bundle,own.interface_margin)
    run_dir=None
    if not (a.dry_plan or a.symbol_check):
        run_dir=Path(a.run_dir or f"runs/{datetime.now(timezone.utc):%Y%m%dT%H%M%S.%fZ}-interface-opt")
        if run_dir.exists():
            raise SystemExit("adapter requires a new output directory")
        if a.run_dir is None:
            rest.extend(["--run-dir",str(run_dir)])
    sys.argv=[sys.argv[0],*rest]
    try:
        zo.main()
    finally:
        if run_dir is not None and run_dir.exists():
            point=run_dir/"lam.npy"
            if point.exists():
                values=ic.validate_bundle(bundle,np.load(point,allow_pickle=False))
                provenance["final_minimum_exact"]=str(min(values))
                provenance["final_cuts_exactly_above_margin"]=all(x>F(own.interface_margin) for x in values)
            with (run_dir/"interface-cuts-provenance.json").open("x") as handle:
                json.dump(provenance,handle,indent=2);handle.write("\n")


if __name__=="__main__":
    main()
