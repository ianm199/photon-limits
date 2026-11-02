#!/usr/bin/env python3
"""Re-verify certifier/ results with verify2.

Usage: verify2/env.sh python3 verify2/recheck.py CERT.json [CERT.json ...] > out.jsonl

For each certifier/ certificate, finds the SDPA file, metadata and y by the
sha256 values the certificate records (instances/*.json, rmath/results/**,
and files next to the certificate), runs verify2.certify, and prints one JSON
line comparing the two certified bounds.
"""

import glob
import hashlib
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import verify2  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
_hash_cache = {}


def sha(path):
    if path not in _hash_cache:
        h = hashlib.sha256()
        with open(path, "rb") as f:
            for ch in iter(lambda: f.read(1 << 24), b""):
                h.update(ch)
        _hash_cache[path] = h.hexdigest()
    return _hash_cache[path]


def find_instance(sdpa_sha):
    for meta in glob.glob(os.path.join(ROOT, "instances", "*.json")) + glob.glob(os.path.join(ROOT, "rmath", "results", "**", "*.json"), recursive=True):
        try:
            d = json.load(open(meta))
        except Exception:
            continue
        if not isinstance(d, dict):
            continue
        if d.get("sdpa_sha256") == sdpa_sha:
            base = meta[:-5]
            cand = [base + ".dat-s"] + glob.glob(os.path.join(os.path.dirname(meta), "*.dat-s"))
            for c in cand:
                if os.path.exists(c) and sha(c) == sdpa_sha:
                    return c, meta
    return None, None


def find_y(cert_path, y_sha):
    d = os.path.dirname(cert_path)
    pats = []
    for up in (d, os.path.dirname(d), os.path.dirname(os.path.dirname(d))):
        pats += glob.glob(os.path.join(up, "*.npy")) + glob.glob(os.path.join(up, "*.txt"))
        pats += glob.glob(os.path.join(up, "*", "*.npy")) + glob.glob(os.path.join(up, "*", "*.txt"))
    for p in pats:
        if os.path.getsize(p) > 200_000_000:
            continue
        if sha(p) == y_sha:
            return p
    return None


def main():
    for cert in sys.argv[1:]:
        c = json.load(open(cert))
        inp = c.get("inputs", {})
        if "sdpa_sha256" not in inp or "y_sha256" not in inp:
            print(json.dumps(dict(cert=os.path.relpath(cert, ROOT), status="skipped: not a file-mode certificate")), flush=True)
            continue
        sdpa, meta = find_instance(inp["sdpa_sha256"])
        y = find_y(cert, inp["y_sha256"])
        row = dict(cert=os.path.relpath(cert, ROOT), certifier_bound=c.get("certified_physical_bound"),
                   certifier_correction=c.get("correction", {}).get("applied"))
        if not (sdpa and meta and y):
            row.update(status="inputs not found", sdpa=sdpa, meta=meta, y=y)
            print(json.dumps(row), flush=True)
            continue
        # use the metadata the certificate was made with when it is still on disk
        if sha(meta) != inp.get("meta_sha256"):
            d = os.path.dirname(cert)
            near = [p for up in (d, os.path.dirname(d), os.path.dirname(os.path.dirname(d)))
                    for p in glob.glob(os.path.join(up, "*.json")) + glob.glob(os.path.join(up, "*", "*.json"))
                    if os.path.getsize(p) < 100_000]
            same = [p for p in near if sha(p) == inp.get("meta_sha256")]
            if same:
                meta = same[0]
                row["meta"] = os.path.relpath(meta, ROOT)
            else:
                row["meta_note"] = "certificate's meta not found; used the instance meta"
        try:
            r = verify2.certify(sdpa, meta, y)
        except Exception as e:  # noqa: BLE001
            r = dict(status=f"error: {type(e).__name__}: {e}")
        row.update(status=r.get("status"), verify2_bound=r.get("certified_physical_bound"),
                   verify2_correction=(r.get("correction") or {}).get("applied"),
                   raw=r.get("raw_objective"), y_nu=r.get("y_nu"), c_nu=r.get("c_nu"),
                   lmin_lower=r.get("lambda_min_lower"),
                   slack=[(b.get("assembly_err"), b.get("residual_F")) for b in r.get("blocks", []) if b.get("kind") == "sdp"],
                   sdpa=os.path.relpath(sdpa, ROOT), y=os.path.relpath(y, ROOT), wall_s=r.get("wall_s"))
        if row["verify2_bound"] is not None and row["certifier_bound"] is not None:
            row["diff_v2_minus_cert"] = float(row["verify2_bound"]) - float(row["certifier_bound"])
        print(json.dumps(row), flush=True)


if __name__ == "__main__":
    main()
