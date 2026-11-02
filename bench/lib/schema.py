"""Checks records against the required keys of schema/metrics-v1.schema.json."""

from __future__ import annotations

import json

from common import BENCH

_SCHEMA = json.loads((BENCH / "schema" / "metrics-v1.schema.json").read_text())


def problems(rec: dict) -> list[str]:
    out = []
    if rec.get("schema") != _SCHEMA["properties"]["schema"]["const"]:
        out.append(f"schema is {rec.get('schema')!r}")
    for k in _SCHEMA["required"]:
        if k not in rec:
            out.append(f"missing {k}")
    for k in ("source", "host", "instance", "work"):
        req = _SCHEMA["properties"][k].get("required", [])
        for kk in req:
            if kk not in (rec.get(k) or {}):
                out.append(f"missing {k}.{kk}")
    for i, p in enumerate(rec.get("phases") or []):
        for kk in _SCHEMA["properties"]["phases"]["items"]["required"]:
            if kk not in p:
                out.append(f"missing phases[{i}].{kk}")
    return out
