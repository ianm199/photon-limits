"""bench/report: fits, extrapolations, regression flags, markdown and SVG."""

from __future__ import annotations

import json
import math
from collections import defaultdict
from pathlib import Path

import sys

import fit
import schema
from common import BASELINES, BENCH, read_jsonl

TIME_FLOOR_S = 0.02     # a phase point below this is timer noise, not growth
MIN_SAMPLES = 20        # perf phases need this many samples to be a point
REGRESSION = 0.15       # flag a slowdown above 15% at the same rung

# Phase colors follow the phase, never its rank (validated categorical slots).
SLOTS = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6", "#e34948"]
SLOTS_DARK = ["#3987e5", "#d95926", "#199e70", "#c98500", "#d55181", "#008300", "#9085e9", "#e66767"]
PHASE_SLOT = {
    "residual": 0, "factor": 1, "parse": 2, "assemble": 3, "estimate": 4, "symbolic": 5, "fill": 6, "other": 7,
    "outer_product": 0, "spmv_a": 1, "spmm_s": 2, "spmv_at": 3, "eig": 4, "lbfgs": 5, "setup_and_certify": 6, "vector": 7,
}


def human_s(t: float | None) -> str:
    if t is None or not math.isfinite(t):
        return "–"
    for unit, s in (("wk", 604800), ("d", 86400), ("h", 3600), ("min", 60), ("s", 1)):
        if t >= s:
            return f"{t / s:.3g} {unit}"
    if t >= 1e-3:
        return f"{t * 1e3:.3g} ms"
    return f"{t * 1e6:.3g} µs"


def human_b(b: float | None) -> str:
    if b is None:
        return "–"
    for unit, s in (("TB", 1e12), ("GB", 1e9), ("MB", 1e6), ("kB", 1e3)):
        if b >= s:
            return f"{b / s:.3g} {unit}"
    return f"{b:.0f} B"


def load(paths: list[str]) -> list[dict]:
    recs = []
    for p in paths:
        pp = Path(p)
        if pp.is_dir():
            pp = pp / "metrics.jsonl"
        for i, r in enumerate(read_jsonl(pp)):
            bad = schema.problems(r)
            if bad:
                print(f"{pp}:{i + 1}: skipped, not metrics v1: {'; '.join(bad[:3])}", file=sys.stderr)
                continue
            recs.append(r)
    return recs


def _n(r: dict) -> float | None:
    s = r["instance"].get("size") or {}
    return s.get("n")


def best_per_rung(recs: list[dict]) -> list[dict]:
    """The fastest repeat per (suite, instance), the usual estimate on a shared host."""
    best = {}
    for r in recs:
        if not r.get("phase_total_s"):
            continue
        key = (r["suite"], r["instance"]["id"], r["tier"], r["host"]["hostname"], r["source"]["tree_sha256"])
        if key not in best or r["phase_total_s"] < best[key]["phase_total_s"]:
            best[key] = r
    return list(best.values())


def series_key(r: dict) -> str:
    method = (r.get("result") or {}).get("method") or ""
    fam = r["instance"].get("family") or ""
    bk = (r.get("result") or {}).get("block_kind") or ""
    host = r["host"].get("pod", {}) or {}
    where = host.get("instance_type") or r["host"]["hostname"]
    parts = [r["mode"], fam, f"on {where}", f"{r['threads']['used']} thr", f"src {r['source']['tree_sha256'][:8]}"]
    if method:
        parts.append(f"path={method}")
    if bk:
        parts.append(f"block={bk}")
    return " ".join(p for p in parts if p)


def phase_points(rows: list[dict]) -> dict[str, list[tuple[float, float]]]:
    pts = defaultdict(list)
    for r in rows:
        n = _n(r)
        if not n:
            continue
        cnt = r["work"].get("count") or 1
        if r["phase_total_s"] >= TIME_FLOOR_S:
            pts["total"].append((n, r["phase_total_s"] / cnt))
        for p in r["phases"]:
            if p["seconds"] < TIME_FLOOR_S or (p.get("samples") is not None and p["samples"] < MIN_SAMPLES):
                continue
            pts[p["name"]].append((n, p["seconds"] / cnt))
    return pts


def fits_for(rows: list[dict]) -> dict:
    out = {}
    for name, pts in phase_points(rows).items():
        pts.sort()
        f = fit.powerlaw([p[0] for p in pts], [p[1] for p in pts])
        if f:
            out[name] = f
    rss = sorted((_n(r), r["mem"]["peak_rss_bytes"]) for r in rows if _n(r) and r["mem"].get("peak_rss_bytes"))
    if len(rss) >= 2:
        f = fit.powerlaw([p[0] for p in rss], [p[1] for p in rss])
        if f:
            out["peak_rss_bytes"] = f
    return out


def svg_chart(title: str, rows: list[dict], fits: dict, targets: list[dict], unit: str) -> str:
    W, H, L, R, T, B = 820, 430, 70, 180, 56, 46
    pts = phase_points(rows)
    names = ["total"] + sorted([k for k in fits if k not in ("total", "peak_rss_bytes") and k in pts],
                               key=lambda k: -max(t for _, t in pts[k]))[:5]
    xs = [n for k in names for n, _ in pts.get(k, [])]
    if not xs:
        return ""
    xmin, xmax = min(xs) / 1.3, max(t["n"] for t in targets) * 1.3
    ys = [t for k in names for _, t in pts.get(k, [])]
    for k in names:
        f = fits.get(k)
        if f:
            for tg in targets:
                c, lo, hi = fit.predict(f, tg["n"])
                ys += [c] + ([hi] if hi else [])
    ymin, ymax = min(ys) / 2, max(ys) * 2
    lx = lambda n: L + (math.log10(n) - math.log10(xmin)) / (math.log10(xmax) - math.log10(xmin)) * (W - L - R)
    ly = lambda t: H - B - (math.log10(t) - math.log10(ymin)) / (math.log10(ymax) - math.log10(ymin)) * (H - T - B)
    o = [f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}" font-family="system-ui, sans-serif" font-size="12">',
         "<style>",
         ".bg{fill:#fcfcfb} text{fill:#52514e} .t{fill:#0b0b0b;font-weight:600;font-size:14px} .grid{stroke:#e4e3df} .ref{stroke:#52514e}"
         " .lT{stroke:#0b0b0b} .pT{fill:#0b0b0b} .ring{stroke:#fcfcfb}"
         + "".join(f" .l{i}{{stroke:{c}}} .p{i}{{fill:{c}}}" for i, c in enumerate(SLOTS)),
         "@media (prefers-color-scheme: dark){.bg{fill:#1a1a19} text{fill:#c3c2b7} .t{fill:#f0efec} .grid{stroke:#383835} .ref{stroke:#c3c2b7}"
         " .lT{stroke:#f0efec} .pT{fill:#f0efec} .ring{stroke:#1a1a19}"
         + "".join(f" .l{i}{{stroke:{c}}} .p{i}{{fill:{c}}}" for i, c in enumerate(SLOTS_DARK)) + "}",
         "</style>",
         f'<rect class="bg" width="{W}" height="{H}"/>',
         f'<text class="t" x="{L}" y="22">{title}</text>',
         f'<text x="{L}" y="40">seconds per {unit}, log-log; points measured, solid = fit range, dashed = extrapolation</text>']
    for label, s in (("1 ms", 1e-3), ("1 s", 1), ("1 min", 60), ("1 h", 3600), ("1 d", 86400), ("1 wk", 604800), ("1 yr", 31557600)):
        if ymin < s < ymax:
            y = ly(s)
            o.append(f'<line x1="{L}" x2="{W - R}" y1="{y:.1f}" y2="{y:.1f}" class="grid"/>')
            o.append(f'<text x="{L - 6}" y="{y + 4:.1f}" text-anchor="end">{label}</text>')
    for e in range(math.ceil(math.log10(xmin)), math.floor(math.log10(xmax)) + 1):
        x = lx(10 ** e)
        o.append(f'<line x1="{x:.1f}" x2="{x:.1f}" y1="{T}" y2="{H - B}" class="grid"/>')
        o.append(f'<text x="{x:.1f}" y="{H - B + 16}" text-anchor="middle">{10 ** e:,}</text>')
    o.append(f'<text x="{(L + W - R) / 2:.0f}" y="{H - 8}" text-anchor="middle">n (Hermitian dimension)</text>')
    for tg in targets:
        x = lx(tg["n"])
        o.append(f'<line x1="{x:.1f}" x2="{x:.1f}" y1="{T}" y2="{H - B}" class="ref" stroke-dasharray="2 3"/>')
        o.append(f'<text x="{x - 3:.1f}" y="{T + 10}" text-anchor="end">{tg["name"]}</text>')
    legend_y = T + 4
    for k in names:
        cid = "T" if k == "total" else str(PHASE_SLOT.get(k, 7))
        f = fits.get(k)
        if f:
            a, b = f["n_min"], f["n_max"]
            seg = lambda n0, n1: f'M{lx(n0):.1f},{ly(fit.predict(f, n0)[0]):.1f} L{lx(n1):.1f},{ly(fit.predict(f, n1)[0]):.1f}'
            o.append(f'<path d="{seg(a, b)}" class="l{cid}" stroke-width="2" fill="none"/>')
            o.append(f'<path d="{seg(b, xmax / 1.3)}" class="l{cid}" stroke-width="2" fill="none" stroke-dasharray="6 4"/>')
        for n, t in pts.get(k, []):
            o.append(f'<circle cx="{lx(n):.1f}" cy="{ly(t):.1f}" r="4" class="p{cid} ring" stroke-width="2">'
                     f'<title>{k} n={n:g}: {human_s(t)}</title></circle>')
        kk = f" k={f['k']:.2f}" if f else ""
        o.append(f'<line x1="{W - R + 10}" x2="{W - R + 26}" y1="{legend_y:.0f}" y2="{legend_y:.0f}" class="l{cid}" stroke-width="2"/>')
        o.append(f'<text x="{W - R + 30}" y="{legend_y + 4:.0f}">{k}{kk}</text>')
        legend_y += 18
    o.append("</svg>")
    return "\n".join(o)


def regression_flags(rows: list[dict], base_rows: list[dict], fits_new: dict, fits_base: dict) -> list[str]:
    flags = []
    idx = {(b["suite"], b["instance"]["id"], b["host"]["cpu_model"]): b for b in best_per_rung(base_rows)}
    for r in rows:
        b = idx.get((r["suite"], r["instance"]["id"], r["host"]["cpu_model"]))
        if not b:
            continue
        cn, cb = (r["work"].get("count") or 1), (b["work"].get("count") or 1)
        tn, tb = r["phase_total_s"] / cn, b["phase_total_s"] / cb
        if tb >= TIME_FLOOR_S and tn > tb * (1 + REGRESSION):
            flags.append(f"SLOWER {r['instance']['id']}: {human_s(tn)} vs baseline {human_s(tb)} (x{tn / tb:.2f}; load1 {r['load1']['before']:.0f} vs {b['load1']['before']:.0f})")
        bp = {p["name"]: p["seconds"] / cb for p in b["phases"]}
        for p in r["phases"]:
            pb = bp.get(p["name"])
            if pb and pb >= TIME_FLOOR_S and p.get("share", 0) >= 0.1 and p["seconds"] / cn > pb * (1 + REGRESSION):
                flags.append(f"SLOWER phase {p['name']} at {r['instance']['id']}: {human_s(p['seconds'] / cn)} vs {human_s(pb)}")
        rn, rb = r.get("result") or {}, b.get("result") or {}
        if rn.get("status") != rb.get("status"):
            flags.append(f"STATUS {r['instance']['id']}: {rn.get('status')} vs baseline {rb.get('status')}")
        cbn, cbb = rn.get("certified_bound"), rb.get("certified_bound")
        if cbn is not None and cbb is not None and cbn != cbb:
            rel = (cbn - cbb) / abs(cbb) if cbb else float("inf")
            flags.append(f"BOUND {r['instance']['id']}: certified {cbn!r} vs baseline {cbb!r} (rel {rel:+.2e}; positive = looser upper bound)")
    for name, f in fits_new.items():
        fb = fits_base.get(name)
        if fb and f.get("k_lo") is not None and fb.get("k_hi") is not None and f["k_lo"] > fb["k_hi"]:
            flags.append(f"GROWTH {name}: k {f['k']:.2f} [{f['k_lo']:.2f}, {f['k_hi']:.2f}] vs baseline {fb['k']:.2f} [{fb['k_lo']:.2f}, {fb['k_hi']:.2f}]")
    return flags


def report(paths: list[str], out_dir: Path, baseline_paths: list[str] | None) -> Path:
    ladder = json.loads((BENCH / "ladder.json").read_text())
    targets = ladder["targets"]
    recs = load(paths) if paths else load([str(p) for p in sorted(BASELINES.glob("*.jsonl"))])
    out_dir.mkdir(parents=True, exist_ok=True)
    md = ["# Bench report", ""]
    by_suite = defaultdict(list)
    for r in best_per_rung(recs):
        by_suite[r["suite"]].append(r)
    summary = {}
    for suite in sorted(by_suite):
        rows = sorted(by_suite[suite], key=lambda r: (r["host"]["hostname"], _n(r) or 0, r["instance"]["id"]))
        r0 = rows[0]
        src = r0["source"]
        srcs = sorted({f"{x['source']['git_sha'][:12]} ({x['source']['ref']}{', dirty' if x['source'].get('dirty') else ''}, tree {x['source']['tree_sha256'][:8]})" for x in rows})
        hosts = sorted({f"{(x['host'].get('pod') or {}).get('instance_type') or x['host']['hostname']}: {x['host']['cpu_model']}, {x['threads']['used']} thread(s)" for x in rows})
        md += [f"## {suite}", "",
               f"component {r0['component']} ({r0['mode']}); unit: {r0['work']['unit']}; tiers {', '.join(sorted({x['tier'] for x in rows}))}", "",
               "sources: " + "; ".join(srcs), "", "hosts: " + "; ".join(hosts), ""]
        phase_names = []
        for r in rows:
            for p in sorted(r["phases"], key=lambda p: -p["seconds"]):
                if p["name"] not in phase_names:
                    phase_names.append(p["name"])
        phase_names = phase_names[:6]
        md.append("| instance | host | n | n_real | total | " + " | ".join(phase_names) + " | GFLOP/s (top phase) | peak RSS | load1 | status | certified | gap to ref |")
        md.append("|---|---|---:|---:|---:|" + "---:|" * len(phase_names) + "---:|---:|---:|---|---:|---:|")
        for r in rows:
            cnt = r["work"].get("count") or 1
            ph = {p["name"]: p for p in r["phases"]}
            cells = []
            for k in phase_names:
                p = ph.get(k)
                cells.append(f"{human_s(p['seconds'] / cnt)} ({p['share'] * 100:.0f}%)" if p and p.get("share") is not None else "–")
            rates = [p for p in r["phases"] if p.get("flop_rate")]
            top = max(rates, key=lambda p: p["seconds"]) if rates else None
            rate = f"{top['flop_rate'] / 1e9:.2f} ({top['name']})" if top else "–"
            res = r.get("result") or {}
            s = r["instance"].get("size") or {}
            cb = res.get("certified_bound")
            gap = res.get("gap_to_reference")
            where = (r["host"].get("pod") or {}).get("instance_type") or r["host"]["hostname"]
            md.append(f"| {r['instance']['id']} | {where} | {s.get('n', '–')} | {s.get('n_real', '–')} | {human_s(r['phase_total_s'] / cnt)} | "
                      + " | ".join(cells)
                      + f" | {rate} | {human_b(r['mem'].get('peak_rss_bytes'))} | {r['load1']['before']:.0f} | {res.get('status', '–')} | "
                      f"{'–' if cb is None else f'{cb:.10g}'} | {'–' if gap is None else f'{gap:+.2e}'} |")
        md.append("")
        groups = defaultdict(list)
        for r in rows:
            if _n(r):
                groups[series_key(r)].append(r)
        suite_fits = {}
        for key, grows in groups.items():
            ns = [_n(r) for r in grows]
            if len(set(ns)) < 2 or max(ns) < 1.5 * min(ns) or max(ns) < 100:  # a slope needs a 1.5x span at real sizes
                continue
            fits = fits_for(grows)
            suite_fits[key] = fits
            md += [f"**Fit: {key}** ({len(grows)} rungs, n {min(_n(r) for r in grows):g}–{max(_n(r) for r in grows):g})", "",
                   "| phase | points | k [95% CI] | " + " | ".join(f"at {t['name']} (n={t['n']:,}) [95% CI]" for t in targets) + " |",
                   "|---|---:|---|" + "---|" * len(targets)]
            order = (["total"] if "total" in fits else []) + sorted([k for k in fits if k not in ("total", "peak_rss_bytes")],
                                       key=lambda k: -fit.predict(fits[k], targets[0]["n"])[0]) + (["peak_rss_bytes"] if "peak_rss_bytes" in fits else [])
            for k in order:
                f = fits[k]
                ci = f" [{f['k_lo']:.2f}, {f['k_hi']:.2f}]" if f.get("k_lo") is not None else " (2 points, no CI)"
                cells = []
                for t in targets:
                    c, lo, hi = fit.predict(f, t["n"])
                    hb = human_b if k == "peak_rss_bytes" else human_s
                    cells.append(f"{hb(c)}" + (f" [{hb(lo)}, {hb(hi)}]" if lo else ""))
                md.append(f"| {k} | {f['points']} | {f['k']:.2f}{ci} | " + " | ".join(cells) + " |")
            md.append("")
            svg = svg_chart(f"{suite}: {key}", grows, fits, targets, r0["work"]["unit"])
            if svg:
                fname = f"{suite}--{key.replace(' ', '_').replace('=', '-').replace('+', '-')}.svg"
                (out_dir / fname).write_text(svg)
                md += [f"![{suite} {key}]({fname})", ""]
        summary[suite] = {k: {p: fit.public(f) for p, f in v.items()} for k, v in suite_fits.items()}
        base = load(baseline_paths) if baseline_paths else read_jsonl(BASELINES / f"{suite}.jsonl")
        base = [b for b in base if b["suite"] == suite]
        if base and paths:
            bfits = {}
            bgroups = defaultdict(list)
            for b in best_per_rung(base):
                if _n(b):
                    bgroups[series_key(b)].append(b)
            flags = []
            for key, grows in groups.items():
                bf = fits_for(bgroups[key]) if len({_n(b) for b in bgroups.get(key, [])}) >= 3 else {}
                flags += regression_flags(grows, bgroups.get(key, []), suite_fits.get(key, {}), bf)
            nogroup = [r for r in rows if not _n(r)]
            flags += regression_flags(nogroup, base, {}, {})
            md += ["**Against baseline** " + (f"({base[0]['source']['git_sha'][:12]}, {base[0]['time']})" if base else ""), ""]
            md += [f"- {f}" for f in flags] if flags else ["- no regressions flagged (thresholds: +15% wall at a rung, disjoint exponent CIs, any status or bound change)"]
            md.append("")
    (out_dir / "report.md").write_text("\n".join(md) + "\n")
    (out_dir / "fits.json").write_text(json.dumps(summary, indent=1, sort_keys=True) + "\n")
    return out_dir / "report.md"
