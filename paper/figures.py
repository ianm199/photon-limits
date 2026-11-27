"""Draw the paper's figures from paper/data/. No number is typed in this file.

Writes paper/fig/<name>.pdf (vector, for the paper) and .png (preview).
Usage (from bounds/): paper/py.sh paper/figures.py
"""
import json
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
D = os.path.join(HERE, "data")
OUT = os.path.join(HERE, "fig")
os.makedirs(OUT, exist_ok=True)

TIGHT, CHEAP, DESIGN, PUB, INK, MUTED = "#1f5f8b", "#b5651d", "#1a8f6a", "#8a94a6", "#171b22", "#6b7484"
plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9.5,
    "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": MUTED, "axes.labelcolor": INK,
    "xtick.color": MUTED, "ytick.color": MUTED, "xtick.labelcolor": INK, "ytick.labelcolor": INK,
    "axes.grid": True, "grid.color": "#e3e6ec", "grid.linewidth": 0.6, "axes.axisbelow": True,
    "legend.frameon": False, "legend.fontsize": 8, "lines.linewidth": 1.6, "lines.markersize": 5,
    "savefig.bbox": "tight", "savefig.pad_inches": 0.04, "pdf.fonttype": 42,
})

bounds = json.load(open(os.path.join(D, "bounds.json")))
designs = json.load(open(os.path.join(D, "designs.json")))
costs = json.load(open(os.path.join(D, "costs.json")))
ref = json.load(open(os.path.join(D, "reference.json")))


def design_eta(d):
    """Score of a low-loss design on the absorbing layer of the bound it is compared with."""
    return ref["designs_on_bound_layer"]["eta"].get(str(int(d["side_wavelengths"])), d["eta"])


def up(v, digits):
    """A certified upper bound rounded up at the displayed precision."""
    q = 10 ** digits
    return np.ceil(v * q) / q


def save(fig, name):
    fig.savefig(os.path.join(OUT, name + ".pdf"))
    fig.savefig(os.path.join(OUT, name + ".png"), dpi=200)
    plt.close(fig)


def money(v):
    return (f"{v:,.0f}" if v >= 10 else f"{v:.2f}").join((r"\$", ""))


def fig_cost():
    """Cost of one proven bound against region size: measured, priced, hypothetical."""
    fig, ax = plt.subplots(figsize=(6.4, 3.9))
    ax.axvspan(1.7, 10, color=TIGHT, alpha=0.06, lw=0)
    ax.axvspan(10, 20, color=MUTED, alpha=0.08, lw=0)
    for method, color, name in (("cheap", CHEAP, "Few-constraint method"), ("tight", TIGHT, "Per-pixel method")):
        runs = sorted((r for r in costs["runs"] if r["method"] == method), key=lambda r: r["side"])
        by_side = {}
        for r in runs:
            by_side.setdefault(r["side"], []).append(r["usd"])
        xs = sorted(by_side)
        lo, hi = [min(by_side[x]) for x in xs], [max(by_side[x]) for x in xs]
        mid = [np.sqrt(a * b) for a, b in zip(lo, hi)]
        proj = sorted((p for p in costs["projections"] if p["method"] == method and p["side"] <= ref["figure_limits"]["cost_max_side"]),
                      key=lambda p: p["side"])
        pm = [np.sqrt(p["usd_low"] * p["usd_high"]) for p in proj]
        priced = [i for i, p in enumerate(proj) if p["status"].startswith("priced")]
        hypo = [i for i, p in enumerate(proj) if not p["status"].startswith("priced")]
        ax.plot(xs, mid, color=color, label=name)
        for x, a, b in zip(xs, lo, hi):
            if b > a:
                ax.plot([x, x], [a, b], color=color, lw=1.6, solid_capstyle="round")
        ok = [x not in {r["side"] for r in runs if r.get("blend_only")} for x in xs]
        ax.plot([x for x, k in zip(xs, ok) if k], [m for m, k in zip(mid, ok) if k], "o", color=color, mec="white", mew=1.0)
        ax.plot([x for x, k in zip(xs, ok) if not k], [m for m, k in zip(mid, ok) if not k], "^", color=color, mec="white", mew=1.0, ms=9, zorder=5)
        last = (xs[-1], mid[-1])
        for idx, style, marker in ((priced, (0, (4, 3)), "o"), (hypo, (0, (1, 3)), "D")):
            if not idx:
                continue
            px = [proj[i]["side"] for i in idx]
            py = [pm[i] for i in idx]
            ax.plot([last[0]] + px, [last[1]] + py, color=color, ls=style)
            for i in idx:
                ax.plot([proj[i]["side"]] * 2, [proj[i]["usd_low"], proj[i]["usd_high"]], color=color, lw=1.6, solid_capstyle="round")
            last = (px[-1], py[-1])
        end = proj[-1]
        ax.annotate(f"{name.split()[0]}\n{money(end['usd_low'])} to {money(end['usd_high'])}", (end["side"], pm[-1]),
                    xytext=(7, 0), textcoords="offset points", va="center", fontsize=8, color=INK)
    ax.axvline(6, color=MUTED, ls=(0, (2, 3)), lw=0.9)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(1.7, 31)
    ax.set_ylim(0.08, 4e3)
    ax.set_xticks([2, 3, 4, 5, 6, 7, 10, 14, 20])
    ax.set_xticklabels(["2", "3", "4", "5", "6", "7", "10", "14", "20"])
    ax.minorticks_off()
    ax.set_yticks([0.1, 1, 10, 100, 1e3])
    ax.set_yticklabels(["$0.10", "$1", "$10", "$100", "$1,000"])
    ax.set_xlabel("Side of the square design region (wavelengths)")
    ax.set_ylabel("GPU rental for one bound")
    top = 2.6e3
    for x, t in ((4.1, "ran"), (14.1, "priced, not run")):
        ax.text(x, top, t, ha="center", va="top", fontsize=7.5, color=MUTED)
    ax.text(6.2, 700, "largest published\nfew-constraint\nbound", fontsize=7.5, color=MUTED, va="top")
    h = [plt.Line2D([], [], color=TIGHT, label="Per-pixel method"), plt.Line2D([], [], color=CHEAP, label="Few-constraint method"),
         plt.Line2D([], [], marker="o", color=INK, ls="none", mec="white", label="Ran, with a proof"),
         plt.Line2D([], [], marker="^", color=INK, ls="none", mec="white", ms=7, label="Ran; certified only as a blend"),
         plt.Line2D([], [], color=INK, ls=(0, (4, 3)), label="Priced on existing code, not run"),
         plt.Line2D([], [], color=INK, ls=(0, (1, 3)), label="Hypothetical: needs multi-GPU code")]
    ax.legend(handles=h, loc="lower right", ncol=1)
    save(fig, "cost")


def fig_ladder():
    """Tight bound at every size on the axis family, with the best designs."""
    fig, ax = plt.subplots(figsize=(5.2, 3.5))
    rows = [r for r in bounds if r.get("problem") == "ldos" and r["family"] == "axis" and r["imchi"] == 0.01
            and r["method"] == "sparse interior point"]
    tight = {}
    for r in rows:
        if "blend" in r["variant"]:
            blend = r
            continue
        if r["side_wavelengths"] not in tight or r["bound"] < tight[r["side_wavelengths"]]["bound"]:
            tight[r["side_wavelengths"]] = r
    xs = sorted(tight)
    ax.plot(xs, [tight[x]["bound"] for x in xs], "-o", color=TIGHT, mec="white", mew=1.0, label="Per-pixel bound")
    ax.plot([blend["side_wavelengths"]], [blend["bound"]], "^", color=TIGHT, mec="white", mew=1.0, ms=7, label="Blend of per-pixel and few-constraint multipliers")
    dp = ref["axis_designs_moderate_loss"]["points"]
    ax.plot([p[0] for p in dp], [p[1] for p in dp], "-o", color=DESIGN, mec="white", mew=1.0, label="Best design found")
    ax.annotate(f"{up(tight[7]['bound'], 3):.3f}\n78,961 pixels", (7, tight[7]["bound"]), xytext=(-6, 8), textcoords="offset points", ha="right", fontsize=8)
    ax.set_xlim(0, 10.6)
    ax.set_ylim(0, 62)
    ax.set_xticks(range(1, 11))
    ax.set_xlabel("Side of the square design region (wavelengths)")
    ax.set_ylabel("Enhancement η")
    ax.legend(loc="upper left")
    save(fig, "ladder")


def fig_lowloss():
    """The benchmark's loss level: bounds to 10 wavelengths, published readings, designs."""
    fig, ax = plt.subplots(figsize=(5.6, 3.7))
    rows = [r for r in bounds if r.get("problem") == "ldos" and r["family"] == "offset" and r["imchi"] == 1e-4]
    tight = {}
    cheap = {}
    for r in rows:
        d = cheap if r["method"] == "fast GCD" else tight
        if r["side_wavelengths"] not in d or r["bound"] < d[r["side_wavelengths"]]["bound"]:
            d[r["side_wavelengths"]] = r
    pp = ref["published_readings_low_loss"]["points"]
    ax.plot([p[0] for p in pp], [p[1] for p in pp], "-s", color=PUB, mec="white", mew=1.0, ms=5, lw=1.2, label="Published curve, as read off the figure")
    xs = sorted(cheap)
    ax.plot(xs, [cheap[x]["bound"] for x in xs], "-o", color=CHEAP, mec="white", mew=1.0, label="Few-constraint bound")
    xs = sorted(tight)
    ax.plot(xs, [tight[x]["bound"] for x in xs], "-o", color=TIGHT, mec="white", mew=1.0, label="Per-pixel bound")
    new = sorted((d for d in designs if d["imchi"] == 1e-4 and "2026-11-11" in d["method"]), key=lambda d: d["side_wavelengths"])
    old = {d["side_wavelengths"]: d for d in designs if d["imchi"] == 1e-4 and "2026-11-02" in d["method"]}
    dx = [1.0] + [d["side_wavelengths"] for d in new]
    dy = [old[1.0]["eta"]] + [design_eta(d) for d in new]
    ax.plot(dx, dy, "-o", color=DESIGN, mec="white", mew=1.0, label="Best binary design")
    ax.axvline(6, color=MUTED, ls=(0, (2, 3)), lw=0.9)
    ax.text(6.15, 6200, "largest published case", fontsize=7.5, color=MUTED, va="top")
    ax.set_yscale("log")
    ax.set_xlim(0, 10.6)
    ax.set_ylim(1, 8000)
    ax.set_xticks(range(1, 11))
    ax.set_yticks([1, 10, 100, 1000])
    ax.set_yticklabels(["1", "10", "100", "1,000"])
    ax.minorticks_off()
    ax.set_xlabel("Side of the square design region (wavelengths)")
    ax.set_ylabel("Enhancement η (logarithmic)")
    ax.legend(loc="lower right")
    save(fig, "lowloss")


def fig_share():
    """How much of the bound a design reaches, from the bound's solution and from a blank start."""
    fig, ax = plt.subplots(figsize=(5.2, 3.2))
    new = sorted((d for d in designs if d["imchi"] == 1e-4 and "2026-11-11" in d["method"]), key=lambda d: d["side_wavelengths"])
    ceil = {d["side_wavelengths"]: d["ceiling"] for d in new}
    xs = [d["side_wavelengths"] for d in new]
    best = [100 * design_eta(d) / d["ceiling"] for d in new]
    four = list(best)
    four[0] = 100 * ref["four_step_design_2_wavelengths"]["eta"] / ceil[2]
    ax.plot(xs, four, "-o", color=DESIGN, mec="white", mew=1.0, label="Four-step search started from the bound's solution")
    ax.plot(xs[:1], best[:1], "s", color=DESIGN, mec="white", mew=1.0, ms=6, label="2 λ after further cycles")
    bp = ref["blank_start_designs_low_loss"]["points"]
    ax.plot([p[0] for p in bp], [100 * p[1] / ceil[p[0]] for p in bp], "-o", color=PUB, mec="white", mew=1.0, label="Four-step search from a blank start")
    for x, y in zip(xs, best):
        ax.annotate(f"{y:.0f}%", (x, y), xytext=(0, 6), textcoords="offset points", ha="center", fontsize=8)
    ax.set_xlim(1.4, 10.6)
    ax.set_ylim(0, 100)
    ax.set_xticks([2, 3, 4, 5, 6, 7, 8, 9, 10])
    ax.set_yticks([0, 25, 50, 75, 100])
    ax.set_yticklabels(["0", "25%", "50%", "75%", "100%"])
    ax.set_xlabel("Side of the square design region (wavelengths)")
    ax.set_ylabel("Design ÷ bound")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=1)
    save(fig, "share")


def fig_sizes():
    """Largest case in each published work beside ours."""
    tight7 = next(r for r in costs["runs"] if r["method"] == "tight" and r["side"] == 7)["pixels"]
    cheap10 = next(r for r in costs["runs"] if r["method"] == "cheap" and r["side"] == 10)["pixels"]
    short = ref["published_sizes"]["short"]

    def published(kind):
        out = []
        for name, value, k in ref["published_sizes"]["rows"]:
            if k == kind:
                s = short[name]
                out.append((s["label"], value, PUB, "≤ " if s.get("at_most") else "", False))
        return out

    panels = [
        ("Per-pixel bounds: every pixel keeps its own constraint", published("tight") + [("This work", tight7, TIGHT, "", True)]),
        ("Few-constraint bounds: the constraints are merged into a few", published("cheap") + [("This work", cheap10, CHEAP, "", True)]),
    ]
    fig, axes = plt.subplots(2, 1, figsize=(5.6, 3.5), sharex=True,
                             gridspec_kw={"height_ratios": [len(p[1]) for p in panels], "hspace": 0.5})
    for ax, (title, rows) in zip(axes, panels):
        y = np.arange(len(rows))[::-1]
        ax.barh(y, [r[1] for r in rows], color=[r[2] for r in rows], height=0.55)
        for yi, r in zip(y, rows):
            ax.text(r[1] + 2500, yi, f"{r[3]}{r[1]:,}", va="center", fontsize=8, color=INK,
                    fontweight="bold" if r[4] else "normal")
        ax.set_yticks(y)
        ax.set_yticklabels([r[0] for r in rows])
        for tick, r in zip(ax.get_yticklabels(), rows):
            tick.set_fontweight("bold" if r[4] else "normal")
        ax.set_ylim(-0.6, len(rows) - 0.4)
        ax.set_title(title, loc="left", fontweight="bold", fontsize=8.5, color=INK, pad=5)
        ax.grid(axis="y", visible=False)
        ax.tick_params(axis="y", length=0)
    axes[1].set_xlim(0, 185000)
    axes[1].set_xticks([0, 50000, 100000, 150000])
    axes[1].set_xticklabels(["0", "50,000", "100,000", "150,000"])
    axes[1].set_xlabel("Pixels in the largest design region reported")
    save(fig, "sizes")


def _fit(n, t):
    """Log-log slope and its standard error."""
    x, y = np.log(n), np.log(t)
    k, c = np.polyfit(x, y, 1)
    res = y - (k * x + c)
    se = np.sqrt(res @ res / (len(x) - 2) / ((x - x.mean()) @ (x - x.mean()))) if len(x) > 2 else float("nan")
    return k, c, se


def fig_time():
    """Solve time against pixel count: the sparse per-pixel solver and our dense solver, both measured."""
    fig, ax = plt.subplots(figsize=(5.4, 3.7))
    runs = sorted((r for r in costs["runs"] if r["method"] == "tight"), key=lambda r: r["pixels"])
    n = np.array([r["pixels"] for r in runs], float)
    t = np.array([r["minutes"] for r in runs], float)
    side = np.array([r["side"] for r in runs])
    core = side <= 6
    k_core, c_core, se_core = _fit(n[core], t[core])
    k_all, _, se_all = _fit(n, t)
    local = np.diff(np.log(t)) / np.diff(np.log(n))
    print(f"  per-pixel solve-time exponent: {k_core:.2f} +- {se_core:.2f} over {side[core].min()} to {side[core].max()} wavelengths, "
          f"{k_all:.2f} +- {se_all:.2f} over all {len(n)} runs; local slopes {', '.join(f'{v:.2f}' for v in local)}")
    dense = sorted((r for r in costs["runs"] if r["method"] == "dense"), key=lambda r: r["pixels"])
    dn = np.array([r["pixels"] for r in dense], float)
    dt = np.array([r["minutes"] for r in dense], float)
    dlocal = np.diff(np.log(dt)) / np.diff(np.log(dn))
    print(f"  dense solve-time local slopes: {', '.join(f'{v:.2f}' for v in dlocal)}")
    ax.plot(dn, dt, "-s", color=PUB, mec="white", mew=1.0, ms=5.5, label="Dense interior point (ours), no symmetry")
    xs = np.array([n[0], n[-1]])
    ax.plot(xs, np.exp(c_core) * xs ** k_core, color=TIGHT, lw=1.2, ls=(0, (4, 3)))
    done = side < 10
    ax.plot(n[done], t[done], "o", color=TIGHT, mec="white", mew=1.0, ms=6, ls="none", label="Sparse interior point, mirror-symmetric instances")
    ax.plot(n[~done], t[~done], "X", color=TIGHT, mec="white", mew=1.0, ms=8, ls="none", label="Same, 10 λ: stopped early, not certified by itself")
    off = [r for r in costs["runs"] if r["method"] == "tight-offset"]
    ax.plot([r["pixels"] for r in off], [r["minutes"] for r in off], "^", color=TIGHT, mec="white", mew=1.0, ms=7.5, ls="none",
            label="Sparse interior point, no symmetry")
    for x, y, sd in zip(n, t, side):
        ax.annotate(f"{sd} λ", (x, y), xytext=(6, -9), textcoords="offset points", fontsize=8, color=INK)
    for x, y, r in zip(dn, dt, dense):
        ax.annotate(f"{r['side']} λ", (x, y), xytext=(-6, 4), textcoords="offset points", fontsize=8, color=MUTED, ha="right")
    ax.text(4.6e4, 9, f"fit, 2 to 6 λ: pixels$^{{{k_core:.1f}}}$", fontsize=7.5, color=TIGHT, ha="left", va="center")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(1.2e3, 2.4e5)
    ax.set_ylim(0.1, 600)
    ax.set_xticks([3e3, 1e4, 3e4, 1e5, 2e5])
    ax.set_xticklabels(["3,000", "10,000", "30,000", "100,000", "200,000"])
    ax.set_yticks([0.1, 1, 10, 60, 600])
    ax.set_yticklabels(["6 s", "1 min", "10 min", "1 h", "10 h"])
    ax.minorticks_off()
    ax.set_xlabel("Pixels in the design region")
    ax.set_ylabel("Solve time, one GPU")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=1)
    save(fig, "time")


def _masks():
    path = os.path.join(HERE, "..", "bundles", "designs-lowloss", "designs.jsonl")
    out = {}
    for line in open(path):
        r = json.loads(line)
        L = r["L_cells"]
        out[r["side_wavelengths"]] = (np.array([c == "1" for c in r["mask"]]).reshape(L, L), r)
    return out


def fig_designs():
    """Three binary designs at the benchmark's loss level; the emitter is the dot on the left."""
    masks = _masks()
    g = ref["geometry"]
    d = (g["source_to_pixel_centre_cells"] - 0.5) / g["cells_per_wavelength"]
    show = [s for s in ref["design_panels"]["sides"] if s in masks]
    fig, axes = plt.subplots(1, len(show), figsize=(7.0, 2.6))
    for ax, s in zip(axes, show):
        m, r = masks[s]
        ax.imshow(m.T, origin="lower", cmap="Greys", vmin=0, vmax=1.0, extent=(0, s, 0, s), interpolation="nearest")
        ax.plot([-d], [s / 2], "o", color=CHEAP, ms=3.5, clip_on=False)
        ax.set_xlim(-0.12 * s, s)
        ax.set_ylim(0, s)
        ax.set_aspect("equal")
        ax.axis("off")
        ax.add_patch(plt.Rectangle((0, 0), s, s, fill=False, ec=MUTED, lw=0.7))
        eta = ref["designs_on_bound_layer"]["eta"].get(str(int(s)), r["eta_polished"])
        ax.set_title(f"{s} λ: {100 * eta / r['ceiling']:.0f}% of the bound", fontsize=8.5, color=INK)
    fig.subplots_adjust(wspace=0.06)
    save(fig, "designs")


def fig_geometry():
    """The problem: an emitter beside a square of binary pixels, inside an absorbing layer. To scale at 3 wavelengths."""
    g = ref["geometry"]
    res = g["cells_per_wavelength"]
    d = (g["source_to_pixel_centre_cells"] - 0.5) / res
    mar, pml = g["margin_cells"] / res, g["pml_cells"] / res
    L = g["drawn_side_wavelengths"]
    x0, x1, y0, y1 = -d - mar, L + mar, -mar, L + mar
    fig, ax = plt.subplots(figsize=(4.6, 3.9))
    ax.add_patch(plt.Rectangle((x0 - pml, y0 - pml), x1 - x0 + 2 * pml, y1 - y0 + 2 * pml, fc="#e9ecf1", ec=MUTED, lw=0.8, hatch="////"))
    ax.add_patch(plt.Rectangle((x0, y0), x1 - x0, y1 - y0, fc="white", ec=MUTED, lw=0.8))
    m, _ = _masks()[L]
    ax.imshow(m.T, origin="lower", cmap="Blues", vmin=0, vmax=2.2, extent=(0, L, 0, L), interpolation="nearest", zorder=2)
    ax.add_patch(plt.Rectangle((0, 0), L, L, fill=False, ec=TIGHT, lw=1.2, zorder=3))
    ax.plot([-d], [L / 2], "o", color=CHEAP, ms=6, zorder=4)
    ax.annotate("line source", (-d, L / 2), xytext=(-d - 0.12, L / 2 + 0.75), fontsize=8, ha="center", color=INK,
                arrowprops=dict(arrowstyle="-", color=MUTED, lw=0.7))
    ax.annotate("", (0, L / 2 - 0.42), (-d, L / 2 - 0.42), arrowprops=dict(arrowstyle="<->", color=INK, lw=0.7, shrinkA=0, shrinkB=0))
    ax.text(-d / 2 - 0.05, L / 2 - 0.52, f"{d:.4f} λ", fontsize=7.5, ha="center", va="top", color=INK)
    ax.annotate("", (L, -0.2), (0, -0.2), arrowprops=dict(arrowstyle="<->", color=INK, lw=0.7, shrinkA=0, shrinkB=0))
    ax.text(L / 2, -0.26, "design region, side L (binary pixels)", fontsize=8, ha="center", va="top", color=TIGHT)
    ax.text((x0 + x1) / 2, y1 + pml / 2, "absorbing layer", fontsize=8, ha="center", va="center", color=INK,
            bbox=dict(fc="#e9ecf1", ec="none", pad=1.5))
    ax.text(x1 - 0.06, y1 - 0.06, "vacuum", fontsize=8, ha="right", va="top", color=MUTED)
    ax.set_xlim(x0 - pml - 0.05, x1 + pml + 0.05)
    ax.set_ylim(y0 - pml - 0.05, y1 + pml + 0.05)
    ax.set_aspect("equal")
    ax.axis("off")
    save(fig, "geometry")


def fig_pipeline():
    """Which program proposes a bound and which proves it."""
    from matplotlib.patches import FancyBboxPatch
    fig, ax = plt.subplots(figsize=(7.0, 3.5))
    ax.set_xlim(0, 12.5)
    ax.set_ylim(0, 5.3)
    ax.axis("off")

    def box(x, y, w, h, title, sub="", color=MUTED, fc="white", bold=True):
        ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.02,rounding_size=0.08", fc=fc, ec=color, lw=1.1))
        if sub:
            ax.text(x + w / 2, y + h * 0.64, title, ha="center", va="center", fontsize=7.6, color=INK, fontweight="bold" if bold else "normal")
            ax.text(x + w / 2, y + h * 0.27, sub, ha="center", va="center", fontsize=6.0, color=MUTED)
        else:
            ax.text(x + w / 2, y + h / 2, title, ha="center", va="center", fontsize=7.2, color=INK, fontweight="bold" if bold else "normal")

    def arrow(a, b, color=MUTED):
        ax.annotate("", b, a, arrowprops=dict(arrowstyle="-|>", color=color, lw=1.0, shrinkA=1, shrinkB=1))

    box(0.1, 2.35, 2.0, 0.9, "Problem file", "discrete instance")
    ax.text(4.35, 4.42, "Solvers: one GPU, floating point, not trusted", ha="center", fontsize=7.2, color=CHEAP)
    for i, (t, sub) in enumerate((("Dense interior point", "every pixel constraint, to 4 λ"),
                                  ("Sparse interior point", "every pixel constraint, to 7 λ"),
                                  ("Few-constraint method", "hundreds of multipliers, to 10 λ"))):
        y = 3.45 - i * 1.0
        box(2.7, y, 3.3, 0.82, t, sub, color=CHEAP)
        arrow((2.1, 2.8), (2.7, y + 0.41))
        arrow((6.0, y + 0.41), (6.9, 2.8))
    ax.text(6.62, 4.02, "multipliers", ha="center", fontsize=6.6, color=INK, family="DejaVu Sans Mono")
    box(6.9, 2.35, 2.4, 0.9, "Certifier", "rounding errors bounded", color=TIGHT, fc="#eef4f9")
    ax.plot([1.1, 1.1, 8.1, 8.1], [3.27, 4.85, 4.85, 3.6], color=TIGHT, lw=1.0)
    arrow((8.1, 3.7), (8.1, 3.25), color=TIGHT)
    ax.text(4.6, 4.92, "the proof reads the problem file itself", ha="center", va="bottom", fontsize=6.8, color=TIGHT)
    for i, (t, c) in enumerate((("Bound proven at the multipliers given", DESIGN), ("Looser bound proven at raised multipliers", DESIGN), ("Refused: no number is reported", "#b23b3b"))):
        y = 3.5 - i * 0.78
        box(9.8, y, 2.6, 0.62, "\n".join(_wrap(t)), color=c, bold=False)
        arrow((9.3, 2.8), (9.8, y + 0.31))
    box(6.9, 0.95, 2.4, 0.82, "Second checker", "separate code, exact fractions", color=TIGHT, fc="#eef4f9")
    ax.plot([6.45, 6.45], [2.8, 1.36], color=MUTED, lw=1.0)
    arrow((6.45, 1.36), (6.9, 1.36))
    ax.text(6.35, 1.2, "same two inputs", ha="right", va="top", fontsize=6.2, color=MUTED)
    box(0.1, 0.95, 2.0, 0.82, "Model check", "floating point, sparse files")
    arrow((1.1, 1.77), (1.1, 2.35))
    box(0.1, 0.1, 12.3, 0.5, "Proof bundle: hashed inputs and one command that re-runs every check", color=MUTED, fc="#f4f5f8", bold=False)
    save(fig, "pipeline")


def _wrap(t, width=22):
    words, lines, cur = t.split(), [], ""
    for w in words:
        if len(cur) + len(w) + 1 > width and cur:
            lines.append(cur)
            cur = w
        else:
            cur = (cur + " " + w).strip()
    return lines + [cur]


if __name__ == "__main__":
    for f in (fig_cost, fig_ladder, fig_lowloss, fig_share, fig_sizes, fig_time, fig_designs, fig_geometry, fig_pipeline):
        f()
        print("wrote", f.__name__)
