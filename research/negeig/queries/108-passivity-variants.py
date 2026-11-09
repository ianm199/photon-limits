# Which spec change makes the passivity form PD at L400, Im χ 1e-4? (a) both outer half-point inverse
# stretches set to 0 (symmetric edge rule); (b) PML grading R = e^-30 (dolphindes' ln R); (c) both.
import copy, math
def pml_variant(spec, lnR=None, edge=False):
    s = copy.deepcopy(spec)
    g = s["grid"]
    if lnR is not None:
        h, npml, omega = 0.025, 20, 2 * math.pi
        smax = -(3 + 1) * lnR / (2 * npml * h)
        for key, n, half in (("inv_s_x_int", g["nx"], False), ("inv_s_x_half", g["nx"], True), ("inv_s_y_int", g["ny"], False), ("inv_s_y_half", g["ny"], True)):
            pos = np.arange(n) + (0.5 if half else 0.0)
            depth = np.clip((np.maximum(npml - pos, 0) + np.maximum(pos - (n - 1 - npml), 0)) / npml, 0, 1)
            v = 1.0 / (1 + 1j * smax * depth**3 / omega)
            g[key] = {"re": [float(x) for x in v.real], "im": [float(x) for x in v.imag]}
    if edge:
        for key in ("inv_s_x_half", "inv_s_y_half"):
            g[key]["re"][-1] = 0.0; g[key]["im"][-1] = 0.0
    return s
res8 = {}
for name, kw in (("edge", dict(edge=True)), ("lnR30", dict(lnR=-30.0)), ("both", dict(lnR=-30.0, edge=True))):
    Sv = core.Spec(spec=pml_variant(spec6, **kw))
    ev = core.Exterior(Sv, iters=1, threads=16)
    Uv, rv = ev.U_r(True)
    pv = core.field_problem(Sv.meta, Uv, rv)
    Fpv = pv.At(yp).tocsc()[:N6, :N6].tocsc()
    res8[name] = core.count_below(Fpv, pv.Id.tocsc()[:N6, :N6].tocsc(), 0.0, tag=f"pass {name}")
    log(name, res8[name])
    del ev
json.dump(res8, open(os.path.join(QDIR, "108-result.json"), "w"), indent=1)
