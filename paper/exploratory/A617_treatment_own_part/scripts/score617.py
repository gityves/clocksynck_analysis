"""A617, block 1: one scoring run after the power note (called by `a617.py score`).

../output/arms.csv      what every arm keeps (all trials, PSORT, the trials without PSORT), rise after treatment
../output/ratios.csv    plaque / uninvolved skin before treatment, cleared, still inflamed; uninvolved skin after / before; week 1 / before
../output/per_series.csv    the same per series
../output/tests.csv     H617.1 to H617.3: labels, companions, Holm (with H617.4 and H617.5 from delay617.py)"""
import json

import a617 as M
import numpy as np
import pandas as pd

D, C, T, OUT, PARTS = M.D, M.C, M.T, M.OUT, M.PARTS


def ready():
    """Cohorts, the yardstick of A612 (donors' other organs) and the one that the companions use (the organ itself)."""
    Z = M.prepare()
    return Z, T.yardstick(Z["sudden"], Z["genes"]), D.own_yardstick(D.healthy(Z["sudden"], Z["genes"]), C.CLOCK, Z["genes"], 0)


def tables(four, two, n):
    """Pooled and per series."""
    arms = pd.DataFrame([dict(set=name, **M.rise([e for s, e in four if inside(s)], n)) for name, inside in
                         (("all trials", lambda s: True), ("PSORT", lambda s: s.bundle == M.PSORT), ("without PSORT", lambda s: s.bundle != M.PSORT), ("plaques before treatment not read in A615", lambda s: s.new))])
    rows, per = [], []
    for name, v in two.items():
        if v:
            rows.append(dict(contrast=name, series=len(v), **{k: x for k, x in M.ratio([e for _, e in v], n).items() if k != "cohorts"}))
            d = D.pooled([e for _, e in v])
            d = d[0] - d[1]
            q, z = M.L.interval(d[:n + 1]), d[n + 1:]
            rows[-1] |= {f"difference_{p}{k}": x for j, p in enumerate(PARTS) for k, x in (("", d[0, j]), ("_lo", q[0, j]), ("_hi", q[1, j]), ("_p_two_sided", min(1, 2 * min((1 + np.sum(z[:, j] <= d[0, j])), (1 + np.sum(z[:, j] >= d[0, j]))) / (n + 1))))}
        per += [dict(contrast=name, series=s.name, **{k: x for k, x in M.ratio([e], n).items() if k.startswith(("case", "control"))}) for s, e in v]
    per += [dict(contrast="after / before, by outcome", series=s.name, **{k: x for k, x in M.rise([e], n).items() if k != "series"}) for s, e in four]
    return arms, pd.DataFrame(rows), pd.DataFrame(per)


def score(n, dry=False):
    from statsmodels.stats.multitest import multipletests
    to = OUT / "dry" if dry else OUT
    to.mkdir(exist_ok=True)
    gate = json.load(open(OUT / "gate.json"))
    gate = gate[next(iter(gate))]
    _, Y, Yo = ready()
    D.log("yardsticks ready")
    four, two = M.read(Y, C.CLOCK, M._Z["offset"], n, 0, dry=dry)
    D.log(len(four), "series after and before;", {k: len(v) for k, v in two.items()})
    arms, ratios, per = tables(four, two, n)
    arms.to_csv(to / "arms.csv", index=False), ratios.to_csv(to / "ratios.csv", index=False), per.to_csv(to / "per_series.csv", index=False)
    f2, t2 = M.read(Yo, C.CLOCK, 0.0, n, 1, (M.FIRST,), dry=dry)                                # the clock read as its companions
    own, first = M.rise([e for _, e in f2], n), M.ratio([e for _, e in t2[M.FIRST]], n)
    alike = {"loss": (np.log(first["own"]), first["own_se"]), "rise": (own["own_rise"], own["own_rise_se"]), "rise_over_inflamed": (own["own_rise_over_inflamed"], own["own_rise_over_inflamed_se"])}
    Q = pd.read_csv(to / "companions.csv")
    Q = Q[Q.readable.astype(bool)]
    Q = Q[(Q.control_common > 3 * Q.control_common_se) & (Q.control_own > 3 * Q.control_own_se)]      # both parts there in uninvolved skin (rule of A615 and A616)
    a, r = arms.set_index("set").loc["all trials"], ratios.set_index("contrast").loc[M.FIRST]
    tests = []
    for h, what, value, lo, hi, p, key in (("H617.1", "own part, plaque / uninvolved before treatment, new series", r.own, r.own_lo, r.own_hi, r.own_p, "loss"),
                                           ("H617.2", "own part, cleared plaques, after minus before", a.own_rise, a.own_rise_lo, a.own_rise_hi, a.own_rise_p, "rise"),
                                           ("H617.3", "that rise minus the rise in plaques still inflamed", a.own_rise_over_inflamed, a.own_rise_over_inflamed_lo, a.own_rise_over_inflamed_hi, a.own_rise_over_inflamed_p, "rise_over_inflamed")):
        col, sign = ("loss_own", 1) if key == "loss" else (f"own_{key}", -1)
        q = D.among(sign * Q[col], Q[f"{col}_se"], sign * alike[key][0], alike[key][1])      # is the clock lower (loss) or higher (rise) than the other programmes?
        tests.append(dict(test=h, what=what, value=value, lo=lo, hi=hi, p_labels=p, as_companions=alike[key][0], companions=q["companions"], companion_mean=sign * np.log(q["companion_mean"]), companion_spread=q["companion_spread"], p_companions=q["p_companion"],
                          p=max(p, q["p_companion"]), gate=gate[h]))
    d, g = pd.read_csv(to / "delay.csv"), pd.read_csv(OUT / "delay_power.csv")
    v = d[(d.test == "H617.4")]
    tests.append(dict(test="H617.4", what="PSORT before treatment, plaque against uninvolved skin, h (core loop; p: the larger of core and 14 genes)", value=v[v.readout == "core"].offset_h.iloc[0], lo=v[v.readout == "core"].lo.iloc[0], hi=v[v.readout == "core"].hi.iloc[0], p_labels=v.p.max(), p=v.p.max(),
                      gate=bool(g[g.test == "H617.4"].gate.all())))
    v = d[(d.test == "H617.5") & (d.readout == "core") & d.set.str.startswith("all four")].iloc[0]
    tests.append(dict(test="H617.5", what="after treatment, offset of cleared minus still inflamed plaques, h (core loop)", value=v.offset_h, lo=v.lo, hi=v.hi, p_labels=v.p, p=v.p, gate=bool(g[(g.test == "H617.5") & (g.readout == "core") & (g.set == "all four")].gate.all())))
    t = pd.DataFrame(tests)
    k = t.gate.astype(bool)
    t.loc[k, "p_holm"] = multipletests(t.p[k], method="holm")[1]
    t["passed"] = t.p_holm < .05
    t.to_csv(to / "tests.csv", index=False)
    pd.set_option("display.width", 250, "display.max_columns", 60, "display.max_colwidth", 90)
    print(t.round(4).T.to_string())
    print(arms.round(2).T.to_string())
    print(ratios.round(3).T.to_string())
