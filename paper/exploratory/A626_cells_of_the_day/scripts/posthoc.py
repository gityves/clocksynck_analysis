"""A626, post hoc (written after the registered scoring): do the atlases agree?

The registered null (donors exchanged) knows chance, not a disturbance that moves clock genes and outputs of a whole atlas together; the breast atlas of Kumar shows one
(endothelial genes against the bulk's hours on one axis only). Such a disturbance has its own direction in every atlas, a clock has the same in all. So here an atlas (by origin of the donors) is one
observation: mean over atlases with the spread between them in its error (random effects, Hartung-Knapp), both parts of `kept` (at the bulk's hours; a quarter of a day off).

    python posthoc.py            # ../output/{posthoc_units,posthoc_kinds,posthoc_settings}.csv
    python posthoc.py --again    # the tables only, from posthoc_units.csv
"""
import argparse
import multiprocessing as mp
import sys
import warnings
from pathlib import Path

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parent)]
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy import optimize, stats  # noqa: E402

import link as K  # noqa: E402
import power626 as P6  # noqa: E402
import reference as R  # noqa: E402
import settings as W  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402

OUT = HERE.parents[1] / "output"
READ = {}


def tables(t):
    """Every kind of cell, and every origin of the donors, over its atlases."""
    for of, file in (("kind", "posthoc_kinds"), ("setting", "posthoc_settings")):
        out = []
        for (name, ref, what), q in t.groupby(["genes_read", "reference", "what"]):
            for k, x in by_atlas(q[q.expected > .7], of).groupby(of):
                m, se, tau, p = pool(x.kept, x.se)
                o, ose, _, _ = pool(x.off, x.se)
                out.append(dict(genes_read=name, reference=ref, what=what, **{of: k}, atlases=len(x), positive=int((x.kept > 0).sum()), kept=m, se=se, between=tau, p=p, off=o, off_se=ose, hours=np.angle(m + 1j * o) * 12 / np.pi,
                                each=", ".join(f"{r.atlas} {r.kept:.2f} ({r.se:.2f})" for r in x.itertuples())))
        k = pd.DataFrame(out)
        k.to_csv(OUT / f"{file}.csv", index=False)
        print(k[k.what == "all"].drop(columns=["what", "each"] if of == "kind" else ["what"]).sort_values(["genes_read", "reference", "p"]).round(3).to_string())


def moments(r):
    S = {k: K.states([v.u for v in V], None if r < 0 else np.random.default_rng([6263, r])) for k, V in READ.items()}
    return {k: np.array([[v.moment(h), v.moment(h, v.Qc)] for v, h in zip(V, S[k])], np.float32) for k, V in READ.items()}


def pool(x, s):
    """Mean of x over atlases, spread between atlases (Paule-Mandel) in its error (Hartung-Knapp, never below the fixed-effect error), one-sided p > 0."""
    x, s = np.asarray(x, float), np.asarray(s, float)
    n = len(x)
    if n == 1:
        return x[0], s[0], np.nan, stats.norm.sf(x[0] / s[0])
    q = lambda t: ((x - np.average(x, weights=1 / (s**2 + t))) ** 2 / (s**2 + t)).sum() - (n - 1)                                             # noqa: E731
    t = optimize.brentq(q, 0, 1e4) if q(0) > 0 else 0.0
    w = 1 / (s**2 + t)
    m = np.average(x, weights=w)
    se = np.sqrt(max((w * (x - m) ** 2).sum() / (n - 1), 1) / w.sum())
    return m, se, np.sqrt(t), stats.t.sf(m / se, n - 1)


def by_atlas(t, of="kind"):
    """Units of one kind inside one atlas (two types of neuron, two of breast epithelium) are one observation."""
    a = t.full / t.sd**2
    g = t.assign(a=a, x=a * t.full * t.kept, y=a * t.full * t.off, f=a * t.full, v=(a * t.full * t.kept_se) ** 2).groupby([of, "atlas", *([] if of == "setting" else ["setting"])])
    q = g[["x", "y", "f", "v"]].sum()
    return pd.DataFrame(dict(kept=q.x / q.f, off=q.y / q.f, se=np.sqrt(q.v) / q.f, donors=g.donors.max(), expected=q.f / np.sqrt(q.v))).reset_index()


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--null", type=int, default=1000)
    ap.add_argument("--again", action="store_true")
    a = ap.parse_args()
    warnings.filterwarnings("ignore")
    limit_threads(6)
    pd.set_option("display.width", 230), pd.set_option("display.max_rows", 300)
    if a.again:
        tables(pd.read_csv(OUT / "posthoc_units.csv"))
        sys.exit()
    B = R.Bulk()
    U = W.units()
    READ.update({(name, kind): K.readings(U, B, kind, **kw) for name, kw in P6.READINGS.items() for kind in ("body", "hour")})
    limit_threads(1)
    with mp.get_context("fork").Pool(6) as p:
        real, *null = p.map(moments, range(-1, a.null), chunksize=20)
    rows = []
    for k, V in READ.items():
        M, N = real[k], np.array([x[k] for x in null])
        for n, v in enumerate(V):
            for m, (what, full) in enumerate((("all", v.full), ("own", v.fullc))):
                if full <= 0:
                    continue
                q, o = M[n, m] / full, N[:, n, m] / full
                sd = (o[:, 0, 0] + o[:, 1, 1]).std()
                rows.append(dict(genes_read=k[0], reference=k[1], what=what, kind=K.family(v.cell), atlas=v.u.atlas.split(",")[0], setting=v.u.setting, cell=v.u.cell, donors=len(v.u.donor), genes=len(v.j), full=full, sd=sd * full, expected=1 / sd,
                                 kept=q[0, 0] + q[1, 1], kept_se=sd, off=q[1, 0] - q[0, 1], off_se=(o[:, 1, 0] - o[:, 0, 1]).std(), axis1=2 * q[0, 0], axis1_se=2 * o[:, 0, 0].std(), axis2=2 * q[1, 1], axis2_se=2 * o[:, 1, 1].std()))
    t = pd.DataFrame(rows)
    t.to_csv(OUT / "posthoc_units.csv", index=False)
    tables(t)
