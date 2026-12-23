"""A577, post hoc diagnostic: why do 12 sheep organs read "not a clock"? T of the arms test (clock minus separate
arms) with one gene left out, one project (stratum) left out, each project alone, and other sample offsets; and the
gene-gene correlations against those the reference clock allows.

    python why_sheep.py      -> output/why_sheep_{T,genes}.csv
"""
import sys
from dataclasses import replace
from pathlib import Path
HERE = Path(__file__).resolve()
sys.path.insert(0, str(HERE.parents[3]))
import numpy as np, pandas as pd  # noqa: E402,E401
from joblib import Parallel, delayed  # noqa: E402
import clocksync as cs  # noqa: E402
from clocksync._core import arms  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from common.paths import DATA  # noqa: E402
OUT, WF = HERE.parents[1] / "output", cs.gtex()
G, AMP, PSI = list(WF.genes), np.asarray(WF.amp, float), np.asarray(WF.psi, float)
HOUR = np.mod(PSI * arms.HOURS, 24)
KEYS = ["donor", "compartment", "depth", "stratum", "n_cells"]


def fit(y, st, keep):
    """T, and the clock model's correlation residuals."""
    f, a, p = len(y) - len(np.unique(st)), AMP[keep], PSI[keep]
    y = arms._centred(y[:, keep], st)
    if f <= len(p) + 1:
        return np.nan, None
    m, one, C = HOUR[keep] < arms.MORNING_BEFORE, np.ones(len(p)), (y.T @ y / f)[None]
    c = arms._fit(C, np.column_stack([a * np.cos(p), a * np.sin(p), one]), arms.CLOCK, f)
    r = arms._fit(C, np.column_stack([a * m, a * ~m, one]), arms.RIVAL, f)
    cor = lambda s: s / np.sqrt(np.outer(np.diag(s), np.diag(s)))  # noqa: E731
    return float(c[0][0] - r[0][0]), (cor(C[0]), cor(c[1][0]), c[2][0])


def unit(name, t):
    limit_threads(1)
    st = arms._strata(t)
    off = arms.sample_offset(t, WF, [c for c in t.columns if c not in KEYS and pd.api.types.is_numeric_dtype(t[c])])
    raw, allg = arms._log_fractions(t, G), np.arange(len(G))
    y = raw - off[:, None]
    T, (obs, exp, S) = fit(y, st, allg)
    rows = [dict(organ=name, what="all", item="", n=len(t), T=T),
            dict(organ=name, what="offset", item="none", n=len(t), T=fit(raw, st, allg)[0]),
            dict(organ=name, what="offset", item="clock-gene mean", n=len(t), T=fit(raw - raw.mean(1, keepdims=True), st, allg)[0]),
            dict(organ=name, what="state", item="eccentricity (minor/major axis)", n=len(t), T=float(np.sqrt(np.divide(*np.linalg.eigvalsh(S[:2, :2])))))]
    rows += [dict(organ=name, what="without gene", item=g, n=len(t), T=fit(y, st, np.delete(allg, i))[0]) for i, g in enumerate(G)]
    for s in np.unique(st):
        lab = t.stratum[st == s].iloc[0] if "stratum" in t else ""
        if (st != s).sum() > 20:
            rows.append(dict(organ=name, what="without project", item=lab, n=int((st != s).sum()), T=fit(y[st != s], st[st != s], allg)[0]))
        rows.append(dict(organ=name, what="project alone", item=lab, n=int((st == s).sum()), T=fit(y[st == s], st[st == s], allg)[0]))
    i, j = np.triu_indices(len(G), 1)
    genes = pd.DataFrame(dict(organ=name, a=np.array(G)[i], b=np.array(G)[j], observed=obs[i, j], clock=exp[i, j]))
    return rows, genes


if __name__ == "__main__":
    pb = pd.read_parquet(DATA / "derived/A263/sheep_genomewide.parquet")
    lab = pd.read_csv(OUT / "animals_atlases.csv").query("source=='sheep'").set_index("compartment").label
    got = Parallel(8)(delayed(unit)(k, t.reset_index(drop=True)) for k, t in pb.groupby("compartment") if k in lab.index)
    d = pd.DataFrame([r for x, _ in got for r in x]); d["label"] = d.organ.map(lab)
    g = pd.concat([x for _, x in got]); g["label"] = g.organ.map(lab)
    d.to_csv(OUT / "why_sheep_T.csv", index=False); g.to_csv(OUT / "why_sheep_genes.csv", index=False)
    print("peaks", dict(zip(G, HOUR.round(1))), "amp", dict(zip(G, AMP.round(2))))
    base = d[d.what == "all"].set_index("organ")["T"]
    no = d[d.label == "not a clock"]
    print(no[no.what == "without gene"].pivot(index="organ", columns="item", values="T").assign(all=base).round(1).to_string())
    print(d[d.what == "without gene"].assign(pos=lambda x: x["T"] > 0).groupby(["label", "item"]).pos.mean().unstack().round(2).to_string())
    print(d[d.what.isin(["offset", "state"])].pivot(index=["label", "organ"], columns="item", values="T").assign(all=base.reindex(d.organ.unique()).rename_axis("organ")).round(2).to_string())
    print(no[no.what.str.contains("project")].round(1).to_string())
    g["res"] = g.observed - g.clock
    print(g.groupby(["label", "a", "b"]).res.mean().unstack(0).assign(o=lambda x: x["not a clock"].abs()).sort_values("o", ascending=False).head(20).round(2).to_string())
