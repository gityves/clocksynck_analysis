"""A592 / A593 (registered in paper/docs/registered_experiments.md): clock against outputs in disease series with known hours.

    python a592.py mouse|human [--jobs 8]      # ../output/{mouse,human}.csv, one row per contrast and programme
    python a592.py pool mouse|human            # ../output/{mouse,human}_pooled.csv
"""
import argparse
import os
import sys
import warnings
from pathlib import Path

HERE = Path(__file__).resolve()
PAPER = HERE.parents[3]
sys.path[:0] = [str(HERE.parent), str(PAPER / "exploratory/A580_outputs_calibration/scripts"), str(PAPER / "exploratory/A582_disease_outputs/scripts"), str(PAPER)]
os.environ["PYTHONPATH"] = os.pathsep.join(sys.path[:4])                              # the workers import the same modules
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from joblib import Parallel, delayed  # noqa: E402
from scipy import stats  # noqa: E402

import timed as T  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from clocksync.genes import CLOCK_GENES, canonical  # noqa: E402
from clocksync.waveform import Waveform  # noqa: E402
from clocksync.waveform import mouse as mouse_waveform  # noqa: E402
from common import clock_outputs as C  # noqa: E402
from common.paths import DATA  # noqa: E402
from series import HUMAN, MOUSE  # noqa: E402

OUT = HERE.parents[1] / "output"
ROOT = {"mouse": DATA / "outputs_bundles_mouse", "human": DATA / "outputs_bundles_timed"}
SEED = {"mouse": 592, "human": 593}
MIN_SNR = 3


def mouse_programmes():
    """Per tissue of Deota 2023 (ad libitum): its 100 clearest daily genes; `shared`: genes daily in >= 3 tissues at one phase."""
    import mouse as M
    pb, _ = M._deota()
    per, own = [], {}
    for t in sorted(pb.compartment.unique()):
        X, d = M.load("deota", t)
        k = (d.arm == "ALF").to_numpy()
        w = C.rhythmic_programme(X.rows(k), d.zt[k], name=t)
        if w is not None:
            own[t] = w
        c = C.cosinor(X.y[k].to_numpy(float), d.zt[k]).assign(gene=X.y.columns)
        c = c[stats.false_discovery_control(c.p.to_numpy(), method="bh") <= .05]
        per.append(c.assign(tissue=t)[["gene", "tissue", "amp", "hour"]])
    g = pd.concat(per)
    g = g[~g.gene.isin(C.EXCLUDED)].assign(e=lambda v: np.exp(1j * v.hour * C.W24))
    g = g.groupby("gene").agg(n=("tissue", "nunique"), amp=("amp", "median"), z=("e", "mean"))
    g = g[(g.n >= 3) & (np.abs(g.z) >= .8)].sort_values("n", ascending=False).head(150)
    return own, Waveform(tuple(g.index), g.amp.to_numpy(float), np.angle(g.z.to_numpy()), name="shared")


def human_programmes():
    import a582 as A
    P = A.programmes()
    return P["tissue"], P["shared"]


def expression(species, bundle):
    import json
    d = ROOT[species] / bundle
    x, m, kind = pd.read_parquet(d / "expr.parquet"), pd.read_csv(d / "meta.csv", dtype={"sample": str}), json.load(open(d / "bundle.json"))["kind"]
    x.index = x.index.astype(str)
    x.columns = [canonical(str(g)) for g in x.columns]
    x = x.loc[m["sample"], ~x.columns.duplicated()].astype(float)
    return x, m, kind


def build(x, kind):
    if "count" in kind:
        return C.Expression.from_counts(x.round())
    return C.Expression.from_log2(x) if kind == "log2" else C.Expression.from_tpm(x)


def one(species, i, c, programmes, n_sets, n):
    limit_threads(1)
    warnings.filterwarnings("ignore")
    x, m, kind = expression(species, c["bundle"])
    hour = pd.to_numeric(m["zt" if species == "mouse" else "hour"], errors="coerce")
    keep = (m.arm.isin((c["control"], c["case"])) & hour.notna()).to_numpy()
    X, m, hour = build(x[keep], kind), m[keep], hour[keep].to_numpy(float)
    case = (m.arm == c["case"]).to_numpy()
    labels, unit = m.arm.astype(str).to_numpy(), c.get("unit")
    if unit == "replicate":                                                          # cultures: own mean per replicate and arm
        labels = (m.arm.astype(str) + ":" + m.replicate.astype(str)).to_numpy()
    design = T.Persons(hour, case, m.person) if unit == "person" else T.Animals(hour, case)
    own, shared = programmes
    rows = []
    for j, (kind_p, w) in enumerate((("tissue", own.get(c.get("tissue"))), ("shared", shared))):
        if w is None or len(C.restrict(w, X.level.index).genes) < 20:
            continue
        r = T.compare(X, mouse_waveform() if species == "mouse" else C.CLOCK, w, design, labels, n_sets, n, n, seed=(SEED[species], i, j))
        rows.append(dict(name=c["name"], cls=c["cls"], study=c["study"], role=c["role"], bundle=c["bundle"], case=c["case"], control=c["control"], programme=kind_p, **r))
    print(c["name"], "done", flush=True)
    return rows


def readable(T_):
    return (T_.clock_snr_control > MIN_SNR) & (T_.clock_snr_case > MIN_SNR) & (T_.outputs_snr_control > MIN_SNR) & (T_.outputs_companion_p < .05)


def random_effects(y, se):
    import a582 as A
    return A.random_effects(np.asarray(y, float), np.asarray(se, float))


def main():
    a = argparse.ArgumentParser()
    a.add_argument("what", choices=("mouse", "human"))
    a.add_argument("--jobs", type=int, default=8)
    a.add_argument("--sets", type=int, default=200)
    a.add_argument("--n", type=int, default=2000)
    a = a.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    L = [c for c in (MOUSE if a.what == "mouse" else HUMAN) if (ROOT[a.what] / c["bundle"] / "meta.csv").exists()]
    P = (mouse_programmes if a.what == "mouse" else human_programmes)()
    R = Parallel(a.jobs)(delayed(one)(a.what, i, c, P, a.sets, a.n) for i, c in enumerate(L))
    t = pd.DataFrame([r for v in R for r in v])
    t["readable"] = readable(t)
    t.to_csv(OUT / f"{a.what}.csv", index=False)
    print(len(L), "contrasts,", int(t.readable.sum()), "of", len(t), "readings readable")


if __name__ == "__main__":
    main()
