"""A588 (registered in paper/docs/registered_experiments.md): how far down the list of rhythmic genes does the link to the organ's own
clock reach? Reading of A583, cross-fitted programmes by rank of rhythmicity on the donors' internal phase.

    python a588.py [--axes 0|10]      # ../output/ranks[_axes10].csv, ranks_tests[_axes10].csv; aggregates only
"""
import argparse
import sys
import warnings
from multiprocessing import Pool
from pathlib import Path
HERE = Path(__file__).resolve()
PAPER = HERE.parents[3]
sys.path[:0] = [str(HERE.parent), str(PAPER), str(PAPER / "results/figure_3/scripts/gtex_cues")]
import numpy as np
import pandas as pd
import a583 as A
from clocksync.config import limit_threads
from clocksync.waveform import Waveform
from common import clock_outputs as C

CLASSES = ((0, 100), (100, 300), (300, 1000), (1000, 3000))
NAMES = [f"{a + 1}-{b}" for a, b in CLASSES]
SEED, N_SETS, N_BOOT = 588, 100, 1000
_D: dict = {}


def tissue_states(t):
    """Per class: (x, q, Y) of every donor of the tissue; Y: the class, then its companions."""
    limit_threads(1)
    j, X, g = _D["order"].index(t), _D["X"][t], _D["group"][t]
    if _D["axes"]:
        X = X.without_axes(_D["axes"], labels=g)
    x, q = C._set_terms(X, C.CLOCK, g)
    dip = _D["dip"].reindex(X.y.index).to_numpy(float)
    half = np.random.default_rng([SEED, j]).permuted(np.arange(len(dip)) % 2 == 0)
    genes = np.array([v for v in X.y.columns if v not in C.EXCLUDED])
    Y = np.zeros((len(CLASSES), len(dip), N_SETS + 1), np.complex64)
    for side in (True, False):
        learn = (half != side) & np.isfinite(dip)
        c = C.cosinor(X.y.loc[:, genes].to_numpy(float)[learn], dip[learn])
        order = np.argsort(-c.F.to_numpy())
        for k, (a, b) in enumerate(CLASSES):
            i = order[a:b]
            w = Waveform(tuple(genes[i]), c.amp.to_numpy()[i], c.hour.to_numpy()[i] * C.W24, name=NAMES[k])
            for m, v in enumerate((w, *C.matched_programmes(X, w, N_SETS, [SEED, j, k, int(side)]))):
                Y[k, half == side, m] = C._set_terms(X, v, g)[0][half == side]
    return t, list(X.y.index), x, q, Y


def main(axes, jobs):
    from common import gtex
    from compute_dip_arm import read_dip
    hardy = {h: k for k, v in A.GROUPS.items() for h in v}
    pb, don = gtex.load(hardy=tuple(hardy), genes="all", require_tod=False, min_donors=A.MIN_DONORS)
    pb = pb[~pb.compartment.str.startswith(A.SKIP)]
    cols = pd.Index([c for c in pb.columns if c not in ("donor", "compartment", "depth")])
    genes = list(cols[~cols.duplicated(keep=False)])
    X, group = {}, {}
    for t, r in pb.groupby("compartment"):
        r = r.set_index("donor")
        g = don.hardy.reindex(r.index).map(hardy).to_numpy()
        E = C.Expression.from_counts(r[genes], r.depth.to_numpy(float), min_cpm=5)
        y = E.y.copy()
        for v in np.unique(g):                                       # age, sex, ischaemic time within group
            k = g == v
            y.loc[k] = E.rows(k).adjusted(don.loc[E.y.index[k], ["age", "male", "ischaemic_h"]]).y
        X[t], group[t] = C.Expression(y, E.level, E.counts), g
    _D.update(X=X, group=group, dip=read_dip(), axes=axes, order=sorted(X))
    with Pool(jobs) as pool:
        states = pool.map(tissue_states, sorted(X), chunksize=1)
    rows, tests, tag = [], [], f"_axes{axes}" if axes else ""
    for gname in A.GROUPS:
        donors = sorted(set(don.index[don.hardy.isin(A.GROUPS[gname])]))
        tissues = [t for t in sorted(X) if (group[t] == gname).sum() >= A.MIN_DONORS]
        boots = {}
        for k, name in enumerate(NAMES):
            s = A.States(donors, tissues, N_SETS + 1)
            for t, d, x, q, Y in states:
                if t in tissues:
                    m = group[t] == gname
                    s.put(t, list(np.array(d)[m]), x[m], q[m], Y[k][m])
            T, o, boot = A.read(s, np.random.default_rng([SEED, list(A.GROUPS).index(gname)]), N_BOOT, sisters=False)   # same draws in every class
            T.assign(group=gname, ranks=name).to_csv(A.OUT / f"ranks_tissues_{gname}_{name}{tag}.csv", index=False)
            boots[name] = boot
            rows.append(dict(group=gname, ranks=name, tissues_all=len(tissues), R=float(np.median(T.R)), R_read=float(np.median(T.R[T["read"]])) if T["read"].any() else np.nan, **o))
            A.log(gname, name, {k_: round(v, 2) for k_, v in o.items()})
        a, b = (next((r for r in rows if r["group"] == gname and r["ranks"] == n), {}) for n in (NAMES[0], NAMES[-1]))
        if "L" in a and "L" in b:
            d = boots[NAMES[0]] - boots[NAMES[-1]]
            tests.append(dict(test="H588.2", group=gname, value=a["L"] - b["L"], lo=np.nanquantile(d, .025), hi=np.nanquantile(d, .975)))
        if "L" in b:
            tests.append(dict(test="H588.1", group=gname, value=b["L"], lo=b["L_lo"], hi=b["L_hi"], companion_q95=b["companion_q95"]))
    R, H = pd.DataFrame(rows), pd.DataFrame(tests)
    R.to_csv(A.OUT / f"ranks{tag}.csv", index=False)
    H.to_csv(A.OUT / f"ranks_tests{tag}.csv", index=False)
    pd.set_option("display.width", 220, "display.max_columns", 30)
    print(R.round(3).to_string(index=False), "\n", H.round(3).to_string(index=False))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--axes", type=int, default=0)
    ap.add_argument("--jobs", type=int, default=6)
    a = ap.parse_args()
    limit_threads(4)
    warnings.filterwarnings("ignore")
    main(a.axes, a.jobs)
