"""A572, POST HOC: ordinary genes of matched abundance in the clock genes' places: how often LR' (p < 0.05), and LR' then V3, read a clock.
    python both_tests.py   # output/both_tests.csv (rates per unit)"""
import warnings

import why_fetal as W
import numpy as np
import pandas as pd
from clocksync._core.pattern import likelihood_test
from joblib import Parallel, delayed

M, A, R = W.M, W.A, W.R


def rates(name, y, codes, other, level, level14, k, n_sets=200):
    A.limit_threads(1)
    warnings.filterwarnings("ignore")
    rng = np.random.default_rng([5726, k])
    near, rows = [np.argsort(np.abs(level - x))[:60] for x in level14], []
    for _ in range(n_sets):
        pick = []
        for i in near:
            pick.append(rng.choice([j for j in i if j not in pick]))
        x = other[:, pick]
        t = pd.DataFrame(np.maximum(np.exp(x) * 1e6, 1), columns=R.GENES).assign(donor=np.arange(len(x)), compartment="k", depth=1e10, stratum=codes)
        lr = likelihood_test(t, A.WF, 199, rng)["p"] < 0.05
        rows.append(dict(LR=lr, both=lr and M.calls(pd.DataFrame([M.read(x, codes, rng, 99)])).V3.iloc[0] == "clock"))
    return dict(unit=name, n=len(y), **pd.DataFrame(rows).mean())


if __name__ == "__main__":
    warnings.filterwarnings("ignore")
    A.limit_threads(1)
    from common import gtex
    for tissue in W.ADULT:
        pb, _ = gtex.load(tissues=[tissue], hardy=gtex.FAST, genes="all")
        W.add(tissue, "adult", pb[A.GENES], pb[[c for c in pb.columns if c not in A.META and c not in A.GENES]], pb.depth, np.zeros(len(pb)), 0, None)
    A.unit = W.add
    for _ in A.fetal(0, np.random.default_rng(0)):
        pass
    d = pd.DataFrame(Parallel(6)(delayed(rates)(n, *u, k) for k, (n, u) in enumerate(W.UNITS.items())))
    d.to_csv(M.OUT / "both_tests.csv", index=False)
    print(d.round(3).to_string(), "\n", d[["LR", "both"]].mean())
