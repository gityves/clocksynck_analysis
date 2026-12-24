"""A602, after its results (post hoc): (1) the pool without the mice killed right after a shift; (2) do outputs move with the clock hour for hour;
(3) what timed feeding gives back, against the disturbed arm; (4) muscle under a human liver, read against its own clock.

    python posthoc.py      # ../output/posthoc_*.csv"""
import warnings

import a602 as D  # sets the paths
import numpy as np
import pandas as pd
from series602 import ARMS, MORE_598, SCALE

S, T, OUT = D.S, D.T, D.OUT


def main():
    warnings.filterwarnings("ignore")
    P = S.layers()
    Q = pd.read_csv(OUT / "arms.csv")
    pd.set_option("display.width", 220, "display.max_columns", 60)
    # 1. chronic arms only
    k = ~Q.case.isin(["cw_one_shift", "ccw_one_shift", "cw_two_shifts", "ccw_two_shifts"])
    M = D.pooled(Q[k]).assign(set="without the mice killed right after a shift")
    M = pd.concat([M, D.pooled(Q[~k]).assign(set="only those")])
    M.to_csv(OUT / "posthoc_chronic.csv", index=False)
    print(M.round(2).to_string(index=False))
    # 2. outputs' hours against the clock's, over every readable arm (day-fed colon and recovery included), one line through 0
    rng, rows = np.random.default_rng([602, 1]), []
    for v in S.LAYERS:
        g = Q[Q.readable & Q[f"{v}_leaves_h"].notna() & Q[f"{v}_seen"].astype("boolean").fillna(False)]
        x, y, w = g.clock_moves_h.to_numpy(), (g.clock_moves_h + g[f"{v}_leaves_h"]).to_numpy(), 1 / (g[f"{v}_leaves_se"].to_numpy() ** 2 + .5 ** 2)
        slope = lambda i: np.sum(w[i] * x[i] * y[i]) / np.sum(w[i] * x[i] ** 2)        # noqa: E731
        st = pd.factorize(g.study)[0]
        b = []
        for _ in range(4000):
            i = np.concatenate([np.flatnonzero(st == s) for s in rng.integers(0, st.max() + 1, st.max() + 1)])
            b.append(slope(i))
        rows.append(dict(layer=v, arms=len(g), studies=st.max() + 1, slope=slope(np.arange(len(g))), lo=np.quantile(b, .025), hi=np.quantile(b, .975), r=np.corrcoef(x, y)[0, 1], largest_clock_move=np.abs(x).max()))
    R = pd.DataFrame(rows)
    R.to_csv(OUT / "posthoc_hour_for_hour.csv", index=False)
    print(R.round(2).to_string(index=False))
    # 3. timed feeding against the disturbance alone
    rows = []
    for b, organ, trf, bad in (("c602_GSE124870_heart", "Heart", "shift_foodnight", "shift_foodany"), ("c602_GSE182931_islets", "Islets", "constant_light_trf", "constant_light")):
        i = sorted({c["bundle"] for c in ARMS}).index(b)
        a = S.arms_of(b, organ, P, [trf, bad, "control"], 600 + i, SCALE.get(b))
        for v in ("clock", *S.LAYERS):
            if v not in a[trf]["est"]:
                continue
            w = abs(a["control"]["est"][v])
            e, d = [abs(a[x]["est"][v]) / w for x in (trf, bad)], (np.abs(a[trf]["boot"][v]) - np.abs(a[bad]["boot"][v])) / np.abs(a["control"]["boot"][v])
            rows.append(dict(bundle=b, state=v, kept_timed_feeding=e[0], kept_disturbed=e[1], gained=e[0] - e[1], lo=np.quantile(d, .025), hi=np.quantile(d, .975)))
    F = pd.DataFrame(rows)
    F.to_csv(OUT / "posthoc_timed_feeding.csv", index=False)
    print(F.round(2).to_string(index=False))
    # 4. the three further series, outputs against the arm's own clock
    rows = []
    for i, c in enumerate(MORE_598):
        a = S.arms_of(c["bundle"], c["organ"], P, [c["case"], c["control"]], 650 + i)
        rows.append(D.one(a[c["case"]], a[c["control"]], dict(c, disturbance=c["kind"], role="further series", pool=False)))
    X = pd.DataFrame(rows)
    X.to_csv(OUT / "posthoc_more_598.csv", index=False)
    print(X.round(2).T.to_string())


if __name__ == "__main__":
    main()
