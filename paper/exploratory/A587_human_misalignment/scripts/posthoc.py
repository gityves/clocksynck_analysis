"""A587, POST HOC: night-shift muscle with the hours known: how far do the clock, the outputs shared between organs and the muscle's own
outputs move, and do the two output programmes differ? 19:00 minus 07:00 differences per man, men resampled.

    python posthoc.py      # ../output/nightshift_timed.csv
"""
import warnings
import numpy as np
import pandas as pd
import a587 as M
from common import clock_outputs as C


def main():
    warnings.filterwarnings("ignore")
    from compute_a257 import load
    smp, y = load()
    P = M.A.programmes()
    X = C.Expression.from_log2(y / np.log(2.0))
    sets = dict(clock=C.CLOCK, shared=P["shared"], living=M.muscle_programme(), gtex=P["tissue"]["Muscle - Skeletal"])
    z = {k: C._set_terms(X, C.restrict(w, X.level.index), np.zeros(len(smp)))[0] for k, w in sets.items()}
    men = sorted(s for s, g in smp.groupby("subjectid") if len(g) == 4)
    at = lambda s, c, pm: smp.index[(smp.subjectid == s) & (smp.cond == c) & (smp.pm == pm)][0]          # noqa: E731
    D = {k: np.array([[v[at(s, c, 1)] - v[at(s, c, 0)] for s in men] for c in ("ctl", "mis")]) for k, v in z.items()}
    B = np.vstack([np.arange(len(men)), np.random.default_rng([587, 40]).integers(0, len(men), size=(4000, len(men)))])
    r = {k: d[1][B].mean(1) / d[0][B].mean(1) for k, d in D.items()}
    sh = lambda v: np.angle(v) * C.HOURS                                                                  # noqa: E731
    rows = []
    # a delay turns the state by a negative angle; shown as hours later (+), between -6 and 18
    for name, v in [(k, r[k]) for k in r] + [(f"{a} minus {b}", r[a] / r[b]) for a, b in (("shared", "clock"), ("living", "clock"), ("gtex", "clock"), ("living", "shared"), ("gtex", "shared"))]:
        h0 = -sh(v[0])
        h0 = h0 + 24 if h0 < -6 else h0
        h = h0 + sh(np.conj(v[1:]) / np.conj(v[0]) / np.abs(v[1:] / v[0]))
        rows.append(dict(what=name, men=len(men), later_h=h0, lo=np.quantile(h, .025), hi=np.quantile(h, .975), size_ratio=abs(v[0]), size_lo=np.quantile(np.abs(v[1:]), .025), size_hi=np.quantile(np.abs(v[1:]), .975)))
    t = pd.DataFrame(rows)
    t.to_csv(M.OUT / "nightshift_timed.csv", index=False)
    print(t.round(2).to_string(index=False))


if __name__ == "__main__":
    main()
