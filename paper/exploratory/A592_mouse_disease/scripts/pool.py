"""A592 / A593: pooled tests on the scored contrasts (one value per study: organs of a study averaged, mean of their SEs).

    python pool.py mouse|human      # ../output/{mouse,human}_pooled.csv
"""
import sys
from pathlib import Path

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parent), str(HERE.parents[2] / "A582_disease_outputs/scripts"), str(HERE.parents[3])]
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy import stats  # noqa: E402

import a582 as A  # noqa: E402
from series import HUMAN, MOUSE  # noqa: E402

OUT = HERE.parents[1] / "output"


def effects(t):
    """Primary programme of each contrast (tissue, else shared) with SEs from the intervals."""
    p = t.sort_values("programme", ascending=False).drop_duplicates("name")          # 'tissue' before 'shared'
    return p.assign(log_kappa=np.log(p.kappa), log_clock=np.log(p.clock_kept), se_clock=(np.log(p.clock_hi) - np.log(p.clock_lo)) / 3.92,
                    se_shift=(p.clock_shift_hi - p.clock_shift_lo) / 3.92, se_leave=(p.leave_hi - p.leave_lo) / 3.92)


def by_study(p, y, se):
    g = p.groupby("study").agg(y=(y, "mean"), se=(se, "mean"))
    m, s, *rest = A.random_effects(g.y.to_numpy(float), g.se.to_numpy(float))
    return len(g), m, s


def main():
    kind = sys.argv[1]
    t = pd.read_csv(OUT / f"{kind}.csv")
    t["role"] = t.name.map({c["name"]: c["role"] for c in (MOUSE if kind == "mouse" else HUMAN)})
    rows = []
    for label, src in (("primary", effects(t[t.readable])), ("shared programme", effects(t[t.readable & (t.programme == "shared")]))):
        d = src[src.role == "disease"]
        n, m, s = by_study(d, "log_kappa", "se_log")
        rows.append(dict(test="H592.1 outputs against clock (kappa)", programmes=label, contrasts=len(d), studies=n, value=np.exp(m), lo=np.exp(m - 1.96 * s), hi=np.exp(m + 1.96 * s), p=stats.norm.cdf(m / s)))
        n, m, s = by_study(d, "leave_h", "se_leave")
        rows.append(dict(test="H592.2 mean hours outputs leave", programmes=label, contrasts=len(d), studies=n, value=m, lo=m - 1.96 * s, hi=m + 1.96 * s, p=2 * stats.norm.sf(abs(m / s))))
        inside = (d.leave_lo > -3) & (d.leave_hi < 3)
        q = d.sort_values("p_leave")
        holm = np.minimum.accumulate((q.p_leave * np.arange(len(q), 0, -1) < .05).to_numpy())
        rows.append(dict(test="H592.2 contrasts with the interval inside +-3 h", programmes=label, contrasts=len(d), value=int(inside.sum()), note="leaves (Holm): " + "; ".join(q.name[holm]) + " | largest " + f"{d.leave_h.abs().max():.2f} h"))
        n, m, s = by_study(d, "log_clock", "se_clock")
        rows.append(dict(test="H592.3 clock amplitude kept", programmes=label, contrasts=len(d), studies=n, value=np.exp(m), lo=np.exp(m - 1.96 * s), hi=np.exp(m + 1.96 * s), p=2 * stats.norm.sf(abs(m / s))))
        n, m, s = by_study(d, "clock_shift_h", "se_shift")
        rows.append(dict(test="H592.3 clock shift (h, ahead +)", programmes=label, contrasts=len(d), studies=n, value=m, lo=m - 1.96 * s, hi=m + 1.96 * s, p=2 * stats.norm.sf(abs(m / s)),
                         note=f"intervals excluding 0: {int(((d.clock_shift_lo > 0) | (d.clock_shift_hi < 0)).sum())} of {len(d)}; median size {d.clock_shift_h.abs().median():.2f} h, largest {d.clock_shift_h.abs().max():.2f} h"))
        if kind == "mouse":
            of = {c["name"]: c["of"] for c in MOUSE if c["role"] == "rescue"}
            r = src[src.role == "rescue"].set_index("name")
            u = src.set_index("name").loc[[of[k] for k in r.index]]
            g = pd.DataFrame(dict(study=r.study.to_numpy(), log_kappa=r.log_kappa.to_numpy() - u.log_kappa.to_numpy(), se_log=np.hypot(r.se_log.to_numpy(), u.se_log.to_numpy())))
            n, m, s = by_study(g, "log_kappa", "se_log")
            rows.append(dict(test="H592.4 kappa treated / untreated", programmes=label, contrasts=len(g), studies=n, value=np.exp(m), lo=np.exp(m - 1.96 * s), hi=np.exp(m + 1.96 * s), p=stats.norm.sf(m / s)))
    R = pd.DataFrame(rows)
    R.to_csv(OUT / f"{kind}_pooled.csv", index=False)
    pd.set_option("display.width", 250, "display.max_columns", 30, "display.max_colwidth", 140)
    print(R.round(3).to_string(index=False))
    if kind == "mouse":
        c = effects(t[t.readable])
        print(c[c.role == "challenge"][["name", "clock_kept", "clock_shift_h", "clock_shift_lo", "clock_shift_hi", "kappa", "kappa_lo", "kappa_hi", "leave_h"]].round(2).to_string(index=False))
        print(c[c.role != "challenge"][["name", "clock_shift_h", "clock_shift_lo", "clock_shift_hi"]].round(2).to_string(index=False))


if __name__ == "__main__":
    main()
