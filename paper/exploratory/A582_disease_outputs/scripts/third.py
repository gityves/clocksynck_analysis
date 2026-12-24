"""A591: pooled readings of the third set of diseases (inflamed skin; classes without a cohort so far), and of all three sets by class.

    python third.py      # ../output/{third_pooled,third_classes}.csv  (after `a582.py score --set third [--axes 10]`)
"""
import sys
from pathlib import Path

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parent), str(HERE.parents[3])]
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy import stats  # noqa: E402

import contrasts as K  # noqa: E402
from a582 import OUT, random_effects  # noqa: E402


def pooled(q, comp, prog):
    m, se, tau, phet, w = random_effects(np.log(q.gain_ratio.to_numpy()), q.log_gain_se.to_numpy())
    sh, sh_se, *_ = random_effects(q.shift_h.to_numpy(), q.shift_se.to_numpy())
    d = (w[:, None] * np.array([comp[f"{n}|{prog}"] for n in q.name]).real).sum(0)                  # programme and companions
    return dict(contrasts=len(q), diseases=q.cls.nunique(), persons=int(np.where(q.design == "pairs", q.n_case, q.n_case + q.n_control).sum()), gain_ratio=np.exp(m), lo=np.exp(m - 1.96 * se),
                hi=np.exp(m + 1.96 * se), loss_limit_95=1 - np.exp(m - 1.645 * se), p_loss=float(stats.norm.cdf(m / se)), tau=tau, p_het=phet, change=d[0], companion_median=float(np.median(d[1:])),
                p_companion=float((1 + (d[1:] <= d[0]).sum()) / len(d)), shift_h=sh, shift_lo=sh - 1.96 * sh_se, shift_hi=sh + 1.96 * sh_se)


def main():
    rows, cls = [], []
    for tag in ("", "_axes10"):
        T = pd.read_csv(OUT / f"contrasts_third{tag}.csv")
        comp = dict(np.load(OUT / f"companions_third{tag}.npz").items())
        old = pd.concat([pd.read_csv(OUT / f"contrasts_{k}{tag}.csv") for k in ("first", "second")])
        for prog in ("shared", "tissue"):
            P = T[(T.programme == prog) & T.readable & T["pool"]]
            skin = P.cls.isin(K.SKIN_NEW)
            for label, q in (("H591.1 inflamed skin, new diseases", P[skin]), ("lesion against own skin only", P[skin & (P.design == "pairs")]), ("H591.2 other new classes", P[~skin]),
                             ("other new classes, same source", P[~skin & (P.source == "same")])):
                if len(q) > 1:
                    rows.append(dict(reading=tag[1:] or "as measured", programme=prog, set=label, **pooled(q, comp, prog)))
            A = pd.concat([old[(old.programme == prog) & old.readable & old["pool"]], P])
            for k, g in A.groupby("cls"):
                m, se = random_effects(np.log(g.gain_ratio.to_numpy()), g.log_gain_se.to_numpy())[:2] if len(g) > 1 else (float(np.log(g.gain_ratio.iloc[0])), float(g.log_gain_se.iloc[0]))
                cls.append(dict(reading=tag[1:] or "as measured", programme=prog, cls=k, contrasts=len(g), persons=int(np.where(g.design == "pairs", g.n_case, g.n_case + g.n_control).sum()),
                                gain_ratio=np.exp(m), lo=np.exp(m - 1.96 * se), hi=np.exp(m + 1.96 * se), loss_limit_95=1 - np.exp(m - 1.645 * se), p=2 * stats.norm.sf(abs(m / se))))
    R, S = pd.DataFrame(rows), pd.DataFrame(cls)
    S["p_holm"] = S.groupby(["reading", "programme"]).p.transform(lambda p: np.minimum(1, np.maximum.accumulate(p.sort_values() * np.arange(len(p), 0, -1))).reindex(p.index))
    R.to_csv(OUT / "third_pooled.csv", index=False)
    S.to_csv(OUT / "third_classes.csv", index=False)
    pd.set_option("display.width", 260, "display.max_columns", 60, "display.max_rows", 200)
    print(R.round(3).to_string(index=False))
    print(S[S.programme == "shared"].round(3).to_string(index=False))


if __name__ == "__main__":
    main()
