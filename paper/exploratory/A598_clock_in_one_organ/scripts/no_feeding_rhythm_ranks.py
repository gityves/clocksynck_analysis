"""A581 (H581.4), POST HOC (2026-12-24): swing kept without a feeding rhythm, by rank of a gene's daily rhythm in OTHER mice (Deota 2023, liver, ad
libitum), so that the ranking shares no noise with the arms compared; and, for comparison, over the genes chosen in the night-fed arm itself (the
registered choice, whose noise makes that arm's swing look larger).

    python no_feeding_rhythm_ranks.py      # ../output/posthoc_no_feeding_rhythm_ranks.csv
"""
import a598 as S  # sets the paths
import mouse as MM
import numpy as np
import pandas as pd
from scipy import stats

from a580 import timed
from a581 import fit
from clocksync.genes import CLOCK_GENES
from clocksync.waveform import mouse as mouse_waveform
from common import clock_outputs as C

BINS = ((0, 100), (100, 400), (400, 1600), (1600, 3200))


def series():
    X, d = MM.load("greenwell", "liver")
    yield "Greenwell 2019", X, d.arm.to_numpy(), d.zt.to_numpy(float), "arrhythmic", "night_restricted"
    x, m, kind = S.M.expression("mouse", "GSE301899_liver")
    yield "GSE301899", S.expression(x, kind, None), m.arm.to_numpy(), pd.to_numeric(m.zt).to_numpy(float), "WT_arrhythmicfed", "WT_nightfed"


def main():
    R, dd = MM.load("deota", "Liver")
    k = (dd.arm == "ALF").to_numpy()
    F = pd.Series(C.cosinor(R.y[k].to_numpy(float), dd.zt[k]).F.to_numpy(), index=R.y.columns).sort_values(ascending=False)
    rows = []
    for i, (study, X, arm, zt, case, ctrl) in enumerate(series()):
        x = C._set_terms(X, C.restrict(mouse_waveform(), X.level.index), arm)[0]
        rng = np.random.default_rng([S.SEED, 11, i])
        cells = [np.flatnonzero((arm == r) & (zt == z)) for r in (ctrl, case) for z in np.unique(zt)]
        draws = [np.concatenate(cells)] + [np.concatenate([rng.choice(c, len(c)) for c in cells]) for _ in range(500)]
        f = [g for g in F.index if g in X.level.index and g not in CLOCK_GENES]
        a = arm == ctrl
        g0 = np.array([g for g in X.y.columns if g not in CLOCK_GENES])
        own = list(g0[stats.false_discovery_control(C.cosinor(X.y.loc[a, g0].to_numpy(float), zt[a]).p.to_numpy(), method="bh") <= .05])
        for name, g in [(f"ranks {lo + 1}-{hi} in other mice", f[lo:hi]) for lo, hi in BINS] + [("chosen in the same arm", own)]:
            Y, got = X.y[g].to_numpy(float), []
            for r in draws:
                p, q = r[arm[r] == ctrl], r[arm[r] == case]
                (c0, v0), (c1, _) = fit(Y[p], zt[p]), fit(Y[q], zt[q])
                ck = abs(timed(x[q], zt[q]) / timed(x[p], zt[p]))
                got.append((abs(np.sum(c1 * np.conj(c0))) / np.sum(np.abs(c0) ** 2 - 2 * v0), ck))
            v = np.array(got)
            o = v[:, 0] / v[:, 1]
            rows.append(dict(study=study, genes=name, n=len(g), outputs_kept=v[0, 0], clock_kept=v[0, 1], over_clock=o[0], se=o[1:].std(), lo=o[0] + np.quantile(o[1:] - o[1:].mean(), .025),
                             hi=o[0] + np.quantile(o[1:] - o[1:].mean(), .975)))          # draws centred on the estimate: resampling 3 animals per hour shrinks the noise that is subtracted
    T = pd.DataFrame(rows)
    T.to_csv(S.OUT / "posthoc_no_feeding_rhythm_ranks.csv", index=False)
    print(T.round(2).to_string(index=False))


if __name__ == "__main__":
    main()
