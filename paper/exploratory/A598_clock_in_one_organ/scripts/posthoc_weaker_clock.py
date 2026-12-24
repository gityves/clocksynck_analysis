"""A598, POST HOC (all values seen): does a weaker clock give weaker outputs, and do cues add to it at the same clock strength?

    outputs kept = c0 + s x clock kept + m x (cues present)      hours known, knock-out arms against their own controls

cues present: the rest of the body has its clock, or food comes at set hours; absent: the organ's clock alone, or no clock anywhere.
Weights 1 / (se^2 + tau^2); intervals: studies resampled with all their arms.

    python posthoc_weaker_clock.py      # ../output/posthoc_weaker_clock.csv
"""
from pathlib import Path

import numpy as np
import pandas as pd

OUT = Path(__file__).resolve().parents[1] / "output"
CUES = {"clock missing here only": 1, "no clock, feeding rhythm imposed": 1, "clock in the brain only": 1, "clock here and in one other organ": 1, "clock here only": 0, "no clock": 0}
SEED, N_BOOT = 5980, 4000


def fit(d, y):
    X = np.column_stack([np.ones(len(d)), d.clock_kept, d.cues])
    v, tau2 = d[y + "_se"].to_numpy() ** 2, 0.0
    for _ in range(50):                                                                # between-arm variance, method of moments (iterated)
        w = 1 / (v + tau2)
        b = np.linalg.lstsq(X * np.sqrt(w)[:, None], d[y + "_kept"] * np.sqrt(w), rcond=None)[0]
        r2 = (d[y + "_kept"].to_numpy() - X @ b) ** 2
        tau2 = max(0.0, tau2 + (np.sum(w * r2) - (len(d) - 3)) / np.sum(w))
    return b, tau2


if __name__ == "__main__":
    K = pd.read_csv(OUT / "kept.csv")
    K = K[K.kind.isin(CUES)].assign(cues=lambda t: t.kind.map(CUES))
    rng, rows = np.random.default_rng(SEED), []
    for y in ("shared", "own"):
        for name, keep in (("readable arms", K.readable), ("all arms", K.readable | ~K.readable), ("liver", K.readable & (K.organ == "Liver")), ("muscle", K.readable & (K.organ == "Muscle"))):
            d = K[keep & K[y + "_kept"].notna()]
            b, tau2 = fit(d, y)
            S, B = d.study.unique(), []
            for _ in range(N_BOOT):
                e = pd.concat([d[d.study == s] for s in rng.choice(S, len(S))])
                if e.cues.nunique() == 2 and e.clock_kept.nunique() > 3:
                    B.append(fit(e, y)[0])
            lo, hi = np.quantile(B, [.025, .975], axis=0)
            rows.append(dict(outputs=y, arms_used=name, arms=len(d), studies=len(S), arms_with_cues=int(d.cues.sum()), at_no_clock=b[0], at_no_clock_lo=lo[0], at_no_clock_hi=hi[0], slope=b[1], slope_lo=lo[1], slope_hi=hi[1],
                             cues_add=b[2], cues_lo=lo[2], cues_hi=hi[2], tau=np.sqrt(tau2)))
    T = pd.DataFrame(rows)
    T.to_csv(OUT / "posthoc_weaker_clock.csv", index=False)
    print(T.round(2).to_string(index=False))
