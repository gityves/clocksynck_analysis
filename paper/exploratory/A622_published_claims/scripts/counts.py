"""A622, H622.6: "fewer genes are rhythmic in patients": which ratio of the two counts does chance give at these numbers of people?

    python counts.py power     # ../output/counts_power.csv: groups exchanged between persons, 1,000 draws; the real counts are not printed or kept
    python counts.py score     # ../output/counts.csv

One test per gene and group at p < 0.05, as in the papers: a daily wave (F test; series: person means removed) or, in tendon, day against night (t test)."""
from __future__ import annotations

import argparse
import sys
from itertools import combinations
from pathlib import Path

HERE = Path(__file__).resolve()
sys.path.insert(0, str(HERE.parent))
import own as W  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy import stats  # noqa: E402

M, C, OUT, SEED = W.M, W.C, W.OUT, W.SEED
N, ALPHA = 1000, .05


class Waves:
    """Counts of genes with a daily wave per group, from cross products of every person (so that groups can be exchanged quickly)."""

    def __init__(self, X, hour, case, person=None):
        Y, t = X.y.to_numpy(float).copy(), np.asarray(hour, float) * C.W24
        series = person is not None
        person = np.arange(len(Y)) if person is None else pd.factorize(person)[0]
        D = np.c_[np.cos(t), np.sin(t)]
        if series:                                                        # every person's own mean taken out
            for p in np.unique(person):
                k = person == p
                Y[k] -= Y[k].mean(0)
                D[k] -= D[k].mean(0)
        else:
            Y -= np.where(case[:, None], Y[case].mean(0), Y[~case].mean(0))
            D = np.c_[np.ones(len(D)), D]
        self.series, self.case = series, np.array([case[person == p][0] for p in np.unique(person)])
        k = [person == p for p in np.unique(person)]
        self.n = np.array([v.sum() for v in k])
        self.xx, self.xy, self.yy = np.array([D[v].T @ D[v] for v in k]), np.array([D[v].T @ Y[v] for v in k]), np.array([(Y[v] ** 2).sum(0) for v in k])
        self.y1 = np.array([Y[v].sum(0) for v in k])
        self.genes = Y.shape[1]

    def count(self, g):
        """Number of genes with p < ALPHA among the persons g."""
        xx, xy, yy, n = self.xx[g].sum(0), self.xy[g].sum(0), self.yy[g].sum(0), self.n[g].sum()
        base = yy if self.series else yy - self.y1[g].sum(0) ** 2 / n
        fit = np.einsum("ig,ig->g", xy, np.linalg.solve(xx, xy))
        rest = np.maximum(yy - fit, 1e-12)
        df = n - 2 - (g.sum() if self.series else 1)
        return int(np.sum((base - rest) / 2 / (rest / df) > stats.f.isf(ALPHA, 2, df)))

    def ratio(self, case):
        a, b = self.count(case), self.count(~case)
        return a, b, np.log(max(a, .5) / max(b, .5))

    def exchanged(self, rng):
        return [self.ratio(rng.permutation(self.case))[2] for _ in range(N)]


class DayNight:
    """Tendon: healthy men in the patients' design. Pairs ignored, means of library type and group taken out, four of the five night samples (mean over the choices)."""

    def __init__(self, X, m):
        Y = X.y.to_numpy(float).copy()
        g = (m.arm + m.batch).to_numpy()
        self.night, self.case = (m.hour_group == "night").to_numpy(), (m.arm == "case").to_numpy()
        for v in np.unique(g):                                            # day and night count the same in the mean that is taken out
            k = g == v
            Y[k] -= (Y[k & self.night].mean(0) + Y[k & ~self.night].mean(0)) / 2
        self.Y, self.genes, self.raw = Y, Y.shape[1], X.y.to_numpy(float)
        self.person = m.person.to_numpy()

    def count(self, day, night):
        return int(np.sum(stats.ttest_ind(self.Y[day], self.Y[night]).pvalue < ALPHA))

    def ratio(self, case):
        d, n = np.flatnonzero(~self.night & ~case), np.flatnonzero(self.night & ~case)
        a = self.count(np.flatnonzero(~self.night & case), np.flatnonzero(self.night & case))
        b = float(np.mean([self.count(d, list(v)) for v in combinations(n, 4)]))
        return a, b, np.log(max(a, .5) / max(b, .5))

    def exchanged(self, rng):
        out = []
        for _ in range(N):
            c = self.case.copy()
            for v in (True, False):
                k = np.flatnonzero(self.night == v)
                c[k] = rng.permutation(c[k])
            out.append(self.ratio(c)[2])
        return out

    def as_published(self):
        """Healthy men paired: day against night within the person."""
        k = {(p, v): np.flatnonzero((self.person == p) & (self.night == v))[0] for p in np.unique(self.person[~self.case]) for v in (True, False)}
        p = np.unique(self.person[~self.case])
        return int(np.sum(stats.ttest_rel(self.raw[[k[v, False] for v in p]], self.raw[[k[v, True] for v in p]]).pvalue < ALPHA))


def studies():
    for acc, (folder, a, b) in W.SERIES.items():
        x, m, kind = W.H.expression("human", folder)
        k = (m.arm.isin([a, b]) & m.hour.notna()).to_numpy()
        m = m[k]
        yield acc, "waves over 24 h", Waves(W.H.build(x[k], kind), m.hour, (m.arm == a).to_numpy(), m.person.astype(str))
    for acc, (name, col) in W.DEATH.items():
        c = next(c for c in M.contrasts() if c["name"] == name)
        X, case, *_ = M.load_contrast(c)
        m = M.K.select(pd.read_csv(M.ROOT / c["bundle"] / "meta.csv", low_memory=False, dtype={"sample": str, "person": str}), c)[0]
        yield acc, "waves over 24 h", Waves(X, m[col], case)
    m = pd.read_csv(M.ROOT / "c622_tendon_emtab11937/meta.csv", dtype=str)
    yield "E-MTAB-11937, E-MTAB-11938", "day against night", DayNight(M.A.expression("c622_tendon_emtab11937", m["sample"]), m)


def main(stage):
    rows = []
    for i, (acc, test, S) in enumerate(studies()):
        null = np.array(S.exchanged(np.random.default_rng([SEED, 50, i])))
        lo, hi = np.exp(np.quantile(null, [.025, .975]))
        r = dict(series=acc, test=test, genes=S.genes, cases=int(S.case.sum()), controls=int((~S.case).sum()) if isinstance(S, Waves) else 5, chance_low=lo, chance_high=hi)
        if stage == "score":
            a, b, e = S.ratio(S.case)
            r |= dict(rhythmic_cases=a, rhythmic_controls=b, ratio=np.exp(e), p=(1 + np.sum(np.abs(null - np.median(null)) >= abs(e - np.median(null)) - 1e-9)) / (1 + N), expected_by_chance=ALPHA * S.genes)
            if isinstance(S, DayNight):
                r["controls_paired_as_published"] = S.as_published()
        rows.append(r)
    R = pd.DataFrame(rows)
    if stage == "score":
        R["p_holm"] = W.S.holm(R.p)
    R.to_csv(OUT / ("counts.csv" if stage == "score" else "counts_power.csv"), index=False)
    pd.set_option("display.width", 240, "display.max_columns", 30)
    print(R.round(3).to_string(index=False))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("stage", choices=("power", "score"))
    main(ap.parse_args().stage)
