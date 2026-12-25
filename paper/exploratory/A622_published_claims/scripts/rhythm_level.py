"""A622, H622.3 and H622.4: does a changed level of the clock genes mean a weaker rhythm, and do clock genes change more than other genes?

    python rhythm_level.py power      # D exchanged among cohorts, matched sets among themselves: ../output/level_power.json; the observed values are not computed
    python rhythm_level.py score      # ../output/level_{tests,cohorts,thirds}.csv

Model: log size of the rhythm of a cohort (A619, its likelihood) = intercept of its design + slope x D + spread between cohorts (tau, from the fit without slope)."""
from __future__ import annotations

import json
import pickle
import sys
from pathlib import Path

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parents[2] / "A619_sharper_reading/scripts")]
import a619 as Q  # noqa: E402
import kept as K  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import score619 as S  # noqa: E402

OUT = HERE.parents[1] / "output"
SEED, N_PERM = 622, 2000
A_GRID, B_GRID = np.arange(-1.2, .81, .03), np.arange(-3, 3.01, .05)       # intercept (log size at D = 0); slope x upper tenth of D (log size)
MARGIN = np.log(.80)


def load():
    R = Q.main_pool(pickle.load(open(Q.OUT / "terms.pkl", "rb")))
    V = {r["name"]: r for r in pickle.load(open(OUT / "levels.pkl", "rb"))}
    R = [r for r in R if r["name"] in V]
    return R, [V[r["name"]] for r in R], S.likelihoods(R, "rhythm"), json.load(open(Q.OUT / "gate.json"))["rhythm"]["widen"]


class Fit:
    """Profile likelihood of the slope, in units of the loss at the upper tenth of D."""

    def __init__(self, L, design):
        self.g = pd.factorize(np.asarray(design))[0]
        ll = []
        for t in K.TAU:
            T = np.array([K.spread_out(l, t) for l in L])
            ll.append(sum(self._at(T[self.g == g], A_GRID[None]).sum(0).max() for g in np.unique(self.g)))
        self.tau = float(K.TAU[int(np.argmax(ll))])
        self.T = np.array([K.spread_out(l, self.tau) for l in L])

    @staticmethod
    def _at(T, th):
        """T (cohorts x TH) read at th (cohorts x n), linear between grid points."""
        x = (np.clip(th, K.TH[0], K.TH[-1] - 1e-9) - K.TH[0]) / (K.TH[1] - K.TH[0])
        i = x.astype(int)
        f = x - i
        r = np.arange(len(T))[:, None]
        return T[r, i] * (1 - f) + T[r, i + 1] * f

    def profile(self, d):
        """d: D over its upper tenth. -> log-likelihood over B_GRID, intercepts at their best."""
        out = np.zeros(len(B_GRID))
        for g in np.unique(self.g):
            k = self.g == g
            th = (A_GRID[None, :, None] + d[k][:, None, None] * B_GRID[None, None]).reshape(k.sum(), -1)
            out += self._at(self.T[k], np.broadcast_to(th, (k.sum(), th.shape[1]))).sum(0).reshape(len(A_GRID), len(B_GRID)).max(0)
        return out

    def read(self, d, widen):
        p = self.profile(d)
        b = B_GRID[p.argmax()]
        ok = B_GRID[p >= p.max() - (K.Z95 * widen) ** 2 / 2]
        z = np.sign(b) * np.sqrt(2 * max(p.max() - np.interp(0, B_GRID, p), 0))
        return dict(b=float(b), lower=float(ok.min()), upper=float(ok.max()), z=float(z))

    def exchanged(self, d, rng):
        e = d.copy()
        for g in np.unique(self.g):
            k = np.flatnonzero(self.g == g)
            e[k] = d[rng.permutation(k)]
        return e


def sets_ratio(V):
    """Level change of the clock genes over that of matched sets, every cohort on the scale of its own sets: (clock, 1,000 sets)."""
    m = np.array([v["sets"].mean() for v in V])
    ok = m > 0
    return float(np.mean([v["D2"] / a for v, a, o in zip(V, m, ok) if o])), np.mean([v["sets"] / a for v, a, o in zip(V, m, ok) if o], 0), int(ok.sum())


def main(stage):
    R, V, L, widen = load()
    D = np.sqrt(np.maximum([v["D2"] for v in V], 0))
    top = float(np.quantile(D, .9))
    F = Fit(L, [r["design"] for r in R])
    rng = np.random.default_rng([SEED, 3])
    if stage == "power":
        E = [F.exchanged(D / top, rng) for _ in range(400)]
        null = pd.DataFrame([F.read(e, widen) for e in E])
        crit = float(np.quantile(null.z, .05))
        T, found = F.T, {}
        for loss in (.8, .7):                                             # a loss at the upper tenth of D, planted
            z = []
            for e in E[:200]:
                F.T = np.array([np.interp(K.TH - np.log(loss) * x, K.TH, t) for t, x in zip(T, e)])
                z.append(F.read(e, widen)["z"])
            F.T, found[loss] = T, float(np.mean(np.array(z) <= crit))
        c, s, n = sets_ratio(V)
        out = dict(cohorts=len(R), pairs=int(sum(r["design"] == "pairs" for r in R)), tau=F.tau, D_median=float(np.median(D)), D_upper_tenth=top, slope_null_sd=float(null.b.std()), lower_limit_if_no_link=float(np.exp(null.lower.median())),
                   nothing_said_if_no_link=float(np.mean(null.lower > MARGIN)), found_20=found[.8], found_30=found[.7], sets_cohorts=n, sets_ratio_needed=float(np.quantile(s, .95)))
        json.dump(out, open(OUT / "level_power.json", "w"), indent=1)
        return print(json.dumps(out, indent=1))
    obs = F.read(D / top, widen)
    z = np.array([F.read(F.exchanged(D / top, rng), widen)["z"] for _ in range(N_PERM)])
    c, s, n = sets_ratio(V)
    changed = np.array([v["changed"] for v in V])
    rows = [dict(test="H622.3", what="size of the rhythm at the upper tenth of D against D = 0", estimate=np.exp(obs["b"]), lower=np.exp(obs["lower"]), upper=np.exp(obs["upper"]), p=(1 + np.sum(z <= obs["z"])) / (1 + N_PERM), cohorts=len(R)),
            dict(test="H622.4", what="level change of the clock genes over matched sets", estimate=c, lower=np.quantile(s, .05), upper=np.quantile(s, .95), p=(1 + np.sum(s >= c)) / (1 + len(s)), cohorts=n)]
    pd.DataFrame(rows).to_csv(OUT / "level_tests.csv", index=False)
    e = pd.read_csv(Q.OUT / "cohorts.csv").query("measure == 'size of the shared rhythm'").set_index("cohort")
    T = pd.DataFrame([dict(cohort=r["name"], disease=e.disease[r["name"]], design=r["design"], cases=v["n_case"], controls=v["n_control"], D=d, D2=v["D2"], sets_median=np.median(v["sets"]), sets_above=np.mean(v["sets"] >= v["D2"]), genes_changed=v["changed"] * len(v["genes"]),
                           genes=len(v["genes"]), matched_changed=v["changed_sets"].mean(), size=e.estimate[r["name"]], size_lower=e.lower[r["name"]], size_upper=e.upper[r["name"]]) for r, v, d in zip(R, V, D)])
    T.to_csv(OUT / "level_cohorts.csv", index=False)
    order, thirds = np.argsort(np.argsort(D)) * 3 // len(D), []
    for k, name in enumerate(("least changed", "middle", "most changed")):
        j = np.flatnonzero(order == k)
        lo = K.own_limits(K.disease(L[j], np.eye(len(K.TAU))[int(np.argmin(np.abs(K.TAU - F.tau)))]), widen)
        thirds.append(dict(third=name, cohorts=len(j), D=np.median(D[j]), genes_changed=np.mean(changed[j]), size=np.exp(lo[0]), lower=np.exp(lo[1]), upper=np.exp(lo[2])))
    pd.DataFrame(thirds).to_csv(OUT / "level_thirds.csv", index=False)
    pd.set_option("display.width", 220, "display.max_columns", 30)
    print(pd.DataFrame(rows).round(4).to_string(index=False), "\n", pd.DataFrame(thirds).round(3).to_string(index=False))
    print("cohorts with at least one clock gene at p < 0.05:", np.mean(T.genes_changed > 0).round(3), "| share of clock genes / matched genes at p < 0.05:", changed.mean().round(3), T.matched_changed.mean().round(3))


if __name__ == "__main__":
    main(sys.argv[1])
