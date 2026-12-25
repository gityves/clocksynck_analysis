"""A617, block 2: the hour of the plaque's clock against uninvolved skin of the same visit (estimator of A347: angle of the noise-corrected complex
correlation of the two states of a patient; < 0: the plaque is late).

    python delay617.py power        # ../output/delay_power.csv: spread under exchanged labels, smallest shift found; no observed value
    python delay617.py score        # ../output/delay.csv, delay_companions.csv
H617.4: PSORT before treatment, plaques late on the core loop and on 14 genes (tissue labels exchanged within patients).
H617.5: after treatment, offset of cleared minus still inflamed plaques above 0 on the core loop (outcomes exchanged within series)."""
import argparse
import json
import sys
import warnings

import a617 as M
import numpy as np
import pandas as pd

sys.path.append(str(M.EXP / "A347_inflamed_skin/scripts"))
import a347 as G  # noqa: E402

OUT, N, SETS, FAMILIES = M.OUT, 10000, 200, ("matched", "responsive")
CORE, ALL14 = "core", "14"


def expression(s):
    """Samples x genes of a series (natural log, or counts with their depth), counts or not."""
    x, kind = pd.read_parquet(M.ROOT / s.bundle / "expr.parquet"), json.loads((M.ROOT / s.bundle / "bundle.json").read_text())["kind"]
    x.index = x.index.astype(str)
    x = x.loc[:, ~x.columns.duplicated()]
    if kind == "counts":
        return x.assign(depth=x.sum(axis=1)), True
    return (np.log(x + 1) if kind == "tpm" else x * np.log(2)), False


class Visit:
    """Plaque and uninvolved skin of the same visit, patients of one series with both."""

    def __init__(self, s, x, counts, when, patients=None):
        t = s.t if patients is None else s.t.loc[patients]
        t = t[[f"plaque_{when}", f"uninvolved_{when}", "outcome"]].dropna()
        self.name, self.counts, self.patients = s.name, counts, t.index
        self.plaque, self.uninvolved = (x.loc[t[f"{k}_{when}"]].reset_index(drop=True) for k in ("plaque", "uninvolved"))
        self.cleared = t.outcome.eq("cleared").to_numpy()
        self.known = t.outcome.ne("").to_numpy()

    def pairs(self, wave):
        g = [v for v in wave.genes if v in self.plaque and self.plaque[v].notna().all() and self.uninvolved[v].notna().all()]
        return G.complex_pairs(self.plaque, self.uninvolved, self.counts, wave if len(g) == len(wave.genes) else wave.drop([v for v in wave.genes if v not in g]))

    def levels(self):
        v = self.uninvolved.drop(columns="depth", errors="ignore")
        return np.log((v.div(self.uninvolved.depth, axis=0) * 1e6 + 1)).mean() if self.counts else v.mean()


def correlation(p, W):
    """Noise-corrected complex correlation of plaque and uninvolved states, patients weighted (draws x patients), centred with the same weights."""
    a, va, b, vb = p
    k = W.sum(1)
    ma, mb = (W @ a) / k, (W @ b) / k
    ea = (W @ (abs(a) ** 2) - k * abs(ma) ** 2) / (k - 1) - (W @ va) / k
    eb = (W @ (abs(b) ** 2) - k * abs(mb) ** 2) / (k - 1) - (W @ vb) / k
    return (W @ (a * np.conj(b)) - k * ma * np.conj(mb)) / (k - 1) / np.sqrt(np.maximum(ea, 1e-12) * np.maximum(eb, 1e-12))


def pooled(P, W):
    """Angle [h] of the sum over series, each weighted by its patients. P: pairs, W: weights, per series."""
    return np.angle(sum(w.sum(1) * correlation(p, w) for p, w in zip(P, W))) * 12 / np.pi


def late(P, n, seed):
    """Offset of plaques, and with the two tissues of patients exchanged: observed, null."""
    rng, z = np.random.default_rng([M.SEED, 4, seed]), 0
    for p in P:
        X = np.r_[np.zeros((1, len(p[0])), bool), rng.random((n, len(p[0]))) < .5]
        z = z + len(p[0]) * G.ccorr_draws(*p, X)
    v = np.angle(z) * 12 / np.pi
    return v[0], v[1:]


def between(P, cleared, n, seed):
    """Offset of cleared minus still inflamed plaques: observed, and outcomes exchanged between the patients of a series."""
    rng = np.random.default_rng([M.SEED, 5, seed])
    L_ = [np.r_[c[None], rng.permuted(np.tile(c, (n, 1)), axis=1)].astype(float) for c in cleared]
    v = G.wrap(pooled(P, L_) - pooled(P, [1 - x for x in L_]))
    return v[0], v[1:]


def resampled(P, group, n, seed):
    """Weights of patients drawn again within series, only those of `group`; row 0: all of them once."""
    rng = np.random.default_rng([M.SEED, 6, seed])
    return [np.r_[g[None].astype(float), (lambda i, W: (np.put_along_axis(W, np.broadcast_to(i, (n, len(i))), rng.multinomial(len(i), np.ones(len(i)) / len(i), size=n), 1), W)[1])(np.flatnonzero(g), np.zeros((n, len(g))))] for g in group]


def interval(v, level=.95):
    """Percentiles of the resampled angles around the observed one."""
    d = v[0] + G.wrap(v[1:] - v[0])
    return np.quantile(d, [(1 - level) / 2, (1 + level) / 2])


def shuffled(v, rng):
    """Dry run: the two tissues of patients exchanged at random, outcomes exchanged between patients."""
    x = rng.random(len(v.cleared)) < .5
    a, b = v.plaque.copy(), v.uninvolved.copy()
    a.iloc[x], b.iloc[x] = v.uninvolved.iloc[x].to_numpy(), v.plaque.iloc[x].to_numpy()
    v.plaque, v.uninvolved, v.cleared = a, b, rng.permutation(v.cleared)
    return v


def load():
    """Visits: PSORT before; after treatment, series with uninvolved skin at both visits; the same cleared patients before."""
    S = [s for s in M.series() if (s.t.uninvolved_after.notna() & s.t.outcome.ne("")).sum() >= 8]
    X_ = {s.name: expression(s) for s in S}
    after = [Visit(s, *X_[s.name], "after", s.t.index[s.t.outcome.ne("")]) for s in S]
    both = [s.t.index[s.t[["plaque_before", "uninvolved_before", "plaque_after", "uninvolved_after"]].notna().all(axis=1) & s.t.outcome.ne("")] for s in S]
    return dict(before=[Visit(s, *X_[s.name], "before") for s in S if s.bundle == M.PSORT], after=after, both_before=[Visit(s, *X_[s.name], "before", i) for s, i in zip(S, both)], both_after=[Visit(s, *X_[s.name], "after", i) for s, i in zip(S, both)],
                psort=[s.bundle == M.PSORT for s in S])


def power():
    V, rows = load(), []
    for ro, wave in G.READOUTS.items():
        P = [v.pairs(wave) for v in V["before"]]
        _, z = late(P, N, 0)
        rows.append(dict(test="H617.4", readout=ro, series=len(P), patients=sum(len(p[0]) for p in P), sd_h=G.sd0(z)))
        for name, keep in (("all four", [True] * len(V["after"])), ("PSORT", V["psort"])):
            v = [x for x, k in zip(V["after"], keep) if k]
            _, z = between([x.pairs(wave) for x in v], [x.cleared for x in v], N, 0)
            rows.append(dict(test="H617.5", readout=ro, set=name, series=len(v), patients=sum(len(x.cleared) for x in v), cleared=int(sum(x.cleared.sum() for x in v)), sd_h=G.sd0(z)))
    t = pd.DataFrame(rows)
    t["found_h"] = 2.49 * t.sd_h
    t["gate"] = t.found_h <= 1
    t.to_csv(OUT / "delay_power.csv", index=False)
    print(t.round(3).to_string(index=False))


def companions(visits, statistic, wave14, core, seed):
    """The same statistic for gene sets that carry the clock's amplitudes and hours: family -> values."""
    out = {}
    for f, family in enumerate(FAMILIES):
        rng = np.random.default_rng([M.SEED, 10 + f, seed])
        per = [G.P.pseudo_waveforms(v.levels(), SETS, rng, wave14, family) for v in visits]
        out[family] = np.array([statistic([v.pairs(G.C.restrict(w[j], base=wave14) if core else w[j]) for v, w in zip(visits, per)]) for j in range(SETS)])
    return out


def score(dry=False):
    global SETS
    V, rows, comp, to = load(), [], [], OUT / "dry" if dry else OUT
    if dry:
        rng, SETS = np.random.default_rng(99), 10
        for k in ("before", "after", "both_before", "both_after"):
            V[k] = [shuffled(v, rng) for v in V[k]]
        for a, b in zip(V["both_before"], V["both_after"]):
            b.cleared = a.cleared
        to.mkdir(exist_ok=True)
    psort = [v for v, k in zip(V["after"], V["psort"]) if k]
    for ro, wave in G.READOUTS.items():
        P = [v.pairs(wave) for v in V["before"]]
        o, z = late(P, N, 0)
        lo, hi = interval(pooled(P, resampled(P, [np.ones(len(p[0]), bool) for p in P], 2000, 0)))
        rows.append(dict(test="H617.4", readout=ro, set="PSORT, plaques before treatment", patients=sum(len(p[0]) for p in P), offset_h=o, lo=lo, hi=hi, p=(1 + np.sum(z <= o)) / (N + 1)))
        q = companions(V["before"], lambda p: late(p, 1, 0)[0], G.WF14, ro == CORE, 4)
        rows[-1] |= {f"sets_as_late_{k}": float(np.mean(v <= o)) for k, v in q.items()}
        comp += [dict(test="H617.4", readout=ro, family=k, offset_h=x) for k, v in q.items() for x in v]
        for name, visits in (("all four series", V["after"]), ("PSORT alone", psort), ("the two earlier trials", [v for v in V["after"] if v not in psort])):
            P, c = [v.pairs(wave) for v in visits], [v.cleared for v in visits]
            d, z = between(P, c, N, 0)
            a, b = (pooled(P, resampled(P, g, 2000, i)) for i, g in enumerate((c, [~x for x in c])))
            for what, v, k in (("cleared, after", a, c), ("still inflamed, after", b, [~x for x in c])):
                lo, hi = interval(v)
                rows.append(dict(test="shown", readout=ro, set=f"{name}: {what}", patients=int(sum(x.sum() for x in k)), offset_h=v[0], lo=lo, hi=hi))
            lo, hi = interval(G.wrap(a - b))
            rows.append(dict(test="H617.5", readout=ro, set=f"{name}: cleared minus still inflamed", patients=int(sum(len(x) for x in c)), offset_h=d, lo=lo, hi=hi, p=(1 + np.sum(z >= d)) / (N + 1)))
            if name == "all four series":
                q = companions(visits, lambda p, c=c: between(p, c, 1, 0)[0], G.WF14, ro == CORE, 5)
                rows[-1] |= {f"sets_as_early_{k}": float(np.mean(v >= d)) for k, v in q.items()}
                comp += [dict(test="H617.5", readout=ro, family=k, offset_h=x) for k, v in q.items() for x in v]
        for name, keep in (("all four series", [True] * len(V["psort"])), ("PSORT alone", V["psort"])):              # H601.4: the same patients at both visits
            for outcome in (True, False):
                b, a = ([v for v, k in zip(V[f"both_{w}"], keep) if k] for w in ("before", "after"))
                g = [v.cleared == outcome for v in b]
                W = resampled(b, g, 5000, 7 + outcome)
                x, y = pooled([v.pairs(wave) for v in b], W), pooled([v.pairs(wave) for v in a], W)
                lo, hi = interval(G.wrap(y - x))
                half = interval(y - x / 2, .90)[0]
                rows.append(dict(test="H601.4" if outcome else "shown", readout=ro, set=f"{name}: {'cleared' if outcome else 'still inflamed'}, after minus before", patients=int(sum(k.sum() for k in g)), before_h=x[0], after_h=y[0], offset_h=G.wrap(y[0] - x[0]), lo=lo, hi=hi,
                                 less_than_half_left=bool(half > 0)))
        M.D.log(ro, "done")
    t = pd.DataFrame(rows)
    t.to_csv(to / "delay.csv", index=False)
    pd.DataFrame(comp).to_csv(to / "delay_companions.csv", index=False)
    pd.set_option("display.width", 250, "display.max_columns", 30, "display.max_colwidth", 60)
    print(t.round(3).to_string(index=False))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=("power", "score"))
    ap.add_argument("--dry", action="store_true", help="score: tissues and outcomes exchanged at random, output/dry")
    a = ap.parse_args()
    warnings.filterwarnings("ignore")
    M.limit_threads(4)
    power() if a.stage == "power" else score(a.dry)
