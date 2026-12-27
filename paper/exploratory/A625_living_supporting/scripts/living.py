"""A625: do genes made by supporting cells have in living people the hours that the same kind of cell has in other organs of sudden deaths?

    python living.py --power [--runs 200]      # planted programmes on exchanged hours (no real link read); ../output/power.csv
    python living.py                           # scoring; ../output/{tests,sets,genes}.csv

Reference: slopes of a gene on the body's clock (A624's panel: sudden deaths, clock read in the donor's other organs) in GTEx tissues of OTHER organs than the
living tissue's where the cell type makes >= 0.6 of the mRNA; inverse-variance mean, shrunk by its noise. Living: slope on the tissue's own clock at the
recorded hour (`contexts.timed`), every volunteer against their own mean. T = sum over sets and genes of reference . living / variance of the living slope.
Null: hours exchanged among the samples of each volunteer (the same exchange at two skin sites of one person)."""
import argparse
import sys
import warnings
from pathlib import Path

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parents[2] / "A624_makers/scripts"), str(HERE.parents[2] / "A612_gene_atlas/scripts"), str(HERE.parents[3])]
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import contexts as X  # noqa: E402
import daily as D  # noqa: E402
import power624 as Q  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from clocksync.genes import canonical  # noqa: E402
from common import clock_outputs as C  # noqa: E402
from common import gene_link as L  # noqa: E402
from atlas import BMAL1  # noqa: E402

OUT = HERE.parents[1] / "output"
CELLS, MAKES = ["fibroblast", "endothelium", "smooth muscle"], .6
MAP = dict(skin="Skin - Not Sun Exposed (Suprapubic)", muscle="Muscle - Skeletal", fat="Adipose - Subcutaneous")
PERSONS = {"skin_photoexposed_gse326530|photoexposed": "gse326530", "skin_photoexposed_gse326530|photoprotected": "gse326530"}   # one group of volunteers, two sites


class Set:
    """One living data set: samples x genes without the volunteers' means; hours can be exchanged within volunteers."""

    def __init__(self, t: L.Tissue):
        self.name, self.organ, self.people = t.name, t.organ, PERSONS.get(t.name, t.name)
        Y = t.Y.copy()
        Y.columns = [canonical(c) for c in Y.columns]
        Y = Y.loc[:, ~Y.columns.duplicated() & ~Y.columns.isin(C.EXCLUDED)]
        self.c = L.Context(L.Tissue(t.name, t.organ, t.person, Y, t.states, t.design, 0, t.info), None)
        self.state, self.person, self.genes = np.asarray(t.states[0][0]), np.asarray(t.person).astype(str), self.c.genes
        self.turn = np.round(np.angle(self.state / t.info["clock"]) % (2 * np.pi), 4)     # hour of the day as an angle

    def exchange(self, seed):
        """State of every sample with the hours of each volunteer exchanged; one seed gives one exchange per person, whatever the site."""
        s = self.state.copy()
        for p in np.unique(self.person):
            j = np.flatnonzero(self.person == p)
            j = j[np.argsort(self.turn[j], kind="stable")]
            r = np.random.default_rng([seed, abs(hash_(self.people + p)) % 2**31])
            s[j] = s[j[r.permutation(len(j))]]
        return s

    def slopes(self, state=None, plant=None, keep=None):
        """(slopes 2 x genes, variance over both axes). `plant`: (true state, 2 x genes)."""
        k = np.ones(len(self.person), bool) if keep is None else keep
        h = self.c.h[0] if state is None else self.c.project(state)
        y = self.c.y.astype(float) if plant is None else self.c.y + self.c.project(plant[0]) @ plant[1]
        h, y = h[k], y[k]
        S = h.T @ h - self.c.q[k].sum() * self.c.noise[0]
        raw, hy, Si = np.linalg.inv(h.T @ h), h.T @ y, np.linalg.inv(S)
        fit = np.einsum("ag,ab,bg->g", hy, raw, hy)
        n = k.sum() - len(np.unique(self.person[k])) - 2
        v = np.maximum((y**2).sum(0) - fit, 1e-9) / max(n, 1)
        return Si @ hy, v * np.trace(Si @ (h.T @ h) @ Si)


def hash_(s):
    h = 0
    for ch in s:
        h = (h * 131 + ord(ch)) % (2**31 - 1)
    return h


def reference(P, organ, cell, genes, folds=None, others=False):
    """(2 x genes slopes from other organs, noise over both axes, number of tissues), genes made there mainly by `cell` (`others`: made there by other cells,
    the share of `cell` below 0.1); zero where none."""
    num, den, n = np.zeros((2, len(genes))), np.zeros(len(genes)), np.zeros(len(genes), int)
    k = P.cells(folds)
    for i, t in enumerate(P.names):
        if P.organ[i] == organ or cell not in P.atlas.common[t]:
            continue
        share = P.atlas.common[t][cell].reindex(P.genes[i])
        made = (share < .1).to_numpy() if others else share.fillna(0).to_numpy() >= MAKES
        b, _, S, v = P.beta(i, k)
        Si = np.linalg.inv(S)
        noise = v * np.trace(Si @ P.hh[i][k].sum(0) @ Si)
        at = genes.get_indexer(P.genes[i])
        j = made & (at >= 0)
        num[:, at[j]] += b[:, j] / noise[j]
        den[at[j]] += 1 / noise[j]
        n[at[j]] += 1
    ok = n > 0
    out, var = np.zeros_like(num), np.full(len(genes), np.inf)
    out[:, ok], var[ok] = num[:, ok] / den[ok], 1 / den[ok]
    return out, var, n


def shrink(b, var):
    m = np.sum(b**2, 0)
    return b * np.where(m > 0, np.clip(1 - var / np.maximum(m, 1e-12), 0, 1), 0)


def plan(P, sets, folds=None):
    """Per set and cell type: genes (columns of the set) the cell type makes there and in another organ, with their shrunk reference slopes."""
    out = {}
    for s in sets:
        here = P.atlas.common[MAP[s.organ]]
        for c in CELLS:
            if c not in here:
                continue
            made = here[c].reindex(s.genes).fillna(0).to_numpy() >= MAKES
            b, var, n = reference(P, s.organ, c, s.genes, folds)
            j = np.flatnonzero(made & (n > 0))
            if len(j) >= 5:
                out[s.name, c] = j, shrink(b[:, j], var[j]), n[j]
    return out


def compare(P, sets):
    """Post hoc: genes that the cell type makes in the living tissue, with a reference from organs where the same kind of cell makes them and one from organs
    where other cells do: share kept of either, their difference, errors from volunteers left out one by one."""
    same, other = {}, {}
    for s in sets:
        here = P.atlas.common[MAP[s.organ]]
        for c in (c for c in CELLS if c in here):
            made = here[c].reindex(s.genes).fillna(0).to_numpy() >= MAKES
            (b, v, n), (b2, v2, n2) = reference(P, s.organ, c, s.genes), reference(P, s.organ, c, s.genes, others=True)
            j = np.flatnonzero(made & (n > 0) & (n2 > 0))
            if len(j) >= 5:
                same[s.name, c], other[s.name, c] = (j, shrink(b[:, j], v[j]), n[j]), (j, shrink(b2[:, j], v2[j]), n2[j])
    f = lambda keep=None: {c: np.array([np.real(evidence(sets, u, keep=keep)[1][c]) for u in (same, other)]) for c in CELLS}      # noqa: E731
    full, var = f(), {c: np.zeros(3) for c in CELLS}
    for g in dict.fromkeys(s.people for s in sets):
        who = sorted(set(np.concatenate([s.person for s in sets if s.people == g])))
        k = [f({s.name: (s.person != w) | (s.people != g) for s in sets}) for w in who]
        for c in CELLS:
            v = np.array([[*x[c], x[c][0] - x[c][1]] for x in k])
            var[c] += (len(v) - 1) / len(v) * np.sum((v - v.mean(0)) ** 2, 0)
    return pd.DataFrame([dict(cell=c, genes=len(set().union(*[set(s.genes[same[s.name, c][0]]) for s in sets if (s.name, c) in same])), same_cells=full[c][0], same_se=np.sqrt(var[c][0]), other_cells=full[c][1], other_se=np.sqrt(var[c][1]),
                              difference=full[c][0] - full[c][1], difference_se=np.sqrt(var[c][2])) for c in CELLS])


def evidence(sets, use, seeds=None, plant=None, keep=None):
    """Per cell type T (one-sided evidence) and, for the size, complex kept share K = sum conj(ref) living / sum |ref|^2 (weights 1 / variance)."""
    T, num, den, by = {c: 0.0 for c in CELLS}, {c: 0j for c in CELLS}, {c: 0.0 for c in CELLS}, {}
    for s in sets:
        state = None if seeds is None else s.exchange(seeds)
        b, v = s.slopes(state, None if plant is None else plant[s.name], None if keep is None else keep[s.name])
        for c in CELLS:
            if (s.name, c) not in use:
                continue
            j, r, _ = use[s.name, c]
            w = 1 / v[j]
            z = np.sum(w * (r[0] - 1j * r[1]) * (b[0, j] + 1j * b[1, j]))
            d = np.sum(w * np.sum(r**2, 0))
            T[c] += z.real
            num[c] += z
            den[c] += d
            by[s.name, c] = z / d if d > 0 else np.nan
    return pd.Series(T), {c: num[c] / den[c] if den[c] else np.nan for c in CELLS}, by


def setup():
    A = D.Atlas()
    T = [t for t in X.organs(X.meta(), "sudden", least=50, hours=False) if t.info["tissue"] in A.share]
    P = D.Panel(T, A)
    living = [Set(t) for t in X.human([x for x in X.LIVING if "epidermis" not in x[0]], "living")] + [Set(D.Layers.wu()["dermis"])]
    return P, living


def holm(p):
    return Q.holm_(p)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--power", action="store_true")
    ap.add_argument("--compare", action="store_true", help="post hoc: reference from the same cells against reference from other cells")
    ap.add_argument("--runs", type=int, default=200)
    ap.add_argument("--null", type=int, default=5000)
    a = ap.parse_args()
    warnings.filterwarnings("ignore")
    limit_threads(4)
    OUT.mkdir(parents=True, exist_ok=True)
    P, sets = setup()
    use = plan(P, sets)
    print(pd.Series({f"{k[0]} | {k[1]}": f"{len(v[0])} genes, {int((np.sum(v[1]**2, 0) > 0).sum())} with a reference rhythm, {np.median(v[2]):.0f} tissues" for k, v in use.items()}).to_string(), flush=True)
    if a.compare:
        r = compare(P, sets)
        r.to_csv(OUT / "posthoc_compare.csv", index=False)
        print(r.round(3).to_string(index=False))
        sys.exit()
    if a.power:
        # truth from folds 0 and 1 of the donors, reference from the others: the reference is noisier than in the scoring
        truth, ref, rows = plan(P, sets, [0, 1]), plan(P, sets, [2, 3, 4]), []
        null = pd.DataFrame([evidence(sets, ref, 10_000_000 + r)[0] for r in range(1000)])
        for kept in (0.0, .3, .5, .75):
            for r in range(a.runs):
                plants, states = {}, {}
                for s in sets:
                    st, b = s.exchange(20_000_000 + r), np.zeros((2, len(s.genes)))
                    for c in CELLS:
                        if (s.name, c) in truth and kept:
                            j, x, _ = truth[s.name, c]
                            b[:, j] = kept * x
                    plants[s.name], states[s.name] = (st, b), st
                T = pd.Series({c: 0.0 for c in CELLS})
                for s in sets:
                    b, v = s.slopes(states[s.name], plants[s.name])
                    for c in CELLS:
                        if (s.name, c) in ref:
                            j, x, _ = ref[s.name, c]
                            T[c] += np.sum(np.sum(x * b[:, j], 0) / v[j])
                p = np.array([(1 + (null[c] >= T[c]).sum()) / (len(null) + 1) for c in CELLS])
                rows += [dict(kept=kept, run=r, cell=c, p=p[n], called=bool(q < .05)) for n, (c, q) in enumerate(zip(CELLS, holm(p)))]
        r = pd.DataFrame(rows)
        r.to_csv(OUT / "power.csv", index=False)
        print(r.groupby(["cell", "kept"]).called.mean().unstack().round(3).to_string())
        sys.exit()
    T, K, by = evidence(sets, use)
    null = pd.DataFrame([evidence(sets, use, r)[0] for r in range(a.null)])
    p = np.array([(1 + (null[c] >= T[c]).sum()) / (a.null + 1) for c in CELLS])
    # error of the size: volunteers left out one by one, group by group
    J = {c: 0.0 for c in CELLS}
    ang = {c: 0.0 for c in CELLS}
    for g in dict.fromkeys(s.people for s in sets):
        who = sorted(set(np.concatenate([s.person for s in sets if s.people == g])))
        k = [evidence(sets, use, keep={s.name: (s.person != w) | (s.people != g) for s in sets})[1] for w in who]
        for c in CELLS:
            v = np.array([x[c] for x in k])
            if np.isfinite(v).all():
                J[c] += (len(v) - 1) / len(v) * np.sum((v.real - v.real.mean()) ** 2)
                h = np.angle(v / v.mean()) * 12 / np.pi
                ang[c] += (len(v) - 1) / len(v) * np.sum((h - h.mean()) ** 2)
    names = {s.name: s for s in sets}
    rows = []
    for n, c in enumerate(CELLS):
        g = set().union(*[set(names[k[0]].genes[v[0]]) for k, v in use.items() if k[1] == c])
        rows.append(dict(cell=c, z=(T[c] - null[c].mean()) / null[c].std(), p=p[n], holm=holm(p)[n], sets=sum(k[1] == c for k in use), genes=len(g), kept=np.real(K[c]), se=np.sqrt(J[c]), later_h=np.angle(K[c]) * 12 / np.pi, later_se=np.sqrt(ang[c])))
    t = pd.DataFrame(rows)
    t.to_csv(OUT / "tests.csv", index=False)
    pd.DataFrame([dict(set=k[0], cell=k[1], genes=len(use[k][0]), kept=np.real(v), hours_apart=np.angle(v) * 12 / np.pi) for k, v in by.items()]).to_csv(OUT / "sets.csv", index=False)
    g = []
    for s in sets:
        b, v = s.slopes()
        for c in CELLS:
            if (s.name, c) in use:
                j, r, n = use[s.name, c]
                f = lambda x: (np.angle(x[0] + 1j * x[1]) - BMAL1) * 12 / np.pi % 24      # noqa: E731
                g.append(pd.DataFrame(dict(set=s.name, cell=c, gene=s.genes[j], tissues=n, ref_size=np.sqrt(np.sum(r**2, 0)), ref_hour=f(r), living_size=np.sqrt(np.sum(b[:, j] ** 2, 0)), living_hour=f(b[:, j]), chi=np.sum(b[:, j] ** 2, 0) / v[j] * 2)))
    pd.concat(g).to_csv(OUT / "genes.csv", index=False)
    print(t.round(4).to_string(index=False), "\n", pd.read_csv(OUT / "sets.csv").round(2).to_string(index=False))
