"""A614 (registered in paper/docs/registered_experiments.md): genes that need the liver's own clock against genes the rest of the body drives, in people.

Score of a gene (mice only): share of its rhythm kept with a clock in the liver only, minus share kept without that clock (mean over studies, A612
mouse arms). The human liver's daily programme is read in two groups of genes, the outer thirds of the score: two groups of one sample share its
library, so their difference does not depend on it.

    python a614.py gate       # ../output/gate.json: does the human liver keep the mouse liver's programme; errors of the contrasts (values not shown)
    python a614.py score      # ../output/{tests,cohorts_disease,cohorts_tumour}.csv
"""
import json
import sys
import warnings
from pathlib import Path

HERE = Path(__file__).resolve()
EXP = HERE.parents[2]
sys.path[:0] = [str(HERE.parent), str(EXP / "A615_disease_programmes/scripts"), str(EXP / "A612_gene_atlas/scripts"), str(HERE.parents[3])]
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from statsmodels.stats.multitest import multipletests  # noqa: E402

import a615 as D  # noqa: E402
import atlas as T  # noqa: E402
import contexts as X  # noqa: E402
import mouse_agreement as M  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from common import clock_outputs as C  # noqa: E402
from common import gene_link as L  # noqa: E402

OUT, SEED, N, SPLITS = HERE.parents[1] / "output", 614, 2000, 10                       # splits of the donors into folds: one organ and few genes, so more than in A612


def mouse_score(fed=False):
    """gene -> need of the liver's own clock, z-scored within quarters of amplitude; wild-type rhythm (complex, hours against the clock)."""
    k, _, kind, W = M.table("Liver", snr=6)
    own, body = (k[[n for n in k if kind[n] == q]] for q in (M.OWN, M.BODY))
    s = (own.mean(axis=1) - body.mean(axis=1))[(own.notna().sum(axis=1) >= 2) & (body.notna().sum(axis=1) >= 2)]
    if fed:                                                                            # genes that night feeding alone keeps are left out
        f = k[[n for n in k if kind[n] == M.FED]].mean(axis=1).reindex(s.index)
        s = s[f < f.median()]
    q = pd.qcut(np.abs(W.b0).reindex(s.index), 4, labels=False)
    return s.groupby(q).transform(lambda v: v.rank(pct=True)), W.b0.reindex(s.index)


def to_human(b0, offset):
    """Mouse rhythms (against the mouse liver's clock, mouse waveform) in the frame of the human body's clock: angle between the two waveforms on their common
    genes, and the human liver's place against the body."""
    from clocksync.waveform import mouse
    a, b = ({g: w * np.exp(1j * p) for g, w, p in zip(x.genes, x.amp, x.psi)} for x in (mouse(), C.CLOCK))
    z = sum(np.conj(a[g]) * b[g] for g in a if g in b)
    return b0 * np.exp(1j * (np.angle(z) - offset))


def groups(genes, s):
    r = s.reindex(genes)
    return dict(own=(r > 2 / 3).to_numpy(), body=(r < 1 / 3).to_numpy())


class Split:
    """The liver's whole programme read apart in the two groups of genes, in a context and in the yardstick (persons left out of the learning)."""

    def __init__(self, Y, g):
        self.Y, self.g, self.o = Y, g, Y.organs.index("liver")
        self.P = {name: Y.P[:, 0, self.o, 2:3] * k for name, k in g.items()}            # folds x 1 x 2 x genes

    def kept(self, c, w):
        """group -> k (real, C = S k reference) in a context: draws of its persons; without each group of the yardstick's persons."""
        left, out = self.Y.left_out("liver"), {}
        for name, P in self.P.items():
            R = L.Reading(c, self.Y, "liver", programme=P)
            G = L.Reading(c, self.Y, "liver", programme=left.reshape(len(left), self.Y.groups, 3, *left.shape[-2:])[:, :, 2] * self.g[name])
            M, S, _ = R.moments(w)
            k = lambda ref, m, S: np.sum(S @ ref * m, (1, 2)) / np.sum((S @ ref) ** 2, (1, 2))      # noqa: E731
            out[name] = k(self.Y.read(R.g, R.P)[self.o][:, 0], M[:, 0], S), k(self.Y.read_groups(G.g, G.P)[self.o][:, 0], G.moments(w[:1])[0][0], S[:1])
        return out

    def arms(self, c, U, D_):
        """group -> equations for the real k of cases and of controls (`a615.arm_equations`)."""
        out = {}
        for name, P in self.P.items():
            R = L.Reading(c, self.Y, "liver", programme=P)
            ref = self.Y.read(R.g, R.P)[self.o][:, 0]
            out[name] = D.arm_equations(c, U, D_, [R.moments(u) for u in U], lambda S, ref=ref: (S @ ref).reshape(-1, 1, 1, 4), np.array([1 / R.e.var()]))
        return out


def k_arms(E):
    """k per group of genes over cohorts, for cases and for controls: [group -> draws] x 2."""
    k = {g: np.linalg.solve(sum(e[g][0] for e in E), sum(e[g][1] for e in E)[..., None])[..., 0] for g in E[0]}
    return [{g: v[:, a] for g, v in k.items()} for a in (0, 1)]


def mouse_in_human(Y, b0, n, rng):
    """Slope of the human liver (body's clock) on the mouse liver's programme, against states exchanged between donors."""
    t = next(i for i, o in enumerate(Y.organ) if o == "liver")
    y, h, f = Y.y[t], Y.h[t][0], Y.f[t]
    v = 1 / np.maximum(y.var(0), 1e-9)
    j = np.flatnonzero(Y.genes.isin(b0.index) & (y.var(0) > 0))
    b = b0.reindex(Y.genes[j]).to_numpy()
    e = y[:, j] @ (np.stack([b.real, b.imag]) * v[j]).T
    e = e - pd.DataFrame(e).groupby(f).transform("mean").to_numpy()
    stat = lambda q: float(np.sum((h[q] - h.mean(0)) * e))                             # noqa: E731
    null = np.array([stat(rng.permutation(len(h))) for _ in range(n)])
    return dict(genes=len(j), z=(stat(np.arange(len(h))) - null.mean()) / null.std(), p=(1 + np.sum(null >= stat(np.arange(len(h))))) / (n + 1))


def setup():
    warnings.filterwarnings("ignore")
    limit_threads(8)
    Z = T.load(groups=("icu", "slow"), elsewhere=False)
    return Z, T.yardsticks(Z["sudden"], Z["genes"], splits=SPLITS)


def deaths(Z, Ys, g, rng):
    """Intensive care and slow deaths: k of the two groups of genes (draws; the same persons for both)."""
    Rs, out = [Split(Y, g) for Y in Ys], {}
    for name in ("icu", "slow"):
        c, = T.contexts_of([t for t in Z[name] if t.organ == "liver"], Z["genes"])
        (w,), draws = L.person_weights([c], N, rng), L.Draws(N, T.GROUPS, len(Ys), rng)
        k = [R.kept(c, w) for R in Rs]
        out[name] = ({q: draws(*(np.stack([x[q][i] for x in k]) for i in (0, 1))) for q in g}, len(c.person))
    return out


def gate():
    """Values stay hidden: only the test of the mouse programme in the human liver and the errors of the two contrasts are kept."""
    Z, Ys = setup()
    rng, Y = np.random.default_rng(SEED), Ys[0]
    s, b0 = mouse_score()
    g = groups(Y.genes, s)
    used = np.any(Y.P[:, 0, Y.organs.index("liver"), 2] != 0, 1).mean(0)               # share of the folds that hold a gene
    m = mouse_in_human(Y, to_human(b0, Z["offset"]["liver"]), N, rng)
    k = deaths(Z, Ys, g, rng)["icu"][0]
    r, _ = cohorts_ratio(Z, Y, g)
    out = dict(mouse_in_human=m, genes={q: int(v.sum()) for q, v in g.items()}, genes_in_programme={q: round(float(used[v].sum()), 1) for q, v in g.items()},
               se_intensive_care=float(np.std((k["body"] - k["own"])[1:])), se_log_disease=r["se"], cohorts=r["cohorts"])
    out["H614.1"] = bool(m["p"] < .05 and 2.8 * out["se_intensive_care"] <= .5)
    out["H614.2"] = bool(m["p"] < .05 and 2.8 * out["se_log_disease"] <= np.log(2))
    json.dump(out, open(OUT / "gate.json", "w"), indent=1)
    print(json.dumps(out, indent=1))


def cohorts_ratio(Z, Y, g, cancer=False):
    """Liver cohorts: k of the two groups of genes in cases and in controls (own clock of the sample), pooled; labels exchanged and persons resampled."""
    E, rows = [], []
    R = Split(Y, g)
    for c0 in D.contrasts(["liver"], cancer):
        h = D.cohort(c0)
        if h is None:
            continue
        h.clean(Z["genes"])
        c = D.read_clock(h, C.CLOCK, Z["offset"]["liver"])
        if not D.readable(c, h):
            continue
        E.append(R.arms(c, *D.draws(h, N, [SEED, len(E)])))
        one = k_arms(E[-1:])
        rows.append(dict(name=h.name, cls=h.cls, cases=int(h.case.sum()), controls=int((~h.case).sum()), **{f"{a}_{k}": one[i][k][0] for i, a in enumerate(("case", "control")) for k in ("own", "body")}))
    if not E:
        return None, None
    k = k_arms(E)
    r = {q: np.log(np.maximum(k[0][q], .05) / np.maximum(k[1][q], .05)) for q in ("own", "body")}
    d = r["own"] - r["body"]
    ci = lambda v: np.exp(L.interval(v[:N + 1]))                                       # noqa: E731
    out = dict(cohorts=len(E), cases=int(sum(q["cases"] for q in rows)), controls=int(sum(q["controls"] for q in rows)))
    for q in ("own", "body"):
        out |= {f"ratio_{q}": np.exp(r[q][0]), f"ratio_{q}_lo": ci(r[q])[0], f"ratio_{q}_hi": ci(r[q])[1]}
    return out | dict(own_over_body=np.exp(d[0]), lo=ci(d)[0], hi=ci(d)[1], p=(1 + np.sum(d[N + 1:] <= d[0])) / (N + 1), se=float(np.std(d[1:N + 1]))), pd.DataFrame(rows)


def score():
    gate_ = json.load(open(OUT / "gate.json"))
    if not (gate_["H614.1"] or gate_["H614.2"]):
        raise SystemExit("gate failed: not scored")
    Z, Ys = setup()
    out, rng, (s, _), Y = [], np.random.default_rng([SEED, 9]), mouse_score(), Ys[0]
    g, q, fed = groups(Y.genes, s), L.interval, groups(Y.genes, mouse_score(fed=True)[0])

    def row(test, what, k, n):
        d = k["body"] - k["own"]
        return dict(test=test, what=what, n=n, own=k["own"][0], own_lo=q(k["own"])[0], own_hi=q(k["own"])[1], body=k["body"][0], body_lo=q(k["body"])[0], body_hi=q(k["body"])[1], difference=d[0], lo=q(d)[0], hi=q(d)[1], p=(1 + np.sum(d[0] + d[1:] - np.median(d[1:]) >= 0)) / len(d))
    k = deaths(Z, Ys, g, rng)
    out += [row("H614.1", "liver, intensive care", *k["icu"]), row("shown", "liver, slow deaths", *k["slow"]), row("shown", "liver, intensive care, without genes that night feeding keeps", *deaths(Z, Ys, fed, rng)["icu"])]
    for test, what, cancer in (("H614.2", "liver disease", False), ("shown", "liver tumours", True)):
        r, per = cohorts_ratio(Z, Y, g, cancer)
        if r is not None:
            out.append(dict(test=test, what=what, **r))
            per.to_csv(OUT / f"cohorts_{'tumour' if cancer else 'disease'}.csv", index=False)
    t = pd.DataFrame(out)
    t["gate"] = t.test.map(gate_)
    h = t.test.str.startswith("H") & (t.gate == True)                                  # noqa: E712
    t.loc[h, "p_holm"] = multipletests(t[h].p, method="holm")[1]
    t["passed"] = t.p_holm < .05
    t.to_csv(OUT / "tests.csv", index=False)
    pd.set_option("display.width", 260, "display.max_columns", 20)
    print(t.round(3).T.to_string())


if __name__ == "__main__":
    dict(gate=gate, score=score)[sys.argv[1]]()
