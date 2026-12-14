"""A490 (registered in paper/docs/registered_experiments.md, "A490"): is the cancer cells' shared clock-plane state
bounded in amplitude, as an oscillation seen at spread phases, or Gaussian-like, as a factor with clock loadings?

Per cancer, on the A486 half-split pseudobulks: zA, zB = residualised 14-gene clock-plane states of the two halves;
w = zA conj(zB). With half noise independent and circular, E[Re w] = E|z|^2 and E[Re w^2] = E|z|^4 (no noise bias).
Pooled kurtosis kappa = sum_c n_c mean(Re w^2) / sum_c n_c mean(Re w)^2 (a mixture of scales across cancers does not
move it): ring 1, isotropic Gaussian 2, one-axis Gaussian 3. Elongation eps = |sum_c n_c mean(zA zB)| / sum_c n_c
mean(Re w) (0 isotropic, 1 one axis; descriptive, the A446 question).

    paper/common/run.sh .../a490.py --stage power --reps 100 --jobs 6   -> output/a490/power/
    paper/common/run.sh .../a490.py --stage score [--check]             -> output/a490/{score,check}/
"""
from __future__ import annotations

import argparse
import time
import warnings
from multiprocessing import Pool

import numpy as np
import pandas as pd

import a486 as S
from clocksync.config import limit_threads
from clocksync.paired import projector
from clocksync.simulate import thin_clock

SEED = 490
OUT = S.OUT / "a490"
BASE = S.BASE
SCEN = ("U", "A", "V", "G2", "G1")  # ring uniform; arc 8 h; ring with variable amplitude; Gaussian 2-D; one axis
RS = (0.5, 1.0)


def states(h: S.Halves, cA, cB):
    g = list(BASE.genes)
    L = projector(pd.DataFrame(cA + cB, columns=g), BASE, counts=True)
    yA, yB = h.y(cA, cB)
    a, b = yA @ L.T, yB @ L.T
    return a[:, 0] + 1j * a[:, 1], b[:, 0] + 1j * b[:, 1]


def moments(zA, zB):
    w = zA * np.conj(zB)
    return dict(m2=float(np.mean(w.real)), m4=float(np.mean((w ** 2).real)), e2=complex(np.mean(zA * zB)))


def pool(parts, n):
    n = np.asarray(n, float)
    m2 = np.array([p["m2"] for p in parts])
    m4 = np.array([p["m4"] for p in parts])
    e2 = np.array([p["e2"] for p in parts])
    return dict(kappa=float((n * m4).sum() / (n * m2 ** 2).sum()), eps=float(abs((n * e2).sum()) / (n * m2).sum()),
                m2=float((n * m2).sum() / n.sum()))


def draw_state(kind, n, rng):
    if kind == "U":
        m = np.exp(1j * rng.uniform(0, 2 * np.pi, n))
    elif kind == "A":
        m = np.exp(1j * (rng.uniform(0, 2 * np.pi) + rng.uniform(0, 2 * np.pi / 3, n)))
    elif kind == "V":
        a = np.exp(0.5 * rng.normal(size=n))
        m = a / np.sqrt(np.exp(0.5)) * np.exp(1j * rng.uniform(0, 2 * np.pi, n))
    elif kind == "G2":
        m = (rng.normal(size=n) + 1j * rng.normal(size=n)) / np.sqrt(2)
    else:
        m = rng.normal(size=n) * np.exp(1j * rng.uniform(0, 2 * np.pi))
    return m


_W: dict = {}


def sim_task(t):
    si, ri, rep = t
    limit_threads(1)
    warnings.filterwarnings("ignore")
    parts = []
    for k, c in enumerate(_W["cancers"]):
        h = _W["halves"][c]
        rng = np.random.default_rng([SEED, si, ri, rep, k])
        cA, cB = S.background(h, rng)
        m = RS[ri] * draw_state(SCEN[si], h.n, rng)
        st = np.column_stack([m.real, m.imag])
        parts.append(moments(*states(h, thin_clock(cA, BASE.X, st, rng), thin_clock(cB, BASE.X, st, rng))))
    return dict(unit=_W["unit"], kind=SCEN[si], r=RS[ri], rep=rep, **pool(parts, _W["w"]))


def stage_power(args):
    out = OUT / "power"
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    sims = []
    for unit in ("cancer", "fibroblast"):
        halves = {c: S.Halves(G) for c, G in S.load(unit).items()}
        _W.update(unit=unit, cancers=list(halves), halves=halves, w=[h.n for h in halves.values()])
        tasks = [(si, ri, rep) for si in range(len(SCEN)) for ri in range(len(RS)) for rep in range(args.reps)]
        with Pool(args.jobs) as pool_:
            sims += pool_.map(sim_task, tasks, chunksize=4)
        S.log(f"{unit} done {(time.time() - t0) / 60:.1f} min")
    T = pd.DataFrame(sims)
    T.to_csv(out / "simulations.csv", index=False)
    q = T.groupby(["unit", "kind", "r"]).kappa.quantile([0.05, 0.5, 0.95]).unstack()
    q.columns = ["q05", "q50", "q95"]
    q = q.join(T.groupby(["unit", "kind", "r"])[["eps", "m2"]].median())
    rows = []
    for (unit, r), _ in q.groupby(level=[0, 2]):
        tau = q.loc[(unit, "G2", r), "q05"]
        sub = T[(T.unit == unit) & (T.r == r)]
        rate = {k: float((sub[sub.kind == k].kappa < tau).mean()) for k in SCEN}
        rows.append(dict(unit=unit, r=r, tau=tau, **{f"below_tau_{k}": v for k, v in rate.items()},
                         decidable=bool(rate["U"] >= 0.8 and rate["A"] >= 0.8)))
    D = pd.DataFrame(rows)
    q.reset_index().to_csv(out / "references.csv", index=False)
    D.to_csv(out / "decision.csv", index=False)
    pd.set_option("display.width", 220)
    S.log("references\n" + q.round(3).to_string())
    S.log("decision\n" + D.round(3).to_string(index=False))
    S.log(f"power done {(time.time() - t0) / 60:.1f} min")


def stage_score(args):
    out = OUT / ("check" if args.check else "score")
    out.mkdir(parents=True, exist_ok=True)
    D = pd.read_csv(OUT / "power/decision.csv")
    rows, per = [], []
    for unit in ("cancer", "fibroblast"):
        halves = {c: S.Halves(G) for c, G in S.load(unit).items()}
        parts, n = [], []
        for k, (c, h) in enumerate(halves.items()):
            cA, cB = h.counts(BASE.genes)
            if args.check:
                cA, cB = S.background(h, np.random.default_rng([SEED, 77, k]))
            p = moments(*states(h, cA, cB))
            parts.append(p)
            n.append(h.n)
            per.append(dict(unit=unit, cancer=c, patients=h.n, m2=p["m2"], m4=p["m4"],
                            kappa=p["m4"] / p["m2"] ** 2 if p["m2"] > 0 else np.nan, eps=abs(p["e2"]) / p["m2"]))
        o = pool(parts, n)
        for _, d in D[D.unit == unit].iterrows():
            rows.append(dict(unit=unit, r=d.r, cancers=len(parts), patients=int(sum(n)), **o, tau=d.tau,
                             decidable=d.decidable, below_tau=bool(o["kappa"] < d.tau)))
    T = pd.DataFrame(rows)
    T.to_csv(out / "tests.csv", index=False)
    pd.DataFrame(per).to_csv(out / "per_cancer.csv", index=False)
    pd.set_option("display.width", 220)
    S.log("tests\n" + T.round(3).to_string(index=False))
    S.log("per cancer\n" + pd.DataFrame(per).round(3).to_string(index=False))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", choices=["power", "score"], required=True)
    ap.add_argument("--reps", type=int, default=100)
    ap.add_argument("--jobs", type=int, default=6)
    ap.add_argument("--check", action="store_true")
    args = ap.parse_args()
    limit_threads(1)
    (stage_power if args.stage == "power" else stage_score)(args)


if __name__ == "__main__":
    main()
