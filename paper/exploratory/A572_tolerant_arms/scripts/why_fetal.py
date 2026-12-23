"""A572, POST HOC diagnosis: why do the fetal kidney and heart read "clock" by V3 when LR' finds nothing?
    python why_fetal.py [--jobs 4]   # output/why_{units,sets,genes}.csv (aggregates only)"""
import argparse
import warnings

import a572 as M
import numpy as np
import pandas as pd
from clocksync._core.pattern import likelihood_test
from joblib import Parallel, delayed

A, R, UNITS = M.A, M.R, {}
ADULT = ["Adrenal Gland", "Lung", "Liver", "Heart - Left Ventricle", "Kidney - Cortex", "Brain - Hypothalamus"]
PSI, AMP = R.PSI, R.AMP


def add(name, group, X14, Xref, depth, strata, n_boot, rng, residual=None, y14=None):
    raw = np.log(np.maximum(np.asarray(X14, float), 0.5) / np.asarray(depth, float)[:, None])
    y, codes = A.centre(raw if y14 is None else y14, strata)
    a, r, level = A.offset_from(Xref, depth, raw.mean(0), strata, residual)
    UNITS[f"{group}: {name}"] = (A.centre(y - a[:, None], strata)[0], codes, A.centre(r - a[:, None], strata)[0], level, raw.mean(0))


def loadings(psi):
    return np.column_stack([AMP * np.cos(psi), AMP * np.sin(psi), np.ones(14)])


def diagnose(name, y, codes, other, level, level14, k, n_sets=200):
    A.limit_threads(1)
    warnings.filterwarnings("ignore")
    rng, f = np.random.default_rng([5724, k]), len(y) - len(np.unique(codes))
    C = y.T @ y / f
    T, clock, rival = M.T_of(C, f)
    T, S = T[0], clock[2][0][:2, :2]
    none = M.fit(C, np.ones((14, 1)) @ np.array([[0, 0, 1.0]]), np.eye(3), f)[0][0]
    w, v = np.linalg.eigh(S)
    long = np.arctan2(v[1, 1], v[0, 1])
    signal = np.einsum("gi,ij,gj->g", R.CLOCK[:, :2], S, R.CLOCK[:, :2])
    # permuted peak times
    perm = {"all": [], "within arms": []}
    for _ in range(499):
        perm["all"].append(M.fit(C, loadings(PSI[rng.permutation(14)]), R.MASK["clock"], f)[0][0])
        p = np.arange(14)
        for arm in (R.MORNING, ~R.MORNING):
            i = np.flatnonzero(arm)
            p[i] = rng.permutation(i)
        perm["within arms"].append(M.fit(C, loadings(PSI[p]), R.MASK["clock"], f)[0][0])
    t = pd.DataFrame(np.maximum(np.exp(y) * 1e6, 1), columns=R.GENES).assign(donor=np.arange(len(y)), compartment="k", depth=1e10, stratum=codes)
    lr = likelihood_test(t, A.WF, 999, rng)
    r = M.read(y, codes, rng)
    row = dict(unit=name, n=len(y), T=T, **{q: r[q] for q in ("p_rival", "p_shuffle", "p_tol")}, LR=lr["LR"], LR_p_gene=lr["p_gene"], LR_p_shape=lr["p_shape"],
               ll_clock_vs_noise=clock[0][0] - none, ll_arms_vs_noise=rival[0][0] - none, sd_long=w[1] ** .5, sd_short=max(w[0], 0) ** .5, long_axis_h=np.mod(long * A.HOURS, 12),
               clock_share=np.mean(signal / np.diag(C)), sd_gene=np.sqrt(np.diag(C)).mean(),
               **{f"p_peaks_{q.replace(' ', '_')}": (1 + np.sum(np.array(x) >= clock[0][0])) / 500 for q, x in perm.items()})
    near = [np.argsort(np.abs(level - x))[:60] for x in level14]
    sets = []
    for s in range(n_sets):
        pick = []
        for i in near:
            pick.append(rng.choice([j for j in i if j not in pick]))
        sets.append(dict(unit=name, set=s, **M.read(other[:, pick], codes, rng, 99)))
    d = M.calls(pd.DataFrame(sets))
    row |= dict(sets_clock=(d.V3 == "clock").mean(), sets_T_median=d["T"].median(), sets_T_q95=d["T"].quantile(.95), p_T_sets=(1 + (d["T"] >= T).sum()) / (1 + len(d)))
    genes = []
    for g in range(14):
        keep = np.arange(14) != g
        Tg = M.T_of(C[np.ix_(keep, keep)], f, keep)[0][0]
        x = np.stack([M.unlink(y, codes, rng) for _ in range(199)])[:, :, keep]
        genes.append(dict(unit=name, left_out=R.GENES[g], T=Tg, p_shuffle=(1 + (M.T_of(np.swapaxes(x, 1, 2) @ x / f, f, keep)[0] >= Tg).sum()) / 200))
    print(name, "done", flush=True)
    return row, d, genes


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=4)
    a = ap.parse_args()
    warnings.filterwarnings("ignore")
    A.limit_threads(1)
    from common import gtex
    for tissue in ADULT:
        pb, _ = gtex.load(tissues=[tissue], hardy=gtex.FAST, genes="all")
        add(tissue, "adult", pb[A.GENES], pb[[c for c in pb.columns if c not in A.META and c not in A.GENES]], pb.depth, np.zeros(len(pb)), 0, None)
    A.unit = add
    for _ in A.fetal(0, np.random.default_rng(0)):
        pass
    out = Parallel(a.jobs)(delayed(diagnose)(n, *u, k) for k, (n, u) in enumerate(UNITS.items()))
    d = pd.DataFrame([o[0] for o in out])
    d.to_csv(M.OUT / "why_units.csv", index=False)
    pd.concat([o[1] for o in out]).to_csv(M.OUT / "why_sets.csv", index=False)
    g = pd.DataFrame(sum((o[2] for o in out), []))
    g.to_csv(M.OUT / "why_genes.csv", index=False)
    print(d.set_index("unit").T.astype(object).map(lambda v: round(v, 3) if isinstance(v, float) else v).to_string())
    for v in ("T", "p_shuffle"):
        print(v, "\n", g.pivot(index="left_out", columns="unit", values=v).round(3).to_string())
