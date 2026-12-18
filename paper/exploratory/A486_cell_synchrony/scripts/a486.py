"""A486 (registered in paper/docs/registered_experiments.md, "A486"): is the cancer cells' clock-shaped variation between
patients a state shared by the cells of a tumour (cross-half coherence C_x), or the sampling of cells whose clocks are
desynchronised within the tumour (half-difference coherence C_d)?

Input: `build.py` (random half-splits, `output/cache/half_<source>.parquet`); A441 patients, cancers and strata.

  power  BLIND to every clock-gene statistic of the real halves: companions (non-clock genes) on the real data; simulation
         on real halves whose clock genes are permuted across patients within stratum (each gene's (A, B) pair moved
         together), plus a simulated clock (synchronised, desynchronised, partial).          -> output/power/
  score  H486.0-2, per cancer, in-plane parts, references, core loop.  NOT TO BE RUN before the power note.
  --check  score code path on data whose clock genes are first permuted (each gene's half pair moved together) within
         stratum: no real clock statistic is computed.                                       -> output/check/

    RUN_CAP_GB=30 paper/common/run.sh paper/exploratory/A486_cell_synchrony/scripts/a486.py --stage power --jobs 6
"""
from __future__ import annotations

import argparse
import os
import sys
import time
import warnings
from multiprocessing import Pool
from pathlib import Path

HERE = Path(__file__).resolve()
PAPER = HERE.parents[3]
A401 = PAPER / "exploratory/A401_cancer_timekeeping"
sys.path.insert(0, str(A401 / "scripts"))
sys.path.insert(0, str(PAPER))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import a401 as U  # noqa: E402
from clocksync._core.study import plane  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from clocksync.decompose import signed_coherence  # noqa: E402
from clocksync.paired import pseudo_waveforms  # noqa: E402
from clocksync.simulate import thin_clock  # noqa: E402
from common import development as dev  # noqa: E402

OUT = HERE.parents[1] / "output"
CACHE = Path(os.environ["A486_CACHE"]) if "A486_CACHE" in os.environ else OUT / "cache"
BASE, CORE = U.BASE, U.CORE
SEED = 486
MIN_HALF, MIN_PATIENTS = 50, 10
UNITS = ("cancer", "fibroblast", "endothelial", "myeloid")
FAMILIES = ("matched", "responsive")
N_SET, N_PERM, N_REP, N_PERM_SIM = 200, 10_000, 100, 500
SCENARIOS = [("S", 0.25, 1.0), ("S", 0.5, 1.0), ("S", 1.0, 1.0), ("D", 1.0, 0.0), ("D", 2.0, 0.0), ("D", 4.0, 0.0),
             ("P", 1.0, 0.5)]  # (kind, amplitude r, order parameter R)
META = ["donor", "unit", "half", "stratum", "n_cells", "depth", "median_umi"]


def log(*a):
    print(time.strftime("%F %T"), *a, flush=True)


# ---- data ----------------------------------------------------------------------------------------------------------------

def load(unit: str) -> dict[str, pd.DataFrame]:
    """{cancer: rows (two per patient, halves A / B)} of one unit: patients with >= MIN_HALF cells per half, cancers with
    >= MIN_PATIENTS patients, genes measured in every source of the cancer."""
    cache = CACHE  # A486_CACHE=<dir> (A523): another half-split cache, with its own donors.csv (donor, source, cancer)
    donors = pd.read_csv((cache / "donors.csv") if "A486_CACHE" in os.environ else A401 / "output/a441/cache/donors.csv")
    cancer_of = dict(zip(donors.donor, donors.cancer))
    frames = []
    for f in sorted(cache.glob("half_*.parquet")):
        if f.name.endswith("_patients.csv"):
            continue
        g = pd.read_parquet(f)
        g = g[g.unit == unit]
        if len(g):
            frames.append(g)
    out = {}
    for c in sorted(set(cancer_of.values())):
        parts = [g[g.donor.map(cancer_of) == c] for g in frames]
        parts = [p for p in parts if len(p)]
        if not parts:
            continue
        G = pd.concat(parts, join="inner", ignore_index=True)
        n = G.pivot_table(index="donor", columns="half", values="n_cells", aggfunc="sum")
        ok = n.index[(n.get("A", 0) >= MIN_HALF) & (n.get("B", 0) >= MIN_HALF)]
        G = G[G.donor.isin(ok)]
        if G.donor.nunique() >= MIN_PATIENTS and set(BASE.genes) <= set(G.columns):
            out[c] = G.sort_values(["donor", "half"]).reset_index(drop=True)
    return out


class Halves:
    """One unit of one cancer: aligned half tables, strata, residual maker."""

    def __init__(self, G: pd.DataFrame):
        a, b = G[G.half == "A"].set_index("donor"), G[G.half == "B"].set_index("donor")
        d = sorted(set(a.index) & set(b.index))
        self.a, self.b = a.loc[d], b.loc[d]
        self.n = len(d)
        self.dA, self.dB = self.a.depth.to_numpy(float), self.b.depth.to_numpy(float)
        self.nA, self.nB = self.a.n_cells.to_numpy(float), self.b.n_cells.to_numpy(float)
        st = self.a.stratum.astype(str).to_numpy()
        self.codes = pd.factorize(st)[0]
        self.base = np.argsort(self.codes, kind="stable")
        Z = pd.get_dummies(pd.Series(st), drop_first=True).to_numpy(float).reshape(self.n, -1)
        M = np.column_stack([np.ones(self.n), Z])
        self.R = np.eye(self.n) - M @ np.linalg.pinv(M)
        genes = [g for g in self.a.columns if g not in META]
        self.genes = genes
        self.log_mean = dev.log_mean(self.a[genes] + self.b[genes], self.dA + self.dB)

    def counts(self, genes):
        return self.a[list(genes)].to_numpy(float), self.b[list(genes)].to_numpy(float)

    def y(self, cA, cB):
        return self.R @ np.log((cA + 0.5) / self.dA[:, None]), self.R @ np.log((cB + 0.5) / self.dB[:, None])

    def perm_index(self, G, rng):
        pos = np.argsort(self.codes[:, None] + rng.random((self.n, G)), axis=0)
        idx = np.empty_like(pos)
        idx[self.base] = pos
        return idx


# ---- statistics ----------------------------------------------------------------------------------------------------------

def _phases(yS, yT, wf):
    """Per gene: phase of gene g of yT on the leave-g-out state (and offset) fitted on yS."""
    X = wf.X
    M = np.column_stack([np.ones(len(X)), X])
    ph = np.empty(len(X))
    for g in range(len(X)):
        keep = np.arange(len(X)) != g
        Mk = M[keep]
        fit = yS[:, keep] @ Mk @ np.linalg.inv(Mk.T @ Mk)
        a, b = np.linalg.lstsq(fit[:, 1:], yT[:, g] - fit[:, 0], rcond=None)[0]
        ph[g] = np.arctan2(b, a)
    return ph


def c_cross(yA, yB, wf) -> float:
    """Cross-half signed coherence: state on one half, gene from the other, both directions."""
    w = wf.amp / wf.amp.sum()
    z = np.sum(w * np.exp(1j * (_phases(yA, yB, wf) - wf.psi))) + np.sum(w * np.exp(1j * (_phases(yB, yA, wf) - wf.psi)))
    return float((z / 2).real)


def stats(yA, yB, wf) -> dict:
    return dict(C_x=c_cross(yA, yB, wf), C_d=signed_coherence(yA - yB, wf), C_sum=signed_coherence((yA + yB) / 2, wf))


def plane_parts(h: Halves, cA, cB, yA, yB, wf) -> dict:
    """Tumour-level in-plane covariance V_x and per-cell in-plane variance s^2 (Poisson expectation removed)."""
    P = plane(wf)
    d = yA - yB
    pois = (1 / np.maximum(cA, 0.5) + 1 / np.maximum(cB, 0.5)) @ np.diag(P)
    dd = np.einsum("ng,gh,nh->n", d, P, d) - pois
    vx = np.einsum("ng,gh,nh->n", yA, P, yB)
    s2 = dd * h.nA * h.nB / (h.nA + h.nB)
    return dict(V_x=float(vx.mean()), s2_cell=float(s2.mean()), dd_excess=float(dd.mean()), pois=float(pois.mean()))


def perm_null(h: Halves, yA, yB, wf, n, rng) -> np.ndarray:
    """(n, 3) C_x, C_d, C_sum under gene-wise permutation of patients within stratum (half pairs moved together)."""
    G = yA.shape[1]
    cols = np.arange(G)
    out = np.empty((n, 3))
    for i in range(n):
        idx = h.perm_index(G, rng)
        s = stats(yA[idx, cols], yB[idx, cols], wf)
        out[i] = s["C_x"], s["C_d"], s["C_sum"]
    return out


def companions(h: Halves, wf, kind, rng, n_set=N_SET) -> np.ndarray:
    """(n_set, 3) statistics of pseudo waveforms (non-clock genes) of one family."""
    ws = pseudo_waveforms(h.log_mean, n_set, rng, wf, kind)
    out = np.empty((len(ws), 3))
    for j, w in enumerate(ws):
        s = stats(*h.y(*h.counts(w.genes)), w)
        out[j] = s["C_x"], s["C_d"], s["C_sum"]
    return out


def pooled(vals, w):
    w = np.asarray(w, float)
    return sum(wi * np.asarray(v) for wi, v in zip(w, vals)) / w.sum()


# ---- simulation ----------------------------------------------------------------------------------------------------------

def background(h: Halves, rng):
    """Clock-gene half counts with each gene's (A, B) pair permuted across patients within stratum (fractions moved)."""
    cA, cB = h.counts(BASE.genes)
    idx = h.perm_index(cA.shape[1], rng)
    cols = np.arange(cA.shape[1])
    fA, fB = cA / h.dA[:, None], cB / h.dB[:, None]
    return np.round(fA[idx, cols] * h.dA[:, None]), np.round(fB[idx, cols] * h.dB[:, None])


def simulate(h: Halves, kind, r, R, rng):
    cA, cB = background(h, rng)
    Theta = rng.uniform(0, 2 * np.pi, h.n)

    def half_mean(n):
        noise = (rng.normal(size=h.n) + 1j * rng.normal(size=h.n)) * np.sqrt((1 - R ** 2) / (2 * n))
        return R * np.exp(1j * Theta) + noise  # mean of n cells' exp(i theta): von Mises scatter about Theta

    if kind == "S":
        mA = mB = np.exp(1j * Theta)
    else:
        mA, mB = half_mean(h.nA), half_mean(h.nB)
    st = lambda m: r * np.column_stack([m.real, m.imag])  # noqa: E731
    return thin_clock(cA, BASE.X, st(mA), rng), thin_clock(cB, BASE.X, st(mB), rng)


_S: dict = {}


def sim_task(t):
    si, rep = t
    kind, r, R = SCENARIOS[si]
    limit_threads(1)
    warnings.filterwarnings("ignore")
    rows, obs, nul = [], [], []
    for k, c in enumerate(_S["cancers"]):
        h = _S["halves"][c]
        rng = np.random.default_rng([SEED, 5, si, rep, k])
        yA, yB = h.y(*simulate(h, kind, r, R, rng))
        s = stats(yA, yB, BASE)
        obs.append([s["C_x"], s["C_d"], s["C_sum"]])
        nul.append(perm_null(h, yA, yB, BASE, N_PERM_SIM, np.random.default_rng([SEED, 6, si, rep, k])))
    w = _S["w"]
    o, nl = pooled(obs, w), pooled(nul, w)
    p = (1 + (nl >= o).sum(0)) / (1 + len(nl))
    q = _S["q95"]
    row = dict(kind=kind, r=r, R=R, rep=rep, C_x=o[0], C_d=o[1], C_sum=o[2], p_x=p[0], p_d=p[1], p_sum=p[2])
    row["pass_x"] = bool(p[0] < 0.05 and o[0] > q["C_x"])
    row["pass_d"] = bool(p[1] < 0.05 and o[1] > q["C_d"])
    rows.append(row)
    return rows


def companion_table(halves, unit, out):
    """Per-cancer and pooled companion statistics (both families) and their q95 (max of the two families)."""
    rows, pooled_rows = [], []
    w = [halves[c].n for c in halves]
    for f, fam in enumerate(FAMILIES):
        per = []
        for k, (c, h) in enumerate(halves.items()):
            cm = companions(h, BASE, fam, np.random.default_rng([SEED, UNITS.index(unit), f, k]))
            per.append(cm)
            for j, v in enumerate(cm):
                rows.append(dict(unit=unit, family=fam, cancer=c, set=j, C_x=v[0], C_d=v[1], C_sum=v[2]))
        pc = pooled(per, w)
        for j, v in enumerate(pc):
            pooled_rows.append(dict(unit=unit, family=fam, set=j, C_x=v[0], C_d=v[1], C_sum=v[2]))
    T = pd.DataFrame(rows)
    PT = pd.DataFrame(pooled_rows)
    q = PT.groupby("family")[["C_x", "C_d", "C_sum"]].quantile(0.95)
    return T, PT, q.max(0).to_dict(), q


def stage_power(args):
    out = OUT / "power"
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    design, allq, sims = [], [], []
    for unit in ("cancer", "fibroblast"):
        data = load(unit)
        halves = {c: Halves(G) for c, G in data.items()}
        for c, h in halves.items():
            design.append(dict(unit=unit, cancer=c, patients=h.n, median_cells_A=float(np.median(h.nA)),
                               median_cells_B=float(np.median(h.nB)), median_depth_A=float(np.median(h.dA)),
                               genes=len(h.genes)))
        log(f"{unit}: {len(halves)} cancers, {sum(h.n for h in halves.values())} patients")
        T, PT, q95, qfam = companion_table(halves, unit, out)
        T.to_csv(out / f"companions_{unit}.csv", index=False)
        PT.to_csv(out / f"companions_pooled_{unit}.csv", index=False)
        allq.append(qfam.reset_index().assign(unit=unit))
        log(f"{unit} companions q95 (pooled, max of families): {q95}")
        _S.update(cancers=list(halves), halves=halves, w=[h.n for h in halves.values()], q95=q95)
        tasks = [(si, rep) for si in range(len(SCENARIOS)) for rep in range(args.reps)]
        with Pool(args.jobs) as pool:
            res = [r for rr in pool.imap_unordered(sim_task, tasks, chunksize=2) for r in rr]
        sims.append(pd.DataFrame(res).assign(unit=unit))
        log(f"{unit} simulation done {(time.time() - t0) / 60:.1f} min")
    pd.DataFrame(design).to_csv(out / "design.csv", index=False)
    pd.concat(allq).to_csv(out / "companion_q95.csv", index=False)
    S = pd.concat(sims)
    S.to_csv(out / "simulations.csv", index=False)
    summ = S.groupby(["unit", "kind", "r", "R"]).agg(
        pass_x=("pass_x", "mean"), pass_d=("pass_d", "mean"), C_x=("C_x", "median"), C_d=("C_d", "median"),
        C_sum=("C_sum", "median"), C_sum_q90=("C_sum", lambda x: x.quantile(0.9)), reps=("rep", "size")).reset_index()
    summ.to_csv(out / "power.csv", index=False)
    pc = summ[summ.unit == "cancer"].set_index(["kind", "r"])
    dec = dict(H486_1=bool(pc.loc[("S", 0.5), "pass_x"] >= 0.8 and pc.loc[("D", 4.0), "pass_x"] <= 0.1),
               H486_2=bool(pc.loc[("D", 2.0), "pass_d"] >= 0.8 and pc.loc[("S", 1.0), "pass_d"] <= 0.1))
    pd.DataFrame([dec]).to_csv(out / "decision.csv", index=False)
    pd.set_option("display.width", 220)
    log("design\n" + pd.DataFrame(design).to_string(index=False))
    log("power\n" + summ.round(3).to_string(index=False))
    log(f"decision {dec}; power done {(time.time() - t0) / 60:.1f} min")


# ---- score ---------------------------------------------------------------------------------------------------------------

def scramble(h: Halves, rng):
    """Check mode: the halves' clock-gene columns permuted across patients within stratum (pairs moved together)."""
    g = list(BASE.genes)
    idx = h.perm_index(len(g), rng)
    cols = np.arange(len(g))
    for t in (h.a, h.b):
        v = t[g].to_numpy(float) / t.depth.to_numpy(float)[:, None]
        t[g] = np.round(v[idx, cols] * t.depth.to_numpy(float)[:, None])


def score_task(t):
    unit, c, wf_name = t
    limit_threads(1)
    warnings.filterwarnings("ignore")
    h = _S["halves"][unit][c]
    wf = BASE if wf_name == "14" else CORE
    cA, cB = h.counts(wf.genes)
    yA, yB = h.y(cA, cB)
    s = stats(yA, yB, wf)
    s.update(plane_parts(h, cA, cB, yA, yB, wf))
    nul = perm_null(h, yA, yB, wf, _S["n_perm"], np.random.default_rng([SEED, 9, UNITS.index(unit), _S["k"][c], wf_name == "core"]))
    comp = {}
    if wf_name == "14":
        for f, fam in enumerate(FAMILIES):
            ws = pseudo_waveforms(h.log_mean, _S["n_set"], np.random.default_rng([SEED, UNITS.index(unit), f, _S["k"][c]]), wf, fam)
            v = []
            for w in ws:
                a, b = h.counts(w.genes)
                ya, yb = h.y(a, b)
                v.append([*stats(ya, yb, w).values(), plane_parts(h, a, b, ya, yb, w)["s2_cell"]])
            comp[fam] = np.array(v)
    return unit, c, wf_name, s, nul, comp


def stage_score(args):
    out = OUT / ("check" if args.check else "score")
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    n_perm, n_set = (500, 20) if args.check else (N_PERM, N_SET)
    halves = {}
    for unit in UNITS:
        halves[unit] = {c: Halves(G) for c, G in load(unit).items()}
        if args.check:
            for k, h in enumerate(halves[unit].values()):
                scramble(h, np.random.default_rng([SEED, 77, UNITS.index(unit), k]))
        log(f"{unit}: {len(halves[unit])} cancers, {sum(h.n for h in halves[unit].values())} patients")
    allc = sorted({c for u in halves.values() for c in u})
    _S.update(halves=halves, n_perm=n_perm, n_set=n_set, k={c: i for i, c in enumerate(allc)})
    tasks = [(u, c, ro) for u in UNITS for c in halves[u] for ro in ("14", "core")]
    with Pool(args.jobs) as pool:
        res = pool.map(score_task, tasks, chunksize=1)
    per, nulls, comps = [], {}, {}
    for unit, c, ro, s, nul, comp in res:
        per.append(dict(unit=unit, cancer=c, readout=ro, patients=halves[unit][c].n, **s,
                        p_x=float((1 + (nul[:, 0] >= s["C_x"]).sum()) / (1 + len(nul))),
                        p_d=float((1 + (nul[:, 1] >= s["C_d"]).sum()) / (1 + len(nul)))))
        nulls[(unit, c, ro)] = nul
        if comp:
            comps[(unit, c)] = comp
            for fam, v in comp.items():
                per[-1][f"comp_{fam}_q95_x"], per[-1][f"comp_{fam}_q95_d"] = np.quantile(v[:, 0], .95), np.quantile(v[:, 1], .95)
                per[-1][f"comp_{fam}_median_s2"] = float(np.median(v[:, 3]))
    per = pd.DataFrame(per)
    per.to_csv(out / "per_cancer.csv", index=False)
    rows = []
    for unit in UNITS:
        for ro in ("14", "core"):
            t = per[(per.unit == unit) & (per.readout == ro)]
            if t.empty:
                continue
            w = t.patients.to_numpy(float)
            cs_ = list(t.cancer)
            o = {k: float(np.average(t[k], weights=w)) for k in ("C_x", "C_d", "C_sum", "V_x", "s2_cell")}
            nl = pooled([nulls[(unit, c, ro)] for c in cs_], w)
            r = dict(unit=unit, readout=ro, cancers=len(cs_), patients=int(w.sum()), **o,
                     p_x=float((1 + (nl[:, 0] >= o["C_x"]).sum()) / (1 + len(nl))),
                     p_d=float((1 + (nl[:, 1] >= o["C_d"]).sum()) / (1 + len(nl))))
            if ro == "14":
                for fam in FAMILIES:
                    pc = pooled([comps[(unit, c)][fam] for c in cs_], w)
                    r[f"q95_{fam}_x"], r[f"q95_{fam}_d"] = float(np.quantile(pc[:, 0], .95)), float(np.quantile(pc[:, 1], .95))
                    r[f"median_{fam}_x"], r[f"median_{fam}_d"] = float(np.median(pc[:, 0])), float(np.median(pc[:, 1]))
                    r[f"median_{fam}_s2"] = float(np.median(pc[:, 3]))
                r["pass_x"] = bool(r["p_x"] < 0.05 and r["C_x"] > max(r["q95_matched_x"], r["q95_responsive_x"]))
                r["pass_d"] = bool(r["p_d"] < 0.05 and r["C_d"] > max(r["q95_matched_d"], r["q95_responsive_d"]))
            rows.append(r)
    tests = pd.DataFrame(rows)
    tests.to_csv(out / "tests.csv", index=False)
    pd.set_option("display.width", 250, "display.max_columns", 40)
    log("tests\n" + tests.round(4).to_string(index=False))
    log("per cancer (14)\n" + per[per.readout == "14"][["unit", "cancer", "patients", "C_x", "C_d", "C_sum", "p_x", "p_d",
                                                         "V_x", "s2_cell"]].round(3).to_string(index=False))
    log(f"score done {(time.time() - t0) / 60:.1f} min")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", choices=["power", "score"], required=True)
    ap.add_argument("--jobs", type=int, default=6)
    ap.add_argument("--reps", type=int, default=N_REP)
    ap.add_argument("--check", action="store_true")
    args = ap.parse_args()
    limit_threads(1)
    (stage_power if args.stage == "power" else stage_score)(args)


if __name__ == "__main__":
    main()
