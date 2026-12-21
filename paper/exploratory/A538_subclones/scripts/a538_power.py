"""A538 power note (simulation only): can the clonal vs tumour-level origin of the cancer cells' shared clock state be told apart?
Registered in paper/docs/registered_experiments.md ("A538", Power).

BLIND: no clock statistic of any real subclone or half pair. The clock genes' log fractions of the four pseudobulks (S1, S2, H1, H2) of a patient
are permuted across patients within stratum (the SAME permutation for the four, per gene) BEFORE a state is planted by binomial thinning;
estimators accept `Sim` objects only (built by `simulate`). Companions are real non-clock gene sets (same Est; replicate-independent).

Statistic (A537): Est.one -> centred T = T - T0 (T0 = mean T over 500 within-stratum gene-wise permutations of the pair) and C_x for the subclone
pair (S1, S2) and the half pair (H1, H2); D = C_x(half) - C_x(sub); R = (T_sub - T0_sub) / (T_half - T0_half). Pooled over the patients of the set
in strata (cohort x chemistry; patients in singleton strata carry no information after centring and are dropped); paired bootstrap over patients
within strata (500; D one-sided p = share of bootstrap D <= 0; R 90 % interval = q05-q95).
Scenarios: (a) tumour-level state, one planted state (unit modulus, uniform phase) in all four pseudobulks; (b) clonal: S1, S2 independent states of the
same size, each half the mean of the two (the halves share the mixture). r is calibrated per scenario so that the HALF-pair pooled C_x = 0.4336 (A486).
Readings (A538 entry): clonal = D > 0 and p < 0.05 and (D above BOTH companion-family q95 OR R below BOTH families' q05);
tumour-level = R interval inside (0.8, 1.25) and not (D above both companion q95). Decidable if (a) tumour-level >= 0.8 and (b) clonal >= 0.8.

    RUN_CAP_GB=30 paper/common/run.sh paper/exploratory/A538_subclones/scripts/a538_power.py --jobs 4
-> output/power/{power,decision,replicates,calibration,companions}.csv
"""
from __future__ import annotations

import argparse
import sys
import time
import warnings
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve()
PAPER = HERE.parents[3]
sys.path.insert(0, str(PAPER / "exploratory/A537_shared_state/scripts"))
import a537_power as P5  # noqa: E402  (Est, BASE)
from clocksync.config import limit_threads  # noqa: E402
from clocksync.paired import pseudo_waveforms  # noqa: E402
from clocksync.simulate import thin_clock  # noqa: E402
from common import development as dev  # noqa: E402

OUT = HERE.parents[1] / "output"
PB = OUT / "pseudobulks"
BASE, EST, G = P5.BASE, P5.EST, P5.G
TARGET = P5.TARGET["cancer"]
SEED = 538
ORDER = ["S1", "S2", "H1", "H2"]
N_SET, N_PERM, N_BOOT = 200, 500, 500
log = P5.log

_TOKEN = object()


class Sim:
    """Strata-centred log fractions (4, n, 14) of S1, S2, H1, H2; built by `simulate` only."""
    def __init__(self, y, token):
        if token is not _TOKEN:
            raise RuntimeError("Sim objects come from simulate() only: no statistic on real clock-gene counts (A538 blindness)")
        self.y = y


def _need(s):
    if not isinstance(s, Sim):
        raise RuntimeError("blindness guard: estimators take simulated clock genes only")


class Data:
    """Four pseudobulks per patient of one patient set."""
    def __init__(self, which: str, donors=None):
        P = pd.read_csv(PB / "patients.csv")
        keep = set(P[P.robust].donor) if which == "primary" else set(P.donor)
        if which == "stored":  # A538 score: stored copy-number-called patients among the 152
            F = pd.read_csv(OUT / "feasibility/patients.csv")
            keep = set(F[F.calls_stored & F.donor.isin(set(P.donor))].donor)
        if donors is not None:
            keep &= set(donors)
        parts = []
        for f in sorted(PB.glob("pb_*.parquet")):
            g = pd.read_parquet(f)
            parts.append(g[g.donor.isin(keep)])
        A = pd.concat([p for p in parts if len(p)], join="inner", ignore_index=True)
        n_st = A.drop_duplicates("donor").groupby("stratum").size()
        ok = set(n_st.index[n_st >= 2])
        A = A[A.stratum.isin(ok)]
        donors = sorted(A.donor.unique())
        self.which, self.n_dropped = which, len(keep) - len(donors)
        meta = ["donor", "pb", "stratum", "n_cells", "depth", "median_umi"]
        genes = [c for c in A.columns if c not in meta]
        T = {k: A[A.pb == k].set_index("donor").loc[donors] for k in ORDER}
        self.donors, self.n = donors, len(donors)
        self.stratum = T["S1"].stratum.astype(str).to_numpy()
        self.codes = pd.factorize(self.stratum)[0]
        self.depth = np.stack([T[k].depth.to_numpy(float) for k in ORDER])          # (4, n)
        self.cells = np.stack([T[k].n_cells.to_numpy(float) for k in ORDER])
        self.cl = np.stack([T[k][list(BASE.genes)].to_numpy(float) for k in ORDER])  # (4, n, 14)
        D = pd.get_dummies(pd.Series(self.stratum), dtype=float).to_numpy()
        self.PD = np.eye(self.n) - D @ np.linalg.pinv(D)
        self.base = np.argsort(self.codes, kind="stable")
        self.groups = [np.flatnonzero(self.codes == k) for k in np.unique(self.codes)]
        nc = [g for g in genes if g not in set(BASE.genes)]
        cnt = np.stack([T[k][nc].to_numpy(float) for k in ORDER])
        tot, dep = cnt.sum(0), self.depth.sum(0)
        lm = dev.log_mean(pd.DataFrame(tot, columns=nc), dep)
        lmc = dev.log_mean(pd.DataFrame(sum(self.cl), columns=list(BASE.genes)), dep, min_count=0.0)
        self.lm = pd.concat([lm, lmc])
        self.gidx = {g: i for i, g in enumerate(nc)}
        self.L = np.einsum("ij,kjg->kig", self.PD, np.log((cnt + 0.5) / self.depth[:, :, None]))  # (4, n, Gn) strata-centred
        self.tag = which

    def perm_index(self, nperm, rng):
        """(nperm, n, 14): within-stratum permutation of patients, independently per gene."""
        out = np.empty((nperm, self.n, G), int)
        for b in range(nperm):
            pos = np.argsort(self.codes[:, None] + rng.random((self.n, G)), axis=0)
            out[b][self.base] = pos
        return out

    def boot_index(self, nb, rng):
        idx = np.empty((nb, self.n), int)
        for g in self.groups:
            idx[:, g] = rng.choice(g, size=(nb, len(g)))
        return idx


def pair_stats(y, ia, ib):
    c, t = EST.one(y[ia], y[ib])
    return c, t


def centred_T(yA, yB, D, rng):
    """T0 = mean T over N_PERM gene-wise within-stratum permutations (pairs moved together)."""
    idx = D.perm_index(N_PERM, rng)
    cols = np.arange(G)
    _, t0 = EST.one(yA[0][idx, cols], yB[0][idx, cols])
    return float(t0.mean())


# ---- companions -----------------------------------------------------------------------------------------------------------

def companions(D: Data, n_set=N_SET):
    rng = np.random.default_rng([SEED, 1])
    rows = []
    for fam in ("matched", "responsive"):
        ws = pseudo_waveforms(D.lm, n_set, np.random.default_rng([SEED, 2, fam == "matched"]), BASE, fam)
        for j, w in enumerate(ws):
            gi = [D.gidx[g] for g in w.genes]
            y = D.L[:, :, gi]
            out = {}
            for nm, (a, b) in (("sub", (0, 1)), ("half", (2, 3))):
                c, t = EST.one(y[a][None], y[b][None])
                t0 = centred_T(y[a][None], y[b][None], D, rng)
                out[nm] = (float(c[0]), float(t[0]) - t0)
            rows.append(dict(family=fam, set=j, C_sub=out["sub"][0], C_half=out["half"][0], Tc_sub=out["sub"][1], Tc_half=out["half"][1],
                             D=out["half"][0] - out["sub"][0], R=out["sub"][1] / out["half"][1]))
    C = pd.DataFrame(rows)
    q = {f: dict(D95=C[C.family == f].D.quantile(.95), R05=C[C.family == f].R.quantile(.05)) for f in ("matched", "responsive")}
    return C, q


# ---- simulation -----------------------------------------------------------------------------------------------------------

def simulate(D: Data, scen: str, r: float, rng) -> Sim:
    idx = D.perm_index(1, rng)[0]
    cols = np.arange(G)
    th = rng.uniform(0, 2 * np.pi, (2, D.n))
    s = r * np.stack([np.column_stack([np.cos(t), np.sin(t)]) for t in th])  # (2, n, 2)
    if scen == "a":
        st = [s[0]] * 4
    else:
        st = [s[0], s[1], (s[0] + s[1]) / 2, (s[0] + s[1]) / 2]
    y = np.empty((4, D.n, G))
    for k in range(4):
        f = D.cl[k] / D.depth[k][:, None]
        c = np.round(f[idx, cols] * D.depth[k][:, None])
        c = thin_clock(c, BASE.X, st[k], rng)
        y[k] = D.PD @ np.log((c + 0.5) / D.depth[k][:, None])
    return Sim(y, _TOKEN)


def stat_pair(y, bidx=None):
    """(C_sub, T_sub, C_half, T_half), batched over bootstrap index if given."""
    if bidx is None:
        a = [y[k][None] for k in range(4)]
    else:
        a = [y[k][bidx] for k in range(4)]
    c1, t1 = EST.one(a[0], a[1])
    c2, t2 = EST.one(a[2], a[3])
    return c1, t1, c2, t2


def analyse(sim: Sim, D: Data, q, rng) -> dict:
    _need(sim)
    y = sim.y
    c1, t1, c2, t2 = [float(v[0]) for v in stat_pair(y)]
    t0s = centred_T(y[0][None], y[1][None], D, rng)
    t0h = centred_T(y[2][None], y[3][None], D, rng)
    Dv, Rv = c2 - c1, (t1 - t0s) / (t2 - t0h)
    bi = D.boot_index(N_BOOT, rng)
    b1, bt1, b2, bt2 = stat_pair(y, bi)
    Db, Rb = b2 - b1, (bt1 - t0s) / (bt2 - t0h)
    p = float((Db <= 0).mean())
    lo, hi = float(np.quantile(Rb, .05)), float(np.quantile(Rb, .95))
    beyond = Dv > max(q["matched"]["D95"], q["responsive"]["D95"])
    r_low = Rv < min(q["matched"]["R05"], q["responsive"]["R05"])
    return dict(C_sub=c1, C_half=c2, T_sub=t1 - t0s, T_half=t2 - t0h, D=Dv, R=Rv, D_p=p, R_lo=lo, R_hi=hi, D_beyond=bool(beyond), R_below=bool(r_low),
                clonal=bool(Dv > 0 and p < 0.05 and (beyond or r_low)), tumour=bool(lo > 0.8 and hi < 1.25 and not beyond))


_D: dict = {}


def calibrate(D, scen, reps, grid):
    rows = []
    for r in grid:
        v, w = [], []
        for rep in range(reps):
            sim = simulate(D, scen, r, np.random.default_rng([SEED, 3, scen == "a", rep, int(r * 1000)]))
            _need(sim)
            c1, _, c2, _ = [float(x[0]) for x in stat_pair(sim.y)]
            v.append(c2); w.append(c1)
        rows.append(dict(set=D.which, scenario=scen, r=r, C_half_median=float(np.median(v)), C_sub_median=float(np.median(w))))
    t = pd.DataFrame(rows)
    rs = float(np.interp(TARGET, t.C_half_median.cummax().to_numpy(), t.r.to_numpy()))
    return rs, t.assign(r_star=rs)


def task(t):
    which, scen, rep, r, q = t
    limit_threads(1)
    warnings.filterwarnings("ignore")
    D = _D[which]
    rng = np.random.default_rng([SEED, 4, which == "primary", scen == "a", rep])
    return dict(set=which, scenario=scen, rep=rep, r=r, **analyse(simulate(D, scen, r, rng), D, q, rng))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--reps", type=int, default=100)
    ap.add_argument("--sets", default="primary,all")
    ap.add_argument("--check", action="store_true")
    a = ap.parse_args()
    limit_threads(1)
    warnings.filterwarnings("ignore")
    out = OUT / "power" / ("check" if a.check else "")
    out.mkdir(parents=True, exist_ok=True)
    reps, cal_reps = (2, 2) if a.check else (a.reps, 20)
    grid = np.geomspace(0.5, 12, 16)
    t0 = time.time()
    cal, comp, rs, qs = [], [], {}, {}
    for w in a.sets.split(","):
        D = _D[w] = Data(w)
        log(f"{w}: {D.n} patients in {len(D.groups)} strata (dropped {D.n_dropped} in singleton strata); median cells per pseudobulk "
            f"{np.median(D.cells[0]):.0f}, genes {len(D.gidx)}")
        C, q = companions(D, 10 if a.check else N_SET)
        qs[w] = q
        comp.append(C.assign(set=w))
        log(f"{w}: companions D q95 matched {q['matched']['D95']:.3f} responsive {q['responsive']['D95']:.3f}; R q05 {q['matched']['R05']:.3f} / "
            f"{q['responsive']['R05']:.3f}; median D {C.D.median():.3f} R {C.R.median():.3f}")
        for s in ("a", "b"):
            r, t = calibrate(D, s, cal_reps, grid)
            rs[(w, s)] = r
            cal.append(t)
            log(f"calibration {w} {s}: r = {r:.3f}")
    pd.concat(cal).to_csv(out / "calibration.csv", index=False)
    pd.concat(comp).to_csv(out / "companions.csv", index=False)
    tasks = [(w, s, rep, rs[(w, s)], qs[w]) for w in a.sets.split(",") for s in ("a", "b") for rep in range(reps)]
    log(f"{len(tasks)} replicates; setup {(time.time() - t0) / 60:.1f} min")
    with Pool(a.jobs) as pool:
        rows = []
        for i, r in enumerate(pool.imap_unordered(task, tasks, chunksize=1)):
            rows.append(r)
            if (i + 1) % max(1, len(tasks) // 20) == 0:
                log(f"{i + 1}/{len(tasks)} replicates, {(time.time() - t0) / 60:.1f} min")
    R = pd.DataFrame(rows).sort_values(["set", "scenario", "rep"])
    R.to_csv(out / "replicates.csv", index=False)
    Pw = R.groupby(["set", "scenario"]).agg(
        reps=("rep", "size"), r=("r", "first"), C_sub_median=("C_sub", "median"), C_half_median=("C_half", "median"), D_median=("D", "median"),
        R_median=("R", "median"), R_interval_width_median=("R_hi", lambda x: float((x - R.loc[x.index, "R_lo"]).median())),
        R_lo_median=("R_lo", "median"), R_hi_median=("R_hi", "median"), D_p_median=("D_p", "median"),
        frac_D_beyond=("D_beyond", "mean"), frac_R_below=("R_below", "mean"), frac_clonal=("clonal", "mean"), frac_tumour=("tumour", "mean")).reset_index()
    Pw.to_csv(out / "power.csv", index=False)
    dec = []
    for w, t in Pw.groupby("set"):
        t = t.set_index("scenario")
        ok_a, ok_b = t.loc["a", "frac_tumour"] >= .8, t.loc["b", "frac_clonal"] >= .8
        dec.append(dict(set=w, a_tumour_level_reading=t.loc["a", "frac_tumour"], b_clonal_reading=t.loc["b", "frac_clonal"],
                        a_clonal_false_alarm=t.loc["a", "frac_clonal"], b_tumour_false_alarm=t.loc["b", "frac_tumour"],
                        a_ok=ok_a, b_ok=ok_b, decidable=bool(ok_a and ok_b)))
    dec = pd.DataFrame(dec)
    dec.to_csv(out / "decision.csv", index=False)
    pd.set_option("display.width", 250, "display.max_columns", 40)
    log("power\n" + Pw.round(3).to_string(index=False))
    log("decision\n" + dec.to_string(index=False))
    log(f"done {(time.time() - t0) / 60:.1f} min")


if __name__ == "__main__":
    main()
