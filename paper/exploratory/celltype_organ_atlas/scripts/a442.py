"""A442: do cell types with more glucocorticoid receptor sit earlier in their organ, and do louder types lead, in five organs
not used to find it (breast, adipose, pancreas, small intestine, muscle)?

Registered in paper/docs/registered_experiments.md (A442). Batch a442 of the A429 route (`A429_BATCH=a442`, set here):
same design, anchors, waveform and fit (`a429.py` functions); gate 1,000 permutations, 200 donor bootstraps, seed 442.
  H442.1  Q = type-weighted mean over organs (gate passed) of the within-organ Spearman of offset (wrapped around the
          organ's circular mean) on type NR3C1 level (mean over rows of log(1 + 1e6 count / depth)); one-sided
          permutation p (2,000 within-organ shuffles) and Q of the 100 level-matched single-gene companions.
  H442.2  R as H437.2 (log gain on offset) against the clock companions' q05 and the clock bootstraps.
  pooled  (descriptive) Q and R over the A429 + A442 organs; A429 single-gene companions level-matched on the A429
          subsample among genes present in the A429 or A437-panel pseudobulks.

    paper/common/run.sh paper/exploratory/celltype_organ_atlas/scripts/a442.py --jobs 6   (A442_SMOKE=1: quick plumbing check)
Outputs (`../output/a442/`): a442_types.csv, a442_tests.csv, a442_boot.parquet, a442_companions.parquet,
a442_pooled.csv. Aggregates only.
"""
import argparse
import os
import sys
import time
import warnings
from pathlib import Path

os.environ["A429_BATCH"] = "a442"
SMOKE = bool(os.environ.get("A442_SMOKE"))  # 2 bootstraps, 50 permutations, 3 companion sets, outputs suffixed _smoke
if SMOKE:
    os.environ["A437_SMOKE"] = "1"
HERE = Path(__file__).resolve()
sys.path.insert(0, str(HERE.parent))

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import scipy.sparse as sp  # noqa: E402
from scipy.stats import rankdata, spearmanr  # noqa: E402

import a429 as B  # noqa: E402
import a429_common as C  # noqa: E402
from a437 import R_stat, circ_mean, companion_points  # noqa: E402,F401  (a437 imports a429 with the same batch)

OUT, ORGANS, SEED = C.OUT, C.ORGANS, 442
N_BOOT, N_PERM, N_GATE = (2, 50, 50) if SMOKE else (200, 2000, 1000)
SFX = "_smoke" if SMOKE else ""
wrap = B.wrap


def logcpm(pb: pd.DataFrame, gene: str) -> pd.Series:
    """Type level of `gene`: mean over the type's rows of log(1 + 1e6 x count / depth)."""
    return np.log1p(pb[gene] / pb.depth * 1e6).groupby(pb.compartment).mean()


def q_stat(off: dict, level: dict, gain: dict | None = None, drop_ly=False) -> tuple[float, dict]:
    """Type-weighted mean over organs of Spearman(offset, level); with `gain`, ranks partialled on log gain."""
    num, den, per = 0.0, 0, {}
    for o in off:
        f, x = pd.Series(off[o]), pd.Series(level[o])
        k = f.index.intersection(x.index)
        if drop_ly:
            k = k[k != "lymphocytes"]
        if len(k) < 4:
            continue
        a, b = rankdata(x[k]), rankdata(wrap(f[k] - circ_mean(f[k])))
        if gain is not None:
            c = rankdata(pd.Series(gain[o])[k])
            a = a - np.polyval(np.polyfit(c, a, 1), c)
            b = b - np.polyval(np.polyfit(c, b, 1), c)
        r = float(np.corrcoef(a, b)[0, 1])
        per[o] = r
        num, den = num + len(k) * r, den + len(k)
    return num / den, per


def perm_p(off, level, gain=None, drop_ly=False) -> float:
    obs = q_stat(off, level, gain, drop_ly)[0]
    rng = np.random.default_rng([SEED, 1])
    null = []
    for _ in range(N_PERM):
        lv = {o: pd.Series(rng.permutation(pd.Series(v).to_numpy()), index=pd.Series(v).index) for o, v in level.items()}
        null.append(q_stat(off, lv, gain, drop_ly)[0])
    return float((np.sum(np.array(null) <= obs) + 1) / (N_PERM + 1))


def clock(organs):
    pts, reps, gates = [], [], []
    for o in organs:
        t0 = time.time()
        pb, comps, anc, rule = B.setup_organ(o)
        ds = B.make_dataset(pb, B.WF, anc)
        gate = ds.gate(n_perm=N_GATE, seed=SEED)
        gates.append(dict(organ=o, anchor_rule=rule, anchors=";".join(anc), types=len(comps), donors=pb.donor.nunique(),
                          gate_passes=bool(gate.passes), gate_p_pairing=float(gate.p_pairing),
                          gate_p_acrophase=float(gate.p_acrophase)))
        if not gate.passes:
            print(o, "gate failed: dropped", flush=True)
            continue
        tab, la, off = B.boot_fit(ds, N_BOOT, seed=SEED, gate=gate)
        pts.append(tab[["log_amp_rel", "offset_h", "coupling", "n"]].rename(columns={"log_amp_rel": "log_gain"})
                   .assign(organ=o).rename_axis("type").reset_index())
        for b in range(len(la)):
            reps += [dict(organ=o, rep=b, type=k, log_gain=la.iloc[b][k], offset_h=off.iloc[b][k]) for k in la.columns]
        print(f"{o}: gate passed, {len(la)} bootstraps, {time.time() - t0:.0f}s", flush=True)
    return pd.concat(pts, ignore_index=True), pd.DataFrame(reps), pd.DataFrame(gates)


def by_organ(df, col):
    return {o: x.set_index("type")[col] for o, x in df.groupby("organ")}


def main(jobs: int):
    pts, reps, gates = clock(ORGANS)
    OUT.mkdir(parents=True, exist_ok=True)
    gates.to_csv(OUT / f"a442_gates{SFX}.csv", index=False)
    reps.to_parquet(OUT / f"a442_boot{SFX}.parquet")
    passed = list(dict.fromkeys(pts.organ))
    # NR3C1 and its level-matched single-gene companions, per type
    nr = pd.read_csv(OUT / "a442_nr3c1_sets.csv")
    lev, comp_lev = {}, {}
    for o in passed:
        pb = B.table(o)
        lev[o] = logcpm(pb, "NR3C1")
        comp_lev[o] = {int(r.set): logcpm(pb, r.gene) for r in nr[nr.organ == o].itertuples()}
    pts["nr3c1_logcpm"] = [lev[o].get(k, np.nan) for o, k in zip(pts.organ, pts.type)]
    off, gain = by_organ(pts, "offset_h"), by_organ(pts, "log_gain")
    tests = []
    Q, per = q_stat(off, lev)
    Qc = np.array([q_stat(off, {o: comp_lev[o][j] for o in passed})[0] for j in range(100)])
    p = perm_p(off, lev)
    tests.append(dict(test="H442.1", stat=Q, p_perm=p, companion_q05=float(np.quantile(Qc, 0.05)),
                      companion_median=float(np.median(Qc)), frac_companion_below=float((Qc <= Q).mean()),
                      passes=bool(Q < 0 and p < 0.05 and Q < np.quantile(Qc, 0.05)), **{f"rho_{o}": v for o, v in per.items()}))
    for label, kw in (("partial log gain", dict(gain=gain)), ("no lymphocytes", dict(drop_ly=True)),
                      ("partial log gain, no lymphocytes", dict(gain=gain, drop_ly=True))):
        Qx, perx = q_stat(off, lev, **kw)
        Qcx = np.array([q_stat(off, {o: comp_lev[o][j] for o in passed}, **kw)[0] for j in range(100)])
        tests.append(dict(test=f"H442.1 reported ({label})", stat=Qx, p_perm=perm_p(off, lev, **kw),
                          companion_q05=float(np.quantile(Qcx, 0.05)), companion_median=float(np.median(Qcx)),
                          frac_companion_below=float((Qcx <= Qx).mean()), **{f"rho_{o}": v for o, v in perx.items()}))
    # H442.2
    comp = companion_points(jobs)
    comp = comp[comp.organ.isin(passed)]
    comp.to_parquet(OUT / f"a442_companions{SFX}.parquet")
    R, rho = R_stat(gain, off)
    Rc = np.array([R_stat(by_organ(x, "log_gain"), by_organ(x, "offset_h"))[0] for _, x in comp.groupby("set")])
    Rb = np.array([R_stat(by_organ(x, "log_gain"), by_organ(x, "offset_h"))[0] for _, x in reps.groupby("rep")])
    tests.append(dict(test="H442.2", stat=R, companion_q05=float(np.quantile(Rc, 0.05)), companion_median=float(np.median(Rc)),
                      frac_companion_below=float((Rc <= R).mean()), boot_lo=float(np.quantile(Rb, 0.05)),
                      boot_ub95=float(np.quantile(Rb, 0.95)),
                      passes=bool(R < np.quantile(Rc, 0.05) and np.quantile(Rb, 0.95) < 0), **{f"rho_{o}": v for o, v in rho.items()}))
    pts.to_csv(OUT / f"a442_types{SFX}.csv", index=False)
    pd.DataFrame(tests).to_csv(OUT / f"a442_tests{SFX}.csv", index=False)
    print(pd.DataFrame(tests).T.to_string(), flush=True)
    pooled(pts, comp_lev)


def pooled(pts442, comp_lev442):
    """Descriptive: Q and R over the A429 + A442 organs. A429 NR3C1 and single-gene companions from the A429 pseudobulks
    and the A437 panel pseudobulks (level-matched on the A429 subsample, deciles, seed [442, 20 + organ index])."""
    from clocksync._core.controls import GC_TARGETS, IMMEDIATE_EARLY, pseudo_clock_genes
    base = C.HERE.parents[0] / "output"
    t429 = pd.read_csv(base / "a437_types.csv")
    d429 = C.DATA / "cells" / "a429_celltype_map"
    var = pd.read_csv(d429 / "genes_census.csv").drop_duplicates("sym")
    lev, comp_lev, missing = {}, {}, []
    for oi, o in enumerate(C.BATCHES["a429"]):
        pa = pd.read_parquet(d429 / f"pseudobulk_{o}.parquet")
        pg = pd.read_parquet(d429 / f"pseudobulk_{o}_a437.parquet")
        avail = (set(pa.columns) | set(pg.columns)) - {"donor", "compartment", "stratum", "role", "depth", "n_cells"}
        S = sp.load_npz(d429 / f"subsample_{o}.npz").tocsc()
        rows = pd.read_csv(d429 / f"subsample_{o}_rows.csv")
        keep = (rows.n_cells >= 20).to_numpy()
        S = S[np.flatnonzero(keep)][:, var.soma_joinid.to_numpy()].tocsr()
        frac = np.asarray(sp.diags(1 / rows.depth.to_numpy()[keep]).dot(S).mean(0)).ravel()
        lm = pd.Series(np.log(frac + 1e-12), index=var.sym.to_numpy())
        lm = lm[lm.index.isin(avail | {"NR3C1"}) & ~lm.index.isin(IMMEDIATE_EARLY) & ~lm.index.isin(GC_TARGETS)]
        genes = [g[0] for g in pseudo_clock_genes(lm, 100, np.random.default_rng([SEED, 20 + oi]), genes=["NR3C1"], n_bins=10)]
        both = pa.merge(pg[["donor", "compartment"] + [c for c in pg.columns if c not in pa.columns]], on=["donor", "compartment"])
        lev[o] = logcpm(both, "NR3C1")
        comp_lev[o] = {j: logcpm(both, g) for j, g in enumerate(genes)}
        missing.append(dict(organ=o, nr3c1_companions=len(genes), pool_genes=len(lm)))
    t = pd.concat([t429[["organ", "type", "log_gain", "offset_h"]], pts442[["organ", "type", "log_gain", "offset_h"]]])
    off, gain = by_organ(t, "offset_h"), by_organ(t, "log_gain")
    lev_all = {**lev, **{o: pts442[pts442.organ == o].set_index("type").nr3c1_logcpm for o in pts442.organ.unique()}}
    cl_all = {**comp_lev, **comp_lev442}
    organs = list(off)
    Q, per = q_stat(off, lev_all)
    Qc = np.array([q_stat(off, {o: cl_all[o][j] for o in organs})[0] for j in range(100)])
    Qp, perp = q_stat(off, lev_all, gain=gain)
    R, rho = R_stat(gain, off)
    out = pd.DataFrame([dict(stat="Q (NR3C1)", value=Q, companion_q05=float(np.quantile(Qc, 0.05)),
                             companion_median=float(np.median(Qc)), frac_companion_below=float((Qc <= Q).mean()),
                             p_perm=perm_p(off, lev_all), **{f"rho_{o}": v for o, v in per.items()}),
                        dict(stat="Q partial log gain", value=Qp, **{f"rho_{o}": v for o, v in perp.items()}),
                        dict(stat="R (log gain)", value=R, **{f"rho_{o}": v for o, v in rho.items()})])
    out.to_csv(OUT / f"a442_pooled{SFX}.csv", index=False)
    pd.DataFrame(missing).to_csv(OUT / f"a442_pooled_a429_companions{SFX}.csv", index=False)
    print(out.T.to_string(), flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=4)
    a = ap.parse_args()
    warnings.filterwarnings("ignore")
    from clocksync.config import limit_threads
    limit_threads(1)
    main(min(a.jobs, 6))
