"""A443: spike-in calibration of the fine-type map. What offset and gain difference of one fine type does the A437
criterion detect at the A429 donor counts?

Registered in paper/docs/registered_experiments.md (A443). For one type of one organ at a time, the type's rows are
edited in count space: per row the clock-plane state (A429 projection: the type's gene weights) is split into the
type x stratum mean and the deviation d; d is rotated by theta (phase spike) or scaled by e^s (gain spike); counts become
counts x exp(Xc (d' - d)) (Xc the centred waveform design, L Xc = I), rounded. Targets: offset +/-1, 2, 3 h (sign
alternating over types), log gain +/-0.5 (alternating); refit with 100 donor bootstraps (seed 443) and the A437 rule.

    paper/common/run.sh paper/exploratory/celltype_organ_atlas/scripts/a443.py --jobs 6 [--smoke]
Outputs (`../output/`): a443_spikes.csv (one row per spike), a443_summary.csv. Aggregates only.
"""
import argparse
import sys
import time
import warnings
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve()
sys.path.insert(0, str(HERE.parent))
import a429 as B  # noqa: E402
from clocksync._core.plane import gene_weights, log_fraction, projector  # noqa: E402
from clocksync.waveform import HOURS  # noqa: E402

OUT = B.OUT
N_BOOT, SEED, TAU2 = 100, 443, 0.05
PHASE_TARGETS, GAIN_TARGET = (1.0, 2.0, 3.0), 0.5
wrap = B.wrap
G = {}


def spike(pb: pd.DataFrame, k: str, theta: float = 0.0, s: float = 0.0) -> pd.DataFrame:
    """Copy of `pb` with type k's clock-plane deviations (around its stratum means) rotated by theta (rad) and scaled by e^s."""
    wf = B.WF
    genes = list(wf.genes)
    out = pb.copy()
    i = np.flatnonzero((pb.compartment == k).to_numpy())
    C = pb.iloc[i][genes].to_numpy(float)
    L = projector(wf, gene_weights(C, TAU2))
    beta = log_fraction(C, pb.depth.to_numpy(float)[i]) @ L.T
    z = beta[:, 0] + 1j * beta[:, 1]
    strat = pb.stratum.to_numpy()[i]
    mu = pd.Series(z).groupby(strat).transform("mean").to_numpy()
    d = z - mu
    dz = d * (np.exp(s + 1j * theta) - 1)
    Xc = wf.X - wf.X.mean(0)  # centred design: L Xc = I (projector centres over genes)
    dy = np.column_stack([dz.real, dz.imag]) @ Xc.T
    out.loc[out.index[i], genes] = np.rint(C * np.exp(dy))
    return out


def init(state):
    G.update(state)
    B.limit_threads(1)
    warnings.filterwarnings("ignore")


def task(job):
    o, k, kind, target = job
    pb, anc, obs = G["pb"][o], G["anchors"][o], G["obs"][(o, k)]
    if kind == "phase":
        theta, s = (target - obs.offset_h) / HOURS, 0.0  # HOURS = h per radian
    else:
        theta, s = 0.0, target - obs.log_gain
    x = spike(pb, k, theta, s)
    ds = B.make_dataset(x, B.WF, anc)
    try:
        tab, la, off = B.boot_fit(ds, G["n_boot"], seed=SEED)
    except Exception as e:  # noqa: BLE001
        return dict(organ=o, type=k, kind=kind, target=target, error=f"{type(e).__name__}: {e}"[:200])
    est_o, est_g = float(tab.offset_h[k]), float(tab.log_amp_rel[k])
    olo, ohi = est_o + np.quantile(wrap(off[k] - est_o), [0.05, 0.95])
    glo, ghi = np.quantile(la[k].dropna(), [0.05, 0.95])
    if kind == "phase":
        ci = bool(olo > 0 or ohi < 0)
        band = bool(est_o < obs.companion_q05 or est_o > obs.companion_q95)
    else:
        ci = bool(glo > 0 or ghi < 0)
        band = bool(est_g < obs.g05 or est_g > obs.g95)
    return dict(organ=o, type=k, donors=int(obs.donors), kind=kind, target=target, start_offset=obs.offset_h,
                start_log_gain=obs.log_gain, est_offset=est_o, offset_lo=olo, offset_hi=ohi, est_log_gain=est_g,
                log_gain_lo=glo, log_gain_hi=ghi, ci_excludes_0=ci, outside_companions=band, detected=ci and band, error="")


def summary(r: pd.DataFrame) -> pd.DataFrame:
    rows = []
    ph = r[r.kind == "phase"].copy()
    ph["abs_target"] = ph.target.abs()
    ph["tercile"] = pd.qcut(ph.donors.rank(method="first"), 3, labels=["low", "mid", "high"])
    for keys, x in [(("all",), ph)] + [((o,), x) for o, x in ph.groupby("organ")] + \
                   [((f"donors {t}",), x) for t, x in ph.groupby("tercile", observed=True)]:
        for a, y in x.groupby("abs_target"):
            rows.append(dict(set=keys[0], kind="phase", abs_target=a, n=len(y), detected=y.detected.mean(),
                             ci_only=y.ci_excludes_0.mean(), donors_median=y.donors.median()))
    # recovery: estimated change vs injected change (from the observed start), all phase spikes
    inj = wrap(ph.target - ph.start_offset)
    got = wrap(ph.est_offset - ph.start_offset)
    rows.append(dict(set="all", kind="phase recovery", slope=float(np.sum(inj * got) / np.sum(inj ** 2)),
                     median_abs_error_h=float(np.median(np.abs(wrap(ph.est_offset - ph.target))))))
    # donors at which a 1 h offset reaches 0.8 detection (logistic on log donors)
    one = ph[ph.abs_target == 1.0]
    if one.detected.nunique() == 2:
        from scipy.optimize import minimize
        xx, yy = np.log(one.donors.to_numpy(float)), one.detected.to_numpy(float)
        nll = lambda b: np.sum(np.logaddexp(0, b[0] + b[1] * xx) - yy * (b[0] + b[1] * xx))
        b = minimize(nll, [0.0, 0.0]).x
        rows.append(dict(set="all", kind="phase 1 h: donors for 0.8", value=float(np.exp((np.log(4) - b[0]) / b[1])) if b[1] > 0 else np.nan))
    g = r[r.kind == "gain"]
    inj = g.target - g.start_log_gain
    got = g.est_log_gain - g.start_log_gain
    rows.append(dict(set="all", kind="gain", abs_target=GAIN_TARGET, n=len(g), detected=g.detected.mean(),
                     ci_only=g.ci_excludes_0.mean(), slope=float(np.sum(inj * got) / np.sum(inj ** 2))))
    for o, y in g.groupby("organ"):
        rows.append(dict(set=o, kind="gain", abs_target=GAIN_TARGET, n=len(y), detected=y.detected.mean(), ci_only=y.ci_excludes_0.mean()))
    return pd.DataFrame(rows)


def main(jobs: int, smoke: bool):
    t0 = time.time()
    types = pd.read_csv(OUT / "a437_types.csv").dropna(subset=["offset_h"])
    comp = pd.read_parquet(OUT / "a437_companions.parquet")
    q = comp.groupby(["organ", "type"]).log_gain.quantile([0.05, 0.95]).unstack()
    q.columns = ["g05", "g95"]
    types = types.merge(q, left_on=["organ", "type"], right_index=True)
    st = dict(pb={}, anchors={}, obs={}, n_boot=2 if smoke else N_BOOT)
    for o in B.ORGANS:
        pb, comps, anc, rule = B.setup_organ(o)
        st["pb"][o], st["anchors"][o] = pb, anc
    jobs_ = []
    for j, r in enumerate(types.itertuples()):
        st["obs"][(r.organ, r.type)] = r
        sign = 1 if j % 2 == 0 else -1
        jobs_ += [(r.organ, r.type, "phase", sign * t) for t in PHASE_TARGETS]
        jobs_.append((r.organ, r.type, "gain", sign * GAIN_TARGET))
    if smoke:
        jobs_ = [x for x in jobs_ if x[0] == "kidney"][:8]
    rows = []
    with Pool(jobs, initializer=init, initargs=(st,)) as p:
        for n, res in enumerate(p.imap_unordered(task, jobs_, chunksize=1)):
            rows.append(res)
            if n % 10 == 0:
                print(f"{n + 1}/{len(jobs_)} spikes, {time.time() - t0:.0f}s", flush=True)
    r = pd.DataFrame(rows)
    sfx = "_smoke" if smoke else ""
    r.to_csv(OUT / f"a443_spikes{sfx}.csv", index=False)
    ok = r[r.error == ""]
    s = summary(ok)
    s.to_csv(OUT / f"a443_summary{sfx}.csv", index=False)
    print(f"errors: {(r.error != '').sum()}")
    print(s.to_string(), flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--smoke", action="store_true")
    a = ap.parse_args()
    main(min(a.jobs, 6), a.smoke)
