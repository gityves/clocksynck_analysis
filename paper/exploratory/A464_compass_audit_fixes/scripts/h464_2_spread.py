"""A464 H464.2: unequal host spread. Do the robust forms of the shared rhythm S (arms matched for coverage,
`compass._coverage_match`) and of the joint offset distance Q (offsets studentised by their per-arm bootstrap SD,
`_body_stats(welch=True)`) remove the false calls that unequal sampling windows produce, and keep their power?

Design (as audit `check_window.py` / `check_q_window.py`): three stromal anchors and seven organs (amplitude 0.6-1.0,
phases -2 ... +2 h, own noise 0.1), 60 + 60 donors, depth 2e6, gene noise 0.35 for clock and non-clock genes (`tau`),
clock statistic only (no gene sets). Cells (case arm unless said):
    null_same        both arms 08-18 h
    null_narrow      control 08-18 h, case 11-15 h
    null_daynight    control 0-24 h, case 08-18 h
    power_quiet07    both 08-18 h, every compartment's amplitude x 0.7 in the case arm
    power_scatter1/2 both 08-18 h; the case arm's organs (not the anchors) shifted by N(0, s^2) h per cohort,
                     s = 1 and 2 h (RMS scatter s, as `reorganization_rule.py`)
Per cohort, two readings (`plain`: compass before A464; `robust`: S on the coverage-matched arms, Q studentised):
Holm over the four body-wide statistics (compass `_body_holm`); S called when Holm p < 0.05 (direction recorded), Q
called when Holm p < 0.05 and z > 0.

    python h464_2_spread.py --reps 30 --reps-scatter 60 --perm 500 --jobs 4
    python h464_2_spread.py --smoke       (one cohort per cell, 40 permutations)
Outputs: output/h464_2/{draws.csv, rates.csv, summary.txt}
"""

import argparse
import importlib
import sys
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from joblib import Parallel, delayed

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
sys.path.insert(0, str(ROOT / "paper" / "exploratory" / "compass_2026-12-03" / "audit"))
from common import ANCHORS, WF, arms  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from clocksync.dataset import Dataset  # noqa: E402

C = importlib.import_module("clocksync.compass")
OUT = HERE.parent / "output" / "h464_2"
TAU = 0.35
LEVELS = ("control", "case")
N = (60, 60)
ORG = [f"organ{i}" for i in range(7)]
BASE = {"fibroblast": (1.0, 0.0, 0.08), "endothelial cell": (0.9, 0.3, 0.08), "pericyte": (0.8, -0.3, 0.08),
        **{f"organ{i}": (0.6 + 0.4 * i / 6, -2 + 4 * i / 6, 0.1) for i in range(7)}}
W818 = (8, 18)
CELLS = {"null_same": (W818, W818, 0), "null_narrow": (W818, (11, 15), 0), "null_daynight": ((0, 24), W818, 0),
         "power_quiet07": (W818, W818, 0), "power_scatter1": (W818, W818, 1.0), "power_scatter2": (W818, W818, 2.0)}
STATS = ("S", "own noise", "d*", "Q")


def _change(cell, seed):
    if cell == "power_quiet07":
        return {"case": {k: dict(amp=0.7) for k in BASE}}
    s = CELLS[cell][2]
    if s:
        sh = np.random.default_rng([seed, 3]).normal(0, s, len(ORG))
        return {"case": {k: dict(shift_h=float(x)) for k, x in zip(ORG, sh)}}
    return {}


def _holm(b, S_p, Q_p):
    p = np.array([S_p, b["own noise"]["p"], b["coupling (d*)"]["p"], Q_p], float)
    return C.G.holm(p)


def one(cell, seed, perm, boot=100):
    limit_threads(1)
    t0 = time.time()
    w0, w1, _ = CELLS[cell]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        t, d = arms(BASE, _change(cell, seed), n=N, windows=(w0, w1), seed=seed, tau=TAU, with_genome=False)
        lab = d.status
        ds = Dataset(t, anchors=list(ANCHORS), donors=d, waveform=WF)
        c = C._contrast(ds, lab, LEVELS, ds.compartments, [], perm, boot, seed)
        if c.observed is None or c.null is None:
            return [dict(cell=cell, seed=seed, version=v, ok=False) for v in ("plain", "robust")]
        ks = [k for k in ds.compartments if str(c.table.status.get(k, "")) == "ok"]
        bp, bw = C._body_stats(c, ks, welch=False), C._body_stats(c, ks, welch=True)
        host = ds.fit(n_boot=0, gate=False).host
        matched, info = C._coverage_match(host, lab, LEVELS, ds.min_donors)
        S_rob = bp["shared rhythm"]
        if matched is not None:
            c_m = C._contrast(ds, matched, LEVELS, ks, [], perm, 0, seed)
            if c_m.observed is not None and c_m.null is not None:
                S_rob = C._body_stats(c_m, ks)["shared rhythm"]
        lv = float(np.nanmedian(c.table.log_V_ratio.astype(float)))
        lz = float(np.nanmedian(c.observed["log_z2_ratio"].reindex(ks)))
    rows = []
    for ver, S, Q in (("plain", bp["shared rhythm"], bp["offsets (joint)"]), ("robust", S_rob, bw["offsets (joint)"])):
        ph = _holm(bp, S["p"], Q["p"])
        rows.append(dict(cell=cell, seed=seed, version=ver, ok=True, S_est=S["estimate"], S_p=S["p"], S_holm=ph[0],
                         S_called=bool(ph[0] < C.ALPHA), S_dir=("louder" if S["estimate"] > 0 else "quieter"),
                         Q=Q["estimate"], Q_p=Q["p"], Q_z=Q["z"], Q_holm=ph[3],
                         Q_called=bool(ph[3] < C.ALPHA and Q["z"] > 0), log_V_ratio=lv, log_z2_ratio=lz,
                         R_control=info.get("anisotropy_control"), R_case=info.get("anisotropy_case"), n_kept=info.get("n_kept"),
                         matched=matched is not None, n_compartments=len(ks), seconds=time.time() - t0))
    return rows


def rates_table(d):
    d = d[d.ok.astype(bool)]
    g = d.groupby(["cell", "version"])
    r = g.agg(n=("seed", "size"), S_quieter=("S_called", lambda s: np.nan), Q_call=("Q_called", "mean"),
              share_matched=("matched", "mean"), median_log_V_ratio=("log_V_ratio", "median"),
              median_log_z2_ratio=("log_z2_ratio", "median"), median_n_kept=("n_kept", "median"),
              median_anisotropy_control=("R_control", "median"), median_anisotropy_case=("R_case", "median"))
    for name in ("quieter", "louder"):
        r[f"S_{name}"] = g.apply(lambda x, n=name: float(((x.S_called.astype(bool)) & (x.S_dir == n)).mean()))
    r["S_call"] = g.S_called.mean()
    r["n_S_false_calls"] = g.apply(lambda x: int(x.S_called.astype(bool).sum()))
    r["n_Q_false_calls"] = g.Q_called.sum().astype(int)
    return r.reset_index()


def summary(r):
    lim = {"null_same": 2 / 30, "null_narrow": 3 / 30, "null_daynight": 3 / 30}
    out = ["H464.2 unequal host spread (rules from the amendment; thresholds on rates: <= 2/30 same, <= 3/30 unequal)", ""]
    R = r.set_index(["cell", "version"])
    get = lambda c, v, col: float(R.loc[(c, v), col]) if (c, v) in R.index else np.nan
    for stat, col, pw in (("S (shared rhythm, any direction)", "S_call", "power_quiet07"),
                          ("Q (joint offsets)", "Q_call", "power_scatter1")):
        out.append(stat)
        ok_all = True
        for c, l in lim.items():
            v = get(c, "robust", col)
            ok = v <= l + 1e-9
            ok_all &= ok
            out.append(f"  (a) {c}: robust {v:.3f} (plain {get(c, 'plain', col):.3f}), limit {l:.3f}: {'PASS' if ok else 'FAIL'}")
        pr, pp = get(pw, "robust", col), get(pw, "plain", col)
        ratio = pr / pp if pp > 0 else np.nan
        ok = ratio >= 0.5
        out.append(f"  (b) power {pw}: robust {pr:.3f}, plain {pp:.3f}, ratio {ratio:.2f} (>= 0.5): "
                   f"{'PASS' if ok else 'FAIL'}")
        if col == "Q_call":
            pr2, pp2 = get("power_scatter2", "robust", col), get("power_scatter2", "plain", col)
            out.append(f"      beside: power_scatter2 robust {pr2:.3f}, plain {pp2:.3f}, ratio "
                       f"{pr2 / pp2 if pp2 > 0 else np.nan:.2f}")
        out.append(f"  H464.2 for {stat.split()[0]}: {'PASS' if ok_all and ok else 'FAIL'}\n")
    return "\n".join(out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--reps", type=int, default=30)
    ap.add_argument("--reps-scatter", type=int, default=60)
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--perm", type=int, default=500)
    ap.add_argument("--smoke", action="store_true")
    a = ap.parse_args()
    if a.smoke:
        a.reps = a.reps_scatter = 1
        a.perm = 40
        a.out = OUT.with_name("h464_2_smoke")
    else:
        a.out = OUT
    a.out.mkdir(parents=True, exist_ok=True)
    jobs = [(c, s) for c in CELLS for s in range(a.reps_scatter if "scatter" in c else a.reps)]
    rows, t0 = [], time.time()
    gen = Parallel(n_jobs=a.jobs, return_as="generator_unordered")(delayed(one)(c, s, a.perm) for c, s in jobs)
    for i, res in enumerate(gen, 1):
        rows += res
        r0 = res[0]
        print(f"[{time.time() - t0:6.0f}s] {i}/{len(jobs)} {r0['cell']} seed {r0['seed']} "
              f"{'%.0fs' % r0['seconds'] if r0.get('seconds') else 'gate failed'}", flush=True)
        if i % 20 == 0:
            pd.DataFrame(rows).to_csv(a.out / "draws.csv", index=False)
    d = pd.DataFrame(rows).sort_values(["cell", "seed", "version"])
    d.to_csv(a.out / "draws.csv", index=False)
    r = rates_table(d)
    r.to_csv(a.out / "rates.csv", index=False)
    txt = summary(r)
    (a.out / "summary.txt").write_text(txt + "\n")
    print(r.round(3).to_string(index=False))
    print(txt)


if __name__ == "__main__":
    main()
