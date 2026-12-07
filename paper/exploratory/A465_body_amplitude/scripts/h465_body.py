"""A465: body-wide amplitude between two arms. H465.1: the timed body amplitude (compass `_timed_body`, recorded
sampling times; studentised per arm, pre-scoring change) in place of the shared rhythm S; H465.2: the untimed S called only when both arms' deconvolved host
anisotropy (`_arm_anisotropy`) is below COVER_GATE (0.35).

Design (A464 H464.2): three stromal anchors and seven organs (amplitude 0.6-1.0, phases -2 ... +2 h, own noise 0.1),
60 + 60 donors, depth 2e6, gene noise 0.35, simulator jitter 1 h, clock statistic only (no gene sets), seeds
1000-1029. Recorded time of a donor = its sampling-window draw (the simulator adds the 1 h jitter to the internal phase
only). Cells: see CELLS (control window, case window, case amplitude factor in every compartment).
A body statistic is called when its Holm p over the four body-wide statistics < 0.05 (S or its replacement, own noise,
d*, joint offsets studentised as in compass); with the gate closed, S leaves the family (Holm over three).

    python h465_body.py --reps 30 --perm 500 --jobs 4
    python h465_body.py --smoke        (one cohort per cell, 40 permutations, seeds 9000+, not the registered ones)
Outputs: output/h465/{draws.csv, rates.csv, summary.txt}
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
OUT = HERE.parent / "output" / "h465"
TAU = 0.35
LEVELS = ("control", "case")
N = (60, 60)
SEED0 = 1000
BASE = {"fibroblast": (1.0, 0.0, 0.08), "endothelial cell": (0.9, 0.3, 0.08), "pericyte": (0.8, -0.3, 0.08),
        **{f"organ{i}": (0.6 + 0.4 * i / 6, -2 + 4 * i / 6, 0.1) for i in range(7)}}
W818, DAY = (8, 18), (0, 24)
CELLS = {"null_same": (W818, W818, 1.0), "null_mid": (W818, (10, 16), 1.0), "null_narrow": (W818, (11, 15), 1.0),
         "null_daynight": (DAY, W818, 1.0), "null_round": (DAY, DAY, 1.0), "power_quiet07": (W818, W818, 0.7),
         "power_quiet07_wide": (W818, DAY, 0.7), "power_quiet07_round": (DAY, DAY, 0.7)}


def recorded_times(windows, seed):
    """The sampling-window draws of `arms` (simulate seeds seed * 7 + j; its first draw), by donor label."""
    out = {}
    for j, (arm, w) in enumerate(zip(LEVELS, windows)):
        t = np.random.default_rng(seed * 7 + j).uniform(*w, N[j])
        out.update({f"{arm[:3]}{j}_r{i:03d}": x for i, x in enumerate(t)})
    return pd.Series(out)


def one(cell, seed, perm, boot=100):
    limit_threads(1)
    t0 = time.time()
    w0, w1, amp = CELLS[cell]
    change = {"case": {k: dict(amp=amp) for k in BASE}} if amp != 1 else {}
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        t, d = arms(BASE, change, n=N, windows=(w0, w1), seed=seed, tau=TAU, with_genome=False)
        lab = d.status
        ds = Dataset(t, anchors=list(ANCHORS), donors=d, waveform=WF)
        c = C._contrast(ds, lab, LEVELS, ds.compartments, [], perm, boot, seed)
        if c.observed is None or c.null is None:
            return dict(cell=cell, seed=seed, ok=False)
        ks = [k for k in ds.compartments if str(c.table.status.get(k, "")) == "ok"]
        b = C._body_stats(c, ks, welch=True)
        tb = C._timed_body(ds, lab, LEVELS, recorded_times((w0, w1), seed), perm, seed)
        gate = C._arm_anisotropy(ds, lab, LEVELS)
    rest = [b["own noise"]["p"], b["coupling (d*)"]["p"], b["offsets (joint)"]["p"]]
    S, B = b["shared rhythm"], tb
    s_holm = C.G.holm(np.array([S["p"], *rest], float))[0]
    b_holm = C.G.holm(np.array([B["p"], *rest], float))[0] if B else np.nan
    open_ = all(a < C.COVER_GATE for a in gate.values())
    word = lambda e: "louder" if e > 0 else "quieter"
    return dict(cell=cell, seed=seed, ok=True, S_est=S["estimate"], S_p=S["p"], S_holm=s_holm,
                S_called=bool(s_holm < C.ALPHA), S_dir=word(S["estimate"]),
                B_est=B["estimate"] if B else np.nan, B_p=B["p"] if B else np.nan, B_holm=b_holm,
                B_called=bool(b_holm < C.ALPHA), B_dir=word(B["z"]) if B else "", B_z=B["z"] if B else np.nan,
                gate_open=open_, S_gated_called=bool(open_ and s_holm < C.ALPHA),
                aniso_control=gate["control"], aniso_case=gate["case"],
                log_V_ratio=float(np.nanmedian(c.table.log_V_ratio.astype(float))), n_compartments=len(ks),
                seconds=time.time() - t0)


def rates_table(d):
    d = d[d.ok.astype(bool)].copy()
    rows = []
    for cell, x in d.groupby("cell"):
        r = dict(cell=cell, n=len(x), gate_open=x.gate_open.mean(), median_log_V_ratio=x.log_V_ratio.median(),
                 median_B=x.B_est.median(), median_S=x.S_est.median(),
                 median_aniso_control=x.aniso_control.median(), median_aniso_case=x.aniso_case.median())
        for s, col in (("S", "S_called"), ("B", "B_called"), ("S_gated", "S_gated_called")):
            dcol = "B_dir" if s == "B" else "S_dir"
            called = x[col].astype(bool)
            r[f"{s}_call"] = called.mean()
            r[f"{s}_quieter"] = (called & (x[dcol] == "quieter")).mean()
            r[f"{s}_louder"] = (called & (x[dcol] == "louder")).mean()
            r[f"n_{s}_calls"] = int(called.sum())
        rows.append(r)
    return pd.DataFrame(rows)


def summary(r):
    R = r.set_index("cell")
    g = lambda c, col: float(R.loc[c, col]) if c in R.index else np.nan
    nulls = [c for c in CELLS if c.startswith("null")]
    out = ["A465 body-wide amplitude (calls = Holm p < 0.05 over the four body-wide statistics; limit 3/30 per null "
           "cell)", ""]
    ok1 = True
    out.append("H465.1 timed body amplitude B")
    for c in nulls:
        v = g(c, "B_call")
        ok = v <= 0.10 + 1e-9
        ok1 &= ok
        out.append(f"  (a) {c}: B {v:.3f} ({int(g(c, 'n_B_calls'))} of {int(g(c, 'n'))}; untimed S {g(c, 'S_call'):.3f}):"
                   f" {'PASS' if ok else 'FAIL'}")
    pb, ps = g("power_quiet07", "B_quieter"), g("power_quiet07", "S_quieter")
    ok = ps > 0 and pb >= 0.8 * ps
    out.append(f"  (b) power_quiet07 'quieter': B {pb:.3f}, untimed S {ps:.3f}, ratio {pb / ps if ps > 0 else np.nan:.2f}"
               f" (>= 0.80): {'PASS' if ok else 'FAIL'}")
    for c in ("power_quiet07_wide", "power_quiet07_round"):
        out.append(f"      beside: {c}: B quieter {g(c, 'B_quieter'):.3f}, louder {g(c, 'B_louder'):.3f}; untimed S "
                   f"quieter {g(c, 'S_quieter'):.3f}, louder {g(c, 'S_louder'):.3f}")
    out.append(f"  H465.1: {'PASS' if ok1 and ok else 'FAIL'}\n")
    ok2 = True
    out.append("H465.2 untimed S behind the coverage gate (both arms' anisotropy < "
               f"{C.COVER_GATE})")
    for c in nulls:
        v = g(c, "S_gated_call")
        ok = v <= 0.10 + 1e-9
        ok2 &= ok
        out.append(f"  (a) {c}: gated S {v:.3f} (ungated {g(c, 'S_call'):.3f}; gate open {g(c, 'gate_open'):.3f}): "
                   f"{'PASS' if ok else 'FAIL'}")
    pg, pu = g("power_quiet07_round", "S_gated_quieter"), g("power_quiet07_round", "S_quieter")
    ok = pu > 0 and pg >= 0.5 * pu
    out.append(f"  (b) power_quiet07_round 'quieter': gated {pg:.3f}, ungated {pu:.3f}, ratio "
               f"{pg / pu if pu > 0 else np.nan:.2f} (>= 0.50): {'PASS' if ok else 'FAIL'}")
    out.append("      gate open per cell: " + ", ".join(f"{c} {g(c, 'gate_open'):.2f}" for c in CELLS))
    out.append(f"  H465.2: {'PASS' if ok2 and ok else 'FAIL'}")
    return "\n".join(out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--reps", type=int, default=30)
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--perm", type=int, default=500)
    ap.add_argument("--smoke", action="store_true")
    a = ap.parse_args()
    out, s0 = OUT, SEED0
    if a.smoke:
        a.reps, a.perm, out, s0 = 1, 40, OUT.with_name("h465_smoke"), 9000
    out.mkdir(parents=True, exist_ok=True)
    jobs = [(c, s0 + s) for c in CELLS for s in range(a.reps)]
    rows, t0 = [], time.time()
    gen = Parallel(n_jobs=a.jobs, return_as="generator_unordered")(delayed(one)(c, s, a.perm) for c, s in jobs)
    for i, res in enumerate(gen, 1):
        rows.append(res)
        print(f"[{time.time() - t0:6.0f}s] {i}/{len(jobs)} {res['cell']} seed {res['seed']} "
              f"{'%.0fs' % res['seconds'] if res.get('ok') else 'gate failed'}", flush=True)
        if i % 20 == 0:
            pd.DataFrame(rows).to_csv(out / "draws.csv", index=False)
    d = pd.DataFrame(rows).sort_values(["cell", "seed"])
    d.to_csv(out / "draws.csv", index=False)
    r = rates_table(d)
    r.to_csv(out / "rates.csv", index=False)
    txt = summary(r)
    (out / "summary.txt").write_text(txt + "\n")
    print(r.round(3).to_string(index=False))
    print(txt)


if __name__ == "__main__":
    main()
