"""A509: half-sampling intervals for the A507 shape-limited rule (registered 2026-12-17).

The A507 generator and scenarios, unchanged, at more designs (amplitude 2.0 at n 20-300, amplitude 1.0 at n 20-70).
Coupling interval as compass (donor bootstrap with replacement, host fixed). Template-free volume ratio and capture:
  half   B half-samples (m = n // 2, no repeated donor), reverse-percentile limits (registered candidate);
  a507   percentile limits of the with-replacement draws (A507; descriptive comparison).

    python a509.py single [--jobs 3]     -> output/single.csv
    python a509.py contrast [--jobs 3]   -> output/contrast.csv
    python a509.py summary               -> output/{single_cells,contrast_cells,tests}.csv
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

from clocksync._core import host as A
from clocksync._core.plane import log_fraction
from clocksync._core.study import _template_free
from clocksync.config import limit_threads
from clocksync.waveform import gtex

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "A507_shape_robust_calls" / "scripts"))
import a507  # noqa: E402
from a507 import ANCHORS, CAP_TOL, CONTRAST, DETACHED_C, SINGLE, VOL_MIN, WINDOWS, wilson_lo  # noqa: E402

OUT = Path(__file__).resolve().parents[1] / "output"
SEED, N_BOOT, REPS = 509, 200, 200
DESIGNS = [(2.0, 20), (2.0, 40), (2.0, 70), (2.0, 300), (1.0, 20), (1.0, 40), (1.0, 70)]
PRIMARY = {(2.0, 70), (2.0, 300)}  # the A507 cells (H509.2, H509.4 shape)


def readouts(ds, rng) -> dict:
    """Coupling (on_host) with its with-replacement interval; volume ratio and capture with both intervals."""
    d, st, X = ds.data, ds.study, ds.waveform.X
    y_all = log_fraction(st.counts, st.depth)
    y_all = y_all - y_all.mean(1, keepdims=True)
    hs = A._hosts(d, list(ANCHORS), list(ANCHORS) + ["T"])
    vols = []
    for a in ANCHORS:
        i, j = A.host_rows(d, a, hs[a])
        vols.append(_template_free(y_all[i], hs[a].f[j], d.stratum[i], X)[0])
    va = float(np.mean(vols))
    ratio = lambda v: np.sqrt(np.maximum(np.asarray(v, float), 0.0) / va) if va > 0 else np.full(np.shape(v), np.nan)  # noqa: E731
    h = hs["T"]
    i, j = A.host_rows(d, "T", h)
    y, f, q = y_all[i], h.f[j], d.stratum[i]
    vol, cap = _template_free(y, f, q, X)
    donors = d.resection[i]
    n = len(donors)
    rows = {r: np.flatnonzero((d.compartment == "T") & (d.resection == r)) for r in donors}
    pos = {r: k for k, r in enumerate(donors)}
    bc, bv, bp, hv, hp = [], [], [], [], []
    for _ in range(N_BOOT):
        draw = rng.choice(donors, n, replace=True)
        try:
            bc.append(float(A.on_host_drawn(d, "T", h, draw, rows=rows)["coupling"]))
            k = np.array([pos[r] for r in draw])
            v, c = _template_free(y[k], f[k], q[k], X)
            bv.append(v)
            bp.append(c)
        except (np.linalg.LinAlgError, ValueError):
            pass
        k = rng.choice(n, n // 2, replace=False)
        try:
            v, c = _template_free(y[k], f[k], q[k], X)
            hv.append(v)
            hp.append(c)
        except (np.linalg.LinAlgError, ValueError):
            pass
    bc, bv, bp, hv, hp = map(np.asarray, (bc, bv, bp, hv, hp))
    vr = float(ratio(vol))
    dv, dp = ratio(hv) - vr, hp - cap
    out = dict(n_donors=n, coupling=float(A.on_host(d, "T", h)["coupling"]), coupling_hi=np.nanquantile(bc, 0.975),
               vol_ratio=vr, capture=cap,
               vol_ratio_lo=vr - np.nanquantile(dv, 0.95) if dv.size else np.nan,
               capture_hi=float(np.clip(cap - np.nanquantile(dp, 0.05), 0, 1)) if np.isfinite(dp).any() else np.nan,
               vol_ratio_lo_a507=np.nanquantile(ratio(bv), 0.05) if bv.size else np.nan,
               capture_hi_a507=np.nanquantile(bp, 0.95) if np.isfinite(bp).any() else np.nan,
               n_half=len(hv))
    for s in ("", "_a507"):
        out[f"shape_limited{s}"] = bool(out[f"capture_hi{s}"] < CAP_TOL and out[f"vol_ratio_lo{s}"] > VOL_MIN)
    out["detached_old"] = bool(out["coupling_hi"] < DETACHED_C)
    out["detached_new"] = out["detached_old"] and not out["shape_limited"]
    out["detached_new_a507"] = out["detached_old"] and not out["shape_limited_a507"]
    return out | dict(_bc=bc, _dp=dp, _cap=cap)


_G = {}


def _init():
    limit_threads(1)
    warnings.filterwarnings("ignore")
    _G.update(g=gtex(), panel=a507.plausible_shapes())


def _data(kind, window, amp, n, rng):
    a507.AMPLITUDE = amp  # read by a507.dataset at call time
    return a507.dataset(kind, window, n, rng, _G["g"], _G["panel"])


def single_one(task) -> dict:
    kind, window, amp, n, rep, seed = task
    rng = np.random.default_rng([seed, 1, SINGLE.index(kind), list(WINDOWS).index(window), int(amp * 10), n, rep])
    key = dict(scenario=kind, window=window, amplitude=amp, n=n, rep=rep)
    try:
        r = readouts(_data(kind, window, amp, n, rng), rng)
    except (np.linalg.LinAlgError, ValueError) as e:
        return key | dict(error=str(e)[:80])
    return key | {k: v for k, v in r.items() if not k.startswith("_")}


def contrast_one(task) -> dict:
    kind, window, amp, n, rep, seed = task
    rng = np.random.default_rng([seed, 2, CONTRAST.index(kind), list(WINDOWS).index(window), int(amp * 10), n, rep])
    key = dict(scenario=kind, window=window, amplitude=amp, n=n, rep=rep)
    arm_b = {"null": "correct", "shape": "reversed3", "loss": "partial"}[kind]
    try:
        ra = readouts(_data("correct", window, amp, n, rng), rng)
        rb = readouts(_data(arm_b, window, amp, n, rng), rng)
    except (np.linalg.LinAlgError, ValueError) as e:
        return key | dict(error=str(e)[:80])
    m = min(len(ra["_bc"]), len(rb["_bc"]))
    less = bool(np.nanquantile(ra["_bc"][:m] - rb["_bc"][:m], 0.025) > 0)
    m = min(len(ra["_dp"]), len(rb["_dp"]))
    diff = rb["_cap"] - ra["_cap"]
    up = diff - np.nanquantile(rb["_dp"][:m] - ra["_dp"][:m], 0.05) if m and np.isfinite(diff) else np.nan
    flag = bool(up < 0)
    return key | dict(coupling_a=ra["coupling"], coupling_b=rb["coupling"], capture_a=ra["capture"],
                      capture_b=rb["capture"], capture_diff_hi=up, less_coupled=less, shape_flag=flag,
                      flagged_call=less and flag)


def run(fn, kinds, jobs, reps, seed, path):
    tasks = [(k, w, a, n, r, seed) for k in kinds for w in WINDOWS for a, n in DESIGNS for r in range(reps)]
    tasks.sort(key=lambda t: -t[3])
    rows, t0 = [], time.time()
    if path.exists():  # resume: every task has its own seed, so a resumed run equals a fresh one
        rows = pd.read_csv(path, keep_default_na=False, na_values=[""]).to_dict("records")
        done = {(r["scenario"], r["window"], float(r["amplitude"]), int(r["n"]), int(r["rep"])) for r in rows}
        tasks = [t for t in tasks if (t[0], t[1], float(t[2]), t[3], t[4]) not in done]
        print(f"{path.name}: resuming, {len(rows)} rows kept, {len(tasks)} to run", flush=True)
    with Pool(jobs, initializer=_init) as pool:
        for i, row in enumerate(pool.imap_unordered(fn, tasks, chunksize=2)):
            rows.append(row)
            if (i + 1) % 200 == 0 or i + 1 == len(tasks):
                print(f"{path.name}: {len(rows)} rows, {i + 1}/{len(tasks)} this run, {(time.time() - t0) / 60:.1f} min", flush=True)
                pd.DataFrame(rows).to_csv(path, index=False)


# ---- summary ---------------------------------------------------------------------------------------------------
def exceeds(x, bound) -> bool:
    return wilson_lo(int(x.sum()), len(x)) > bound


def summary(out: Path) -> None:
    s = pd.read_csv(out / "single.csv", keep_default_na=False, na_values=[""])
    s = s[s["error"].isna()] if "error" in s else s
    g = ["scenario", "window", "amplitude", "n"]
    s["inside"] = (s.vol_ratio_lo <= s.vol_ratio + 1e-12) & (s.capture_hi >= s.capture - 1e-12)
    s["inside_ok"] = s[["vol_ratio", "vol_ratio_lo", "capture", "capture_hi"]].notna().all(1)
    cells = s.groupby(g).agg(reps=("rep", "size"), coupling=("coupling", "median"), coupling_hi=("coupling_hi", "median"),
                             vol_ratio=("vol_ratio", "median"), capture=("capture", "median"),
                             detached_old=("detached_old", "mean"), detached_new=("detached_new", "mean"),
                             shape_limited=("shape_limited", "mean"), shape_limited_a507=("shape_limited_a507", "mean"),
                             detached_new_a507=("detached_new_a507", "mean"))
    inside = s[s.inside_ok].groupby(g).inside.mean().rename("inside")
    cells = cells.join(inside)
    cells.to_csv(out / "single_cells.csv")
    print(cells.round(3).to_string())
    tests = []

    ok, det = True, []  # H509.1
    for key, d in s[s.scenario.isin(["correct", "plausible"])].groupby(g):
        ok &= not exceeds(d.shape_limited, 0.05)
        det.append(f"{key}: {d.shape_limited.mean():.3f}")
    tests.append(dict(test="H509.1", passes=ok, detail="; ".join(det)))

    ok, det = True, []  # H509.2 (A507 cells)
    for key, d in s[s.scenario.isin(["reversed3", "reversed5"])].groupby(g):
        old = d[d.detached_old]
        caught = old.shape_limited.mean() if len(old) >= 20 else np.nan
        if (key[2], key[3]) in PRIMARY:
            ok &= not exceeds(d.detached_new, 0.05) and (np.isnan(caught) or caught >= 0.80)
        det.append(f"{key}{'' if (key[2], key[3]) in PRIMARY else ' (descr.)'}: detached new {d.detached_new.mean():.3f} "
                   f"(old {d.detached_old.mean():.3f}), shape-limited | old {caught:.2f} ({len(old)})")
    tests.append(dict(test="H509.2", passes=ok, detail="; ".join(det)))

    ok, det = True, []  # H509.3
    for key, d in s[s.scenario.isin(["detached", "partial"])].groupby(g):
        old = d[d.detached_old]
        kept = old.detached_new.mean() if len(old) >= 20 else np.nan
        ok &= np.isnan(kept) or kept >= 0.95
        det.append(f"{key}: kept {kept:.3f} of {len(old)}")
    tests.append(dict(test="H509.3", passes=ok, detail="; ".join(det)))

    c = pd.read_csv(out / "contrast.csv", keep_default_na=False, na_values=[""])
    c = c[c["error"].isna()] if "error" in c else c
    cc = c.groupby(g).agg(reps=("rep", "size"), coupling_a=("coupling_a", "median"), coupling_b=("coupling_b", "median"),
                          capture_a=("capture_a", "median"), capture_b=("capture_b", "median"),
                          less_coupled=("less_coupled", "mean"), shape_flag=("shape_flag", "mean"),
                          flagged_call=("flagged_call", "mean"))
    cc.to_csv(out / "contrast_cells.csv")
    print(cc.round(3).to_string())
    ok, det = True, []  # H509.4
    for key, d in c.groupby(g):
        calls = d[d.less_coupled]
        if key[0] == "shape":
            r = calls.shape_flag.mean() if len(calls) >= 20 else np.nan
            if (key[2], key[3]) in PRIMARY:
                ok &= np.isnan(r) or r >= 0.80
            det.append(f"{key}: flagged {r:.2f} of {len(calls)} calls")
        elif key[0] == "loss":
            ok &= not (len(calls) >= 20 and exceeds(calls.shape_flag, 0.05))
            det.append(f"{key}: flagged {calls.shape_flag.mean():.3f} of {len(calls)} calls")
        else:
            ok &= not exceeds(d.shape_flag, 0.05)
            det.append(f"{key}: flag {d.shape_flag.mean():.3f}")
    tests.append(dict(test="H509.4", passes=ok, detail="; ".join(det)))

    ok, det = True, []  # H509.5
    for key, d in s[s.scenario.isin(["correct", "plausible", "detached", "partial"]) & s.inside_ok].groupby(g):
        r = d.inside.mean()
        ok &= r >= 0.99
        det.append(f"{key}: {r:.3f}")
    tests.append(dict(test="H509.5", passes=ok, detail="; ".join(det)))

    t = pd.DataFrame(tests)
    t.to_csv(out / "tests.csv", index=False)
    for _, r in t.iterrows():
        print(f"{r.test}: {'PASS' if r.passes else 'FAIL'} -- {r.detail}")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=["single", "contrast", "summary"])
    ap.add_argument("--jobs", type=int, default=3)
    ap.add_argument("--reps", type=int, default=REPS)
    ap.add_argument("--seed", type=int, default=SEED)
    ap.add_argument("--out", default=str(OUT))
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    if a.stage == "single":
        run(single_one, SINGLE, a.jobs, a.reps, a.seed, out / "single.csv")
    elif a.stage == "contrast":
        run(contrast_one, CONTRAST, a.jobs, a.reps, a.seed, out / "contrast.csv")
    else:
        summary(out)


if __name__ == "__main__":
    main()
