"""A507: shape-robust coupling calls from the template-free readouts (registered 2026-12-16).

A compartment's host-coupled clock-gene variation is read without its template (template-free volume: each gene
regressed on the host's states; capture: the share of that variation in the reference plane, `Study.template_free`).
Rules tested (fixed host, donor bootstrap of the target, B = 200):
  shape-limited   capture_hi (one-sided 95 %) < 0.8 and vol_ratio_lo (one-sided 5 %) > 0.25, where vol_ratio =
                  sqrt(template-free volume of the target / mean of the anchors'): the target tracks the host in
                  directions the plane misses, so its coupling is under-read;
  detached        coupling_hi (97.5 %) < 0.30 (the A469 bound) and not shape-limited;
  contrast flag   "less coupled" (2.5 % quantile of coupling_A - coupling_B > 0) flagged "shape changed" when the 95 %
                  upper limit of capture_B - capture_A is < 0.

    python a507.py single [--jobs 6]   # one-arm scenarios  -> output/single.csv
    python a507.py contrast [--jobs 6] # two-arm scenarios  -> output/contrast.csv
    python a507.py summary             # H507.1-4           -> output/{single_cells,contrast_cells,tests}.csv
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

from clocksync import simulate as sim
from clocksync._core import host as A
from clocksync._core.plane import log_fraction
from clocksync._core.study import _centre
from clocksync.config import limit_threads
from clocksync.dataset import Dataset
from clocksync.waveform import HOURS, gtex

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "A504_stage_gates" / "scripts"))
from a504 import ANCHOR_Z, ANCHORS, plausible_shapes, target_shape  # noqa: E402

OUT = Path(__file__).resolve().parents[1] / "output"
SEED, N_BOOT = 507, 200
AMPLITUDE, TAU, DEPTH, PSI, SHIFT_SD = 2.0, 0.35, 3e6, 0.05, 0.2
TARGET_Z = 0.8 * np.exp(1j * 2.0 / HOURS)
PSI_PARTIAL = 4.0  # loud own noise: true coupling about 0.14 round the clock
DETACHED_C, CAP_TOL, VOL_MIN = 0.30, 0.8, 0.25
WINDOWS = {"day": ((0.0, 24.0), 0.0), "hospital": ((8.0, 18.0), 1.0)}
NS = (70, 300)
SINGLE = ("correct", "plausible", "reversed3", "reversed5", "amp5", "detached", "partial")
CONTRAST = ("null", "shape", "loss")
REPS = 200


# ---- simulation ------------------------------------------------------------------------------------------------
def target(kind: str, rng, g, panel) -> sim.Compartment:
    if kind == "detached":
        return sim.Compartment(z=TARGET_Z, psi=PSI, coupled=False)
    if kind == "partial":
        return sim.Compartment(z=TARGET_Z, psi=PSI_PARTIAL)
    shape = kind if kind in ("plausible", "reversed3", "reversed5", "amp5") else "correct"
    _, shift, gain = target_shape(shape, rng, list(g.genes), panel)
    return sim.Compartment(z=TARGET_Z, psi=PSI, gene_shift_h=shift, gene_gain=gain)


def dataset(kind: str, window: str, n: int, rng, g, panel) -> Dataset:
    comps = {a: sim.Compartment(z=za, psi=PSI) for a, za in zip(ANCHORS, ANCHOR_Z)}
    comps["T"] = target(kind, rng, g, panel)
    win, jit = WINDOWS[window]
    t, _ = sim.simulate(g, comps, n=n, window_h=win, jitter_h=jit, amplitude=AMPLITUDE, depth=DEPTH, tau=TAU,
                        shift_sd=SHIFT_SD, seed=int(rng.integers(2 ** 31)))
    return Dataset(t.rename(columns={"resection": "donor"}), anchors=list(ANCHORS), waveform=g)


# ---- readouts --------------------------------------------------------------------------------------------------
def template_free(y: np.ndarray, f: np.ndarray, q: np.ndarray, X: np.ndarray) -> tuple[float, float]:
    """Template-free volume and capture of a target (rows y, gene-centred log fractions) on host states f, as
    `Study.template_free`."""
    yc, fc = _centre(y, q), _centre(f, q)
    n, G = yc.shape
    df = n - (q.max() + 1) - 2
    B = np.linalg.solve(fc.T @ fc, fc.T @ yc)
    E = yc - fc @ B
    D = np.column_stack([np.ones(G), X])
    P = np.eye(G) - D @ np.linalg.pinv(D)

    def explained(M):
        return np.trace(M @ B.T @ (fc.T @ fc) @ B @ M) - 2 * np.trace(M @ (E.T @ E) @ M) / df

    tot = explained(np.eye(G))
    cap = 1.0 - max(explained(P), 0.0) / tot if tot > 0 else np.nan
    return max(tot, 0.0) / n, float(np.clip(cap, 0.0, 1.0))


def readouts(ds: Dataset, rng) -> dict:
    """Coupling (on_host, as compass), template-free volume ratio and capture of T, with fixed-host donor bootstraps."""
    d, st, X = ds.data, ds.study, ds.waveform.X
    y_all = log_fraction(st.counts, st.depth)
    y_all = y_all - y_all.mean(1, keepdims=True)
    hs = A._hosts(d, list(ANCHORS), list(ANCHORS) + ["T"])
    vols = []
    for a in ANCHORS:
        i, j = A.host_rows(d, a, hs[a])
        vols.append(template_free(y_all[i], hs[a].f[j], pd.factorize(d.stratum[i])[0], X)[0])
    va = float(np.mean(vols))
    h = hs["T"]
    i, j = A.host_rows(d, "T", h)
    q = pd.factorize(d.stratum[i])[0]
    oh = A.on_host(d, "T", h)
    vol, cap = template_free(y_all[i], h.f[j], q, X)
    donors = d.resection[i]
    rows = {r: np.flatnonzero((d.compartment == "T") & (d.resection == r)) for r in donors}
    pos = {r: k for k, r in enumerate(donors)}
    bc, bv, bp = [], [], []
    for _ in range(N_BOOT):
        draw = rng.choice(donors, len(donors), replace=True)
        try:
            bc.append(float(A.on_host_drawn(d, "T", h, draw, rows=rows)["coupling"]))
            k = np.array([pos[r] for r in draw])
            v, c = template_free(y_all[i][k], h.f[j][k], q[k], X)
            bv.append(v)
            bp.append(c)
        except (np.linalg.LinAlgError, ValueError):
            continue
    bc, bv, bp = map(np.asarray, (bc, bv, bp))
    ratio = lambda v: np.sqrt(np.maximum(v, 0.0) / va) if va > 0 else np.nan  # noqa: E731
    out = dict(coupling=float(oh["coupling"]), coupling_lo=np.nanquantile(bc, 0.025),
               coupling_hi=np.nanquantile(bc, 0.975), vol_ratio=ratio(vol), vol_ratio_lo=np.nanquantile(ratio(bv), 0.05),
               capture=cap, capture_hi=np.nanquantile(bp, 0.95), n_boot=len(bc))
    out["shape_limited"] = bool(out["capture_hi"] < CAP_TOL and out["vol_ratio_lo"] > VOL_MIN)
    out["detached_old"] = bool(out["coupling_hi"] < DETACHED_C)
    out["detached_new"] = out["detached_old"] and not out["shape_limited"]
    return out | dict(_bc=bc, _bp=bp)


# ---- tasks -----------------------------------------------------------------------------------------------------
_G = {}


def _init():
    limit_threads(1)
    warnings.filterwarnings("ignore")
    _G.update(g=gtex(), panel=plausible_shapes())


def single_one(task) -> dict:
    kind, window, n, rep, seed = task
    rng = np.random.default_rng([seed, 1, SINGLE.index(kind), list(WINDOWS).index(window), n, rep])
    try:
        r = readouts(dataset(kind, window, n, rng, _G["g"], _G["panel"]), rng)
    except (np.linalg.LinAlgError, ValueError) as e:
        return dict(scenario=kind, window=window, n=n, rep=rep, error=str(e)[:80])
    return dict(scenario=kind, window=window, n=n, rep=rep, **{k: v for k, v in r.items() if not k.startswith("_")})


def contrast_one(task) -> dict:
    kind, window, n, rep, seed = task
    rng = np.random.default_rng([seed, 2, CONTRAST.index(kind), list(WINDOWS).index(window), n, rep])
    arm_b = {"null": "correct", "shape": "reversed3", "loss": "partial"}[kind]
    try:
        ra = readouts(dataset("correct", window, n, rng, _G["g"], _G["panel"]), rng)
        rb = readouts(dataset(arm_b, window, n, rng, _G["g"], _G["panel"]), rng)
    except (np.linalg.LinAlgError, ValueError) as e:
        return dict(scenario=kind, window=window, n=n, rep=rep, error=str(e)[:80])
    m = min(len(ra["_bc"]), len(rb["_bc"]))
    dc = ra["_bc"][:m] - rb["_bc"][:m]  # independent arms: paired draws of two independent bootstraps
    dp = rb["_bp"][:m] - ra["_bp"][:m]
    less = bool(np.nanquantile(dc, 0.025) > 0)
    flag = bool(np.nanquantile(dp, 0.95) < 0)
    return dict(scenario=kind, window=window, n=n, rep=rep, coupling_a=ra["coupling"], coupling_b=rb["coupling"],
                capture_a=ra["capture"], capture_b=rb["capture"], less_coupled=less, shape_flag=flag,
                flagged_call=less and flag)


def run(fn, kinds, jobs, reps, seed, path):
    tasks = [(k, w, n, r, seed) for k in kinds for w in WINDOWS for n in NS for r in range(reps)]
    tasks.sort(key=lambda t: -t[2])
    rows, t0 = [], time.time()
    with Pool(jobs, initializer=_init) as pool:
        for i, row in enumerate(pool.imap_unordered(fn, tasks, chunksize=2)):
            rows.append(row)
            if (i + 1) % 100 == 0 or i + 1 == len(tasks):
                print(f"{path.name}: {i + 1}/{len(tasks)}, {(time.time() - t0) / 60:.1f} min", flush=True)
                pd.DataFrame(rows).to_csv(path, index=False)


# ---- summary ---------------------------------------------------------------------------------------------------
def wilson_lo(k: int, n: int, z: float = 1.959964) -> float:
    if n == 0:
        return np.nan
    p = k / n
    return float((p + z * z / (2 * n) - z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n))) / (1 + z * z / n))


def summary(out: Path) -> None:
    s = pd.read_csv(out / "single.csv", keep_default_na=False, na_values=[""])
    s = s[s.get("error").isna()] if "error" in s else s
    cells = s.groupby(["scenario", "window", "n"]).agg(
        reps=("rep", "size"), coupling=("coupling", "median"), coupling_hi=("coupling_hi", "median"),
        vol_ratio=("vol_ratio", "median"), capture=("capture", "median"), detached_old=("detached_old", "mean"),
        detached_new=("detached_new", "mean"), shape_limited=("shape_limited", "mean"))
    cells.to_csv(out / "single_cells.csv")
    print(cells.round(3).to_string())
    tests = []

    def exceeds(x, bound):  # rate's Wilson 95 % lower limit above the bound
        return wilson_lo(int(x.sum()), len(x)) > bound

    ok, det = True, []  # H507.1: misshaped coupled clocks are not called detached
    for (k, w, n), d in s[s.scenario.isin(["reversed3", "reversed5"])].groupby(["scenario", "window", "n"]):
        bad = exceeds(d.detached_new, 0.05)
        old = d[d.detached_old]
        caught = old.shape_limited.mean() if len(old) >= 20 else np.nan
        ok &= not bad and (np.isnan(caught) or caught >= 0.80)
        det.append(f"{k} {w} {n}: detached new {d.detached_new.mean():.3f} (old {d.detached_old.mean():.3f}), "
                   f"shape-limited | old {caught:.2f} ({len(old)})")
    tests.append(dict(test="H507.1", passes=ok, detail="; ".join(det)))

    ok, det = True, []  # H507.2: real low coupling keeps the call
    for (k, w, n), d in s[s.scenario.isin(["detached", "partial"])].groupby(["scenario", "window", "n"]):
        old = d[d.detached_old]
        kept = old.detached_new.mean() if len(old) >= 20 else np.nan
        ok &= np.isnan(kept) or kept >= 0.95
        det.append(f"{k} {w} {n}: kept {kept:.3f} of {len(old)}")
    tests.append(dict(test="H507.2", passes=ok, detail="; ".join(det)))

    ok, det = True, []  # H507.3: right and plausible shapes are not shape-limited
    for (k, w, n), d in s[s.scenario.isin(["correct", "plausible"])].groupby(["scenario", "window", "n"]):
        ok &= not exceeds(d.shape_limited, 0.05)
        det.append(f"{k} {w} {n}: {d.shape_limited.mean():.3f}")
    tests.append(dict(test="H507.3", passes=ok, detail="; ".join(det)))

    c = pd.read_csv(out / "contrast.csv", keep_default_na=False, na_values=[""])
    c = c[c.get("error").isna()] if "error" in c else c
    cc = c.groupby(["scenario", "window", "n"]).agg(
        reps=("rep", "size"), coupling_a=("coupling_a", "median"), coupling_b=("coupling_b", "median"),
        capture_a=("capture_a", "median"), capture_b=("capture_b", "median"), less_coupled=("less_coupled", "mean"),
        shape_flag=("shape_flag", "mean"), flagged_call=("flagged_call", "mean"))
    cc.to_csv(out / "contrast_cells.csv")
    print(cc.round(3).to_string())
    ok, det = True, []  # H507.4
    for (k, w, n), d in c.groupby(["scenario", "window", "n"]):
        calls = d[d.less_coupled]
        if k == "shape":
            r = calls.shape_flag.mean() if len(calls) >= 20 else np.nan
            ok &= np.isnan(r) or r >= 0.80
            det.append(f"shape {w} {n}: flagged {r:.2f} of {len(calls)} calls")
        elif k == "loss":
            bad = len(calls) >= 20 and exceeds(calls.shape_flag, 0.05)
            ok &= not bad
            det.append(f"loss {w} {n}: flagged {calls.shape_flag.mean():.3f} of {len(calls)} calls")
        else:
            ok &= not exceeds(d.shape_flag, 0.05)
            det.append(f"null {w} {n}: flag {d.shape_flag.mean():.3f}")
    tests.append(dict(test="H507.4", passes=ok, detail="; ".join(det)))
    t = pd.DataFrame(tests)
    t.to_csv(out / "tests.csv", index=False)
    for _, r in t.iterrows():
        print(f"{r.test}: {'PASS' if r.passes else 'FAIL'} -- {r.detail}")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=["single", "contrast", "summary"])
    ap.add_argument("--jobs", type=int, default=6)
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
