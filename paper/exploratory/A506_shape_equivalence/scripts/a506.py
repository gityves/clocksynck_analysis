"""A506: single-compartment shape-equivalence verdict (registered 2026-12-16, d37d2fc).

delta = share of a compartment's between-donor clock-gene signal outside the gene-centred reference plane, from a
3-factor model of the gene-centred log fractions (two clock factors, one per-sample shift), after regressing out the
responsive marker score. Verdict against delta0 = 0.35 (the largest deviation among the 31 real shapes) with one-sided
95 % donor-bootstrap limits: conforms / violates / undecided.

    python a506.py sim [--jobs 12]      # simulation, writes output/replicates.csv
    python a506.py summary              # H506.1-3, writes output/{cells,bands,tests}.csv
    python a506.py fetal                # stage B (only after H506.1-2 pass)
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
from sklearn.decomposition import FactorAnalysis

from clocksync.config import limit_threads
from clocksync.waveform import gtex

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "A504_stage_gates" / "scripts"))
from a504 import plausible_shapes  # noqa: E402

OUT = Path(__file__).resolve().parents[1] / "output"
HOURS = 24.0 / (2 * np.pi)
DELTA0, N_BOOT, SEED = 0.35, 200, 506
MARKERS = ("FKBP5", "TSC22D3", "ZBTB16", "DDIT4", "KLF9", "KLF15")
GC_CLOCK = {"PER1": 0.4, "PER2": 0.2, "NR1D1": 0.3}
GC_MARKER_LOAD, MARKER_LOG_RATE = 0.5, -9.0
TAU, PSI, SHIFT_SD, DEPTH, AMP = 0.35, 0.05, 0.2, 3e6, 1.0
WINDOWS = {"day": None, "hospital": (8.0, 18.0)}
NS = (20, 40, 70, 300)
SHAPES = ("correct", "plausible", "reversed1", "reversed2", "reversed3", "reversed5", "amp5", "gc")
REPS = 200


# ---- shapes and truth ------------------------------------------------------------------------------------------
def shape_X(g, shift_h: dict | None, gain: dict | None) -> np.ndarray:
    psi = g.psi + np.array([(shift_h or {}).get(x, 0.0) for x in g.genes]) / HOURS
    amp = g.amp * np.array([(gain or {}).get(x, 1.0) for x in g.genes])
    return np.column_stack([amp * np.cos(psi), amp * np.sin(psi)])


def draw_shape(shape: str, rng, g, panel) -> tuple[dict | None, dict | None]:
    G = len(g.genes)
    if shape == "plausible":
        _, s, gn = panel[int(rng.integers(len(panel)))]
        return s, gn
    if shape.startswith("reversed"):
        idx = rng.choice(G, int(shape[-1]), replace=False)
        return {g.genes[i]: 12.0 for i in idx}, None
    if shape == "amp5":
        idx = rng.choice(G, 5, replace=False)
        return None, {g.genes[i]: 3.0 ** rng.choice([-1.0, 1.0]) for i in idx}
    return None, None


def state_cov(window) -> np.ndarray:
    """Covariance of the clock state beta over donors (amplitude AMP, own noise PSI) for the sampling window."""
    if window is None:
        return AMP ** 2 * 0.5 * np.eye(2) + PSI * np.eye(2)
    r = np.random.default_rng(0)
    t = r.uniform(*window, 200_000) + r.normal(0.0, 1.0, 200_000)
    return AMP ** 2 * np.cov(np.column_stack([np.cos(t / HOURS), np.sin(t / HOURS)]).T) + PSI * np.eye(2)


def plane_projector(g) -> tuple[np.ndarray, np.ndarray]:
    G = len(g.genes)
    C = np.eye(G) - 1.0 / G
    B = np.linalg.qr(C @ g.X)[0]
    return C, B @ B.T


def delta_of(S: np.ndarray, C: np.ndarray, P: np.ndarray) -> float:
    Sc = C @ S @ C
    tr = np.trace(Sc)
    return float(np.sqrt(max(0.0, 1.0 - np.trace(P @ Sc) / tr))) if tr > 0 else np.nan


# ---- simulation ------------------------------------------------------------------------------------------------
def simulate(g, X: np.ndarray, window, n: int, rng, gc: bool) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Clock-gene counts, marker counts and depth of one compartment (as `clocksync.simulate`, one compartment, plus
    the per-donor depth thinning of A500 and, with gc, a donor-level responsive axis on PER1/PER2/NR1D1 and markers)."""
    G = len(g.genes)
    base = np.full(G, -10.0) if g.mesor is None else np.asarray(g.mesor, float)
    t = rng.uniform(0.0, 24.0, n) if window is None else rng.uniform(*window, n) + rng.normal(0.0, 1.0, n)
    beta = AMP * np.column_stack([np.cos(t / HOURS), np.sin(t / HOURS)]) + rng.normal(0.0, np.sqrt(PSI), (n, 2))
    shift = rng.normal(0.0, SHIFT_SD, n)
    a = rng.normal(0.0, 1.0, n) if gc else np.zeros(n)
    load = np.array([GC_CLOCK.get(x, 0.0) for x in g.genes])
    lr = base + beta @ X.T + rng.normal(0.0, TAU, (n, G)) + shift[:, None] + np.outer(a, load)
    lm = MARKER_LOG_RATE + rng.normal(0.0, TAU, (n, len(MARKERS))) + shift[:, None] + GC_MARKER_LOAD * a[:, None]
    counts, markers = rng.poisson(DEPTH * np.exp(lr)), rng.poisson(DEPTH * np.exp(lm))
    f = np.minimum(np.exp(rng.normal(-0.6, 0.5, n)), 1.0)
    return rng.binomial(counts, f[:, None]), rng.binomial(markers, f[:, None]), DEPTH * f


# ---- statistic -------------------------------------------------------------------------------------------------
def log_centred(counts: np.ndarray, depth: np.ndarray, strata=None) -> np.ndarray:
    x = np.log((counts + 0.5) / depth[:, None])
    q = np.zeros(len(x), int) if strata is None else pd.factorize(strata)[0]
    for s in np.unique(q):
        x[q == s] -= x[q == s].mean(0)
    return x


def residualise(x: np.ndarray, m: np.ndarray | None) -> np.ndarray:
    """Clock-gene x with the donor marker score (mean centred marker x) regressed out."""
    if m is None:
        return x
    s = m.mean(1)
    s = s - s.mean()
    return x - np.outer(s, s @ x / (s @ s))


def delta_hat(x: np.ndarray, C, P, seed: int = 0) -> float:
    fa = FactorAnalysis(n_components=3, random_state=seed).fit(x)
    L = fa.components_.T
    return delta_of(L @ L.T, C, P)


def verdict_interval(x: np.ndarray, C, P, rng, n_boot: int = N_BOOT) -> dict:
    d = delta_hat(x, C, P)
    n = len(x)
    boots = np.array([delta_hat(x[rng.integers(0, n, n)], C, P) for _ in range(n_boot)])
    lo, hi = np.nanquantile(boots, [0.05, 0.95])
    v = "conforms" if hi < DELTA0 else "violates" if lo > DELTA0 else "undecided"
    return dict(delta=d, delta_lo=lo, delta_hi=hi, verdict=v)


# ---- simulation driver -----------------------------------------------------------------------------------------
_G = {}


def _init():
    limit_threads(1)
    warnings.filterwarnings("ignore")
    g = gtex()
    C, P = plane_projector(g)
    _G.update(g=g, C=C, P=P, panel=plausible_shapes(), cov={k: state_cov(w) for k, w in WINDOWS.items()})


def one(task) -> dict:
    shape, window, n, rep, seed = task
    g, C, P = _G["g"], _G["C"], _G["P"]
    rng = np.random.default_rng([seed, SHAPES.index(shape), list(WINDOWS).index(window), n, rep])
    s, gn = draw_shape(shape, rng, g, _G["panel"])
    X = shape_X(g, s, gn)
    true = delta_of(X @ _G["cov"][window] @ X.T, C, P)
    counts, markers, depth = simulate(g, X, WINDOWS[window], n, rng, gc=shape == "gc")
    x, m = log_centred(counts, depth), log_centred(markers, depth)
    out = dict(shape=shape, window=window, n=n, rep=rep, true_delta=true,
               **verdict_interval(residualise(x, m), C, P, rng))
    if shape == "gc":  # descriptive: without the marker regression
        out.update({f"{k}_raw": v for k, v in verdict_interval(x, C, P, rng).items()})
    return out


def run_sim(jobs: int, reps: int, seed: int, path: Path) -> None:
    tasks = [(s, w, n, r, seed) for s in SHAPES for w in WINDOWS for n in NS for r in range(reps)]
    tasks.sort(key=lambda t: -t[2])  # largest n first: balances the pool's tail
    rows, t0 = [], time.time()
    with Pool(jobs, initializer=_init) as pool:
        for i, row in enumerate(pool.imap_unordered(one, tasks, chunksize=4)):
            rows.append(row)
            if (i + 1) % 200 == 0 or i + 1 == len(tasks):
                print(f"{i + 1}/{len(tasks)}, {(time.time() - t0) / 60:.1f} min", flush=True)
                pd.DataFrame(rows).to_csv(path, index=False)


# ---- summary ---------------------------------------------------------------------------------------------------
BANDS = [(0.0, 0.20), (0.20, DELTA0), (DELTA0, 0.50), (0.50, 1.01)]


def wilson_lo(k: int, n: int, z: float = 1.959964) -> float:
    if n == 0:
        return np.nan
    p = k / n
    return float((p + z * z / (2 * n) - z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n))) / (1 + z * z / n))


def summary(out: Path) -> None:
    r = pd.read_csv(out / "replicates.csv")
    r["bias"] = r.delta - r.true_delta
    cells = r.groupby(["shape", "window", "n"]).agg(
        reps=("rep", "size"), true_delta=("true_delta", "median"), delta=("delta", "median"), bias=("bias", "median"),
        conforms=("verdict", lambda v: (v == "conforms").mean()), violates=("verdict", lambda v: (v == "violates").mean()),
        undecided=("verdict", lambda v: (v == "undecided").mean()))
    if "verdict_raw" in r:
        raw = r[r.shape == "gc"].groupby(["window", "n"]).verdict_raw.agg(
            raw_conforms=lambda v: (v == "conforms").mean(), raw_violates=lambda v: (v == "violates").mean())
        print("gc without marker regression:\n", raw.round(3).to_string())
    cells.to_csv(out / "cells.csv")
    print(cells.round(3).to_string())

    tests, brows = [], []
    nogc = r[r.shape != "gc"]
    for (w, n), d in nogc.groupby(["window", "n"]):
        for lo, hi in BANDS:
            b = d[(d.true_delta >= lo) & (d.true_delta < hi)]
            wrong = "conforms" if lo >= DELTA0 else "violates"
            k = int((b.verdict == wrong).sum())
            brows.append(dict(window=w, n=n, band=f"[{lo:.2f},{min(hi, 1):.2f})", reps=len(b), wrong=wrong,
                              rate=k / len(b) if len(b) else np.nan, wilson_lo=wilson_lo(k, len(b)),
                              scored=len(b) >= 30, exceeds=len(b) >= 30 and wilson_lo(k, len(b)) > 0.05))
    bands = pd.DataFrame(brows)
    bands.to_csv(out / "bands.csv", index=False)
    print(bands.round(3).to_string())
    sc = bands[bands.scored]
    tests.append(dict(test="H506.1", passes=bool(not sc.exceeds.any()), detail=f"max rate {sc.rate.max():.3f}; "
                      f"{int(sc.exceeds.sum())} of {len(sc)} scored bands exceed 0.05"))

    good = nogc[nogc["shape"].isin(["correct", "plausible"]) & (nogc.true_delta <= 0.8 * DELTA0)]
    bad = nogc[nogc["shape"].str.startswith("reversed") & (nogc.true_delta >= 1.25 * DELTA0)]
    ok, det = True, []
    for name, d, want in (("good", good, "conforms"), ("bad", bad, "violates")):
        for w, dw in d.groupby("window"):
            rate = dw.groupby("n").verdict.apply(lambda v: (v == want).mean()).reindex(NS)
            mono = all(rate.iloc[i + 1] >= rate.iloc[i] - 0.03 for i in range(len(NS) - 1))
            ok &= bool(rate.loc[300] >= 0.80 and mono)
            det.append(f"{name} {w}: " + "/".join(f"{v:.2f}" for v in rate) + ("" if mono else " (falls)"))
    tests.append(dict(test="H506.2", passes=ok, detail="; ".join(det) + f" (n {'/'.join(map(str, NS))})"))

    gc = r[r.shape == "gc"]
    ok, det = True, []
    for w, dw in gc.groupby("window"):
        for n, dn in dw.groupby("n"):
            k = int((dn.verdict == "violates").sum())
            ok &= not (wilson_lo(k, len(dn)) > 0.05)
        c300 = (dw[dw.n == 300].verdict == "conforms").mean()
        ref = (r[(r.shape == "correct") & (r.window == w) & (r.n == 300)].verdict == "conforms").mean()
        ok &= bool(c300 >= ref - 0.10)
        det.append(f"{w}: violates max {dw.groupby('n').verdict.apply(lambda v: (v == 'violates').mean()).max():.3f}, "
                   f"conforms n300 {c300:.2f} vs correct {ref:.2f}")
    tests.append(dict(test="H506.3", passes=ok, detail="; ".join(det)))
    t = pd.DataFrame(tests)
    t.to_csv(out / "tests.csv", index=False)
    print(t.to_string())


# ---- stage B ---------------------------------------------------------------------------------------------------
def fetal(out: Path) -> None:
    sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "A502_fetal_likelihood" / "scripts"))
    from a502 import capture  # noqa: E402
    g = gtex()
    rows = []
    for row in ("e2b_fetal", "fetal_adrenal"):
        t, wf = capture(row)
        C, P = plane_projector(wf)
        genes = list(wf.genes)
        mk = [m for m in MARKERS if m in t.columns]
        for k, d in t.groupby("compartment"):
            strata = d["stratum"].to_numpy() if "stratum" in d else None
            x = log_centred(d[genes].to_numpy(float), d.depth.to_numpy(float), strata)
            m = log_centred(d[mk].to_numpy(float), d.depth.to_numpy(float), strata) if len(mk) == len(MARKERS) else None
            res = verdict_interval(residualise(x, m), C, P, np.random.default_rng(SEED))
            rows.append(dict(row=row, compartment=k, donors=len(d), markers=m is not None, **res))
    f = pd.DataFrame(rows)
    f.to_csv(out / "fetal.csv", index=False)
    print(f.round(3).to_string())
    del g


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=["sim", "summary", "fetal"])
    ap.add_argument("--jobs", type=int, default=12)
    ap.add_argument("--reps", type=int, default=REPS)
    ap.add_argument("--seed", type=int, default=SEED)
    ap.add_argument("--out", default=str(OUT))
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    if a.stage == "sim":
        run_sim(a.jobs, a.reps, a.seed, out / "replicates.csv")
    elif a.stage == "summary":
        summary(out)
    else:
        fetal(out)


if __name__ == "__main__":
    main()
