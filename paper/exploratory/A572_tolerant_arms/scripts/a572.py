"""A572 (registered): the arms test, tolerant of clocks that depart from the reference shape (V3: rule fixed after sim and dev).

    python a572.py sim | dev | fresh | confirm | units   [--jobs 4]
Outputs: output/{sim,dev,confirm,units}.csv and *_rates.csv. GTEx: per-tissue aggregates only.
"""
import argparse
import itertools
import sys
import time
import warnings
from pathlib import Path

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parents[2] / "A569_rival_programmes/scripts")]
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import rival as R  # noqa: E402
from joblib import Parallel, delayed  # noqa: E402

A, OUT, G = R.A, HERE.parents[1] / "output", np.array(R.GENES)
SEEN = ["Adrenal Gland", "Lung", "Liver", "Heart - Left Ventricle", "Skin - Sun Exposed (Lower leg)", "Esophagus - Mucosa", "Colon - Transverse"]
NEGATIVES = ("arms unlinked", "morning arm only", "night arm only")
SD_H, SD_LOG, M = 1.5, 0.3, R.MORNING


def fit(C, L, mask, f, n_iter=400):
    """`rival.fit` with the 3 x 3 inverse (same iterations, faster)."""
    C = np.asarray(C, float).reshape(-1, len(L), len(L))
    v = np.einsum("bii->bi", C)
    S, D, I = np.repeat((0.3 * np.eye(3))[None], len(C), 0), 0.6 * v, np.eye(3)
    S[:, 2, 2] = 0.1 * v.mean(1)
    for _ in range(n_iter):
        LD = L.T[None] / D[:, None, :]
        B = np.linalg.solve(I + S @ (LD @ L), S @ LD)
        BC = B @ C
        E = S - B @ L @ S + BC @ np.swapaxes(B, 1, 2)
        D = np.maximum(v - 2 * np.einsum("ik,bki->bi", L, BC) + ((L @ E) * L).sum(2), 1e-3 * v)
        S = E * mask
    sigma = L @ S @ L.T + D[:, :, None] * np.eye(len(L))
    return -0.5 * f * (np.linalg.slogdet(sigma)[1] + np.einsum("bij,bji->b", np.linalg.inv(sigma), C)), sigma, S, D


def T_of(C, f, keep=slice(None)):
    a, b = fit(C, R.CLOCK[keep], R.MASK["clock"], f), fit(C, R.RIVAL[keep], R.MASK["rival"], f)
    return a[0] - b[0], a, b


def unlink(y, codes, rng):
    """Night-arm genes taken from other samples than the morning-arm genes, within strata."""
    out = y.copy()
    for c in np.unique(codes):
        i = np.flatnonzero(codes == c)
        out[np.ix_(i, ~M)] = y[np.ix_(rng.permutation(i), ~M)]
    return out


def scatter(y, codes, genes, rng):
    out = y.copy()
    for c, g in itertools.product(np.unique(codes), np.flatnonzero(genes)):
        i = np.flatnonzero(codes == c)
        out[i, g] = y[rng.permutation(i), g]
    return out


def read(y, codes, rng, n_boot=199):
    """T and the four p; y centred within strata, offset removed."""
    f = len(y) - len(np.unique(codes))
    T, clock, rival = T_of(y.T @ y / f, f)
    T = T[0]

    def drawn(chol):
        x = rng.standard_normal((n_boot, f, 14)) @ np.swapaxes(chol, -1, -2)
        return T_of(np.swapaxes(x, 1, 2) @ x / f, f)[0]
    z = (R.CLOCK[:, 0] + 1j * R.CLOCK[:, 1]) * np.exp(rng.normal(0, SD_LOG, (n_boot, 14)) + 1j * rng.normal(0, SD_H, (n_boot, 14)) / A.HOURS)
    Lb = np.stack([z.real, z.imag, np.ones(z.shape)], 2)
    bent = Lb @ clock[2][0] @ np.swapaxes(Lb, 1, 2) + np.diag(clock[3][0])
    s = np.stack([unlink(y, codes, rng) for _ in range(n_boot)])
    up = lambda d: (1 + (d >= T).sum()) / (n_boot + 1)  # noqa: E731
    low = lambda d: (1 + (d <= T).sum()) / (n_boot + 1)  # noqa: E731
    return dict(T=T, p_rival=up(drawn(np.linalg.cholesky(rival[1][0]))), p_shuffle=up(T_of(np.swapaxes(s, 1, 2) @ s / f, f)[0]),
                p_clock=low(drawn(np.linalg.cholesky(clock[1][0]))), p_tol=low(drawn(np.linalg.cholesky(bent))))


def calls(d):
    no = (d["T"] <= 0) & (d.p_tol < 0.05)
    for name, p in (("V1", d.p_rival), ("V2", d.p_shuffle)):
        d[name] = np.select([(d["T"] > 0) & (p < 0.05), no], ["clock", "not a clock"], "not decided")
    d["V3"] = np.select([(d["T"] > 0) & (d.p_rival < 0.05) & (d.p_shuffle < 0.05), no], ["clock", "not a clock"], "not decided")
    d["old"] = np.select([(d.p_rival < .05) & (d.p_clock >= .05), d.p_clock < .05], ["clock", "not a clock"], "not decided")
    return d


def rates(d, key):
    return pd.concat({(r, c): d[r].eq(c).groupby([d[k] for k in key]).mean() for r in ("V3", "V1", "V2", "old") for c in ("clock", "not a clock")}, axis=1).round(3).assign(sets=d.groupby(key).size())


# ---- simulation --------------------------------------------------------------------------------------------------
WINDOW = {"clock, whole day": (0, 24), "clock, 8-18 h": (8, 18), "clock, 18-22 h": (18, 22)}
ARMS = {"morning arm": (1, 0), "night arm": (0, 1), "arms independent": (1, 1), "both arms together": None}
KINDS = (*WINDOW, *ARMS)


def simulated(kind, n, strength, bent, seed):
    A.limit_threads(1)
    rng = np.random.default_rng([572, KINDS.index(kind), n, int(10 * strength), bent, seed])
    amp = R.AMP * (np.exp(rng.normal(0, SD_LOG, 14)) if bent else 1)
    psi = R.PSI + (rng.normal(0, SD_H, 14) / A.HOURS if bent else 0)
    if kind in WINDOW:
        phase = (rng.uniform(*WINDOW[kind], n) + rng.normal(0, 1, n)) / A.HOURS
        signal = strength * np.exp(rng.normal(0, 0.3, n))[:, None] * amp * np.cos(phase[:, None] - psi)
    elif ARMS[kind] is None:
        signal = strength / np.sqrt(2) * amp * rng.standard_normal((n, 1))
    else:
        signal = strength / np.sqrt(2) * amp * sum(a * rng.standard_normal((n, 1)) * m for a, m in zip(ARMS[kind], (M, ~M)))
    offset, depth = rng.normal(0, 0.15, (n, 1)), 3e6
    counts = rng.poisson(depth * np.exp(rng.uniform(np.log(2e-5), np.log(3e-4), 14) + offset + signal + rng.normal(0, 0.25, (n, 14))))
    y = np.log(np.maximum(counts, 0.5) / depth) - offset - rng.normal(0, 0.05, (n, 1))
    return dict(kind=kind, n=n, strength=strength, bent=bent, seed=seed, **read(y - y.mean(0), np.zeros(n, int), rng))


def simulation(jobs, reps=100, first=0, kinds=KINDS, name="sim"):
    cells = list(itertools.product(kinds, (30, 65), (0.5, 1.0), (False, True)))
    rows, t0 = [], time.time()
    for c in cells:
        rows += Parallel(jobs)(delayed(simulated)(*c, s) for s in range(first, first + reps))
        print(f"{time.time() - t0:6.0f} s", c, flush=True)
    finish(calls(pd.DataFrame(rows)), name, ["kind", "n", "strength", "bent"])


# ---- GTEx --------------------------------------------------------------------------------------------------------
def tissue_rows(tissue, k, n_neg):
    from common import gtex
    A.limit_threads(1)
    warnings.filterwarnings("ignore")
    rng = np.random.default_rng([5720, k])
    pb, don = gtex.load(tissues=[tissue], hardy=gtex.FAST, genes="all")
    if len(pb) < 40:
        return []
    tod, w = (t := pb.donor.map(don.tod).to_numpy(float)), None
    w = tod / A.HOURS
    ref, rows = [c for c in pb.columns if c not in A.META and c not in A.GENES], []

    def values(m):
        q = pb[m]
        raw = np.log(np.maximum(q[A.GENES].to_numpy(float), 0.5) / q.depth.to_numpy(float)[:, None])
        a, r, _ = A.offset_from(q[ref], q.depth, raw.mean(0), np.zeros(len(q)))
        return A.centre(raw - a[:, None], np.zeros(len(q)))[0], r.shape[1]
    y, _ = values(np.ones(len(pb), bool))
    X = np.linalg.qr(np.column_stack([np.ones(len(w)), np.cos(w), np.sin(w)]))[0][:, 1:]
    z = y / y.std(0)
    r2 = lambda v: float(((X.T @ v) ** 2).sum() / len(v) / 14)  # noqa: E731
    obs = r2(z)
    p_time = (1 + sum(r2(z[rng.permutation(len(z))]) >= obs for _ in range(1000))) / 1001
    for window, m in (("all hours", np.ones(len(pb), bool)), ("08-18 h", (tod >= 8) & (tod <= 18))):
        if m.sum() < 25:
            continue
        y, n_ref = values(m)
        base = dict(tissue=tissue, window=window, n=len(y), p_time=p_time, R2_time=obs, reference_genes=n_ref)
        if n_ref < A.MIN_REF:
            continue
        codes = np.zeros(len(y), int)
        real = read(y, codes, rng)
        if real["p_clock"] < 0.05:  # which gene departs
            f, best = len(y) - 1, {}
            for g in range(14):
                keep = np.arange(14) != g
                C = (y.T @ y / f)[np.ix_(keep, keep)]
                T, c, _ = T_of(C, f, keep)
                x = rng.standard_normal((199, f, 13)) @ np.linalg.cholesky(c[1][0]).T
                best[G[g]] = (1 + (T_of(np.swapaxes(x, 1, 2) @ x / f, f, keep)[0] <= T[0]).sum()) / 200
            base["omission_lifts"] = " ".join(f"{g}:{p:.2f}" for g, p in best.items() if p >= 0.05)
        rows.append(dict(base, kind="real", **real))
        for kind, s in itertools.product(NEGATIVES, range(n_neg)):
            q = unlink(y, codes, rng) if kind == NEGATIVES[0] else scatter(y, codes, ~M if kind == NEGATIVES[1] else M, rng)
            rows.append(dict(base, kind=kind, seed=s, **read(q, codes, rng)))
    print(tissue, len(pb), f"p_time {p_time:.3f} done", flush=True)
    return rows


def tissues(names, jobs, name, n_neg=10):
    d = calls(pd.DataFrame(sum(Parallel(jobs, verbose=0)(delayed(tissue_rows)(t, k, n_neg) for k, t in enumerate(names)), [])))
    d["runs"] = d.p_time < 0.01
    finish(d, name, ["runs", "window", "kind"])
    print(d[d.kind == "real"].drop(columns=["seed", "kind"]).round(3).to_string())


def units(jobs):
    rows = []

    def unit(name, group, X14, Xref, depth, strata, n_boot, rng, residual=None, y14=None):
        raw = np.log(np.maximum(np.asarray(X14, float), 0.5) / np.asarray(depth, float)[:, None])
        y, codes = A.centre(raw if y14 is None else y14, strata)
        a, r, _ = A.offset_from(Xref, depth, raw.mean(0), strata, residual)
        if r.shape[1] >= A.MIN_REF:
            rows.append(dict(unit=name, group=group, n=len(y), **read(A.centre(y - a[:, None], strata)[0], codes, np.random.default_rng([5721, len(rows)]))))
            print(rows[-1], flush=True)
    A.unit = unit
    for source in (A.lines, A.fetal, A.tumours):
        for _ in source(0, np.random.default_rng(0)):
            pass
    d = calls(pd.DataFrame(rows))
    d.to_csv(OUT / "units.csv", index=False)
    print(d.round(3).to_string())


def finish(d, name, key):
    d.to_csv(OUT / f"{name}.csv", index=False)
    r = rates(d, key)
    r.to_csv(OUT / f"{name}_rates.csv")
    print(r.to_string(), flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("part", choices=["sim", "fresh", "dev", "confirm", "units", "check"])
    ap.add_argument("--jobs", type=int, default=4)
    a = ap.parse_args()
    warnings.filterwarnings("ignore")
    A.limit_threads(1)
    if a.part == "sim":
        simulation(a.jobs)
    elif a.part == "fresh":
        simulation(a.jobs, 300, 1000, tuple(ARMS), "fresh")
    elif a.part == "dev":
        tissues(SEEN, a.jobs, "dev")
    elif a.part == "confirm":
        import anndata as ad
        from common import gtex
        h = ad.read_h5ad(gtex.LABELLED, backed="r")
        every = sorted(t for t in h.obs.tissue.astype(str).unique() if not t.startswith("Cells -") and t not in SEEN)
        h.file.close()
        tissues(every, a.jobs, "confirm")
    elif a.part == "units":
        units(a.jobs)
    else:  # the faster fit gives the A569 fit
        rng = np.random.default_rng(0)
        x = rng.standard_normal((200, 60, 14)) + rng.standard_normal((200, 60, 1))
        C = np.swapaxes(x, 1, 2) @ x / 60
        t = time.time()
        q = T_of(C, 60)[0]
        t1 = time.time()
        o = R.contrast(C, 60)[0]
        print("max |difference|", np.abs(q - o).max(), "seconds", t1 - t, time.time() - t1)
        t = time.time()
        print(simulated("clock, 8-18 h", 65, 1.0, False, 0), simulated("both arms together", 65, 1.0, False, 0), time.time() - t)
