"""A577 (registered): one pattern test on the relations between the morning and the evening clock genes.

    python a577.py check | sim | gtex | external | fresh | units   [--jobs 8]
Outputs: output/<part>.csv, <part>_rates.csv. GTEx: per-tissue aggregates only. Data and planted negatives: a575.py, a572.py.
"""
import argparse
import itertools
import sys
import warnings
from pathlib import Path

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parents[2] / "A575_unified_pattern/scripts")]
import a575 as B  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from joblib import Parallel, delayed  # noqa: E402

A, M, R, OUT, OLD, SERIES = B.A, B.M, B.R, HERE.parents[1] / "output", B.OUT, B.series


def expected(psi, amp, sd, morning):
    """Correlations a clock state equal in all directions gives, up to scale, between the groups only; unit norm (... x p x p)."""
    a = amp / sd
    e = a[..., :, None] * a[..., None, :] * np.cos(psi[..., :, None] - psi[..., None, :])
    e = e * (morning[..., :, None] & ~morning[..., None, :])
    return e / np.sqrt((e ** 2).sum((-2, -1), keepdims=True))


def test(y, codes, rng, n=999, stats=None, sequence=None, keep=B.ALL):
    """S = sum over (morning, evening) pairs of measured x expected correlation; y: offset removed on other genes, centred in strata."""
    n, psi, amp, m = 999, R.PSI[keep], R.AMP[keep], R.MORNING[keep]
    sd = np.sqrt((y ** 2).sum(0))
    z = y / sd
    e = expected(psi, amp, sd, m)
    S = float(((z.T @ z) * e).sum())
    order = np.tile(np.arange(len(z)), (n, 1))
    for i in (np.flatnonzero(codes == c) for c in np.unique(codes)):
        order[:, i] = i[np.argsort(rng.random((n, len(i))), 1)]
    unlinked = np.einsum("di,bdi->b", z @ e, z[order])
    g = np.argsort(rng.random((n, len(psi))), 1)
    other = (expected(psi[g], amp, sd, m[g]) * (z.T @ z)).sum((1, 2))
    p = [(1 + int((q >= S - 1e-12).sum())) / (1 + n) for q in (unlinked, other)]
    return dict(S=S, p_link=p[0], p_peaks=p[1], p=max(p), call=max(p) < 0.05)


def patch():
    """The runners of a575 with this test, and more planted negatives."""
    B.everything, B.OUT = test, OUT
    B.series = lambda *a, **k: SERIES(*a[:7], 100, 200 if a[8] else 0, *a[9:], **k)


def patched(name, *args):
    patch()
    return getattr(B, name)(*args)


def simulated(kind, n, strength, bent, seed):
    A.limit_threads(1)
    rng = np.random.default_rng([575, M.KINDS.index(kind), n, int(10 * strength), bent, seed])
    y = B.simulate(kind, n, strength, bent, rng)
    return dict(kind=kind, n=n, strength=strength, bent=bent, seed=seed, **test(y, np.zeros(n, int), rng))


def simulation(jobs, kinds, seeds):
    cells = itertools.product(kinds, (30, 65), (0.5, 1.0), (False, True))
    return pd.DataFrame(sum((Parallel(jobs)(delayed(simulated)(*c, s) for s in seeds) for c in cells), []))


def limit(n):
    """Largest rate not above 0.05 beyond counting error (one-sided 95 %)."""
    return 0.05 + 1.645 * np.sqrt(0.05 * 0.95 / n)


def rates(d, name, key):
    d.to_csv(OUT / f"{name}.csv", index=False)
    r = d.groupby(key).agg(call=("call", "mean"), link=("p_link", lambda p: (p < 0.05).mean()), peaks=("p_peaks", lambda p: (p < 0.05).mean()), sets=("call", "size"))
    r["limit"] = limit(r.sets)
    r.round(4).to_csv(OUT / f"{name}_rates.csv")
    print(r.round(3).to_string(), flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("part", choices=["check", "sim", "gtex", "external", "fresh", "units"])
    ap.add_argument("--jobs", type=int, default=8)
    a = ap.parse_args()
    warnings.filterwarnings("ignore")
    A.limit_threads(1)
    if a.part == "check":  # pure noise, no clock: p values uniform or conservative; the statistic against a double loop
        rng = np.random.default_rng(0)
        y = rng.standard_normal((40, 14))
        y -= y.mean(0)
        sd = np.sqrt((y ** 2).sum(0))
        pairs = [(i, j) for i in range(14) for j in range(14) if R.MORNING[i] and not R.MORNING[j]]
        w = np.array([R.AMP[i] * R.AMP[j] * np.cos(R.PSI[i] - R.PSI[j]) / sd[i] / sd[j] for i, j in pairs])
        c = np.array([y[:, i] @ y[:, j] / sd[i] / sd[j] for i, j in pairs])
        print("S", test(y, np.zeros(40, int), rng)["S"], "by loop", w @ c / np.sqrt(w @ w))
        d = pd.DataFrame([test(q - q.mean(0), np.zeros(40, int), rng) for q in rng.standard_normal((400, 40, 14))])
        print((d[["p_link", "p_peaks", "p"]] < 0.05).mean().round(3).to_dict(), dict(zip(B.G, R.MORNING)))
    elif a.part == "sim":
        d = simulation(a.jobs, M.KINDS, range(150))
        rates(d, "sim", ["kind", "n", "strength", "bent"])
        key = ["kind", "n", "strength", "bent", "seed"]
        d = d.merge(pd.read_csv(OLD / "sim.csv")[[*key, "LR_alone", "sequence"]], on=key, validate="1:1")
        r = d.groupby("kind")[["call", "sequence", "LR_alone"]].mean()
        r.round(4).to_csv(OUT / "sim_kinds.csv")
        print(r.round(3).to_string(), "\nmean power", r.loc[list(M.WINDOW)].mean().round(3).to_dict())
    elif a.part == "fresh":
        d = simulation(a.jobs, tuple(M.ARMS), range(2000, 2400))
        rates(d, "fresh", ["kind", "n", "strength", "bent"])
        print(d.groupby("kind").call.mean().round(4).to_dict(), "limit", round(limit(3200), 4))
    elif a.part == "gtex":
        import anndata as ad
        from common import gtex
        h = ad.read_h5ad(gtex.LABELLED, backed="r")
        names = sorted(t for t in h.obs.tissue.astype(str).unique() if not t.startswith("Cells -"))
        h.file.close()
        d = pd.DataFrame(sum(Parallel(a.jobs)(delayed(patched)("gtex_tissue", t, k) for k, t in enumerate(names)), []))
        d["positive"] = d.p_hour < 0.01
        rates(d, "gtex", ["positive", "window", "kind"])
        old = pd.read_csv(OLD / "gtex.csv").query("kind == 'real'")[["window", "unit", "LR_alone", "sequence", "r_cross"]]
        r = d[d.kind == "real"].merge(old, on=["window", "unit"], validate="1:1").drop(columns="kind")
        r.to_csv(OUT / "gtex_tissues.csv", index=False)
        print(r.round(3).to_string())
        print(r.groupby(["positive", "window"])[["call", "sequence", "LR_alone"]].sum())
    elif a.part == "external":
        d = pd.DataFrame(sum(Parallel(a.jobs)(delayed(patched)("external_set", n, k, *v, "U1") for k, (n, v) in enumerate(B.matrices().items())), []))
        rates(d, "external", ["unit", "kind"])
        r = d[d.kind != "real"].groupby("kind").call.agg(["mean", "size"])
        print(r.assign(limit=limit(r["size"])).round(4), "\n", d[d.kind == "real"].round(4).to_string())
    else:
        patch()
        B.units("U1")
