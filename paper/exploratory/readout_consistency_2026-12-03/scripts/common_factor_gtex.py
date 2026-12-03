"""EXPLORATORY, NOT REGISTERED (user, 2026-12-03). Is the compression of untimed offsets against the timed truth (GTEx)
explained by a shared non-clock component that enters every compartment's clock plane without rotating with its
offset?

Moment models on the 2 x 2 cross-covariances of clock-plane states between tissue pairs (shared donors; own noise does
not enter them):
- A (the clocksync model): C_kl = Z_k S_f Z_l^T, Z_k conformal (z_k; z_ref = 1), S_f symmetric 2 x 2;
- B: A + S_g (a common symmetric 2 x 2 term: a shared non-clock component with the same in-plane loading everywhere);
- B': A + a_k a_l S_g (tissue-specific sensitivity a_k >= 0, mean 1).
Weighted least squares (weights: shared donors). Offsets arg z_k, centred, against the centred timed truth
(`model_truth`, same donors); compression = slope of the error on the true offset. Designs: all fast deaths, 08-18 h.

    common_factor_gtex.py      -> output/common_factor_{tissues,summary}.csv (aggregates only)
"""

from __future__ import annotations

import sys
import warnings
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
sys.path.insert(0, str(ROOT / "paper"))
sys.path.insert(0, str(ROOT / "paper/results/figure_1/scripts/method"))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy.optimize import least_squares  # noqa: E402

from common import cli  # noqa: E402
from common.benchmark import evaluate as ev  # noqa: E402
from common.benchmark.data import in_window  # noqa: E402

OUT = HERE.parent / "output"
HOURS = 24 / (2 * np.pi)
MIN_SHARED = 10


def pair_covariances(d):
    """Centred states per tissue; 2 x 2 cross-covariance and shared-donor count of every tissue pair."""
    comps = sorted(np.unique(d.compartment))
    st = {}
    for k in comps:
        i = d.compartment == k
        b = d.beta[i] - d.beta[i].mean(0)
        st[k] = pd.DataFrame(b, index=d.resection[i])
    pairs = []
    for a in range(len(comps)):
        for b in range(a + 1, len(comps)):
            x, y = st[comps[a]], st[comps[b]]
            s = x.index.intersection(y.index)
            if len(s) >= MIN_SHARED:
                pairs.append((a, b, len(s), x.loc[s].to_numpy().T @ y.loc[s].to_numpy() / len(s)))
    return comps, pairs


def conf(z):
    return np.array([[z.real, -z.imag], [z.imag, z.real]])


def chol(p):
    L = np.array([[np.exp(p[0]), 0.0], [p[1], np.exp(p[2])]])
    return L @ L.T


def fit(comps, pairs, ref, model, rng, n_start=6, block=None):
    """model: "A", "B", "Bp", or "Bb" (B plus one extra term S_b shared only by pairs inside `block`, a set of tissue
    indices, e.g. the brain regions: block-specific shared structure is then not taken for the common term)."""
    K = len(comps)
    block = set() if block is None else set(block)
    free = [k for k in range(K) if k != ref]
    nz = 2 * len(free)
    w = np.sqrt(np.array([p[2] for p in pairs], float))

    def unpack(th):
        z = np.ones(K, complex)
        z[free] = th[:nz:2] + 1j * th[1:nz:2]
        Sf = chol(th[nz:nz + 3])
        Sg = chol(th[nz + 3:nz + 6]) if model != "A" else np.zeros((2, 2))
        Sb = chol(th[nz + 6:nz + 9]) if model == "Bb" else np.zeros((2, 2))
        a = np.ones(K)
        if model == "Bp":
            a = np.exp(th[nz + 6:nz + 6 + K])
            a = a / a.mean()
        return z, Sf, Sg, a, Sb

    def resid(th):
        z, Sf, Sg, a, Sb = unpack(th)
        Z = [conf(x) for x in z]
        return np.concatenate([wi * (C - Z[i] @ Sf @ Z[j].T - a[i] * a[j] * Sg - (Sb if i in block and j in block else 0)).ravel()
                               for wi, (i, j, _, C) in zip(w, pairs)])

    n_par = nz + 3 + (3 if model != "A" else 0) + (K if model == "Bp" else 0) + (3 if model == "Bb" else 0)
    best = None
    for s in range(n_start):
        th0 = np.zeros(n_par)
        th0[:nz:2] = 1.0 + 0.3 * rng.normal(size=len(free))
        th0[1:nz:2] = 0.3 * rng.normal(size=len(free))
        th0[nz:nz + 3] = [0.0, 0.0, 0.0]
        if model != "A":
            th0[nz + 3:nz + 6] = [-1.5 + rng.normal(0, 0.5), 0.0, -1.5 + rng.normal(0, 0.5)]
        if model == "Bb":
            th0[nz + 6:nz + 9] = [-1.5 + rng.normal(0, 0.5), 0.0, -1.5 + rng.normal(0, 0.5)]
        r = least_squares(resid, th0, method="trf", max_nfev=4000)
        if best is None or r.cost < best.cost:
            best = r
    z, Sf, Sg, a, Sb = unpack(best.x)
    tot = sum(p[2] * np.sum(p[3] ** 2) for p in pairs)
    return dict(z=z, Sf=Sf, Sg=Sg, a=a, Sb=Sb, r2=1 - 2 * best.cost / tot)


def main():
    ap = cli.parser(__doc__)
    args = ap.parse_args()
    cli.setup(args)
    import compute_gtex_benchmark as B
    import clocksync as cs

    OUT.mkdir(parents=True, exist_ok=True)
    wf = cs.gtex()
    data = B.load(B.working_hours_tissues())
    table = B.clock_table(data)
    tod = B.donor_times(data)
    rng = np.random.default_rng(2026)
    rows, summ = [], []
    for design in ("full", "window"):
        keep = tod.index[in_window(tod)] if design == "window" else tod.index
        tab = table[table.donor.isin(keep)]
        cnt = tab.compartment.value_counts()
        tab = tab[tab.compartment.isin(cnt[cnt >= MIN_SHARED].index)]
        truth = B.model_truth(tab, wf, tod)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            d = cs.Dataset(tab.drop(columns="tod"), anchors=sorted(tab.compartment.unique()), waveform=wf).data
        comps, pairs = pair_covariances(d)
        ref = comps.index(cnt.idxmax())
        for model in ("A", "B", "Bp"):
            f = fit(comps, pairs, ref, model, rng)
            est = pd.DataFrame({"amplitude": np.abs(f["z"]), "offset_h": np.angle(f["z"]) * HOURS}, index=comps)
            k = est.index.intersection(truth.index)
            e, t = ev.centred(est, k), ev.centred(truth, k)
            err = pd.Series(ev.wrap(e.offset_h - t.offset_h), index=k)
            slope = np.polyfit(t.offset_h, err, 1)[0]
            ev_g = np.linalg.eigh(f["Sg"])
            summ.append(dict(design=design, model=model, n_tissues=len(k), n_pairs=len(pairs), r2=f["r2"],
                             compression_slope=slope, r_err_truth=np.corrcoef(t.offset_h, err)[0, 1],
                             median_abs_err_h=err.abs().median(), brain_minus_other_h=err[k.str.startswith("Brain")].mean()
                             - err[~k.str.startswith("Brain")].mean(),
                             tr_Sf=np.trace(f["Sf"]), tr_Sg=np.trace(f["Sg"]),
                             Sg_major_axis_h=np.angle(ev_g[1][0, 1] + 1j * ev_g[1][1, 1]) * HOURS % 12,
                             Sg_minor_major=ev_g[0][0] / max(ev_g[0][1], 1e-12)))
            for tissue in k:
                rows.append(dict(design=design, model=model, tissue=tissue, offset_h=e.loc[tissue, "offset_h"],
                                 truth_offset_h=t.loc[tissue, "offset_h"], offset_err_h=err[tissue],
                                 log2_amp=e.loc[tissue, "log2_amp"], truth_log2_amp=t.loc[tissue, "log2_amp"],
                                 a=f["a"][comps.index(tissue)]))
            print(design, model, f"R2 {f['r2']:.3f} slope {slope:+.3f}", flush=True)
    pd.DataFrame(rows).to_csv(OUT / "common_factor_tissues.csv", index=False)
    S = pd.DataFrame(summ)
    S.to_csv(OUT / "common_factor_summary.csv", index=False)
    pd.set_option("display.width", 220)
    print(S.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
