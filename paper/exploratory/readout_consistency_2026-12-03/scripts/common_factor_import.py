"""EXPLORATORY, NOT REGISTERED (user, 2026-12-03). Follow-up of `common_factor_gtex.py`:
1. hospital hours with the shared non-clock line imported from the whole day (fixed S_g, or its direction only);
2. donor bootstrap (whole day) of S_g and of the compression slope under models A and B.

    common_factor_import.py [--n-boot 100]   -> output/common_factor_{import,boot}.csv (aggregates only)
"""

from __future__ import annotations

import sys
import warnings
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy.optimize import least_squares  # noqa: E402

import common_factor_gtex as CF  # noqa: E402
from common import cli  # noqa: E402
from common.benchmark import evaluate as ev  # noqa: E402
from common.benchmark.data import in_window  # noqa: E402


def fit_fixed(comps, pairs, ref, Sg_fixed=None, direction=None, rng=None, n_start=4):
    """Model A plus a common term that is either fixed (S_g) or a line of fixed direction with a free variance."""
    K = len(comps)
    free = [k for k in range(K) if k != ref]
    nz = 2 * len(free)
    w = np.sqrt(np.array([p[2] for p in pairs], float))
    u = None if direction is None else np.array([np.cos(direction), np.sin(direction)])

    def unpack(th):
        z = np.ones(K, complex)
        z[free] = th[:nz:2] + 1j * th[1:nz:2]
        Sf = CF.chol(th[nz:nz + 3])
        Sg = Sg_fixed if Sg_fixed is not None else np.exp(2 * th[nz + 3]) * np.outer(u, u)
        return z, Sf, Sg

    def resid(th):
        z, Sf, Sg = unpack(th)
        Z = [CF.conf(x) for x in z]
        return np.concatenate([wi * (C - Z[i] @ Sf @ Z[j].T - Sg).ravel() for wi, (i, j, _, C) in zip(w, pairs)])

    n_par = nz + 3 + (1 if Sg_fixed is None else 0)
    best = None
    for _ in range(n_start):
        th0 = np.zeros(n_par)
        th0[:nz:2] = 1.0 + 0.3 * rng.normal(size=len(free))
        th0[1:nz:2] = 0.3 * rng.normal(size=len(free))
        if Sg_fixed is None:
            th0[-1] = -1.0 + rng.normal(0, 0.3)
        r = least_squares(resid, th0, method="trf", max_nfev=4000)
        best = r if best is None or r.cost < best.cost else best
    z, Sf, Sg = unpack(best.x)
    return dict(z=z, Sf=Sf, Sg=Sg)


def score(z, comps, truth):
    est = pd.DataFrame({"amplitude": np.abs(z), "offset_h": np.angle(z) * CF.HOURS}, index=comps)
    k = est.index.intersection(truth.index)
    e, t = ev.centred(est, k), ev.centred(truth, k)
    err = pd.Series(ev.wrap(e.offset_h - t.offset_h), index=k)
    return dict(compression_slope=np.polyfit(t.offset_h, err, 1)[0], median_abs_err_h=err.abs().median(),
                brain_minus_other_h=err[k.str.startswith("Brain")].mean() - err[~k.str.startswith("Brain")].mean(),
                median_abs_log2_amp_err=(e.log2_amp - t.log2_amp).abs().median())


def states(tab, wf):
    import clocksync as cs

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return cs.Dataset(tab.drop(columns="tod"), anchors=sorted(tab.compartment.unique()), waveform=wf).data


def main():
    ap = cli.parser(__doc__)
    ap.add_argument("--n-boot", type=int, default=100)
    args = ap.parse_args()
    cli.setup(args)
    import compute_gtex_benchmark as B
    import clocksync as cs

    wf = cs.gtex()
    data = B.load(B.working_hours_tissues())
    table = B.clock_table(data)
    tod = B.donor_times(data)
    rng = np.random.default_rng(4630)

    def prepare(keep):
        tab = table[table.donor.isin(keep)]
        cnt = tab.compartment.value_counts()
        tab = tab[tab.compartment.isin(cnt[cnt >= CF.MIN_SHARED].index)]
        comps, pairs = CF.pair_covariances(states(tab, wf))
        return tab, cnt, comps, pairs

    tab_f, cnt_f, comps_f, pairs_f = prepare(tod.index)
    truth_f = B.model_truth(tab_f, wf, tod)
    full_B = CF.fit(comps_f, pairs_f, comps_f.index(cnt_f.idxmax()), "B", rng)
    ev_g = np.linalg.eigh(full_B["Sg"])
    direction = float(np.angle(ev_g[1][0, 1] + 1j * ev_g[1][1, 1]))
    rows = [dict(design="full", model="B (free S_g)", **score(full_B["z"], comps_f, truth_f))]

    tab_w, cnt_w, comps_w, pairs_w = prepare(tod.index[in_window(tod)])
    truth_w = B.model_truth(tab_w, wf, tod)
    ref_w = comps_w.index(cnt_w.idxmax())
    for name, kw in (("A", dict(Sg_fixed=np.zeros((2, 2)))), ("B, S_g imported from whole day", dict(Sg_fixed=full_B["Sg"])),
                     ("B, direction imported, variance free", dict(direction=direction))):
        f = fit_fixed(comps_w, pairs_w, ref_w, rng=rng, **kw)
        rows.append(dict(design="window", model=name, tr_Sg=float(np.trace(f["Sg"])), **score(f["z"], comps_w, truth_w)))
        print(rows[-1], flush=True)
    pd.DataFrame(rows).to_csv(CF.OUT / "common_factor_import.csv", index=False)

    boot = []
    donors = np.asarray(tod.index)
    for b in range(args.n_boot):
        draw = rng.choice(donors, len(donors), replace=True)
        # duplicated donors: relabel so that each copy is its own unit in every tissue
        rel = pd.Series(draw).groupby(draw).cumcount().astype(str).to_numpy()
        m = pd.DataFrame({"donor": draw, "new": [f"{d}#{r}" for d, r in zip(draw, rel)]})
        tb = tab_f.merge(m, on="donor").drop(columns="donor").rename(columns={"new": "donor"})
        comps_b, pairs_b = CF.pair_covariances(states(tb, wf))
        ref_b = comps_b.index(tb.compartment.value_counts().idxmax())
        tod_b = pd.Series(tod.loc[m.donor].to_numpy(), index=m.new)
        truth_b = B.model_truth(tb, wf, tod_b)
        for model in ("A", "B"):
            f = CF.fit(comps_b, pairs_b, ref_b, model, rng, n_start=2)
            e = np.linalg.eigh(f["Sg"])
            boot.append(dict(draw=b, model=model, tr_Sg=float(np.trace(f["Sg"])),
                             Sg_axis_h=float(np.angle(e[1][0, 1] + 1j * e[1][1, 1]) * CF.HOURS % 12),
                             **score(f["z"], comps_b, truth_b)))
        print("boot", b, flush=True)
    Bt = pd.DataFrame(boot)
    Bt.to_csv(CF.OUT / "common_factor_boot.csv", index=False)
    print(Bt.groupby("model")[["tr_Sg", "compression_slope", "median_abs_err_h", "brain_minus_other_h"]]
          .quantile([0.05, 0.5, 0.95]).round(3).to_string())


if __name__ == "__main__":
    main()
