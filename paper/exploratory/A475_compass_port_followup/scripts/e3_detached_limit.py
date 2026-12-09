"""A475 Part 1, E3: is the per-cancer "detached" word (A469: clock-shaped above gene sets and coupling upper bound
< 0.30) missed for power or for the rule? Per cancer (A470 E3 frames and design), the coupling upper bound that an
uncoupled cancer-cell compartment reaches at that design: the cancer-cell pseudobulks' patient labels are permuted
within stratum (its own pattern kept, coupling to the host destroyed), the reading refitted (`Dataset.fit`, compass's
fast-mode bootstrap count), 20 times; the median `coupling_hi` is the detection limit. Registered rule: "power" when
the limit is >= 0.30; "rule" when the limit is < 0.30 and the observed c_hi >= 0.30. Also the descriptive pooled
reading: inverse-variance pooled c of cancer cells over the clock-shaped cancers (SE = (c_hi - c_lo) / 3.92).

    python e3_detached_limit.py [--jobs 2]
"""

from __future__ import annotations

import argparse
import importlib
from pathlib import Path

import numpy as np
import pandas as pd

import clocksync as cs
from clocksync.config import limit_threads

C = importlib.import_module("clocksync.compass")
HERE = Path(__file__).resolve().parent
A470 = HERE.parents[1] / "A470_compass_port_check/output"
OUT = HERE.parent / "output"
MAL = "tumour:malignant"
N_PERM = 20


def design(f: Path):
    """The A470 E3 table of one cancer (clock genes only) and its anchors, or None when A470 skipped it."""
    pb = pd.read_parquet(f)
    mal = set(pb.donor[pb.compartment == MAL])
    anc = [a for a in ("tumour:fibroblast", "tumour:endothelial", "tumour:mural")
           if pb[pb.compartment == a].donor.nunique() >= 5]
    pb = pb[pb.donor.isin(mal) & pb.compartment.isin(anc + [MAL])]
    n = pb.groupby("donor").compartment.nunique()
    pb = pb[pb.donor.isin(n.index[n >= 2])]
    if pb[pb.compartment == MAL].donor.nunique() < 10 or len(anc) < 2:
        return None
    wf = cs.waveform.gtex()
    keys = [c for c in ("donor", "compartment", "stratum", "depth", "n_cells") if c in pb]
    return pb[keys + [g for g in wf.genes if g in pb]].reset_index(drop=True), anc


def c_hi(pb, anc, seed):
    mixed = "stratum" in pb and pb.groupby("donor").stratum.nunique().max() > 1
    with C._quiet():
        ds = cs.Dataset(pb, anchors=anc, mixed_strata=mixed)
        r = ds.fit(n_boot=C.SETTINGS["fast"]["fit_boot"], seed=seed, gate=False).table
    return float(r.loc[MAL, "coupling_hi"]), float(r.loc[MAL, "coupling"])


def permuted(pb, rng):
    """Cancer-cell rows moved to other patients of the same stratum (patients with an anchor sample)."""
    out = pb.copy()
    i = np.flatnonzero((out.compartment == MAL).to_numpy())
    grp = out.stratum.iloc[i].to_numpy() if "stratum" in out else np.zeros(len(i))
    new = out.donor.iloc[i].to_numpy().copy()
    for s in np.unique(grp):
        j = np.flatnonzero(grp == s)
        new[j] = new[j][rng.permutation(len(j))]
    out.loc[out.index[i], "donor"] = new
    return out


def one(f):
    d = design(f)
    if d is None:
        return None
    pb, anc = d
    rng = np.random.default_rng([475, 3])
    lim = [c_hi(permuted(pb, rng), anc, b)[0] for b in range(N_PERM)]
    obs = A470 / f"e3_{f.stem}/reading.csv"
    r = pd.read_csv(obs, index_col=0).loc[MAL] if obs.exists() else None
    p = pd.read_csv(A470 / f"e3_{f.stem}/pattern.csv", index_col=0).loc[MAL] if obs.exists() else None
    shaped = bool(p is not None and p.pattern == "clock-shaped" and str(p.get("beats_gene_sets")) == "True")
    lim_med = float(np.median(lim))
    obs_hi = float(r.coupling_hi) if r is not None else np.nan
    cause = ("" if not shaped else "detached" if obs_hi < C.DETACHED_C else
             "power" if lim_med >= C.DETACHED_C else "rule")
    return dict(cancer=f.stem, n=int(pb[pb.compartment == MAL].donor.nunique()), anchors=len(anc),
                clock_shaped_above_sets=shaped, c=float(r.coupling) if r is not None else np.nan,
                c_lo=float(r.coupling_lo) if r is not None else np.nan, c_hi=obs_hi, limit_median=lim_med,
                limit_q10=float(np.quantile(lim, 0.1)), limit_q90=float(np.quantile(lim, 0.9)), cause=cause)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=2)
    a = ap.parse_args()
    limit_threads(1)
    from joblib import Parallel, delayed
    files = sorted((A470 / "e3_frames").glob("*.parquet"))
    rows = [r for r in Parallel(n_jobs=a.jobs)(delayed(one)(f) for f in files) if r]
    out = pd.DataFrame(rows)
    sh = out[out.clock_shaped_above_sets & out.cancer.ne("LUAD")].dropna(subset=["c_lo", "c_hi"])
    se = (sh.c_hi - sh.c_lo) / 3.92
    w = 1 / se ** 2
    est = float((w * sh.c).sum() / w.sum())
    pse = float(np.sqrt(1 / w.sum()))
    pooled = dict(cancer="pooled (clock-shaped, non-LUAD)", n=int(sh.n.sum()), c=est, c_lo=est - 1.96 * pse,
                  c_hi=est + 1.96 * pse, cause=f"{len(sh)} cancers, inverse variance (descriptive)")
    out = pd.concat([out, pd.DataFrame([pooled])], ignore_index=True)
    out.to_csv(OUT / "e3_detached_limit.csv", index=False)
    print(out.to_string())


if __name__ == "__main__":
    main()
