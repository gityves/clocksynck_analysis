"""Per-patient data for Figure 6 (public cohort GSE233242, A200; recorded hospital hours are not controlled access).

Writes data/fig6_breast_surgery.csv: per patient, the recorded resection hour, the internal time from both tissues
(V25.5 estimator exactly as presentation/scripts/living_breast_compute.py: 13:00 rule, hours), and the tangent score
of the tumour alone and of the normal tissue alone (the single-tissue readout of compute_breast_timed.run: the tissue's
clock-plane state projected on the host's tangent, > 0 later; ordering only, not hours). Spearman values reproduce
0.558 (both), 0.517 (tumour alone), 0.528 (normal alone).

    python fig6_data.py [--classes]    (one worker; --classes writes data/pb14_classes.parquet: the A447 units of all seven classes inside tumours, 14 genes + depth, patients per class equal to A447 tests.csv readout 14)
"""
import importlib.util
import sys

import numpy as np
import pandas as pd
from scipy import stats as sps

import _common as C

PAPER = C.PAPER
_spec = importlib.util.spec_from_file_location("a200", PAPER / "exploratory/A200_breast_surgery_rerun/scripts/score_a200.py")
A = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(A)
V, IT = A.V, A.IT


def main():
    A.limit_threads(1)
    x, key, donors = A.tables()
    pb = A.pseudobulk(x, key, A.CLOCK)
    import clocksync as cs
    ds = cs.Dataset(pb, anchors=V.COMPS, name="a200", waveform="human")
    e, host = V.two_host_estimate(ds)
    hour = donors.resection_h
    truth = hour.reindex(host.index).to_numpy(float) % 24
    est = e["donor_day_h"].to_numpy(float)
    off = IT.cdiff(A.PRIOR, (np.angle(np.exp(1j * IT.W * est).mean()) / IT.W) % 24)
    out = pd.DataFrame(dict(patient=host.index.astype(str), resection_h=truth, internal_h_both=(est + off) % 24,
                            tangent_both=e["tangent_day"].to_numpy(float)))
    # single tissue alone, as compute_breast_timed.run
    ev, evec = np.linalg.eigh((e["sigma_f"] + e["sigma_f"].T) / 2)
    cand = np.arctan2(evec[1, 1], evec[0, 1]) + np.pi / 2
    use = cand if abs(IT.cdiff(e["c_day"], (cand + e["shift_h"] / V.HOURS) * V.HOURS)) < 6 else cand + np.pi
    e_t = np.array([-np.sin(use), np.cos(use)])
    d = ds.data
    for k in V.COMPS:
        i = np.flatnonzero(d.compartment == k)
        tk = (d.beta[i] - d.beta[i].mean(0)) @ e_t
        s = pd.Series(tk, index=pd.Index(d.resection[i]).astype(str))
        out[f"tangent_{k}_alone"] = out.patient.map(s)
    rho = {c: sps.spearmanr(out[c], out.resection_h, nan_policy="omit")[0] for c in
           ("tangent_both", "tangent_tumour_alone", "tangent_normal_alone")}
    print({k: round(v, 3) for k, v in rho.items()}, "n", len(out))
    C.DATA.mkdir(exist_ok=True)
    out.drop(columns="patient").to_csv(C.DATA / "fig6_breast_surgery.csv", index=False)  # no patient id needed in the figure



# ---------------------------------------------------------------- pseudobulks of every class inside tumours (A447)
A401 = C.EXP / "A401_cancer_timekeeping/output"
KEYS = {"cancer_cells": ("mal", A401 / "a441/cache"), "fibroblast": ("fib", A401 / "a441/cache"),
        "endothelial": ("endo", A401 / "a447/cache"), "mural": ("mural", A401 / "a447/cache"),
        "myeloid": ("myel", A401 / "a447/cache"), "T_NK": ("tnk", A401 / "a447/cache"), "B_plasma": ("bpl", A401 / "a447/cache")}


def classes_table() -> pd.DataFrame:
    """The A447 units (readout 14): clock-gene counts + depth per patient and class for every cancer that enters that class
    (>= 10 patients of >= 50 cells; `a447/power/counts.csv`, tier map), from the caches the scoring read. Columns donor, compartment
    (class), cancer, stratum (cohort x chemistry), n_cells, depth, 14 genes."""
    from clocksync.waveform import gtex
    genes = list(gtex().genes)
    N = pd.read_csv(A401 / "a447/power/counts.csv").query("tier == 'map'")
    parts = []
    for cls, (pre, folder) in KEYS.items():
        for c in sorted(N[N[f"enters_{cls}"]].cancer):
            f = folder / f"{pre}_{c}.parquet"
            cols = ["donor", "stratum", "depth"] + genes + (["n_cells"] if "n_cells" in pq.read_schema(f).names else [])
            g = pd.read_parquet(f, columns=cols)
            g["compartment"], g["cancer"] = cls, c
            parts.append(g)
    return pd.concat(parts, ignore_index=True)


def main_classes():
    import pyarrow.parquet  # noqa: F401
    t = classes_table()
    ref = pd.read_csv(A401 / "a447/score/tests.csv").query("readout == '14'").set_index("unit")
    n = t.groupby("compartment").donor.nunique()
    chk = pd.DataFrame(dict(patients=n, A447_tests=ref.patients.reindex(n.index), cancers=t.groupby("compartment").cancer.nunique(),
                            A447_cancers=ref.n_cancers.reindex(n.index)))
    print(chk)
    t.to_parquet(C.DATA / "pb14_classes.parquet")
    return chk


import pyarrow.parquet as pq  # noqa: E402

if __name__ == "__main__":
    main_classes() if "--classes" in sys.argv else main()
