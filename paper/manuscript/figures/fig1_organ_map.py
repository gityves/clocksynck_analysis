"""Organ phases read without times by the current compass, for Figure 1D (other donors: project record only, not in the paper): deaths at 08-18 h and the whole day (GTEx sudden deaths,
A475 C3 design, tissues with >= 20 donors), against the recorded-time maps of A123 (truth i, whole day) and A123c (truth iii, other donors).
Writes data/fig1_compass_map.csv and data/fig1_compass_agreement.csv (tissue aggregates only).
Intervals: 2000 bootstraps over tissues.      ../../common/run.sh paper/manuscript/figures/fig1_organ_map.py"""
import sys
import numpy as np
import pandas as pd
from _common import DATA, EXP
sys.path.insert(0, str(EXP.parent))
import clocksync as cs  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from common import gtex  # noqa: E402

W = 2 * np.pi / 24
mean = lambda h: np.angle(np.exp(1j * W * np.asarray(h, float)).mean()) / W
wrap = lambda h: (np.asarray(h, float) + 12) % 24 - 12


def circ_r(a, b):
    x, y = (np.sin(W * (np.asarray(v, float) - mean(v))) for v in (a, b))
    return (x * y).sum() / np.sqrt((x ** 2).sum() * (y ** 2).sum())


def error(a, b):
    d = wrap(np.asarray(a, float) - np.asarray(b, float))
    return np.median(np.abs(wrap(d - mean(d))))


limit_threads(4)
pb, don = gtex.load(hardy=(1, 2), genes="all", depth="sum", require_tod=True)
t1 = pd.read_csv(EXP / "A123_working_hours/output/organ_map.csv").set_index("tissue")
t3 = pd.read_csv(EXP / "A123_working_hours/output/a123c/truth_iii.csv").query("kept").set_index("tissue")
maps, rows, rng = [], [], np.random.default_rng(0)
for design, keep, sampling in (("hospital hours (08-18 h)", don.index[(don.tod >= 8) & (don.tod < 18)], "hospital hours"), ("whole day", don.index, "around the clock")):
    x = pb[pb.donor.isin(keep)]
    n = x.groupby("compartment").donor.nunique()
    x = x[x.compartment.isin(n.index[n >= 20])]
    r = cs.compass(x, donors=don.loc[keep], anchors="auto", sampling=sampling, mode="fast", seed=0, n_jobs=6, gene_sets=0).reading
    r = r.set_index("compartment") if "compartment" in r else r
    m = pd.DataFrame(dict(design=design, est_h=r.offset_h, log2_amp=np.log2(r.amplitude))).rename_axis("tissue").reset_index()
    maps.append(m)
    for truth, off, amp in (("whole day", t1.truth_i_offset_h, t1.truth_i_log2_amp), ("other donors", t3.offset_h, t3.log2_amp_centred)):
        q = m.set_index("tissue").join(pd.DataFrame(dict(t=off, a=amp)), how="inner").dropna()
        b = [q.iloc[rng.integers(0, len(q), len(q))] for _ in range(2000)]
        lo, hi = np.percentile([circ_r(v.est_h, v.t) for v in b], [2.5, 97.5])
        rows.append(dict(design=design, truth=truth, donors=len(keep), tissues=len(q), circ_r=circ_r(q.est_h, q.t), lo=lo, hi=hi, median_error_h=error(q.est_h, q.t),
                         r_log2_amp=np.corrcoef(q.log2_amp, q.a)[0, 1]))
    print(design, "done", flush=True)
pd.concat(maps).to_csv(DATA / "fig1_compass_map.csv", index=False)
rows = pd.DataFrame(rows); rows.to_csv(DATA / "fig1_compass_agreement.csv", index=False)
print(rows.round(3).to_string())
old = pd.read_csv(EXP / "A478_full_rerun/output/c3_working_hours/reading.csv").set_index("compartment").offset_h
print("largest difference from A478 [h]", np.abs(maps[0].set_index("tissue").est_h - old).max())
