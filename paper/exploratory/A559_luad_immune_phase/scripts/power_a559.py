"""A559 power stage (blind): can TCGA + CPTAC LUAD pairs show tumour T-cell activation or abundance following the clock
phase read in the same patient's normal lung?

Real data used: normal-tissue clock states (and their matched / responsive pseudo-clock states), the gate of the normals,
gene eligibility and the MARGINAL SD of the two tumour scores (A146 definitions). No tumour score is ever paired with a
state: every association below is simulated on the real states.

Statistic: c = sum over cohorts w_b sum(y conj z) / sqrt(sum y^2 sum |z|^2), w_b = patient share, y and z centred per cohort.
  free      |c|                      (any peak hour; one phase common to the cohorts)
  directed  Re(c exp(i phi0))        (peak 17.0 h, the LUAD peak of A414), one-sided
Pass rule simulated: permutation p < alpha and statistic above the 95th percentile of 200 matched (and responsive) states.
Effect R = correlation of y with the clock state along the peak axis. Reference: A414 LUAD r 0.410, null mean 0.249 and SD
0.059, so r_signal = sqrt(0.410^2 - 0.249^2 - 0.059^2) = 0.32 and R = 0.45 (round clock, x sqrt 2); half of it (0.23) is
the planning effect, since 0.45 was picked as the best of 12 cancers.

    python power_a559.py [--reps 1000]        -> output/{design,power,power_fold}.csv
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
EXPL = HERE.parents[1]
sys.path.insert(0, str(EXPL / "A186_cptac_c1" / "scripts"))
import a186_lib as L  # noqa: E402  (puts the repo, paper/ and the A138 library on the path)
from clocksync import stats as S  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from clocksync.paired import cohort_states, pseudo_waveforms  # noqa: E402

OUT = HERE.parent / "output"
WF, SEED, PEAK = L.q.WF, 559, 17.0
ACT, ABU = "TCF7 LEF1 RUNX3 BCL6".split(), "CD3D CD3E CD2 TRAC".split()
EFFECTS = (0.0, 0.15, 0.23, 0.30, 0.35, 0.45)
FOLDS = (1.2, 1.4, 2.0, 2.8)
PHASE_ERROR_H = 1.8


def load(name):
    if name == "TCGA":
        t, n, ct, cn = L.q.sh.tcga_builder()._pairs("LUAD")
        ct.index, cn.index = t.patient.to_numpy(), n.patient.to_numpy()
    else:
        _, ct, cn = L.load_type("LUAD")
    return ct.loc[:, ~ct.columns.duplicated()], cn.loc[:, ~cn.columns.duplicated()]


def cohort(name, i, n_sets=200):
    ct, cn = load(name)
    assert (ct.index == cn.index).all() and ct.index.is_unique
    ft, fn = ct.assign(depth=ct.sum(axis=1)), cn.assign(depth=cn.sum(axis=1))
    state = lambda w: S.complex_state(cohort_states(ft, fn, True, w)[2])  # noqa: E731
    centre = lambda z: z - z.mean()  # noqa: E731
    lm = np.log(cn.div(fn.depth, axis=0).mean() + 1e-12)[(cn.mean() >= 1) | cn.columns.isin(list(WF.genes))]
    comp = {k: np.array([centre(state(w)) for w in pseudo_waveforms(lm, n_sets, np.random.default_rng([SEED, j, i]), WF, kind=k)])
            for j, k in enumerate(("matched", "responsive"))}
    yr = np.log(np.maximum(fn[list(WF.genes)].astype(float), 1e-300)).sub(np.log(fn.depth), axis=0).to_numpy()
    gate = L.q.reference_gate(yr, WF, 1000, np.random.default_rng([SEED, 9, i]))["p"]
    lc = np.log2(ct[ACT + ABU].div(ft.depth, axis=0) * 1e6 + 1)
    abu, act = lc[ABU].mean(axis=1), lc[ACT].mean(axis=1)
    A = np.c_[np.ones(len(abu)), abu]
    res = act - A @ np.linalg.lstsq(A, act, rcond=None)[0]
    z = centre(state(WF))
    ev = np.linalg.eigvalsh(np.cov(np.c_[z.real, z.imag].T))
    d = dict(cohort=name, pairs=len(z), gate_p=gate, axis_ratio=float(np.sqrt(ev[0] / ev[1])),
             min_median_count=float(ct[ACT + ABU].median().min()), sd_activation=float(res.std()), sd_abundance=float(abu.std()))
    return dict(name=name, n=len(z), z=z, comp=comp, info=d, log_cpm=lc)


def stat(Y, Z):
    """Y (reps, n) or (n,), Z (sets, n): normalised complex cross product, (reps, sets)."""
    Y = np.atleast_2d(Y); Y = Y - Y.mean(1, keepdims=True); Z = np.atleast_2d(Z)
    return Y @ np.conj(Z).T / np.sqrt((Y ** 2).sum(1)[:, None] * (np.abs(Z) ** 2).sum(1)[None])


def simulate(cohorts, make_y, reps, rng, alphas=(0.05, 0.025), n_perm=1000):
    N = sum(c["n"] for c in cohorts)
    rot = np.exp(1j * PEAK / S.HOURS)
    obs, comp, nul = 0, {k: 0 for k in ("matched", "responsive")}, 0
    for c in cohorts:
        Y = make_y(c, reps, rng); w = c["n"] / N
        obs = obs + w * stat(Y, c["z"])[:, 0]
        for k in comp:
            comp[k] = comp[k] + w * stat(Y, c["comp"][k])
        Zp = c["z"][np.argsort(rng.random((n_perm, c["n"])), axis=1)]
        nul = nul + w * stat(Y, Zp)
    out = {}
    for name, f in (("free", np.abs), ("directed", lambda x: np.real(x * rot))):
        o, nl = f(obs), f(nul)
        p = (1 + (nl >= o[:, None]).sum(1)) / (1 + n_perm)
        m, r = (o > np.quantile(f(comp[k]), .95, axis=1) for k in ("matched", "responsive"))
        for a in alphas:
            out[f"{name}_p{a}"] = float((p < a).mean())
            out[f"{name}_p{a}_matched"] = float(((p < a) & m).mean())
            out[f"{name}_p{a}_both"] = float(((p < a) & m & r).mean())
    return out


def axis(z, peak):
    u = np.real(z * np.exp(-1j * peak / S.HOURS))
    return u / u.std()


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--reps", type=int, default=1000); a = ap.parse_args()
    limit_threads(4)
    OUT.mkdir(parents=True, exist_ok=True)
    C = [cohort(n, i) for i, n in enumerate(("TCGA", "CPTAC"))]
    D = pd.DataFrame([c["info"] for c in C]); D.to_csv(OUT / "design.csv", index=False)
    print(D.round(3).to_string(), flush=True)
    rows = []
    for ei, R in enumerate(EFFECTS):
        for off in ((0.0,) if R == 0 else (0.0, 3.0)):
            make = lambda c, n, rng: R * axis(c["z"], PEAK + off) + np.sqrt(1 - R ** 2) * rng.normal(size=(n, c["n"]))  # noqa: E731
            for label, cs_ in (("both", C), ("TCGA", C[:1]), ("CPTAC", C[1:])):
                rows.append(dict(cohorts=label, R=R, true_peak_h=PEAK + off, **simulate(cs_, make, a.reps, np.random.default_rng([SEED, 20, ei, int(off)]))))
    P = pd.DataFrame(rows); P.to_csv(OUT / "power.csv", index=False)
    print(P.round(2).to_string(), flush=True)
    # fold rhythms on the log2 scale of each score, read through a phase error of 1.8 h
    rows, k = [], np.exp(-(PHASE_ERROR_H / S.HOURS) ** 2 / 2)
    for score in ("activation", "abundance"):
        for fi, F in enumerate(FOLDS):
            def make(c, n, rng):
                sd = c["info"][f"sd_{score}"]
                wave = np.log2(F) / 2 * k * np.cos(np.angle(c["z"]) - PEAK / S.HOURS)
                return wave + np.sqrt(max(sd ** 2 - wave.var(), 1e-6)) * rng.normal(size=(n, c["n"]))
            rows.append(dict(score=score, fold=F, **simulate(C, make, a.reps, np.random.default_rng([SEED, 30, fi]))))
    Fo = pd.DataFrame(rows); Fo.to_csv(OUT / "power_fold.csv", index=False)
    print(Fo.round(2).to_string(), flush=True)


if __name__ == "__main__":
    main()
