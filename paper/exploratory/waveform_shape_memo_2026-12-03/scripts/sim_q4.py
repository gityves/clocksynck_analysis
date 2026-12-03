"""Q4 (synthetic only): does clocksync's estimator, fed 40 tissues with the A459 timed ellipses (aggregates z_k, w_k),
produce the organ-structured whole-day offset error seen in the benchmark (brain late, periphery early)?

Each pseudobulk's clock-plane state is z_k F_s + w_k conj(F_s) + own noise, F_s = lam_s exp(i(W t_s + delta_s)) (shared
donor deviation delta_s from clock time), written into 14-gene counts through the global waveform, so clocksync's
projection returns it (plus Poisson). Fit as the benchmark (all tissues anchors, global waveform), n 80 draws.
Truth = the generating z_k (centred over tissues). Several independent populations separate a systematic estimator
bias from noise shared by overlapping draws and by the brain regions' common donors.

    sim_q4.py tissues.csv variant n_pop n_draws outdir      variant: base | conformal | lowdev | highdev
"""
import sys
import time
import warnings

import numpy as np
import pandas as pd

import clocksync as cs
from clocksync.config import limit_threads

limit_threads(4)
W = 2 * np.pi / 24
HOURS = 1 / W
T = pd.read_csv(sys.argv[1], index_col=0)
variant, n_pop, n_draws, outdir = sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
wf = cs.gtex()
G = len(wf.genes)
tissues = list(T.index)
K = len(tissues)
brain = np.array([t.startswith("Brain") for t in tissues])
z_t = (T.z_abs * np.exp(1j * T.z_arg_h * W)).to_numpy(complex)
w_t = (T.w_abs * np.exp(1j * T.w_arg_h * W)).to_numpy(complex)
if variant == "conformal":
    w_t = np.zeros_like(w_t)
sd_delta_h = {"lowdev": 0.5, "highdev": 3.0}.get(variant, 2.0)
R = np.exp(-(sd_delta_h * W) ** 2 / 2)
z_true, w_true = z_t / R, w_t / R  # A459 loadings are attenuated by the donor deviation
s2_tot = (T.n * T.e ** 2 * T.z_abs ** 2 / (2 * T.F)).to_numpy()
psi = np.maximum(s2_tot - (np.abs(z_true) ** 2 + np.abs(w_true) ** 2) * (1 - R ** 2) / 2, 0.05 * s2_tot)


def centred_h(z):
    a = np.angle(z * np.exp(-1j * np.angle(np.mean(np.exp(1j * np.angle(z))))))
    return pd.Series((a - a.mean()) * HOURS, index=tissues)


truth = centred_h(z_true)
mesor = np.asarray(wf.mesor, float)
rows_out = []
for pop in range(n_pop):
    rng = np.random.default_rng([4590, pop])
    N = 244
    mix = rng.random(N) < 0.35
    t = np.where(mix, rng.vonmises(14 * W, 1.2, N) * HOURS, rng.uniform(0, 24, N)) % 24
    h = np.exp(1j * W * t)
    h -= h.mean()
    rho_pop = np.conj((h ** 2).mean()) / (np.abs(h) ** 2).mean()
    F = np.exp(rng.normal(0, 0.15, N)) * np.exp(1j * (W * t + rng.normal(0, sd_delta_h * W, N)))
    has_brain = rng.random(N) < 170 / 244
    off_k = rng.normal(0, 0.3, (K, G))
    rows = []
    for k in range(K):
        p = min(T.n.iloc[k] / (170 if brain[k] else 244), 1)
        for s in np.flatnonzero((rng.random(N) < p) & (has_brain if brain[k] else True)):
            b = z_true[k] * F[s] + w_true[k] * np.conj(F[s]) + rng.normal(0, np.sqrt(psi[k]), 2) @ [1, 1j]
            y = mesor + off_k[k] + wf.X @ np.array([b.real, b.imag]) + rng.normal(0, 0.02, G)
            rows.append([f"d{s:03d}", tissues[k], 3e7, *rng.poisson(3e7 * np.exp(y))])
    tab = pd.DataFrame(rows, columns=["donor", "compartment", "depth", *wf.genes])
    pred = pd.Series(np.angle(1 + rho_pop * w_true / z_true) * HOURS, index=tissues)
    window = np.flatnonzero((t >= 8) & (t < 18))
    for design in ("full", "window"):
        pool = np.arange(N) if design == "full" else window
        for i in range(n_draws):
            t0 = time.time()
            d = np.sort(rng.choice(pool, min(80, len(pool)), replace=False))
            sub = tab[tab.donor.isin([f"d{s:03d}" for s in d])]
            cnt = sub.compartment.value_counts()
            sub = sub[sub.compartment.isin(cnt[cnt >= 5].index)]
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                f = cs.Dataset(sub, anchors=sorted(sub.compartment.unique()), waveform=wf).fit(n_boot=0, gate=False).table
            k = f.index
            err = ((f.offset_h - f.offset_h.mean()) - (truth.loc[k] - truth.loc[k].mean()) + 12) % 24 - 12
            rows_out.append(pd.DataFrame({"err": err, "pred": pred.loc[k] - pred.loc[k].mean(), "design": design,
                                          "pop": pop, "draw": i}))
            print(f"pop {pop} {design} draw {i}: {time.time() - t0:.0f} s, brain {err[err.index.str.startswith('Brain')].mean():+.3f}",
                  flush=True)
E = pd.concat(rows_out).rename_axis("tissue").reset_index()
E["brain"] = E.tissue.str.startswith("Brain")
E.to_csv(f"{outdir}/sim_q4_{variant}.csv", index=False)
print(f"variant {variant}: |rho_pop| ~{abs(rho_pop):.3f}, R {R:.2f}, {n_pop} populations x {n_draws} draws")
for design, e in E.groupby("design"):
    per_pop = e.groupby(["pop", "brain"]).err.mean().unstack()  # population means of brain and other tissues
    split = per_pop[True] - per_pop[False]
    sysbias = e.groupby("tissue").err.mean()  # systematic part: mean over populations and draws
    within = e.groupby(["pop", "tissue"]).err.mean().groupby("pop").std().mean()
    print(f"  {design}: brain-minus-other per population mean {split.mean():+.3f} h (SD over populations {split.std():.3f}); "
          f"SD of per-population tissue means {within:.3f} h; SD of systematic tissue bias {sysbias.std():.3f} h; "
          f"r(systematic, first-order) {np.corrcoef(sysbias, e.groupby('tissue').pred.mean())[0, 1]:+.2f}")
