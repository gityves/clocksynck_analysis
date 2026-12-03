"""Post-processing of sim_q4 (synthetic): first-order prediction with each design's own anisotropy (whole day: all
deaths; window: 08-18 h deaths), per population the correlation of per-tissue mean error with it and the brain-group split.

    post_q4.py A459_tissues.csv sim_q4_<variant>.csv out.csv
"""
import sys
import numpy as np, pandas as pd
W = 2 * np.pi / 24; HOURS = 1 / W
T = pd.read_csv(sys.argv[1], index_col=0)
E = pd.read_csv(sys.argv[2])
z = (T.z_abs * np.exp(1j * T.z_arg_h * W)); w = (T.w_abs * np.exp(1j * T.w_arg_h * W)); r = (w / z)
def rho(t):
    h = np.exp(1j * W * t); h = h - h.mean(); return np.conj((h ** 2).mean()) / (np.abs(h) ** 2).mean()
out = []
for pop, e in E.groupby("pop"):
    rng = np.random.default_rng([4590, pop]); N = 244
    mix = rng.random(N) < 0.35
    t = np.where(mix, rng.vonmises(14 * W, 1.2, N) * HOURS, rng.uniform(0, 24, N)) % 24
    for design, ed in e.groupby("design"):
        rh = rho(t) if design == "full" else rho(t[(t >= 8) & (t < 18)])
        m = ed.groupby("tissue").err.mean()
        p = pd.Series(np.angle(1 + rh * r.reindex(m.index)) * HOURS, index=m.index); p -= p.mean()
        br = m.index.str.startswith("Brain")
        out.append(dict(pop=pop, design=design, rho_abs=abs(rh), r=np.corrcoef(m, p)[0, 1], split=m[br].mean() - m[~br].mean(),
                        sd_err=m.std(), sd_pred=p.std()))
O = pd.DataFrame(out)
O.to_csv(sys.argv[3], index=False)
print(O.round(3).to_string(index=False))
print(O.groupby("design")[["rho_abs", "r", "split", "sd_err", "sd_pred"]].agg(["mean", "std", "min", "max"]).round(3).T.to_string())
