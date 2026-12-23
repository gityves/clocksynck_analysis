"""POST HOC to A570 (2026-12-23, after its real data were seen): delay with amplitudes AND peak times free.

The registered model fixes each gene's peak time to a reference; an error of the reference, common to both tissues, then
reads as a delay (atopic skin 2 h; 2.1 against 0.6 h with two references). Here psi_g is free but shared by the two tissues:
C_gj = a_g b_j cos(psi_g + delta - psi_j). A reference error or a change of amplitudes cannot make a delay; only an asymmetry
between the tissues that no gene scaling removes can. State covariance is absorbed by psi (isotropic gauge), which enlarges
|delta| under narrow sampling hours but keeps 0 at 0 (size read against simulation).
Also: the registered model with skin peak times, without NR1D1 and on the core loop.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from joblib import Parallel, delayed
from scipy.optimize import least_squares

sys.path.insert(0, str(Path(__file__).resolve().parent))
import a570 as Z  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402

SKIN = Z.variants()["GTEx skin peaks"][1]
SETS = {"14": Z.keep(), "without NR1D1": Z.keep("NR1D1"), "core": Z.keep("PER1", "PER2", "NR1D1")}
SETS |= {f"14 without {g}": Z.keep(g) for g in Z.GENES if g != "NR1D1"}


def fit_free(C, psi0, x0=None):
    G = len(psi0)

    def resid(x):
        a, b, p, d = x[:G] ** 2, x[G:2 * G] ** 2, x[2 * G:3 * G], x[-1]
        M = np.outer(a, b) * np.cos(p[:, None] + d - p)
        return np.r_[(M - C).ravel(), 1e-2 * ((a ** 2).sum() - (b ** 2).sum()), 1e-2 * (p - psi0)]
    best = None
    for s in ([x0] if x0 is not None else [np.r_[np.full(2 * G, .6), psi0, d] for d in (-.3, 0., .3)]):
        f = least_squares(resid, s, max_nfev=300)
        best = f if best is None or f.cost < best.cost else best
    return Z.wrap(best.x[-1] * Z.HRS), best.x


def all_reads(y, x0=None, full=True):
    C, out, xs = Z.crosscorr(y), {}, {}
    for n, k in SETS.items():
        if not full and n.startswith("14 without"):
            continue
        out[f"free peaks: {n}"], xs[n] = fit_free(C[np.ix_(k, k)], SKIN[k], x0[n] if x0 else None)
    for n in ("without NR1D1", "core"):
        k = SETS[n]
        out[f"skin peaks: {n}"], _, xs[f"s{n}"] = Z.fit(C[np.ix_(k, k)], SKIN[k], x0=x0[f"s{n}"] if x0 else None)
    return pd.Series(out), xs


def boot(y, x0, seed):
    return all_reads(Z.resample(y, np.random.default_rng(seed)), x0)[0]


def one(st, delay, nr, seed):
    return all_reads(Z.simulate(st, .5, delay, nr, np.random.default_rng(seed)), full=False)[0]


if __name__ == "__main__":
    limit_threads(1)
    st, S = Z.sim_setup(), []
    for j, (d, nr) in enumerate(((0., 0.), (1., 0.), (1.5, 0.), (0., 4.))):
        r = pd.DataFrame(Parallel(14)(delayed(one)(st, d, nr, [570, 5, j, i]) for i in range(200)))
        for q in r:
            S.append(dict(delay=d, nr1d1=nr, read=q, median=r[q].median(), q05=r[q].quantile(.05), q95=r[q].quantile(.95)))
    S = pd.DataFrame(S)
    S.to_csv(Z.OUT / "posthoc_free_peaks_sim.csv", index=False)
    print(S.round(2).to_string(index=False), flush=True)
    rows, B = [], {}
    for s, name in enumerate(("psoriasis", "heldout", "atopic_dermatitis")):
        y = list(Z.logs(Z.load(name)).values())
        e, x0 = all_reads(y)
        b = pd.DataFrame(Parallel(14)(delayed(boot)(y, x0, [570, 6, s, r]) for r in range(500)))
        B[name] = (e, pd.DataFrame(Z.wrap(b[e.index] - e), columns=e.index) + e)
        if name == "psoriasis":
            p = x0["14"]
            pd.DataFrame(dict(gene=Z.GENES, peak_h=(p[28:42] * Z.HRS) % 24, skin_h=(SKIN * Z.HRS) % 24, lesion=p[:14] ** 2,
                              uninvolved=p[14:28] ** 2)).to_csv(Z.OUT / "posthoc_free_peaks_genes.csv", index=False)
    B["psoriasis minus atopic"] = tuple(B["psoriasis"][i] - B["atopic_dermatitis"][i] for i in (0, 1))
    for name, (e, b) in B.items():
        rows += [dict(set=name, read=q, delay_h=e[q], lo90=b[q].quantile(.05), hi90=b[q].quantile(.95)) for q in e.index]
    R = pd.DataFrame(rows)
    R.to_csv(Z.OUT / "posthoc_free_peaks.csv", index=False)
    R["x"] = [f"{a:+.2f} ({b:+.2f}, {c:+.2f})" for a, b, c in zip(R.delay_h, R.lo90, R.hi90)]
    print(R.pivot(index="read", columns="set", values="x").to_string())
    print(pd.read_csv(Z.OUT / "posthoc_free_peaks_genes.csv").round(2).to_string(index=False))
