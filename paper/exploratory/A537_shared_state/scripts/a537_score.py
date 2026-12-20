"""A537 scoring run (registered in paper/docs/registered_experiments.md, "A537" and "A537 power note and corrections").

Reuses a537_power.py (statistic T, cross-fitting, companions, random blocks) and blocks.py.  Share of a block =
1 - (T_resid - T0) / (T_raw - T0), T0 = mean of T over 500 within-stratum gene-wise permutations of the unit's own raw halves.
Intervals: 2,000 patient bootstrap resamples within stratum x cancer (residualised data and T0 fixed), 90 %.
Residual C_x: 2,000 permutations and the q95 of the 200 matched / 200 responsive companions residualised on the same block.
Random blocks: 200 per block.

    python a537_score.py --check     scrambled code check: clock genes permuted across patients within strata (half pairs kept)
    python a537_score.py             the real run (ONE run)
"""
from __future__ import annotations

import argparse
import sys
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve()
sys.path.insert(0, str(HERE.parent))
import a537_power as P  # noqa: E402
import a486 as S  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402

G, SEED, log = P.G, 537, P.log
N_T0, N_PERM, N_BOOT, N_RAND = 500, 2000, 2000, 200
A486_C = {"cancer": 0.4336347387289681, "fibroblast": 0.8194767671183694}  # A486 tests.csv (fibroblast: its 278-patient set)
MIN_CANCER = 20


def real_halves(D: P.Design, scramble: bool, rng) -> P.Sim:
    """Clock-gene log fractions of the real halves (strata-centred); scramble: genes permuted across patients within stratum."""
    yA, yB = np.empty((D.N, G)), np.empty((D.N, G))
    for sl, h in zip(D.slices, D.hs):
        cA, cB = S.background(h, rng) if scramble else h.counts(P.BASE.genes)
        yA[sl] = np.log((cA + 0.5) / h.dA[:, None])
        yB[sl] = np.log((cB + 0.5) / h.dB[:, None])
    return P.Sim(D.PD @ yA, D.PD @ yB, P._TOKEN)


def score_unit(D: P.Design, scramble: bool):
    P._need(sim := real_halves(D, scramble, np.random.default_rng([SEED, 11, D.unit == "fibroblast"])))
    rng = np.random.default_rng([SEED, 12, D.unit == "fibroblast"])
    yA, yB = sim.yA[None], sim.yB[None]
    vA, vB = D.views(yA), D.views(yB)
    C_raw, T_raw = (x[0] for x in D.stats(yA, yB))
    nc, nt = P.perm_null(D, vA, vB, rng, N_T0)
    T0, den = float(nt.mean()), T_raw - float(nt.mean())
    nc2, _ = P.perm_null(D, vA, vB, rng, N_PERM)
    tests = dict(unit=D.unit, mode="check" if scramble else "score", patients=D.N, cancers=len(D.hs), T_raw=T_raw, T0=T0,
                 T0_sd=float(nt.std()), C_x_raw=C_raw, p_C_raw=(1 + (nc2 >= C_raw).sum()) / (1 + N_PERM),
                 A486_C_x=A486_C[D.unit], q95_matched=float(np.quantile(D.comp["raw"]["matched"], .95)),
                 q95_responsive=float(np.quantile(D.comp["raw"]["responsive"], .95)))
    tests["pass_raw"] = bool(tests["p_C_raw"] < .05 and C_raw > max(tests["q95_matched"], tests["q95_responsive"]))
    bidx = P.boot_idx(D, N_BOOT, rng)
    _, Tb_raw = P.pooled([a[0][i] for a, i in zip(vA, bidx)], [b[0][i] for b, i in zip(vB, bidx)], D.wts)
    shares, resid = [], []
    resid.append(dict(unit=D.unit, variant="raw", C_res=C_raw, p=tests["p_C_raw"], q95_matched=tests["q95_matched"],
                      q95_responsive=tests["q95_responsive"], pass_=tests["pass_raw"]))
    comb_res = None
    for v in P.VARIANTS:
        ra, rb = D.resid(yA, yB, *D.real[v])
        c, t = (x[0] for x in D.stats(ra, rb))
        share = 1 - (t - T0) / den
        qa, qb = D.resid(yA, yB, *D.rand[v])
        _, tr = D.stats(qa, qb)
        sr = 1 - (tr - T0) / den
        va, vb = D.views(ra), D.views(rb)
        _, tb = P.pooled([a[0][i] for a, i in zip(va, bidx)], [b[0][i] for b, i in zip(vb, bidx)], D.wts)
        sb = 1 - (tb - T0) / (Tb_raw - T0)
        pc, _ = P.perm_null(D, va, vb, rng, N_PERM)
        qm, qr = (float(np.quantile(D.comp[v][f], .95)) for f in ("matched", "responsive"))
        p = (1 + (pc >= c).sum()) / (1 + N_PERM)
        shares.append(dict(unit=D.unit, block=v, T_resid=t, share=share, share_uncentred=1 - t / T_raw, lo90=np.quantile(sb, .05),
                           hi90=np.quantile(sb, .95), rand_q50=np.quantile(sr, .5), rand_q95=np.quantile(sr, .95),
                           beyond_generic=bool(share > np.quantile(sr, .95)), interval_reaches_1=bool(np.quantile(sb, .95) >= 1)))
        resid.append(dict(unit=D.unit, variant=v, C_res=c, p=p, q95_matched=qm, q95_responsive=qr, pass_=bool(p < .05 and c > max(qm, qr))))
        if v == "comb":
            comb_res = (ra, rb)
        log(f"{D.unit} {v}: share {share:.3f} [{shares[-1]['lo90']:.3f}, {shares[-1]['hi90']:.3f}] random q95 {np.quantile(sr, .95):.3f}; C_res {c:.3f} p {p:.4f}")
    per = []
    ra, rb = comb_res
    for k, (sl, R, h, c_) in enumerate(zip(D.slices, D.R, D.hs, D.U.cancers)):
        if h.n < MIN_CANCER:
            continue
        a0, b0 = vA[k], vB[k]
        ar, br = D.views(ra)[k], D.views(rb)[k]
        Cr, Tr = (x[0] for x in P.EST.one(a0, b0))
        Cc, Tc = (x[0] for x in P.EST.one(ar, br))
        idx = np.stack([h.perm_index(G, rng) for _ in range(500)])
        cols = np.arange(G)
        _, tn = P.EST.one(a0[0][idx, cols], b0[0][idx, cols])
        cn, _ = P.EST.one(ar[0][idx, cols], br[0][idx, cols])
        T0c = tn.mean()
        per.append(dict(unit=D.unit, cancer=c_, patients=h.n, T_raw=Tr, T0=T0c, C_x_raw=Cr, comb_T_resid=Tc,
                        comb_share=1 - (Tc - T0c) / (Tr - T0c), comb_C_res=Cc, comb_p=(1 + (cn >= Cc).sum()) / (1 + len(cn))))
    return tests, shares, resid, per


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--units", default="cancer,fibroblast")
    a = ap.parse_args()
    limit_threads(1)
    warnings.filterwarnings("ignore")
    out = P.HERE.parents[1] / "output" / ("score_check" if a.check else "score")
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    T, Sh, Re, Pc = [], [], [], []
    for u in a.units.split(","):
        D = P.Design(u, N_RAND, P.N_SET)
        t, s, r, p = score_unit(D, a.check)
        T.append(t); Sh += s; Re += r; Pc += p
        log(f"{u} tests: " + ", ".join(f"{k} {v:.4g}" if isinstance(v, float) else f"{k} {v}" for k, v in t.items()))
    pd.DataFrame(T).to_csv(out / "tests.csv", index=False)
    pd.DataFrame(Sh).to_csv(out / "shares.csv", index=False)
    pd.DataFrame(Re).rename(columns={"pass_": "pass"}).to_csv(out / "residual.csv", index=False)
    pd.DataFrame(Pc).to_csv(out / "per_cancer.csv", index=False)
    log(f"done {(time.time() - t0) / 60:.1f} min")


if __name__ == "__main__":
    main()
