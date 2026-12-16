"""A508 (registered 2026-12-16): can non-rhythmic genes predict a sample's own clock-plane center? GTEx scout.

Per tissue (fast deaths with recorded time of death), 5-fold cross-fitting by donor, 5 repeats. Training fold: weighted
cosinor of the 14 clock genes on the recorded time defines the clock plane L = [a b]; a sample's in-plane coordinate u
(amplitude units) and its center offset c = u - (cos t, sin t). Ridge of c on 30 PCs of the non-clock genes (10 % most
rhythmic removed in the training fold) plus log depth. Held out: offset size and radial / tangential split, R2 of c,
single-sample phase error with the population center (M0) and with the predicted center (M1).
Aggregates only (time of death is controlled access).

    RUN_CAP_GB=16 paper/common/run.sh paper/exploratory/A508_single_sample_center/scripts/a508.py --jobs 4
Outputs (`../output/`): per_tissue.csv, summary.csv.
"""
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve()
sys.path.insert(0, str(HERE.parents[3]))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from joblib import Parallel, delayed  # noqa: E402
from sklearn.linear_model import RidgeCV  # noqa: E402
from sklearn.model_selection import KFold  # noqa: E402

import clocksync as cs  # noqa: E402
from common import cli  # noqa: E402
from common import gtex  # noqa: E402

OUT = HERE.parents[1] / "output"
SEED, K, REPEATS, N_PC, DROP_RHYTHMIC, N_BOOT, MIN_DONORS = 508, 5, 5, 30, 0.10, 1000, 100
EXCLUDED = ("Whole Blood", "Testis")
CNS = ("Brain", "Pituitary")  # intracranial: secondary
CLOCK = list(cs.gtex().genes)
ALPHAS = np.logspace(-2, 4, 25)


def circ_err(phase, t):
    """Circular |phase - t| in hours (both radians)."""
    return np.abs(np.angle(np.exp(1j * (phase - t)))) * 24 / (2 * np.pi)


def cosinor(Y, t):
    """(intercept, cos, sin coefficients, residual variance, R2) per column of Y."""
    D = np.column_stack([np.ones_like(t), np.cos(t), np.sin(t)])
    B, *_ = np.linalg.lstsq(D, Y, rcond=None)
    R = Y - D @ B
    ss = (R ** 2).sum(0)
    tot = ((Y - Y.mean(0)) ** 2).sum(0)
    return B, ss / (len(t) - 3), 1 - ss / np.where(tot > 0, tot, np.nan)


def features(Xtr, Xte, rhythmic_r2, drop):
    """Training-fold PCs (+ log depth column appended by caller) of standardised non-clock genes."""
    keep = np.ones(Xtr.shape[1], bool)
    if drop:
        keep &= rhythmic_r2 < np.nanquantile(rhythmic_r2, 1 - DROP_RHYTHMIC)
    A, Bt = Xtr[:, keep], Xte[:, keep]
    mu, sd = A.mean(0), A.std(0)
    sd[sd == 0] = 1
    A, Bt = (A - mu) / sd, (Bt - mu) / sd
    _, _, Vt = np.linalg.svd(A, full_matrices=False)
    V = Vt[:N_PC].T
    return A @ V, Bt @ V


def tissue(name):
    t0 = time.time()
    pb, donors = gtex.load(tissues=[name], genes="all")
    genes = [g for g in pb.columns if g not in ("donor", "compartment", "depth")]
    X = pb[genes].to_numpy(float)
    depth = pb.depth.to_numpy(float)
    L2 = np.log2(X / depth[:, None] * 1e6 + 1)
    t = 2 * np.pi * donors.tod.reindex(pb.donor).to_numpy(float) / 24
    ci = [genes.index(g) for g in CLOCK]
    other = np.setdiff1d(np.arange(len(genes)), ci)
    ld = np.log(depth)
    n = len(t)
    rec = {k: np.full((REPEATS, n), np.nan) for k in ("e0", "e1", "e1all")}
    cs_, pr_, pr_all = np.full((REPEATS, n, 2), np.nan), np.full((REPEATS, n, 2), np.nan), np.full((REPEATS, n, 2), np.nan)
    for r in range(REPEATS):
        for tr, te in KFold(K, shuffle=True, random_state=SEED + r).split(np.arange(n)):
            Y = L2[:, ci]
            B, s2, _ = cosinor(Y[tr], t[tr])
            Lp = B[1:3].T  # 14 x 2
            W = 1 / s2
            P = np.linalg.solve((Lp.T * W) @ Lp, Lp.T * W)  # 2 x 14
            u = (Y - B[0]) @ P.T
            unit = np.column_stack([np.cos(t), np.sin(t)])
            c = u - unit
            cpm_ok = (X[tr][:, other] / depth[tr, None] * 1e6).mean(0) >= 1
            go = other[cpm_ok]
            _, _, r2 = cosinor(L2[tr][:, go], t[tr])
            ldm, lds = ld[tr].mean(), ld[tr].std() or 1
            for drop, store in ((True, pr_), (False, pr_all)):
                Ftr, Fte = features(L2[tr][:, go], L2[te][:, go], r2, drop)
                Ftr = np.column_stack([Ftr, (ld[tr] - ldm) / lds])
                Fte = np.column_stack([Fte, (ld[te] - ldm) / lds])
                m = RidgeCV(alphas=ALPHAS).fit(Ftr, c[tr])
                store[r, te] = m.predict(Fte)
            cs_[r, te] = c[te]
            ph0 = np.angle(u[te, 0] + 1j * u[te, 1])
            d1, d2 = u[te] - pr_[r, te], u[te] - pr_all[r, te]
            rec["e0"][r, te] = circ_err(ph0, t[te])
            rec["e1"][r, te] = circ_err(np.angle(d1[:, 0] + 1j * d1[:, 1]), t[te])
            rec["e1all"][r, te] = circ_err(np.angle(d2[:, 0] + 1j * d2[:, 1]), t[te])
    e0, e1, e1a = (rec[k].mean(0) for k in ("e0", "e1", "e1all"))
    unit = np.column_stack([np.cos(t), np.sin(t)])
    perp = np.column_stack([-np.sin(t), np.cos(t)])
    rad = ((cs_ * unit).sum(2) ** 2).mean()
    tan = ((cs_ * perp).sum(2) ** 2).mean()

    def r2c(P):
        return float(np.mean([1 - ((cs_[r] - P[r]) ** 2).sum() / ((cs_[r] - cs_[r].mean(0)) ** 2).sum()
                              for r in range(REPEATS)]))
    rng = np.random.default_rng(SEED)
    idx = rng.integers(0, n, (N_BOOT, n))
    g = np.median(e0[idx], 1) - np.median(e1[idx], 1)
    amp = np.hypot(*B[1:3])  # last fold, descriptive
    return dict(tissue=name, cns=name.startswith(CNS), n=n, median_amp_log2=float(np.median(amp)),
                s2=float(rad + tan), s2_radial=float(rad), s2_tangential=float(tan),
                mean_offset=float(np.hypot(*cs_.mean((0, 1)))),
                r2_center=r2c(pr_), r2_center_all=r2c(pr_all),
                err_m0=float(np.median(e0)), err_m1=float(np.median(e1)), err_m1_all=float(np.median(e1a)),
                gain=float(np.median(e0) - np.median(e1)), gain_lo=float(np.quantile(g, 0.05)),
                gain_hi=float(np.quantile(g, 0.95)), gain_all=float(np.median(e0) - np.median(e1a)),
                minutes=(time.time() - t0) / 60)


def main():
    ap = cli.parser(__doc__)
    a = ap.parse_args()
    cli.setup(a)
    import anndata as ad
    o = ad.read_h5ad(gtex.LABELLED, backed="r").obs
    k = o.DTHHRDY.isin(list(gtex.FAST)) & o.tod.notna() & ~o.tissue.astype(str).str.startswith("Cells -")
    vc = o[k].drop_duplicates(["subject", "tissue"]).tissue.astype(str).value_counts()
    tissues = [x for x in vc.index[vc >= MIN_DONORS] if x not in EXCLUDED]
    print(f"{len(tissues)} tissues", flush=True)
    rows = Parallel(n_jobs=a.jobs, verbose=5)(delayed(tissue)(x) for x in tissues)
    df = pd.DataFrame(rows).sort_values(["cns", "tissue"])
    OUT.mkdir(parents=True, exist_ok=True)
    df.to_csv(OUT / "per_tissue.csv", index=False, float_format="%.4f")
    s = []
    for lab, d in (("primary", df[~df.cns]), ("cns", df[df.cns])):
        s.append(dict(set=lab, n_tissues=len(d), **{f"median_{c}": d[c].median() for c in
                 ("s2", "s2_radial", "s2_tangential", "r2_center", "r2_center_all", "err_m0", "err_m1",
                  "err_m1_all", "gain", "gain_all")}, n_gain_lo_above_0=int((d.gain_lo > 0).sum())))
    pd.DataFrame(s).to_csv(OUT / "summary.csv", index=False, float_format="%.4f")
    print(pd.DataFrame(s).T.to_string(), flush=True)


if __name__ == "__main__":
    main()
