"""A569, POST HOC (user question): the GTEx adrenal fails the reference clock, yet its timed phase and amplitude are read well. Why?

Per GTEx tissue (fast deaths): (1) clock fit test with each gene left out; (2) agreement of the state read by the clock fit with
the recorded hour, all genes and leaving one out; (3) timed cosinor of each gene against the reference (one rotation, one gain);
(4) 08-18 h donors tested with loadings learned on the OTHER donors of the tissue. Aggregates only (controlled access).
    python adrenal.py   # output/adrenal_{genes,state,own}.csv
"""
import warnings

import numpy as np
import pandas as pd
import rival as R

A, G = R.A, np.array(R.GENES)
TISSUES = ["Adrenal Gland", "Lung", "Liver", "Heart - Left Ventricle", "Skin - Sun Exposed (Lower leg)", "Esophagus - Mucosa", "Colon - Transverse"]
Z = R.AMP * np.exp(1j * R.PSI)


def loads(z):
    return np.column_stack([z.real, z.imag, np.ones(len(z))])


def test(y, z, keep, rng, n_boot=499):
    f, y = len(y) - 1, y[:, keep]
    L1, L2 = loads(z[keep]), R.RIVAL[keep]
    def c(C):
        a, s = R.fit(C, L1, R.MASK["clock"], f)
        return a - R.fit(C, L2, R.MASK["rival"], f)[0], s
    T, s = c(y.T @ y / f)
    x = rng.standard_normal((n_boot, f, keep.sum())) @ np.linalg.cholesky(s[0]).T
    d = c(np.swapaxes(x, 1, 2) @ x / f)[0]
    return T[0], (1 + (d <= T[0]).sum()) / (n_boot + 1), s[0]


def state(y, z, keep, sigma):
    B = np.linalg.lstsq(np.column_stack([z[keep].real, z[keep].imag]), np.eye(keep.sum()), rcond=None)[0]
    return (y[:, keep] @ B.T) @ np.array([1, 1j])


def cosinor(y, w):
    X = np.column_stack([np.ones(len(w)), np.cos(w), np.sin(w)])
    b = np.linalg.lstsq(X, y, rcond=None)[0]
    res = y - X @ b
    se = np.sqrt((res ** 2).sum(0) / (len(w) - 3) * np.linalg.inv(X.T @ X)[1, 1])
    return b[1] + 1j * b[2], se


def main():
    A.limit_threads(4)
    warnings.filterwarnings("ignore")
    from common import gtex
    genes, states, own = [], [], []
    for k, tissue in enumerate(TISSUES):
        rng = np.random.default_rng([5691, k])
        pb, don = gtex.load(tissues=[tissue], hardy=gtex.FAST, genes="all")
        tod = pb.donor.map(don.tod).to_numpy(float)
        ref = [c for c in pb.columns if c not in A.META and c not in A.GENES]

        def data(m):
            q = pb[m]
            raw = np.log(np.maximum(q[A.GENES].to_numpy(float), 0.5) / q.depth.to_numpy(float)[:, None])
            s = np.zeros(len(q))
            al = A.offset_from(q[ref], q.depth, raw.mean(0), s)[0]
            return A.centre(raw - al[:, None], s)[0]
        inside = (tod >= 8) & (tod <= 18)
        y, w = data(np.ones(len(pb), bool)), tod * 2 * np.pi / 24
        ok = np.isfinite(w)
        z, se = cosinor(y[ok], w[ok])
        rot = np.vdot(Z, z) / np.vdot(Z, Z).real
        d = z / rot
        full = np.ones(14, bool)
        sets = [("none", full)] + [(g, G != g) for g in G]
        for lab, m in (("all hours", np.ones(len(pb), bool)), ("08-18 h", inside)):
            yy, ww = data(m), w[m]
            for g, keep in sets:
                T, p, s = test(yy, Z, keep, rng)
                e = np.exp(1j * (np.angle(state(yy, Z, keep, s)) - ww))[np.isfinite(ww)]
                e *= np.exp(-1j * np.angle(e.mean()))
                states.append(dict(tissue=tissue, window=lab, n=len(yy), left_out=g, T=T, p_clock=p, R_phase_hour=abs(e.mean()), median_error_h=np.median(np.abs(np.angle(e))) * 12 / np.pi))
        for i, g in enumerate(G):
            genes.append(dict(tissue=tissue, gene=g, gain=abs(rot), offset_h=np.angle(rot) * 12 / np.pi, amp_ratio=abs(d[i]) / R.AMP[i], delay_h=np.angle(d[i] / Z[i]) * 12 / np.pi, misfit_z=abs(z[i] - rot * Z[i]) / se[i], residual_sd=(y[ok][:, i] - np.real(z[i] * np.exp(-1j * w[ok]))).std()))
        out = ok & ~inside
        zo, _ = cosinor(data(out), w[out])
        yi = data(inside)
        for lab, zz in (("reference", Z), ("tissue's own, other donors", zo)):
            T, p, _ = test(yi, zz, full, rng)
            own.append(dict(tissue=tissue, loadings=lab, n=len(yi), n_learn=int(out.sum()), T=T, p_clock=p))
        print(tissue, "done", flush=True)
    for name, r in (("genes", genes), ("state", states), ("own", own)):
        pd.DataFrame(r).to_csv(R.OUT / f"adrenal_{name}.csv", index=False)
    s, g = pd.DataFrame(states), pd.DataFrame(genes)
    print(s[s.left_out == "none"].round(3).to_string())
    print(s[s.tissue == "Adrenal Gland"].round(3).to_string())
    print(g[g.tissue == "Adrenal Gland"].round(2).to_string())
    print(g.groupby("tissue")[["gain", "offset_h", "misfit_z"]].agg(["median", "max"]).round(2).to_string())
    print(pd.DataFrame(own).round(3).to_string())


if __name__ == "__main__":
    main()
