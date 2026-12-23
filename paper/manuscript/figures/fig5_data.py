"""Aggregates drawn in Figure 5.

psoriasis  data/fig5_psoriasis_wave.csv: the clock genes of lesional and uninvolved skin against the phase of the SAME
           patient's uninvolved skin (A347 series, 465 pairs, public). Expression is centred within series and condition; for
           a gene the phase comes from the other 13 genes of the uninvolved sample, so neither curve is circular. Genes are
           put on one axis (hours after the gene's reference peak) and averaged with the reference amplitude as weight;
           bands: 90 % over patients (bootstrap). Atopic dermatitis the same way. Illustration of A347.
dying      data/fig5_dying_waves.csv: the clock of the solid organs, each divided by its gain in sudden deaths, against the
           recorded hour of death in sudden deaths, slow deaths and ventilated donors with a living brain; 3 h bins with
           >= 5 donors (GTEx: aggregates only). Illustration of A27 / A314 / A554.

    python fig5_data.py
"""
import sys
import warnings

import numpy as np
import pandas as pd

from _common import DATA, EXP, PAPER

for p in (PAPER, EXP / "A347_inflamed_skin/scripts", EXP / "A336_two_readouts/scripts", PAPER / "common/datasets/_bulk_common", EXP / "A132_brain_death/scripts"):
    sys.path.insert(0, str(p))
import clocksync as cs  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from clocksync.waveform import HOURS  # noqa: E402

WF = cs.gtex()
AMP, PSI = np.asarray(WF.amp), np.asarray(WF.psi)
X = np.column_stack([AMP * np.cos(PSI), AMP * np.sin(PSI)])


def psoriasis(n_boot=300):
    import a347 as A
    s, _ = A.builder().build()
    genes = [g for g in WF.genes if g in s.columns]
    print(s.groupby(["disease", "condition"]).size().to_dict(), s.value_type.unique())
    rng, grid, out = np.random.default_rng(5), np.arange(-12, 12.01, 0.5), []
    for disease in ("psoriasis", "atopic_dermatitis"):
        q = s[s.disease == disease]
        x_all, les, uni, ser, w = [], [], [], [], []
        for series, t in q.groupby("series"):
            y = t[genes].to_numpy(float)
            counts = t.value_type.iloc[0] == "counts" or ("depth" in t and t.depth.notna().all() and y.max() > 40)
            y = np.log(np.maximum(y, 0.5) / t.depth.to_numpy(float)[:, None]) if counts else y * np.log(2)
            d = pd.DataFrame(y, columns=genes).assign(unit=t.unit.to_numpy(), lesion=t.condition.to_numpy() == "lesional")
            L, U = (d[d.lesion == v].groupby("unit")[genes].mean() for v in (True, False))
            both = L.index.intersection(U.index)
            L, U = L.loc[both] - L.loc[both].mean(), U.loc[both] - U.loc[both].mean()
            keep = [g for g in genes if U[g].std() > 0 and np.isfinite(U[g]).all() and np.isfinite(L[g]).all()]
            idx = [WF.genes.index(g) if isinstance(WF.genes, list) else list(WF.genes).index(g) for g in keep]
            for j, g in enumerate(keep):
                rest = [i for i in range(len(keep)) if i != j]
                b = np.linalg.lstsq(X[[idx[i] for i in rest]], U[[keep[i] for i in rest]].to_numpy().T, rcond=None)[0]
                hour = np.arctan2(b[1], b[0]) * HOURS
                x_all.append((hour - PSI[idx[j]] * HOURS + 12) % 24 - 12)
                sd = U[g].std()
                les.append(L[g].to_numpy() / sd)
                uni.append(U[g].to_numpy() / sd)
                ser.append(np.array([f"{series}:{u}" for u in both]))
                w.append(np.full(len(both), AMP[idx[j]]))
        x_all, les, uni, ser, w = (np.concatenate(v) for v in (x_all, les, uni, ser, w))
        codes, names = pd.factorize(ser)
        gap = (grid[:, None] - x_all[None, :] + 12) % 24 - 12
        K = np.exp(-0.5 * (gap / 2.0) ** 2) * w
        pat = np.zeros((len(names), len(x_all)))
        pat[codes, np.arange(len(codes))] = 1
        num = {c: (K * v) @ pat.T for c, v in (("lesional", les), ("uninvolved", uni))}  # grid x patients
        den = K @ pat.T
        for c in num:
            est = num[c].sum(1) / den.sum(1)
            boots = []
            for _ in range(n_boot):
                m = np.bincount(rng.integers(len(names), size=len(names)), minlength=len(names))
                boots.append((num[c] @ m) / (den @ m))
            lo, hi = np.quantile(boots, [0.05, 0.95], axis=0)
            f = np.sum(est[:-1] * np.exp(2j * np.pi * grid[:-1] / 24))
            crest = np.angle(f) * 24 / (2 * np.pi)
            print(disease, c, "patients", len(names), "crest of the first harmonic", round(crest, 2), "h")
            out += [dict(disease=disease, condition=c, hour=h, value=e, lo=a, hi=b, patients=len(names), crest_h=crest) for h, e, a, b in zip(grid, est, lo, hi)]
    pd.DataFrame(out).to_csv(DATA / "fig5_psoriasis_wave.csv", index=False)


def dying(axis_h=9.0, bin_h=3.0, min_n=5):
    from common import gtex
    import compute_brain_death as B
    import figdata as D
    from fig2_data import fit, states
    gain = D.gain_table()
    solid = [t for t in gain.index if t not in ("Whole Blood", "Testis")]
    pb, don = gtex.load(tissues=solid, hardy=(0, 1, 2, 4))
    ph = gtex.phenotypes(B.PH_COLS).reindex(don.index)
    group = pd.Series(np.where(don.hardy.isin((1, 2)), "sudden", np.where(don.hardy == 4, "slow", np.where(ph.COHORT == B.PM, "intensive care", ""))), don.index)
    pb = pb.assign(group=pb.donor.map(group))
    pb = pb[pb.group != ""].reset_index(drop=True)
    out, g = [], {}
    axis = np.exp(-1j * axis_h / HOURS)
    parts = []
    for name in ("sudden", "slow", "intensive care"):
        q = pb[pb.group == name].reset_index(drop=True)
        z, tod = states(q, WF), q.donor.map(don.tod).to_numpy(float)  # centred per tissue within the group
        if name == "sudden":
            for t in solid:
                m = (q.compartment == t).to_numpy()
                g[t] = fit(z[m], tod[m])[1]
        u = z / q.compartment.map(g).to_numpy(complex)
        d = pd.DataFrame(dict(donor=q.donor, hour=tod, re=u.real, im=u.imag)).groupby("donor").mean()
        u, tod = d.re.to_numpy() + 1j * d.im.to_numpy(), d.hour.to_numpy()
        _, a = fit(u, tod)
        out.append(dict(group=name, kind="fit", hour=np.nan, value=abs(a), sem=np.nan, donors=len(d), crest_h=(axis_h - np.angle(a) * HOURS) % 24))
        w, b = np.real(u * axis), np.floor(tod / bin_h).astype(int) % int(24 / bin_h)
        for k in range(int(24 / bin_h)):
            v = w[b == k]
            if len(v) >= min_n:
                out.append(dict(group=name, kind="bin", hour=(k + 0.5) * bin_h, value=v.mean(), sem=v.std(ddof=1) / np.sqrt(len(v)), donors=len(v), crest_h=np.nan))
        parts.append(name)
    r = pd.DataFrame(out)
    r.to_csv(DATA / "fig5_dying_waves.csv", index=False)
    print(r[r.kind == "fit"].to_string())


if __name__ == "__main__":
    limit_threads(2)
    warnings.filterwarnings("ignore")
    psoriasis()
    dying()
