"""A567 post hoc check (E): can the hours sampled, or a flat or barely counted BMAL1, hide its opposition to the morning genes?

    python time_of_day.py     # output/time_of_day_windows.csv (GTEx, means over tissues), output/bmal1_variation.csv
Aggregates only.
"""
import warnings

import a567 as A
import numpy as np
import pandas as pd

TISSUES = ["Adrenal Gland", "Lung", "Liver", "Heart - Left Ventricle", "Skin - Sun Exposed (Lower leg)", "Esophagus - Mucosa", "Colon - Transverse"]
MIN_DONORS, MIN_TISSUES, BOOT = 20, 4, 1000


def adjusted(X14, Xref, depth, strata):
    raw = np.log(np.maximum(np.asarray(X14, float), 0.5) / np.asarray(depth, float)[:, None])
    y, codes = A.centre(raw, strata)
    alpha, ref, _ = A.offset_from(Xref, depth, raw.mean(0), strata)
    return y - alpha[:, None], codes, ref.shape[1]


def references(t):
    return [c for c in t.columns if c not in A.META and c not in A.GENES and pd.api.types.is_numeric_dtype(t[c])]


def windows(rng):
    from common import gtex
    data = {}
    for tissue in TISSUES:
        pb, don = gtex.load(tissues=[tissue], hardy=gtex.FAST, genes="all")
        data[tissue] = (pb.reset_index(drop=True), pb.donor.map(don.tod).to_numpy(float), references(pb))
    rows = []
    for width in (4, 6, 24):
        for centre in (range(0, 24, 2) if width < 24 else (12,)):
            q = {}
            for tissue, (pb, tod, ref) in data.items():
                far = np.abs((tod - centre + 12) % 24 - 12)
                keep = np.isfinite(tod) & ((far <= width / 2) if width < 24 else True)
                if keep.sum() >= MIN_DONORS:
                    s = pb[keep]
                    q[tissue] = pd.DataFrame(adjusted(s[A.GENES], s[ref], s.depth, np.zeros(len(s)))[0], index=s.donor.to_numpy())
            if len(q) < MIN_TISSUES:
                rows.append(dict(width=width, centre=centre, tissues=len(q)))
                continue
            donors = np.array(sorted(set().union(*(set(v.index) for v in q.values()))))
            draws = np.empty(BOOT)
            for b in range(BOOT):
                w = pd.Series(rng.multinomial(len(donors), np.full(len(donors), 1 / len(donors))), index=donors)
                draws[b] = np.mean([A.r_b(np.repeat(v.to_numpy(), w.loc[v.index].to_numpy(), axis=0)) for v in q.values()])
            each = [A.r_b(v.to_numpy()) for v in q.values()]
            sd = np.mean([v.to_numpy()[:, A.GENES.index("ARNTL")].std() for v in q.values()])
            rows.append(dict(width=width, centre=centre, tissues=len(q), donors=len(donors), r_B=np.mean(each), lo=np.nanquantile(draws, 0.05),
                             hi=np.nanquantile(draws, 0.95), weakest_tissue=max(each), sd_BMAL1=sd))
    return pd.DataFrame(rows)


def variation():
    def row(unit, group, X14, Xref, depth, strata):
        q, codes, n_ref = adjusted(X14, Xref, depth, strata)
        if n_ref < A.MIN_REF:
            return None
        X = np.asarray(X14, float)
        dof = len(q) / (len(q) - len(np.unique(codes)))
        total, counting = q.var(0) * dof, (1 / np.maximum(X, 1)).mean(0)
        rel = np.clip(1 - counting / total, 0, 1)
        a, k = A.GENES.index("ARNTL"), [A.GENES.index(g) for g in A.PARTNERS]
        R = np.corrcoef(q.T)[a, k]
        with np.errstate(divide="ignore", invalid="ignore"):
            fixed = np.mean(R / np.sqrt(rel[a] * rel[k]))
        return dict(unit=unit, group=group, n=len(q), counts_median=np.median(X[:, a]), share_below_5=(X[:, a] < 5).mean(), sd=np.sqrt(total[a]),
                    sd_counting=np.sqrt(counting[a]), sd_beyond_counting=np.sqrt(max(total[a] - counting[a], 0)), reliability=rel[a],
                    sd_partners_beyond_counting=np.sqrt(np.maximum(total[k] - counting[k], 0)).mean(), r_B=R.mean(), r_B_counting_removed=fixed)
    rows = []
    original = A.unit
    A.unit = lambda name, group, X14, Xref, depth, strata, *_, **__: row(name, group, X14, Xref, depth, strata)
    try:
        for source in (A.tumours, A.lines):
            rows += [r for r in source(0, None) if r]
    finally:
        A.unit = original
    return pd.DataFrame(rows)


if __name__ == "__main__":
    A.limit_threads(4)
    warnings.filterwarnings("ignore")
    v = variation()
    v.to_csv(A.OUT / "bmal1_variation.csv", index=False)
    print(v.round(3).to_string(), flush=True)
    w = windows(np.random.default_rng(5671))
    w.to_csv(A.OUT / "time_of_day_windows.csv", index=False)
    print(w.round(3).to_string())
