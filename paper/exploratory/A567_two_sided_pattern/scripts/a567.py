"""A567 (registered): does BMAL1 run opposite to the morning clock genes, once each sample's offset is measured on other genes?

Per unit (a cell class of a cancer, a cell-line group, a fetal organ, a GTEx tissue): log fractions of the 14 clock genes
centred within strata, minus the sample's offset (median over level-matched non-clock genes, centred the same way);
r_B = mean correlation of ARNTL with NR1D1, DBP, PER3, TEF, CIART, 90 % bootstrap interval over samples within strata.

    python a567.py [--boot 2000]        # output/units.csv, output/pooled.csv, output/sets.csv
GTEx: per-tissue aggregates only.
"""
import argparse
import glob
import sys
import time
import warnings
from pathlib import Path

HERE = Path(__file__).resolve()
PAPER = HERE.parents[3]
FIG = PAPER / "manuscript/figures"
sys.path[:0] = [str(PAPER), str(FIG)]
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import clocksync as cs  # noqa: E402
import loaders as L  # noqa: E402
from clocksync.config import limit_threads  # noqa: E402
from clocksync.waveform import HOURS  # noqa: E402

OUT = HERE.parents[1] / "output"
WF = cs.gtex()
GENES = list(WF.genes)
PEAK = np.mod(np.asarray(WF.psi) * HOURS, 24)
MORNING, NIGHT = [g for g, p in zip(GENES, PEAK) if p < 13], [g for g, p in zip(GENES, PEAK) if p > 17]
PARTNERS = ("NR1D1", "DBP", "PER3", "TEF", "CIART")
META = {"donor", "compartment", "stratum", "depth", "n_cells"}
CANCERS = ("ESCA", "STAD", "PAAD", "LUAD", "lung_mixed", "THCA", "LIHC", "KIRC", "PRAD", "BRCA", "OV", "COAD", "CESC")
PATTERNED = ("STAD", "PAAD", "LUAD", "lung_mixed", "THCA", "LIHC", "KIRC", "PRAD")
MIN_REF, MIN_COUNT, SEED = 200, 3, 567


def centre(y, strata):
    codes = pd.factorize(pd.Series(strata).astype(str))[0]
    out = np.array(y, float)
    for c in np.unique(codes):
        out[codes == c] -= out[codes == c].mean(0)
    return out, codes


def offset_from(X, depth, clock_level, strata, residual=None):
    """Per-sample offset and the reference genes' matrix (log fractions centred within strata)."""
    X = np.asarray(X, float)
    keep = (X >= MIN_COUNT).mean(0) >= 0.9
    y = np.log(np.maximum(X[:, keep], 0.5) / np.asarray(depth, float)[:, None])
    level = y.mean(0)
    inside = (level >= clock_level.min()) & (level <= clock_level.max())
    y, level = y[:, inside], level[inside]
    y = residual(y) if residual is not None else centre(y, strata)[0]
    return np.median(y, 1), y, level


def r_b(y, genes=GENES):
    z = (y - y.mean(0)) / y.std(0)
    a = z[:, genes.index("ARNTL")]
    return float(np.mean([np.mean(a * z[:, genes.index(g)]) for g in PARTNERS]))


def between(y):
    R = np.corrcoef(y.T)
    return float(R[np.ix_([GENES.index(g) for g in MORNING], [GENES.index(g) for g in NIGHT])].mean())


def boot(y, codes, n, rng):
    groups = [np.flatnonzero(codes == c) for c in np.unique(codes)]
    out = np.empty((n, 2))
    for b in range(n):
        i = np.concatenate([g[rng.integers(len(g), size=len(g))] for g in groups])
        q = y[i]
        ok = q.std(0) > 0
        out[b] = (r_b(q), between(q)) if ok.all() else np.nan
    return np.nanquantile(out, [0.05, 0.95], axis=0), np.nanstd(np.arctanh(np.clip(out[:, 0], -0.99, 0.99)))


def unit(name, group, X14, Xref, depth, strata, n_boot, rng, residual=None, y14=None):
    """One row of the table; X14 / Xref counts (or y14: log fractions already adjusted)."""
    raw14 = np.log(np.maximum(np.asarray(X14, float), 0.5) / np.asarray(depth, float)[:, None])
    y, codes = centre(raw14 if y14 is None else y14, strata)
    alpha, ref, level = offset_from(Xref, depth, raw14.mean(0), strata, residual)
    row = dict(unit=name, group=group, n=len(y), strata=len(np.unique(codes)), reference_genes=ref.shape[1], offset_sd=alpha.std())
    if ref.shape[1] < MIN_REF:
        return dict(row, call="not readable: too few reference genes")
    q = y - alpha[:, None]
    raw, centred = r_b(y), r_b(y - y.mean(1, keepdims=True))
    (lo, hi), se = boot(q, codes, n_boot, rng)
    level14, sets = raw14.mean(0), []
    near = [np.argsort(np.abs(level - level14[GENES.index(g)]))[:50] for g in ("ARNTL", *PARTNERS)]
    z = (ref - alpha[:, None])
    z = (z - z.mean(0)) / z.std(0)
    for _ in range(200):
        k = [int(rng.choice(v)) for v in near]
        sets.append(np.mean([np.mean(z[:, k[0]] * z[:, j]) for j in k[1:] if j != k[0]]))
    est = r_b(q)
    good = abs(np.median(sets)) <= 0.10
    call = "not readable: offset check" if not good else "opposite" if hi[0] < 0 else "one-sided" if lo[0] > -0.10 else "not decided"
    return dict(row, r_B=est, lo=lo[0], hi=hi[0], se_z=se, between=between(q), between_lo=lo[1], between_hi=hi[1], r_B_raw=raw, r_B_centred_on_14=centred,
                sets_median=np.median(sets), sets_q05=np.quantile(sets, 0.05), call=call)


def tumours(n_boot, rng):
    for cancer in CANCERS:
        fr = pd.read_parquet(L.FRAMES / f"{cancer}.parquet")
        parts = [p[(p.compartment == L.CC) & p.donor.isin(set(fr.donor))] for p in (pd.read_parquet(f) for f in sorted(glob.glob(str(L.SPLIT / "split_*.parquet"))))]
        parts = [p for p in parts if len(p)]
        strata = fr.drop_duplicates("donor").set_index("donor").stratum
        frames = {}
        if parts:
            shared = sorted(set.intersection(*(set(p.columns) for p in parts)))
            h = pd.concat([p[shared] for p in parts], ignore_index=True)
            frames["cancer cells"] = h.assign(stratum=h.donor.map(strata))
        for key, name in (("tumour:fibroblast", "fibroblasts"), ("tumour:endothelial", "endothelium")):
            frames[name] = fr[fr.compartment == key].reset_index(drop=True)
        for name, t in frames.items():
            if len(t) < 15:
                continue
            ref = [c for c in t.columns if c not in META and c not in GENES and pd.api.types.is_numeric_dtype(t[c])]
            yield unit(cancer, name, t[GENES], t[ref], t.depth, t.stratum, n_boot, rng)


def lines(n_boot, rng):
    folder, pooled = PAPER / "exploratory/A529_cell_lines/output/units", []
    for f in sorted(folder.glob("*.parquet")):
        t = pd.read_parquet(f)
        if len(t) < 20 or f.stem in ("Lymphoid", "Myeloid"):
            continue
        ref = [c for c in t.columns if c not in META and c not in GENES and pd.api.types.is_numeric_dtype(t[c])]
        if f.stem == "Fibroblast":
            yield unit("fibroblast lines", "cell lines", t[GENES], t[ref], t.depth, t.stratum, n_boot, rng)
        else:
            pooled.append(t.assign(stratum=f.stem + "|" + t.stratum.astype(str)))
    t = pd.concat(pooled, ignore_index=True)
    size = t.groupby("stratum").donor.transform("size")
    t = t[size >= 5].reset_index(drop=True)
    ref = [c for c in t.columns if c not in META and c not in GENES and pd.api.types.is_numeric_dtype(t[c])]
    yield unit("cancer lines", "cell lines", t[GENES], t[ref].fillna(0), t.depth, t.stratum, n_boot, rng)


def fetal(n_boot, rng):
    import fetal_samples as F
    from common import development as dev
    for name in ("adrenal_blind", "adrenal_all", "cortex", "lung", "liver", "heart", "kidney", "medulla"):
        folder, script, test = F.UNITS[name]
        m, counts, obs = F._loaded(folder, script)
        if script == "score_a328a":
            rows, cov = m.rows(obs, test), m.cov
        else:
            l1, _ = m.tests(obs)
            rows, cov = l1[test][0], l1[test][1]
        y, o = F.unit(name)
        sub = obs[rows]
        genes = [g for g in counts.columns if g not in GENES and pd.api.types.is_numeric_dtype(counts[g])]
        X14, X = counts.loc[sub.index, GENES], counts.loc[sub.index, genes]
        depth = sub["depth"].to_numpy(float) if "depth" in sub else counts.loc[sub.index].select_dtypes("number").sum(1).to_numpy(float)
        Z = np.asarray(cov(sub), float) if callable(cov) else np.zeros((len(sub), 0))

        def fitted(v, Z=Z, blocks=o.block.to_numpy()):  # as development.adjust (intercept included), then centred within blocks
            return centre(dev.residual(v, Z), blocks)[0]
        yield unit(name, "before birth", X14, X, depth, o.block, n_boot, rng, residual=fitted, y14=y[GENES].to_numpy(float))


def adults(n_boot, rng):
    from common import gtex
    tissues = ["Adrenal Gland", "Lung", "Liver", "Heart - Left Ventricle", "Skin - Sun Exposed (Lower leg)", "Esophagus - Mucosa", "Colon - Transverse", "Whole Blood"]
    for tissue in tissues:
        pb, don = gtex.load(tissues=[tissue], hardy=gtex.FAST, genes="all")
        tod = pb.donor.map(don.tod).to_numpy(float)
        ref = [c for c in pb.columns if c not in META and c not in GENES]
        for label, keep in (("all hours", np.ones(len(pb), bool)), ("08-18 h", (tod >= 8) & (tod <= 18))):
            q = pb[keep]
            yield unit(tissue, f"GTEx, {label}", q[GENES], q[ref], q.depth, np.zeros(len(q)), n_boot, rng)


def pool(t):
    """DerSimonian-Laird on Fisher z."""
    z, v = np.arctanh(t.r_B), t.se_z ** 2
    w = 1 / v
    m = (w * z).sum() / w.sum()
    tau = max(0.0, ((w * (z - m) ** 2).sum() - (len(t) - 1)) / (w.sum() - (w ** 2).sum() / w.sum()))
    w = 1 / (v + tau)
    m, se = (w * z).sum() / w.sum(), w.sum() ** -0.5
    return dict(units=len(t), patients=int(t.n.sum()), r_B=np.tanh(m), lo=np.tanh(m - 1.645 * se), hi=np.tanh(m + 1.645 * se), tau=np.sqrt(tau))


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--boot", type=int, default=2000)
    ap.add_argument("--only", default="", help="rerun one source (tumours, lines, fetal, adults) and replace its rows")
    a = ap.parse_args()
    limit_threads(2)
    warnings.filterwarnings("ignore")
    OUT.mkdir(parents=True, exist_ok=True)
    rows, t0 = [], time.time()
    groups = dict(tumours=("cancer cells", "fibroblasts", "endothelium"), lines=("cell lines",), fetal=("before birth",), adults=("GTEx, all hours", "GTEx, 08-18 h"))
    if a.only:
        old = pd.read_csv(OUT / "units.csv")
        rows = old[~old.group.isin(groups[a.only])].to_dict("records")
    for k, source in enumerate((tumours, lines, fetal, adults)):
        if a.only and source.__name__ != a.only:
            continue
        rng = np.random.default_rng([SEED, k])
        try:
            for r in source(a.boot, rng):
                rows.append(r)
                print(f"{time.time() - t0:5.0f} s", {i: (round(v, 3) if isinstance(v, float) else v) for i, v in r.items() if i in ("unit", "group", "n", "reference_genes", "r_B", "lo", "hi", "r_B_raw", "sets_median", "call")}, flush=True)
        except Exception as e:  # noqa: BLE001 - one source that fails must not hide the others; reported
            print("FAILED", source.__name__, type(e).__name__, e, flush=True)
        pd.DataFrame(rows).to_csv(OUT / "units.csv", index=False)
    t = pd.DataFrame(rows)
    c = t[(t.group == "cancer cells") & t.unit.isin(PATTERNED) & t.r_B.notna()]
    f = t[(t.group == "fibroblasts") & t.r_B.notna()]
    p = pd.DataFrame([dict(pool="cancer cells, the other patterned cancers", **pool(c)), dict(pool="fibroblasts, all cancers", **pool(f)),
                      dict(pool="cancer cells, all but ESCA", **pool(t[(t.group == "cancer cells") & (t.unit != "ESCA") & t.r_B.notna()]))])
    p.to_csv(OUT / "pooled.csv", index=False)
    print(p.round(3).to_string())


if __name__ == "__main__":
    main()
