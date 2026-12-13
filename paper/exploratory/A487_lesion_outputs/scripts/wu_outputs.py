"""A487 step 1 (BLIND to every psoriasis series): skin output programme from timed human skin, Wu et al. 2020
(GSE139301 LCM epidermis, GSE139300 dermis; forearm; subjects sampled at 0, 6, 12 and 18 h; RMA log2 arrays).

Per gene (probe set with the highest mean, Gene Symbol of GPL13667): subject-centred log2 expression regressed on
cos / sin of clock time (24 h), F test against the subject-only model, BH over genes; amplitude (log2, half
peak-to-trough) and acrophase. Output programme O (fixed rule): genes outside `CLOCK_LIKE` and the responsive
(glucocorticoid / immediate-early) genes, BH q < 0.05 in the epidermis, the 40 with the largest epidermal amplitude.
Reference programmes written beside it: the glucocorticoid targets of `controls.GC_TARGETS` present (G), and the
14 clock genes (fits only, as a check of the time axis against the GTEx waveform's acrophase order).

    python -I wu_outputs.py         -> ../output/wu/{fits_epidermis,fits_dermis,programmes}.csv
"""
import gzip
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import f as fdist

HERE = Path(__file__).resolve()
PAPER = HERE.parents[3]
sys.path.insert(0, str(PAPER.parent / "clocksync/src"))
from clocksync.genes import canonical, CLOCK_GENES  # noqa: E402
from clocksync._core.controls import CLOCK_LIKE, RESPONSIVE_GENES, GC_TARGETS  # noqa: E402

D = Path("/mnt/max8tb/data/CoPhaser_data/cancer_circadian/skin_wu2020_gse139301")
OUT = HERE.parents[1] / "output/wu"
N_OUT, Q = 40, 0.05


def platform():
    with open(D / "GPL13667_full.txt") as fh:
        skip = next(i for i, l in enumerate(fh) if l.startswith("ID\t"))
    t = pd.read_csv(D / "GPL13667_full.txt", sep="\t", skiprows=skip, usecols=["ID", "Gene Symbol"], dtype=str,
                    on_bad_lines="skip")
    t = t.dropna()
    t = t[~t["Gene Symbol"].str.contains("///")]
    return t.set_index("ID")["Gene Symbol"].map(lambda s: canonical(s.strip()))


def read(gse):
    with gzip.open(D / f"{gse}_series_matrix.txt.gz", "rt") as fh:
        lines = fh.read().split("\n")
    title = next(l for l in lines if l.startswith("!Sample_title")).split("\t")[1:]
    title = [t.strip('"') for t in title]
    i0 = next(i for i, l in enumerate(lines) if l.startswith("!series_matrix_table_begin"))
    i1 = next(i for i, l in enumerate(lines) if l.startswith("!series_matrix_table_end"))
    rows = [l.split("\t") for l in lines[i0 + 1:i1]]
    cols = [c.strip('"') for c in rows[0]]
    X = pd.DataFrame([[v for v in r[1:]] for r in rows[1:]], index=[r[0].strip('"') for r in rows[1:]],
                     columns=cols[1:]).apply(pd.to_numeric, errors="coerce")
    m = [re.match(r"(\S+?)_(\d+) (\w)_(\d+)$", t) for t in title]
    keep = [c for c, x in zip(cols[1:], m) if x]  # the timed series (male subjects, 4 times); the rest are untimed women
    meta = pd.DataFrame([x.groups() for x in m if x], columns=["batch", "subject", "sex", "time"], index=keep)
    meta["hour"] = meta.time.astype(int) / 100.0
    return X[keep], meta


def fit(X, meta, sym):
    X = X.loc[X.index.isin(sym.index)]
    g = sym.reindex(X.index)
    best = X.mean(1).groupby(g).idxmax()
    E = X.loc[best.values]
    E.index = best.index
    subj = meta.subject.to_numpy()
    Y = E.to_numpy(float)
    Yc = Y - pd.DataFrame(Y.T).groupby(subj).transform("mean").to_numpy().T
    w = 2 * np.pi * meta.hour.to_numpy() / 24
    C = np.column_stack([np.cos(w), np.sin(w)])
    C = C - pd.DataFrame(C).groupby(subj).transform("mean").to_numpy()
    B, *_ = np.linalg.lstsq(C, Yc.T, rcond=None)
    rss1 = ((Yc.T - C @ B) ** 2).sum(0)
    rss0 = (Yc ** 2).sum(1)
    n, ns = len(subj), len(set(subj))
    df1, df2 = 2, n - ns - 2
    F = ((rss0 - rss1) / df1) / (rss1 / df2)
    p = fdist.sf(F, df1, df2)
    o = np.argsort(p)
    q = np.empty_like(p)
    q[o] = np.minimum.accumulate((p[o] * len(p) / np.arange(1, len(p) + 1))[::-1])[::-1]
    amp = np.hypot(B[0], B[1])
    acro = (np.arctan2(B[1], B[0]) * 24 / (2 * np.pi)) % 24
    return pd.DataFrame(dict(gene=E.index, mean=E.mean(1).to_numpy(), amp_log2=amp, acrophase_h=acro, p=p, q=q,
                             n=n, subjects=ns))


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    sym = platform()
    fits = {}
    for gse, name in (("GSE139301", "epidermis"), ("GSE139300", "dermis")):
        X, meta = read(gse)
        fits[name] = fit(X, meta, sym)
        fits[name].to_csv(OUT / f"fits_{name}.csv", index=False)
        print(name, meta.subject.nunique(), "subjects", len(meta), "samples;",
              int((fits[name].q < Q).sum()), "genes q < 0.05")
    ep = fits["epidermis"].set_index("gene")
    excl = set(CLOCK_LIKE) | set(RESPONSIVE_GENES) | set(CLOCK_GENES)
    cand = ep[(ep.q < Q) & ~ep.index.isin(excl)].sort_values("amp_log2", ascending=False)
    O = cand.head(N_OUT)
    G = ep.reindex([g for g in GC_TARGETS if g in ep.index])
    K = ep.reindex([g for g in CLOCK_GENES if g in ep.index])
    rows = [O.assign(programme="O"), G.assign(programme="G"), K.assign(programme="clock")]
    P = pd.concat(rows).reset_index().rename(columns={"index": "gene"})
    P.to_csv(OUT / "programmes.csv", index=False)
    pd.set_option("display.width", 200)
    print(P.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
