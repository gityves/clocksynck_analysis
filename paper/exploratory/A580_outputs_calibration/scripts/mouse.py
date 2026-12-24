"""A580 / A581 loaders: genome-wide mouse tissues with known time under feeding that conflicts with the light cycle.

    load("xin", tissue)      night- (N) or day-restricted (D) feeding, 7 ZT x 4 mice per arm; liver, heart, kidney, VAT (TPM)
    load("manella", tissue)  ad libitum (AL) or day feeding (DF), control or liver-clock knockout, 12 ZT x 2; Liver, WAT, Lung
    load("deota", tissue)    ad libitum (ALF) or night-restricted (TRF), 12 ZT x 2, 22 tissues: programmes are learned here
    load("greenwell", "liver")  ad libitum, night-restricted, arrhythmic feeding, 6 ZT x 3
Each returns (Expression, design) with design columns zt, arm (and mouse).

    python mouse.py       # shapes, genes, clock genes present; no rhythm is computed
"""
from __future__ import annotations

import importlib.util
import re
import sys
from functools import lru_cache
from pathlib import Path

HERE = Path(__file__).resolve()
PAPER = HERE.parents[3]
sys.path.insert(0, str(PAPER))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from clocksync.genes import CLOCK_GENES, canonical  # noqa: E402
from common import mouse_ids  # noqa: E402
from common.clock_outputs import Expression  # noqa: E402

XIN, MANELLA = ("liver", "heart", "kidney", "VAT"), ("Liver", "WAT", "Lung")


def builder(name):
    spec = importlib.util.spec_from_file_location(f"build_{name}", PAPER / "common/datasets" / name / "build.py")
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def by_symbol(x: pd.DataFrame, symbols) -> pd.DataFrame:
    """genes x libraries -> libraries x canonical symbols (summed)."""
    s = pd.Series([canonical(g) if isinstance(g, str) else "" for g in symbols], index=range(len(x)))
    x = x.set_axis(range(len(x))).groupby(s).sum()
    return x.drop(index="", errors="ignore").T


@lru_cache(None)
def _xin(tissue):
    B = builder("xin2021")
    f, how = B.FILES[tissue]
    x = pd.read_csv(B.SRC / f, sep="\t", dtype=str, skiprows=[1])
    ids = x["geneID"] if "geneID" in x else x.iloc[:, -1]
    cols = [c for c in x.columns if re.fullmatch(r"[DN]\d+_\d+", c)]
    t = by_symbol(x[cols].astype(float), mouse_ids.to_symbols(ids, how).tolist())
    d = pd.DataFrame(dict(arm=[c[0] for c in t.index], zt=[int(re.search(r"[DN](\d+)_", c)[1]) % 24 for c in t.index],
                          mouse=[c.split("_")[1] for c in t.index]), index=t.index)
    return Expression.from_tpm(t), d


@lru_cache(None)
def _manella(tissue):
    B = builder("manella2021")
    parts = [by_symbol(x, x.index) for x in (B.read_tissue(tissue, g) for g in B.GENOTYPES)]
    depth = np.concatenate([p.sum(axis=1) for p in parts])
    t = pd.concat(parts).fillna(0)
    d = pd.DataFrame([dict(genotype=c.split("_")[0], arm=c.split("_")[1], zt=int(c.split("_ZT")[1].split("_")[0]), mouse=c[-1])
                      for c in t.index], index=t.index)
    return Expression.from_counts(t, depth, min_cpm=20), d     # 3' libraries of about a million reads


@lru_cache(None)
def _deota():
    return builder("mouse_ageing_deota").build(genes="all")


def _deota_tissue(tissue):
    pb, donors = _deota()
    r = pb[pb.compartment == tissue].set_index("donor")
    X = Expression.from_counts(r.drop(columns=[c for c in ("compartment", "depth", "stratum") if c in r]), r.depth, min_cpm=1)
    return X, donors.loc[r.index]


@lru_cache(None)
def _greenwell(_):
    B = builder("greenwell2019")
    c = B.counts()
    c = c[0] if isinstance(c, tuple) else c
    t = by_symbol(c, c.index)
    pb, donors = B.build()
    return t, donors


def load(source, tissue):
    if source == "xin":
        return _xin(tissue)
    if source == "manella":
        return _manella(tissue)
    if source == "deota":
        return _deota_tissue(tissue)
    t, donors = _greenwell(tissue)
    t = t.loc[[i for i in t.index if i in donors.index]] if set(donors.index) & set(t.index) else t.set_axis(donors.index)
    return Expression.from_counts(t, min_cpm=1), donors.loc[t.index]


if __name__ == "__main__":
    pd.set_option("display.width", 200)
    for s, ts in (("xin", XIN), ("manella", MANELLA), ("greenwell", ("liver",)), ("deota", None)):
        for t in ts or sorted(_deota()[0].compartment.unique()):
            X, d = load(s, t)
            n = d.groupby([c for c in ("genotype", "arm") if c in d]).size().to_dict()
            print(s, t, X.y.shape, "clock genes", sum(g in X.y.columns for g in CLOCK_GENES), n, "ZT", sorted(d.zt.unique()))
